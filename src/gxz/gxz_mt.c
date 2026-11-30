// SPDX-License-Identifier: 0BSD
// gxz: continuous-dictionary multi-threaded compression (-T<N>, N > 1).
//
// One .xz Stream, one Block, one LZMA2 chunk sequence with a single
// dictionary reset at the start and no state resets: parallelism comes from
// splitting the *parse* (match finding and symbol choice), not the coding.
// The stream is processed in waves of WAVE_SLICES slices of SLICE bytes:
//   1. ingest   (main): genomes are read/normalized into the stream buffer;
//   2. index    (pool): DNA sampling per interval in parallel, sample ids
//               assigned in order, chain linking partitioned by head slot
//               (race-free, order-preserving); text records sequentially;
//   3. parse    (pool): each slice is parsed by a worker into a list of
//               explicit-distance symbols, using a dry-run LZMA model seeded
//               from the coder's model at the start of the wave (prices);
//   4. code     (main): slices are range-coded in order against the true,
//               continuous model; distances are remapped to rep codes.
// The index only links backwards, so a worker's queries at position x see
// exactly the data before x: the result is deterministic and independent of
// the thread count (identical archives for every N > 1).
// Pool design follows minimap2's kt_for (work-stealing over task indices).

#include "gxz_mt.h"
#include "gxz_comp.h"

#include <pthread.h>
#include <stdlib.h>
#include <string.h>

// ---------------------------------------------------------------------------
// Fork-join pool (caller participates as thread 0)
// ---------------------------------------------------------------------------

typedef void (*gm_fn)(void *ctx, size_t task, int tid);

typedef struct gm_pool gm_pool;
typedef struct {
	gm_pool *p;
	int tid;
} gm_targ;

struct gm_pool {
	int n;
	pthread_t *th;
	gm_targ *args;
	pthread_mutex_t mu;
	pthread_cond_t cv_start, cv_done;
	gm_fn fn;
	void *ctx;
	size_t ntask;
	size_t next;
	int active;
	unsigned gen;
	bool quit;
};

static void
pool_work(gm_pool *p, gm_fn fn, void *ctx, size_t ntask, int tid)
{
	for (;;) {
		const size_t t = __atomic_fetch_add(&p->next, 1, __ATOMIC_RELAXED);
		if (t >= ntask)
			break;
		fn(ctx, t, tid);
	}
}

static void *
pool_main(void *arg)
{
	gm_targ *a = arg;
	gm_pool *p = a->p;
	unsigned seen = 0;
	pthread_mutex_lock(&p->mu);
	for (;;) {
		while (p->gen == seen && !p->quit)
			pthread_cond_wait(&p->cv_start, &p->mu);
		if (p->quit)
			break;
		seen = p->gen;
		gm_fn fn = p->fn;
		void *ctx = p->ctx;
		const size_t ntask = p->ntask;
		pthread_mutex_unlock(&p->mu);
		pool_work(p, fn, ctx, ntask, a->tid);
		pthread_mutex_lock(&p->mu);
		if (--p->active == 0)
			pthread_cond_signal(&p->cv_done);
	}
	pthread_mutex_unlock(&p->mu);
	return NULL;
}

static void
pool_init(gm_pool *p, int n)
{
	memset(p, 0, sizeof(*p));
	p->n = n;
	pthread_mutex_init(&p->mu, NULL);
	pthread_cond_init(&p->cv_start, NULL);
	pthread_cond_init(&p->cv_done, NULL);
	p->th = gxz_malloc((size_t)n * sizeof(pthread_t));
	p->args = gxz_malloc((size_t)n * sizeof(gm_targ));
	for (int i = 1; i < n; ++i) {
		p->args[i].p = p;
		p->args[i].tid = i;
		if (pthread_create(&p->th[i], NULL, pool_main, &p->args[i]) != 0)
			gxz_die("cannot create thread");
	}
}

static void
pool_run(gm_pool *p, size_t ntask, gm_fn fn, void *ctx)
{
	if (ntask == 0)
		return;
	if (p->n == 1 || ntask == 1) {
		for (size_t t = 0; t < ntask; ++t)
			fn(ctx, t, 0);
		return;
	}
	pthread_mutex_lock(&p->mu);
	p->fn = fn;
	p->ctx = ctx;
	p->ntask = ntask;
	p->next = 0;
	p->active = p->n - 1;
	++p->gen;
	pthread_cond_broadcast(&p->cv_start);
	pthread_mutex_unlock(&p->mu);
	pool_work(p, fn, ctx, ntask, 0);
	pthread_mutex_lock(&p->mu);
	while (p->active > 0)
		pthread_cond_wait(&p->cv_done, &p->mu);
	pthread_mutex_unlock(&p->mu);
}

static void
pool_free(gm_pool *p)
{
	pthread_mutex_lock(&p->mu);
	p->quit = true;
	pthread_cond_broadcast(&p->cv_start);
	pthread_mutex_unlock(&p->mu);
	for (int i = 1; i < p->n; ++i)
		pthread_join(p->th[i], NULL);
	pthread_mutex_destroy(&p->mu);
	pthread_cond_destroy(&p->cv_start);
	pthread_cond_destroy(&p->cv_done);
	free(p->th);
	free(p->args);
}

// ---------------------------------------------------------------------------
// Compressor state
// ---------------------------------------------------------------------------

typedef struct {
	lz_enc e;               // dry-run encoder (prices, rep state)
	gx_parse ps;
	uint32_t *toff, *tk;    // sampling arena (appended per segment)
	size_t tn, tcap;
	uint64_t n_lookups, n_hits;
} gm_worker;

typedef struct {
	size_t worker;          // which worker arena holds the samples
	size_t off, cnt;        // range in that arena
} gm_samp;

typedef struct {
	gc_params par;
	int nth;
	uint64_t slice;
	uint32_t wave_slices;
	uint64_t warm;          // warm-up bytes before each slice (k > 0)
	uint8_t *sb;
	size_t cap;
	uint64_t base, end;
	gx_index ix;
	lz_enc e;               // the real coder
	gxz_xzw w;
	gm_pool pool;
	gm_worker *wk;
	gx_segs dna, segs;
	gm_samp *samp;          // per DNA segment of the wave
	size_t samp_cap;
	uint32_t *wkeys;        // head slot per sample id of the wave
	size_t wkeys_cap;
	lz_rec *recs;           // per slice of the wave
	size_t nrecs;
	// current wave (for task callbacks)
	uint64_t ws, we, sid0;
	size_t *dseg;           // indices of DNA segments in segs
	size_t ndseg, dseg_cap;
	lz_model snap;          // coder model at wave start
	uint32_t snap_state, snap_reps[4];
	double t_ingest, t_index, t_parse, t_code;
	double t_sample, t_place, t_link, t_textidx;
} gm_comp;

static void
gm_open(gm_comp *c, const gc_params *par, const char *path, int nth)
{
	memset(c, 0, sizeof(*c));
	c->par = *par;
	c->nth = nth;
	uint32_t sl = 0;
	const char *ev = getenv("GXZ_SLICE");
	if (ev && *ev)
		sl = (uint32_t)strtoul(ev, NULL, 0);
	c->slice = (uint64_t)(sl ? sl : 8) << 20;
	ev = getenv("GXZ_WAVE");
	c->wave_slices = (ev && *ev) ? (uint32_t)strtoul(ev, NULL, 0) : 8;
	if (c->wave_slices < 1)
		c->wave_slices = 1;
	ev = getenv("GXZ_WARM");
	c->warm = (uint64_t)((ev && *ev) ? strtoul(ev, NULL, 0) : 1024) << 10;
	c->cap = (size_t)par->dict + 3 * (size_t)c->slice * c->wave_slices
			+ (64u << 20);
	c->sb = gxz_malloc(c->cap + 64);
	lz_init(&c->e, par->lc, par->lp, par->pb, 0xE0);
	c->e.buf = c->sb;
	uint32_t ring_bits = 26 - par->samp_bits + 1;
	if (ring_bits < 16)
		ring_bits = 16;
	gx_index_init(&c->ix, par->samp_bits, ring_bits, par->head_bits, 23, 18,
			false);
	gx_dna_simd_init();
	pool_init(&c->pool, nth);
	c->wk = gxz_malloc((size_t)nth * sizeof(gm_worker));
	memset(c->wk, 0, (size_t)nth * sizeof(gm_worker));
	for (int i = 0; i < nth; ++i) {
		gm_worker *w = &c->wk[i];
		lz_init(&w->e, par->lc, par->lp, par->pb, 0xE0);
		w->e.dry = true;
		gx_parse_init(&w->ps, &c->par, &c->ix, &w->e);
		w->ps.timing = false;
	}
	gxz_xzw_open(&c->w, path, par->dict, par->lc, par->lp, par->pb);
}

static void
gm_ensure_space(gm_comp *c, size_t need)
{
	if ((size_t)(c->end - c->base) + need <= c->cap)
		return;
	uint64_t keep = c->e.pos > c->par.dict ? c->e.pos - c->par.dict : 0;
	keep &= ~(uint64_t)63;
	if (keep < c->base)
		keep = c->base;
	const size_t live = (size_t)(c->end - keep);
	memmove(c->sb, c->sb + (keep - c->base), live);
	c->base = keep;
	if (live + need > c->cap) {
		c->cap = live + need + (64u << 20);
		c->sb = gxz_realloc(c->sb, c->cap + 64);
	}
}

static void
hdr_cb_mt(void *ctx, size_t hs, size_t he)
{
	gx_segs *s = ctx;
	if (hs > 0 && s->payload_at + hs - 1 > s->seq_start)
		gx_segs_push(s, s->seq_start, s->payload_at + hs - 1, 1);
	s->seq_start = s->payload_at + he + 1;
}

/// Place one genome into the stream buffer (no encoding). Returns raw bytes.
static uint64_t
gm_ingest(gm_comp *c, const char *name, const char *path, gxz_rawbuf *scratch)
{
	uint8_t hdrbuf[4 * GXZ_TAR_BLOCK + 8192];
	const size_t hl = gxz_tar_header(hdrbuf, sizeof(hdrbuf), name, 0);
	uint64_t fsize;
	const int gz = gxz_probe_file(path, &fsize);
	size_t raw_len = (size_t)fsize;
	if (gz) {
		gxz_read_file(path, scratch);
		raw_len = scratch->raw_len;
	}
	gm_ensure_space(c, hl + gxz_norm_bound(raw_len) + GXZ_TAR_BLOCK + 2048);
	const uint64_t start = c->end;
	const uint64_t payload_at = start + hl;
	uint8_t *dst = c->sb + (payload_at - c->base);
	gx_segs *dna = &c->dna;
	size_t len;
	if (gz) {
		len = gx_normalize_member(scratch->raw, raw_len, dst, payload_at, dna);
	} else {
		gxz_read_plain(path, dst, fsize);
		len = (size_t)fsize;
		dna->payload_at = payload_at;
		dna->seq_start = payload_at;
		const size_t n0 = dna->n;
		if (gxz_is_normalized(dst, len, hdr_cb_mt, dna)) {
			if (len > 0 && payload_at + len - 1 > dna->seq_start)
				gx_segs_push(dna, dna->seq_start, payload_at + len - 1, 1);
		} else {
			dna->n = n0;
			if (scratch->raw_cap < len + 1) {
				free(scratch->raw);
				scratch->raw_cap = len + 1;
				scratch->raw = gxz_malloc(scratch->raw_cap);
			}
			memcpy(scratch->raw, dst, len);
			len = gx_normalize_member(scratch->raw, (size_t)fsize, dst,
					payload_at, dna);
		}
	}
	gxz_tar_header(c->sb + (start - c->base), hl, name, len);
	const size_t pad = (GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK) % GXZ_TAR_BLOCK;
	memset(dst + len, 0, pad + 64);
	c->end = payload_at + len + pad;
	gxz_xzw_data(&c->w, c->sb + (start - c->base), (size_t)(c->end - start));
	return gz ? raw_len : fsize;
}

// --- index phase -------------------------------------------------------------

static void
task_sample(void *ctx, size_t k, int tid)
{
	gm_comp *c = ctx;
	gm_worker *w = &c->wk[tid];
	const gx_seg *g = &c->segs.v[c->dseg[k]];
	const size_t n = (size_t)(g->b - g->a);
	if (w->tn + n + 64 > w->tcap) {
		w->tcap = (w->tn + n + 64) * 2;
		w->toff = gxz_realloc(w->toff, w->tcap * sizeof(uint32_t));
		w->tk = gxz_realloc(w->tk, w->tcap * sizeof(uint32_t));
	}
	const size_t cnt = gx_dna_sample(c->sb + (g->a - c->base), n,
			c->par.samp_bits, w->toff + w->tn, w->tk + w->tn);
	c->samp[k].worker = (size_t)tid;
	c->samp[k].off = w->tn;
	c->samp[k].cnt = cnt;
	w->tn += cnt;
}

static void
task_place(void *ctx, size_t k, int tid)
{
	(void)tid;
	gm_comp *c = ctx;
	const gx_seg *g = &c->segs.v[c->dseg[k]];
	const gm_samp *sm = &c->samp[k];
	const gm_worker *w = &c->wk[sm->worker];
	const uint32_t a32 = (uint32_t)g->a;
	const uint32_t mask = c->ix.s_mask;
	for (size_t j = 0; j < sm->cnt; ++j) {
		const uint64_t id = g->id0 + j;
		c->ix.s_rec[id & mask].pos = a32 + w->toff[sm->off + j];
		c->ix.s_rec[id & mask].key = w->tk[sm->off + j];
		c->wkeys[id - c->sid0] = gx_dna_slot(&c->ix, w->tk[sm->off + j]);
	}
}

static void
task_link(void *ctx, size_t part, int tid)
{
	(void)tid;
	gm_comp *c = ctx;
	gx_dna_link_part(&c->ix, c->sid0, c->ix.s_count, c->wkeys,
			(uint32_t)part, (uint32_t)c->nth);
}

// --- parse phase -------------------------------------------------------------

static void
task_parse(void *ctx, size_t k, int tid)
{
	gm_comp *c = ctx;
	gm_worker *w = &c->wk[tid];
	lz_enc *e = &w->e;
	const uint64_t s = c->ws + (uint64_t)k * c->slice;
	const uint64_t t = s + c->slice < c->we ? s + c->slice : c->we;
	// Seed the dry-run model with the coder's state at the wave start.
	memcpy(&e->m, &c->snap, sizeof(e->m));
	e->state = c->snap_state;
	memcpy(e->reps, c->snap_reps, sizeof(e->reps));
	lz_update_len_prices(e);
	lz_update_dist_prices(e);
	e->buf = c->sb;
	e->base = c->base;
	e->chunk_open = false;
	lz_rec *r = &c->recs[k];
	r->n = 0;
	gx_parse *ps = &w->ps;
	ps->sb = c->sb;
	ps->base = c->base;
	// Warm-up: slices after the first of the wave first dry-parse the
	// preceding bytes of this wave (unrecorded) to adapt prices and reps.
	uint64_t s0 = s;
	if (k > 0 && c->warm) {
		s0 = s - c->warm < c->ws ? c->ws : s - c->warm;
		// Start at a segment boundary so that text/DNA state is clean.
		size_t lo = 0, hi = c->segs.n;
		while (lo < hi) {
			const size_t mid = (lo + hi) / 2;
			if (c->segs.v[mid].b <= s0)
				lo = mid + 1;
			else
				hi = mid;
		}
		if (lo < c->segs.n && c->segs.v[lo].a > s0)
			s0 = c->segs.v[lo].a;
		if (s0 > s)
			s0 = s;
	}
	e->pos = s0;
	e->rec = s0 < s ? NULL : r;
	size_t lo = 0, hi = c->segs.n;
	while (lo < hi) {
		const size_t mid = (lo + hi) / 2;
		if (c->segs.v[mid].b <= s0)
			lo = mid + 1;
		else
			hi = mid;
	}
	for (size_t i = lo; i < c->segs.n && c->segs.v[i].a < t; ++i) {
		const gx_seg *g = &c->segs.v[i];
		// Parse up to the slice start without recording, then record.
		for (int phase = 0; phase < 2; ++phase) {
			const uint64_t lim = phase == 0 ? s : t;
			const uint64_t b = g->b < lim ? g->b : lim;
			if (phase == 1 && e->rec == NULL && e->pos >= s) {
				if (e->pos != s)
					gxz_die("internal error: slice %zu recording starts "
							"at %llu, expected %llu", k,
							(unsigned long long)e->pos,
							(unsigned long long)s);
				e->rec = r;
			}
			if (e->pos >= b)
				continue;
			const uint64_t p0 = e->pos;
			if (g->dna)
				gx_parse_dna(ps, b, g->id0, g->id1, NULL);
			else
				gx_parse_text(ps, b, g->id0 + (e->pos - g->a));
			if (e->pos != b)
				gxz_die("internal error: slice %zu %s segment [%llu, %llu) "
						"parsed %llu -> %llu, limit %llu", k,
						g->dna ? "DNA" : "text",
						(unsigned long long)g->a, (unsigned long long)g->b,
						(unsigned long long)p0, (unsigned long long)e->pos,
						(unsigned long long)b);
		}
	}
	e->rec = NULL;
}

// --- code phase ----------------------------------------------------------------

static void
code_records(gm_comp *c, const lz_rec *r)
{
	lz_enc *e = &c->e;
	// Replay the worker's symbols. Kinds are kept (a match stays a match,
	// rep i stays rep i) so that the coder's rep state follows the
	// worker's; only when they disagree (after a slice start) is a rep
	// re-resolved by distance.
	for (size_t i = 0; i < r->n; i += 2) {
		const uint32_t dist = r->v[i];
		if (dist == 0) {
			// Literal runs use the full 32-bit count (runs can exceed
			// 65,535 bytes in novel sequence).
			const uint32_t run = r->v[i + 1];
			for (uint32_t j = 0; j < run; ++j)
				lz_literal(e);
			continue;
		}
		const uint32_t len = r->v[i + 1] & 0xFFFF;
		const uint32_t kind = r->v[i + 1] >> 16;
		if (kind > 0 && e->reps[kind - 1] + 1 == dist) {
			lz_rep(e, kind - 1, len);
			continue;
		}
		uint32_t rep = 4;
		if (kind > 0)
			for (uint32_t k = 0; k < 4; ++k)
				if (e->reps[k] + 1 == dist) {
					rep = k;
					break;
				}
		if (rep < 4 && (len > 1 || rep == 0))
			lz_rep(e, rep, len);   // a 1-byte rep exists only for rep0
		else if (len == 1)
			lz_literal(e);
		else
			lz_match(e, dist, len);
	}
}

static void
gm_encode_wave(gm_comp *c, uint64_t ws, uint64_t we)
{
	double t0 = gxz_now();
	// Segments of the wave.
	gx_segs *sg = &c->segs;
	sg->n = 0;
	uint64_t x = ws;
	for (size_t i = 0; i < c->dna.n; ++i) {
		gx_segs_push(sg, x, c->dna.v[i].a, 0);
		gx_segs_push(sg, c->dna.v[i].a, c->dna.v[i].b, 1);
		x = c->dna.v[i].b;
	}
	gx_segs_push(sg, x, we, 0);
	c->dna.n = 0;
	c->ndseg = 0;
	for (size_t i = 0; i < sg->n; ++i) {
		if (!sg->v[i].dna)
			continue;
		if (c->ndseg == c->dseg_cap) {
			c->dseg_cap = c->dseg_cap ? 2 * c->dseg_cap : 1024;
			c->dseg = gxz_realloc(c->dseg, c->dseg_cap * sizeof(size_t));
		}
		c->dseg[c->ndseg++] = i;
	}
	if (c->ndseg > c->samp_cap) {
		c->samp_cap = c->ndseg * 2;
		c->samp = gxz_realloc(c->samp, c->samp_cap * sizeof(gm_samp));
	}
	// Index: sample (parallel), assign ids (ordered), place + link (parallel).
	for (int i = 0; i < c->nth; ++i)
		c->wk[i].tn = 0;
	double ta = gxz_now();
	pool_run(&c->pool, c->ndseg, task_sample, c);
	double tb = gxz_now();
	c->sid0 = c->ix.s_count;
	uint64_t id = c->sid0;
	for (size_t k = 0; k < c->ndseg; ++k) {
		gx_seg *g = &sg->v[c->dseg[k]];
		g->id0 = id;
		id += c->samp[k].cnt;
		g->id1 = id;
	}
	const size_t nw = (size_t)(id - c->sid0);
	if (nw > c->wkeys_cap) {
		c->wkeys_cap = nw + nw / 2 + 1024;
		free(c->wkeys);
		c->wkeys = gxz_malloc(c->wkeys_cap * sizeof(uint32_t));
	}
	pool_run(&c->pool, c->ndseg, task_place, c);
	c->ix.s_count = id;
	double tc = gxz_now();
	pool_run(&c->pool, (size_t)c->nth, task_link, c);
	double td = gxz_now();
	for (size_t i = 0; i < sg->n; ++i) {
		gx_seg *g = &sg->v[i];
		if (!g->dna)
			g->id0 = gx_text_add(&c->ix, c->sb, c->base, g->a, g->b);
	}
	double t1 = gxz_now();
	c->t_sample += tb - ta;
	c->t_place += tc - tb;
	c->t_link += td - tc;
	c->t_textidx += t1 - td;
	// Parse slices in parallel.
	const size_t ns = (size_t)((we - ws + c->slice - 1) / c->slice);
	if (ns > c->nrecs) {
		c->recs = gxz_realloc(c->recs, ns * sizeof(lz_rec));
		memset(c->recs + c->nrecs, 0, (ns - c->nrecs) * sizeof(lz_rec));
		c->nrecs = ns;
	}
	memcpy(&c->snap, &c->e.m, sizeof(c->snap));
	c->snap_state = c->e.state;
	memcpy(c->snap_reps, c->e.reps, sizeof(c->snap_reps));
	c->ws = ws;
	c->we = we;
	c->e.buf = c->sb;
	c->e.base = c->base;
	pool_run(&c->pool, ns, task_parse, c);
	double t2 = gxz_now();
	// Code in order (each slice must end exactly at its boundary).
	for (size_t k = 0; k < ns; ++k) {
		code_records(c, &c->recs[k]);
		const uint64_t t = ws + (uint64_t)(k + 1) * c->slice < we
				? ws + (uint64_t)(k + 1) * c->slice : we;
		if (c->e.pos != t)
			gxz_die("internal error: slice %zu/%zu of wave [%llu, %llu) "
					"ends at %llu, expected %llu", k, ns,
					(unsigned long long)ws, (unsigned long long)we,
					(unsigned long long)c->e.pos,
					(unsigned long long)t);
	}
	if (c->e.pos != we)
		gxz_die("internal error: coder position %llu != wave end %llu",
				(unsigned long long)c->e.pos, (unsigned long long)we);
	if (c->e.out_len) {
		gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
		lz_consume_out(&c->e);
	}
	double t3 = gxz_now();
	c->t_index += t1 - t0;
	c->t_parse += t2 - t1;
	c->t_code += t3 - t2;
}

static uint64_t
gm_out_bytes(const gm_comp *c)
{
	return c->w.file_bytes + c->e.out_len
			+ (c->e.chunk_open ? lz_chunk_bytes(&c->e) : 0);
}

static uint64_t
gm_close(gm_comp *c)
{
	lz_finish(&c->e, true);
	gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
	lz_consume_out(&c->e);
	gxz_xzw_close(&c->w);
	const uint64_t bytes = c->w.file_bytes;
	if (gxz_verbose) {
		uint64_t look = 0, hit = 0;
		for (int i = 0; i < c->nth; ++i) {
			look += c->wk[i].ps.n_anchor_lookups;
			hit += c->wk[i].ps.n_anchor_hits;
		}
		fprintf(stderr, "bxz-mt: %d threads, slice %llu MiB x %u; ingest %.2f s, "
				"index %.2f s, parse %.2f s, code %.2f s; anchors %llu/%llu\n",
				c->nth, (unsigned long long)(c->slice >> 20), c->wave_slices,
				c->t_ingest, c->t_index, c->t_parse, c->t_code,
				(unsigned long long)hit, (unsigned long long)look);
		fprintf(stderr, "bxz-mt: index = sample %.2f + place %.2f + link %.2f "
				"+ text %.2f s\n", c->t_sample, c->t_place, c->t_link,
				c->t_textidx);
	}
	pool_free(&c->pool);
	for (int i = 0; i < c->nth; ++i) {
		gx_parse_free(&c->wk[i].ps);
		lz_free(&c->wk[i].e);
		free(c->wk[i].toff);
		free(c->wk[i].tk);
	}
	free(c->wk);
	for (size_t k = 0; k < c->nrecs; ++k)
		free(c->recs[k].v);
	free(c->recs);
	free(c->samp);
	free(c->wkeys);
	free(c->dseg);
	gx_index_free(&c->ix);
	lz_free(&c->e);
	free(c->sb);
	free(c->dna.v);
	free(c->segs.v);
	memset(c, 0, sizeof(*c));
	return bytes;
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

static char *
batch_path(const char *output, size_t k)
{
	size_t l = strlen(output);
	if (l >= 7 && strcmp(output + l - 7, ".tar.xz") == 0)
		l -= 7;
	char *p = gxz_malloc(l + 32);
	memcpy(p, output, l);
	snprintf(p + l, 32, "__%04zu.tar.xz", k);
	return p;
}

static char *
batch_dir(const char *dir, size_t k)
{
	if (dir == NULL)
		return NULL;
	size_t l = strlen(dir);
	char *p = gxz_malloc(l + 16);
	memcpy(p, dir, l);
	snprintf(p + l, 16, "__%04zu", k);
	return p;
}

void
gxz_run_mt(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st)
{
	const bool batching = opt->batch_size > 0;
	gc_params par;
	gc_params_default(&par, (int)opt->preset);
	gxz_rawbuf rb = { 0 };
	size_t batch = 1;
	char *path = batching ? batch_path(opt->output, batch) : (char *)opt->output;
	char *dir = batching ? batch_dir(opt->dir, batch) : (char *)opt->dir;
	gm_comp *c = gxz_malloc(sizeof(gm_comp));
	gm_open(c, &par, path, opt->threads);
	size_t i = 0;
	while (i < n) {
		// Wave size: normally WAVE_SLICES slices; when batching, shrink it
		// so that the predicted output stays near the remaining budget.
		uint64_t wave = c->slice * c->wave_slices;
		if (batching) {
			// First wave of an archive: one genome (calibrates the
			// compression ratio); then the predicted remaining budget
			// (a wave always holds at least one genome).
			uint64_t want = 0;
			if (c->e.pos > 0) {
				const uint64_t out = gm_out_bytes(c);
				const double r = (double)out / (double)c->e.pos;
				const double left = out < opt->batch_size
						? (double)(opt->batch_size - out) : 0.0;
				want = r > 0 ? (uint64_t)(left / r) : wave;
			}
			if (want < wave)
				wave = want;
		}
		const double ti = gxz_now();
		const uint64_t ws = c->end;
		while (i < n && (c->end - ws < wave || c->end == ws)) {
			if (i + 1 < n)
				gxz_prefetch_file(genomes[i + 1]);
			char *name = gxz_member_name(genomes[i], dir);
			st->fasta_bytes += gm_ingest(c, name, genomes[i], &rb);
			free(name);
			++i;
		}
		const bool last = i == n;
		bool cut = false;
		if (last) {
			// ustar end-of-archive marker.
			gm_ensure_space(c, 2048);
			memset(c->sb + (c->end - c->base), 0, 1024 + 64);
			gxz_xzw_data(&c->w, c->sb + (c->end - c->base), 1024);
			c->end += 1024;
		}
		c->t_ingest += gxz_now() - ti;
		gm_encode_wave(c, ws, c->end);
		if (!last && batching && gm_out_bytes(c) >= opt->batch_size)
			cut = true;
		if (cut) {
			// Close this archive at the wave (= genome) boundary.
			gm_ensure_space(c, 2048);
			memset(c->sb + (c->end - c->base), 0, 1024 + 64);
			gxz_xzw_data(&c->w, c->sb + (c->end - c->base), 1024);
			const uint64_t ws2 = c->end;
			c->end += 1024;
			gm_encode_wave(c, ws2, c->end);
			st->tar_bytes += c->end;
			st->xz_bytes += gm_close(c);
			st->archives++;
			free(path);
			free(dir);
			++batch;
			path = batch_path(opt->output, batch);
			dir = batch_dir(opt->dir, batch);
			gm_open(c, &par, path, opt->threads);
		}
	}
	st->tar_bytes += c->end;
	st->xz_bytes += gm_close(c);
	st->archives++;
	if (batching) {
		free(path);
		free(dir);
	}
	free(c);
	free(rb.raw);
}
