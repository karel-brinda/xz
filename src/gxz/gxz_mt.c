// SPDX-License-Identifier: 0BSD
// bxz: continuous-dictionary multi-threaded compression (-T<N>, N > 1).
//
// One .xz Stream, one Block, one LZMA2 chunk sequence with a single
// dictionary reset at the start and no state resets: parallelism comes from
// splitting the *parse* (match finding and symbol choice), not the coding.
// The stream is processed in waves of WAVE_SLICES slices of SLICE bytes;
// three waves are in flight (pipelined):
//   phase A (all threads)   parse the slices of wave w (dry-run models
//                           seeded with the coder's model after wave w-1)
//                           and sample the DNA intervals of wave w+1;
//   phase B (workers)       place and link the samples of wave w+1
//                           (chains partitioned into contiguous head-slot
//                           ranges; race-free and order-preserving),
//           (main, in parallel) range-code wave w in order against the true
//                           continuous model, CRC64, ingest wave w+2, and
//                           index the text bytes of wave w+1.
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
// Pool: synchronous jobs (caller participates) and asynchronous two-stage
// jobs run by the workers only (stage 2 starts after all of stage 1).
// ---------------------------------------------------------------------------

typedef void (*gm_fn)(void *ctx, size_t task, int tid);
typedef void (*gm_barrier_fn)(void *ctx, int stage);

typedef struct gm_pool gm_pool;
typedef struct {
	gm_pool *p;
	int tid;
} gm_targ;

#define GM_STAGES 3

struct gm_pool {
	int n;                  // threads including the caller
	pthread_t *th;
	gm_targ *args;
	pthread_mutex_t mu;
	pthread_cond_t cv_start, cv_done, cv_stage;
	int nstage;
	gm_fn fn[GM_STAGES];
	size_t ntask[GM_STAGES];
	size_t next[GM_STAGES];
	int arrived[GM_STAGES];
	int open[GM_STAGES];
	gm_barrier_fn barrier;  // run by the last worker finishing stage s
	void *ctx;
	int active;             // workers still running the current job
	unsigned gen;
	bool quit;
};

static void
pool_work(size_t *next, gm_fn fn, void *ctx, size_t ntask, int tid)
{
	if (fn == NULL)
		return;
	for (;;) {
		const size_t t = __atomic_fetch_add(next, 1, __ATOMIC_RELAXED);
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
		const int ns = p->nstage;
		void *ctx = p->ctx;
		for (int st = 0; st < ns; ++st) {
			gm_fn fn = p->fn[st];
			const size_t nt = p->ntask[st];
			pthread_mutex_unlock(&p->mu);
			pool_work(&p->next[st], fn, ctx, nt, a->tid);
			pthread_mutex_lock(&p->mu);
			if (st + 1 < ns) {
				if (++p->arrived[st] == p->n - 1) {
					if (p->barrier)
						p->barrier(ctx, st);
					p->open[st + 1] = 1;
					pthread_cond_broadcast(&p->cv_stage);
				} else {
					while (!p->open[st + 1])
						pthread_cond_wait(&p->cv_stage, &p->mu);
				}
			}
		}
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
	pthread_cond_init(&p->cv_stage, NULL);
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
pool_launch(gm_pool *p, int nstage, const gm_fn *fn, const size_t *ntask,
		gm_barrier_fn barrier, void *ctx)
{
	pthread_mutex_lock(&p->mu);
	p->nstage = nstage;
	for (int s = 0; s < GM_STAGES; ++s) {
		p->fn[s] = s < nstage ? fn[s] : NULL;
		p->ntask[s] = s < nstage ? ntask[s] : 0;
		p->next[s] = 0;
		p->arrived[s] = 0;
		p->open[s] = 0;
	}
	p->barrier = barrier;
	p->ctx = ctx;
	p->active = p->n - 1;
	++p->gen;
	pthread_cond_broadcast(&p->cv_start);
	pthread_mutex_unlock(&p->mu);
}

static void
pool_wait(gm_pool *p)
{
	pthread_mutex_lock(&p->mu);
	while (p->active > 0)
		pthread_cond_wait(&p->cv_done, &p->mu);
	pthread_mutex_unlock(&p->mu);
}

/// Synchronous one-stage job: all threads (caller as thread 0).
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
	pool_launch(p, 1, &fn, &ntask, NULL, ctx);
	pool_work(&p->next[0], fn, ctx, ntask, 0);
	pool_wait(p);
}

/// Asynchronous multi-stage job on the workers only (stage s + 1 starts
/// after every task of stage s and the barrier action); returns at once.
static void
pool_start(gm_pool *p, int nstage, const gm_fn *fn, const size_t *ntask,
		gm_barrier_fn barrier, void *ctx)
{
	if (p->n == 1) {
		for (int s = 0; s < nstage; ++s) {
			for (size_t t = 0; t < ntask[s]; ++t)
				fn[s](ctx, t, 0);
			if (s + 1 < nstage && barrier)
				barrier(ctx, s);
		}
		return;
	}
	pool_launch(p, nstage, fn, ntask, barrier, ctx);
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
	pthread_cond_destroy(&p->cv_stage);
	free(p->th);
	free(p->args);
}

// ---------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------

typedef struct {
	lz_enc e;               // dry-run encoder (prices, rep state)
	gx_parse ps;
	uint32_t *toff, *tk;    // sampling arena (appended per segment)
	size_t tn, tcap;
} gm_worker;

typedef struct {
	size_t worker;          // which worker arena holds the samples
	size_t off, cnt;        // range in that arena
} gm_samp;

typedef struct {
	bool used;
	uint64_t ws, we;        // stream range
	size_t g0, g1;          // genome indices [g0, g1)
	bool last;              // ends with the ustar EOF marker
	uint64_t raw;           // raw input bytes of its genomes
	uint64_t crc;           // CRC64 of [ws, we) (computed at ingest)
	gx_segs dna;            // DNA intervals collected during ingest
	gx_segs segs;           // text/DNA segments with index ids
	size_t *dseg;           // indices of DNA segments in segs
	size_t ndseg, dseg_cap;
	gm_samp *samp;
	size_t samp_cap;
	uint64_t sid0;          // first sample id of the wave
	uint32_t *wkeys;        // head slot per sample id
	size_t wkeys_cap, wkeys_n;
	size_t gnext;           // first genome index to ingest
	lz_rec *recs;           // per slice
	size_t ns, nrecs;
} gm_wave;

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
	gm_wave wave[4];
	gm_wave *pparse;        // wave parsed by the current job
	gm_wave *pidx;          // wave indexed by the current job
	gm_wave *ping;          // wave ingested by the current job (async)
	struct gm_input *in;    // input cursor for the ingest task
	size_t ing_g1;          // planned genome range end for the ingest task
	uint64_t lim_s, lim_t;  // index-count snapshots for parse tasks
	lz_model snap;          // coder model at the start of the parsed wave
	uint32_t snap_state, snap_reps[4];
	double t_ingest, t_a, t_b, t_code, t_wait;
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
	c->slice = (uint64_t)(sl ? sl : 2) << 20;
	ev = getenv("GXZ_WAVE");
	c->wave_slices = (ev && *ev) ? (uint32_t)strtoul(ev, NULL, 0) : 8;
	if (c->wave_slices < 1)
		c->wave_slices = 1;
	ev = getenv("GXZ_WARM");
	c->warm = (uint64_t)((ev && *ev) ? strtoul(ev, NULL, 0) : 0) << 10;
	// Window + four waves in flight + slack: a shift (on the coder thread)
	// moves the live window, so make shifts rare.
	c->cap = (size_t)par->dict + 4 * (size_t)c->slice * c->wave_slices
			+ (320u << 20);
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
	// Keep the dictionary window before the coder position (all later data
	// belongs to waves in flight).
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

/// Place one genome into the stream buffer; DNA intervals go to `dna`.
static uint64_t
gm_ingest_one(gm_comp *c, gx_segs *dna, const char *name, const char *path,
		gxz_rawbuf *scratch)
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
	return gz ? raw_len : fsize;
}

// --- index tasks ---------------------------------------------------------------

static void
task_sample_w(gm_comp *c, gm_wave *v, size_t k, int tid)
{
	gm_worker *w = &c->wk[tid];
	const gx_seg *g = &v->segs.v[v->dseg[k]];
	const size_t n = (size_t)(g->b - g->a);
	if (w->tn + n + 64 > w->tcap) {
		w->tcap = (w->tn + n + 64) * 2;
		w->toff = gxz_realloc(w->toff, w->tcap * sizeof(uint32_t));
		w->tk = gxz_realloc(w->tk, w->tcap * sizeof(uint32_t));
	}
	const size_t cnt = gx_dna_sample(c->sb + (g->a - c->base), n,
			c->par.samp_bits, w->toff + w->tn, w->tk + w->tn);
	v->samp[k].worker = (size_t)tid;
	v->samp[k].off = w->tn;
	v->samp[k].cnt = cnt;
	w->tn += cnt;
}

/// Build segments and DNA segment list of a freshly ingested wave.
static void
wave_segments(gm_wave *v)
{
	gx_segs *sg = &v->segs;
	sg->n = 0;
	uint64_t x = v->ws;
	for (size_t i = 0; i < v->dna.n; ++i) {
		gx_segs_push(sg, x, v->dna.v[i].a, 0);
		gx_segs_push(sg, v->dna.v[i].a, v->dna.v[i].b, 1);
		x = v->dna.v[i].b;
	}
	gx_segs_push(sg, x, v->we, 0);
	v->dna.n = 0;
	v->ndseg = 0;
	for (size_t i = 0; i < sg->n; ++i) {
		if (!sg->v[i].dna)
			continue;
		if (v->ndseg == v->dseg_cap) {
			v->dseg_cap = v->dseg_cap ? 2 * v->dseg_cap : 1024;
			v->dseg = gxz_realloc(v->dseg, v->dseg_cap * sizeof(size_t));
		}
		v->dseg[v->ndseg++] = i;
	}
	if (v->ndseg > v->samp_cap) {
		v->samp_cap = v->ndseg * 2;
		v->samp = gxz_realloc(v->samp, v->samp_cap * sizeof(gm_samp));
	}
}

/// After sampling: assign sample ids in stream order (main thread).
static void
wave_assign_ids(gm_comp *c, gm_wave *v)
{
	v->sid0 = c->ix.s_count;
	uint64_t id = v->sid0;
	for (size_t k = 0; k < v->ndseg; ++k) {
		gx_seg *g = &v->segs.v[v->dseg[k]];
		g->id0 = id;
		id += v->samp[k].cnt;
		g->id1 = id;
	}
	const size_t nw = (size_t)(id - v->sid0);
	v->wkeys_n = nw;
	if (nw > v->wkeys_cap) {
		v->wkeys_cap = nw + nw / 2 + 1024;
		free(v->wkeys);
		v->wkeys = gxz_malloc(v->wkeys_cap * sizeof(uint32_t));
	}
	c->ix.s_count = id;
}

static void
wave_text_index(gm_comp *c, gm_wave *v)
{
	for (size_t i = 0; i < v->segs.n; ++i) {
		gx_seg *g = &v->segs.v[i];
		if (!g->dna)
			g->id0 = gx_text_add(&c->ix, c->sb, c->base, g->a, g->b, v->we);
	}
}

// --- parse tasks ---------------------------------------------------------------

static void
parse_slice(gm_comp *c, gm_wave *v, size_t k, int tid)
{
	gm_worker *w = &c->wk[tid];
	lz_enc *e = &w->e;
	const uint64_t s = v->ws + (uint64_t)k * c->slice;
	const uint64_t t = s + c->slice < v->we ? s + c->slice : v->we;
	// Seed the dry-run model with the coder's state before this wave.
	memcpy(&e->m, &c->snap, sizeof(e->m));
	e->state = c->snap_state;
	memcpy(e->reps, c->snap_reps, sizeof(e->reps));
	lz_update_len_prices(e);
	lz_update_dist_prices(e);
	e->buf = c->sb;
	e->base = c->base;
	e->chunk_open = false;
	lz_rec *r = &v->recs[k];
	r->n = 0;
	gx_parse *ps = &w->ps;
	ps->sb = c->sb;
	ps->base = c->base;
	ps->s_lim = c->lim_s;
	ps->t_lim = c->lim_t;
	// Optional warm-up: dry-parse the preceding bytes of this wave
	// (unrecorded) to adapt prices and reps.
	uint64_t s0 = s;
	if (k > 0 && c->warm)
		s0 = s - c->warm < v->ws ? v->ws : s - c->warm;
	e->pos = s0;
	e->rec = s0 < s ? NULL : r;
	size_t lo = 0, hi = v->segs.n;
	while (lo < hi) {
		const size_t mid = (lo + hi) / 2;
		if (v->segs.v[mid].b <= s0)
			lo = mid + 1;
		else
			hi = mid;
	}
	for (size_t i = lo; i < v->segs.n && v->segs.v[i].a < t; ++i) {
		const gx_seg *g = &v->segs.v[i];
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

static void ingest_planned(gm_comp *c, gm_wave *v, struct gm_input *in,
		size_t g1);

/// Stage 0 of the pipeline job. Task order: [ingest], [text index],
/// parse slices, sample segments (long single tasks first).
static void
task_stage0(void *ctx, size_t t, int tid)
{
	gm_comp *c = ctx;
	if (c->ping) {
		if (t == 0) {
			ingest_planned(c, c->ping, c->in, c->ing_g1);
			return;
		}
		--t;
	}
	if (c->pidx) {
		if (t == 0) {
			wave_text_index(c, c->pidx);
			return;
		}
		--t;
	}
	if (c->pparse) {
		if (t < c->pparse->ns) {
			parse_slice(c, c->pparse, t, tid);
			return;
		}
		t -= c->pparse->ns;
	}
	task_sample_w(c, c->pidx, t, tid);
}

static void
task_sample_only(void *ctx, size_t t, int tid)
{
	gm_comp *c = ctx;
	task_sample_w(c, c->pidx, t, tid);
}

static void
task_place_idx(void *ctx, size_t k, int tid)
{
	(void)tid;
	gm_comp *c = ctx;
	gm_wave *v = c->pidx;
	const gx_seg *g = &v->segs.v[v->dseg[k]];
	const gm_samp *sm = &v->samp[k];
	const gm_worker *w = &c->wk[sm->worker];
	const uint32_t a32 = (uint32_t)g->a;
	const uint32_t mask = c->ix.s_mask;
	for (size_t j = 0; j < sm->cnt; ++j) {
		const uint64_t id = g->id0 + j;
		gx_srec *r = &c->ix.s_rec[id & mask];
		r->pos = a32 + w->toff[sm->off + j];
		r->key = w->tk[sm->off + j];
		v->wkeys[id - v->sid0] = gx_dna_slot(&c->ix, r->key);
	}
}

static void
task_link_idx(void *ctx, size_t part, int tid)
{
	(void)tid;
	gm_comp *c = ctx;
	gm_wave *v = c->pidx;
	gx_dna_link_part(&c->ix, v->sid0, v->sid0 + (uint64_t)(v->wkeys_n),
			v->wkeys, (uint32_t)part, (uint32_t)c->nth);
}

static void wave_assign_ids(gm_comp *c, gm_wave *v);

static void
barrier_ids(void *ctx, int stage)
{
	gm_comp *c = ctx;
	if (stage == 0 && c->pidx)
		wave_assign_ids(c, c->pidx);
}

// --- code ------------------------------------------------------------------------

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
			lz_literals(e, r->v[i + 1]);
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
code_wave(gm_comp *c, gm_wave *v)
{
	if (getenv("GXZ_DBG_REC")) {
		uint64_t h = 1469598103934665603ull;
		for (size_t k = 0; k < v->ns; ++k)
			for (size_t i = 0; i < v->recs[k].n; ++i)
				h = (h ^ v->recs[k].v[i]) * 1099511628211ull;
		fprintf(stderr, "wave %llu-%llu recs %016llx\n",
				(unsigned long long)v->ws, (unsigned long long)v->we,
				(unsigned long long)h);
	}
	for (size_t k = 0; k < v->ns; ++k) {
		code_records(c, &v->recs[k]);
		const uint64_t t = v->ws + (uint64_t)(k + 1) * c->slice < v->we
				? v->ws + (uint64_t)(k + 1) * c->slice : v->we;
		if (c->e.pos != t)
			gxz_die("internal error: slice %zu/%zu of wave [%llu, %llu) "
					"ends at %llu, expected %llu", k, v->ns,
					(unsigned long long)v->ws, (unsigned long long)v->we,
					(unsigned long long)c->e.pos,
					(unsigned long long)t);
	}
	gxz_xzw_data_crc(&c->w, v->crc, v->we - v->ws);
	if (c->e.out_len) {
		gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
		lz_consume_out(&c->e);
	}
}

static uint64_t
gm_out_bytes(const gm_comp *c)
{
	return c->w.file_bytes + c->e.out_len
			+ (c->e.chunk_open ? lz_chunk_bytes(&c->e) : 0);
}

static void
wave_free(gm_wave *v)
{
	for (size_t k = 0; k < v->nrecs; ++k)
		free(v->recs[k].v);
	free(v->recs);
	free(v->samp);
	free(v->wkeys);
	free(v->dseg);
	free(v->dna.v);
	free(v->segs.v);
	memset(v, 0, sizeof(*v));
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
				"phase A (parse+sample) %.2f s, phase B index %.2f s "
				"(code %.2f s, wait %.2f s); anchors %llu/%llu\n",
				c->nth, (unsigned long long)(c->slice >> 20), c->wave_slices,
				c->t_ingest, c->t_a, c->t_b, c->t_code, c->t_wait,
				(unsigned long long)hit, (unsigned long long)look);
	}
	pool_free(&c->pool);
	for (int i = 0; i < c->nth; ++i) {
		gx_parse_free(&c->wk[i].ps);
		lz_free(&c->wk[i].e);
		free(c->wk[i].toff);
		free(c->wk[i].tk);
	}
	free(c->wk);
	for (int i = 0; i < 4; ++i)
		wave_free(&c->wave[i]);
	gx_index_free(&c->ix);
	lz_free(&c->e);
	free(c->sb);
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

typedef struct gm_input {
	const gxz_options *opt;
	const char *const *genomes;
	size_t n;
	const char *dir;
	gxz_rawbuf rb;
	gxz_stats *st;
} gm_input;

/// Choose the genomes of the next wave (main thread): returns the end of
/// the genome range, the buffer space it may need, and whether any input is
/// gzip-compressed (then it is ingested synchronously).
static size_t
plan_wave(gm_comp *c, gm_input *in, size_t gi, size_t *need, bool *any_gz)
{
	const gxz_options *opt = in->opt;
	uint64_t wave = c->slice * c->wave_slices;
	if (opt->batch_size > 0) {
		// First wave of an archive: one genome (calibrates the ratio);
		// then the predicted remaining budget minus what is in flight.
		uint64_t want = 0;
		if (c->e.pos > 0) {
			const uint64_t out = gm_out_bytes(c);
			const double r = (double)out / (double)c->e.pos;
			double left = out < opt->batch_size
					? (double)(opt->batch_size - out) : 0.0;
			left -= r * (double)(c->end - c->e.pos);
			want = (r > 0 && left > 0) ? (uint64_t)(left / r) : 0;
		}
		if (want < wave)
			wave = want;
	}
	size_t g = gi, nd = 4096;
	uint64_t tot = 0;
	*any_gz = false;
	while (g < in->n && (tot < wave || g == gi)) {
		uint64_t fsize;
		if (gxz_probe_file(in->genomes[g], &fsize))
			*any_gz = true;
		tot += fsize + GXZ_TAR_BLOCK;
		nd += 4 * GXZ_TAR_BLOCK + 8192 + gxz_norm_bound((size_t)fsize)
				+ GXZ_TAR_BLOCK + 2048;
		++g;
	}
	*need = nd;
	return g;
}

/// Ingest genomes [in cursor, g1) into wave v (+ EOF after the last genome).
static void
ingest_planned(gm_comp *c, gm_wave *v, gm_input *in, size_t g1)
{
	v->used = true;
	v->ws = c->end;
	v->g0 = v->g1 = 0;
	v->raw = 0;
	v->dna.n = 0;
	size_t gi = v->gnext;
	v->g0 = gi;
	while (gi < g1) {
		if (gi + 1 < in->n)
			gxz_prefetch_file(in->genomes[gi + 1]);
		char *name = gxz_member_name(in->genomes[gi], in->dir);
		const uint64_t rb = gm_ingest_one(c, &v->dna, name,
				in->genomes[gi], &in->rb);
		v->raw += rb;
		free(name);
		++gi;
	}
	v->g1 = gi;
	v->last = gi == in->n;
	if (v->last) {
		gm_ensure_space(c, 2048);
		memset(c->sb + (c->end - c->base), 0, 1024 + 64);
		c->end += 1024;
	}
	v->we = c->end;
	v->crc = gxz_crc64(c->sb + (v->ws - c->base), (size_t)(v->we - v->ws));
	wave_segments(v);
	v->ns = (size_t)((v->we - v->ws + c->slice - 1) / c->slice);
	if (v->ns > v->nrecs) {
		v->recs = gxz_realloc(v->recs, v->ns * sizeof(lz_rec));
		memset(v->recs + v->nrecs, 0, (v->ns - v->nrecs) * sizeof(lz_rec));
		v->nrecs = v->ns;
	}
}

/// End the archive right after the coded data with the ustar EOF marker,
/// coded directly (one literal and a distance-1 copy).
static void
encode_eof(gm_comp *c)
{
	gm_ensure_space(c, 2048);
	const uint64_t at = c->e.pos;
	uint8_t *p = c->sb + (at - c->base);
	memset(p, 0, 1024 + 64);
	c->end = at + 1024;
	c->e.buf = c->sb;
	c->e.base = c->base;
	lz_literal(&c->e);
	lz_copy(&c->e, 1, 1023);
	gxz_xzw_data(&c->w, p, 1024);
	if (c->e.out_len) {
		gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
		lz_consume_out(&c->e);
	}
}

/// Launch the pipeline job: parse `pp`, index `pi`, ingest into `pg` (async
/// when no gzip input), all on the workers.
static void
launch_job(gm_comp *c, gm_wave *pp, gm_wave *pi, gm_wave *pg, size_t g1)
{
	c->pparse = pp;
	c->pidx = pi;
	c->ping = pg;
	c->ing_g1 = g1;
	c->lim_s = c->ix.s_count;
	c->lim_t = c->ix.t_count;
	memcpy(&c->snap, &c->e.m, sizeof(c->snap));
	c->snap_state = c->e.state;
	memcpy(c->snap_reps, c->e.reps, sizeof(c->snap_reps));
	for (int i = 0; i < c->nth; ++i)
		c->wk[i].tn = 0;
	gm_fn fn[3] = { task_stage0, task_place_idx, task_link_idx };
	size_t nt[3];
	nt[0] = (pg ? 1 : 0) + (pi ? 1 : 0) + (pp ? pp->ns : 0)
			+ (pi ? pi->ndseg : 0);
	nt[1] = pi ? pi->ndseg : 0;
	nt[2] = pi ? (size_t)c->nth : 0;
	pool_start(&c->pool, pi ? 3 : 1, fn, nt, barrier_ids, c);
}

/// Plan the next wave at *gi and make room for it (main thread, no job
/// running). Gzip inputs are ingested synchronously here (*pg = NULL);
/// otherwise *pg = v for asynchronous ingest by the next job.
static void
prepare_ingest(gm_comp *c, gm_wave *v, gm_input *in, size_t *gi,
		gm_wave **pg, size_t *g1)
{
	size_t need;
	bool gz;
	*g1 = plan_wave(c, in, *gi, &need, &gz);
	gm_ensure_space(c, need);
	v->gnext = *gi;
	*gi = *g1;
	if (gz) {
		ingest_planned(c, v, in, *g1);
		in->st->fasta_bytes += v->raw;
		*pg = NULL;
	} else {
		*pg = v;
	}
}

/// Compress genomes [*gi, n) into one archive; returns at the end of the
/// input or at a batch cut (genome index of the next archive in *gi).
/// Pipeline invariant at the top of iteration w: wave w parsed, wave w+1
/// indexed, wave w+2 ingested (when they exist).
static void
run_archive(gm_comp *c, gm_input *in, size_t *gi, bool *cut)
{
	const gxz_options *opt = in->opt;
	c->in = in;
	*cut = false;
	gm_wave *W = c->wave;
	for (int i = 0; i < 4; ++i)
		W[i].used = false;
	gm_wave *pg;
	size_t g1;
	// Prologue: ingest and index wave 0; ingest wave 1.
	prepare_ingest(c, &W[0], in, gi, &pg, &g1);
	if (pg) {
		ingest_planned(c, &W[0], in, g1);
		in->st->fasta_bytes += W[0].raw;
	}
	c->pidx = &W[0];
	for (int i = 0; i < c->nth; ++i)
		c->wk[i].tn = 0;
	pool_run(&c->pool, W[0].ndseg, task_sample_only, c);
	wave_assign_ids(c, &W[0]);
	pool_run(&c->pool, W[0].ndseg, task_place_idx, c);
	pool_run(&c->pool, (size_t)c->nth, task_link_idx, c);
	wave_text_index(c, &W[0]);
	if (!W[0].last) {
		prepare_ingest(c, &W[1], in, gi, &pg, &g1);
		if (pg) {
			ingest_planned(c, &W[1], in, g1);
			in->st->fasta_bytes += W[1].raw;
		}
	}
	// Prologue job: parse wave 0, index wave 1, ingest wave 2.
	{
		gm_wave *pi = W[0].last ? NULL : &W[1];
		pg = NULL;
		g1 = 0;
		if (pi && !W[1].last)
			prepare_ingest(c, &W[2], in, gi, &pg, &g1);
		c->e.buf = c->sb;
		c->e.base = c->base;
		launch_job(c, &W[0], pi, pg, g1);
		pool_wait(&c->pool);
		if (pg)
			in->st->fasta_bytes += pg->raw;
	}
	for (size_t w = 0;; ++w) {
		gm_wave *cur = &W[w & 3];
		gm_wave *nxt = &W[(w + 1) & 3];
		gm_wave *idx = &W[(w + 2) & 3];
		gm_wave *ing = &W[(w + 3) & 3];
		gm_wave *pp = (!cur->last && nxt->used) ? nxt : NULL;
		gm_wave *pi = (pp && !nxt->last && idx->used) ? idx : NULL;
		pg = NULL;
		g1 = 0;
		if (pi && !idx->last)
			prepare_ingest(c, ing, in, gi, &pg, &g1);
		else
			ing->used = false;
		c->e.buf = c->sb;
		c->e.base = c->base;
		const bool job = pp || pi || pg;
		if (job)
			launch_job(c, pp, pi, pg, g1);
		const double tc = gxz_now();
		code_wave(c, cur);
		c->t_code += gxz_now() - tc;
		if (!cur->last && opt->batch_size > 0
				&& gm_out_bytes(c) >= opt->batch_size)
			*cut = true;
		const double tw = gxz_now();
		if (job)
			pool_wait(&c->pool);
		c->t_wait += gxz_now() - tw;
		if (pg)
			in->st->fasta_bytes += pg->raw;
		if (cur->last)
			return;
		if (*cut) {
			// The next archive restarts at the first genome after cur;
			// genomes ingested ahead are re-read there.
			*gi = cur->g1;
			for (int k = 1; k <= 3; ++k) {
				gm_wave *v = &W[(w + (size_t)k) & 3];
				if (v->used)
					in->st->fasta_bytes -= v->raw;
			}
			encode_eof(c);
			return;
		}
		cur->used = false;
	}
}

void
gxz_run_mt(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st)
{
	const bool batching = opt->batch_size > 0;
	gc_params par;
	gc_params_default(&par, (int)opt->preset);
	size_t batch = 1;
	char *path = batching ? batch_path(opt->output, batch) : (char *)opt->output;
	char *dir = batching ? batch_dir(opt->dir, batch) : (char *)opt->dir;
	gm_input in;
	memset(&in, 0, sizeof(in));
	in.opt = opt;
	in.genomes = genomes;
	in.n = n;
	in.st = st;
	gm_comp *c = gxz_malloc(sizeof(gm_comp));
	size_t gi = 0;
	for (;;) {
		in.dir = dir;
		gm_open(c, &par, path, opt->threads);
		bool cut;
		run_archive(c, &in, &gi, &cut);
		st->tar_bytes += c->end;
		st->xz_bytes += gm_close(c);
		st->archives++;
		if (!cut)
			break;
		free(path);
		free(dir);
		++batch;
		path = batch_path(opt->output, batch);
		dir = batch_dir(opt->dir, batch);
	}
	if (batching) {
		free(path);
		free(dir);
	}
	free(c);
	free(in.rb.raw);
}
