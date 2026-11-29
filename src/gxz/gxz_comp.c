// SPDX-License-Identifier: 0BSD
// gxz: structure-aware LZMA2 compressor for MiniPhy ustar streams.
//
// The archiver synthesizes the tar stream itself, so every byte is known to
// be either "text" (512-byte ustar headers, '>' FASTA header lines, newline
// and NUL padding) or "DNA" (single-line sequence payload). The two classes
// are parsed by different engines that drive one shared LZMA model:
//
//   * text: hash-chain match finder over text bytes only + optimal parse
//     (forward DP over LZMA prices, as in liblzma's normal mode);
//   * DNA: content-defined sampled 16-mer anchors (gear-hash sampling,
//     cf. FastCDC; sparse k-mer seeding, cf. mbgc/minimap2) stored in
//     64-byte buckets, backward/forward anchor extension, and rep-distance
//     continuation across SNPs (literal + rep0).

#include "gxz_comp.h"

#include <stdlib.h>
#include <string.h>

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "gxz currently assumes a little-endian host"
#endif

#define TEXT_HEAD_BITS 18
#define TEXT_RING_BITS 21
#define OPT_MAX 4096
#define LIT_EST 33   // estimated DNA literal price (1/16 bit units)

static uint32_t
env_u32(const char *name, uint32_t def)
{
	const char *v = getenv(name);
	if (v == NULL || *v == '\0')
		return def;
	return (uint32_t)strtoul(v, NULL, 0);
}

void
gc_params_default(gc_params *p, int preset)
{
	memset(p, 0, sizeof(*p));
	p->dict = 64u << 20;
	p->lc = 4;
	p->lp = 0;
	p->pb = 0;
	p->samp_bits = 2;
	p->bucket_bits = 20;
	p->cov_bits = 0;
	p->lookahead = 64;
	p->fwd_cap = 16384;
	p->long_rep = 32;
	p->snp_take = 256;
	p->min_match = 16;
	p->indel_max = 0;
	p->indel_min = 12;
	p->text_depth = 16;
	p->text_nice = 64;
	p->text_dp = 1;
	if (preset == 2) {          // fast
		p->samp_bits = 3;
		p->fwd_cap = 1024;
		p->snp_take = 32;
		p->text_depth = 4;
		p->text_nice = 32;
	} else if (preset == 1) {   // small
		p->fwd_cap = 65536;
		p->snp_take = 65536;
		p->text_depth = 64;
		p->text_nice = 128;
	}
	// Developer overrides for parameter sweeps.
	p->lc = env_u32("GXZ_LC", p->lc);
	p->lp = env_u32("GXZ_LP", p->lp);
	p->pb = env_u32("GXZ_PB", p->pb);
	p->samp_bits = env_u32("GXZ_SAMP", p->samp_bits);
	p->bucket_bits = env_u32("GXZ_BUCKETS", p->bucket_bits);
	p->cov_bits = env_u32("GXZ_COVBITS", p->cov_bits);
	p->lookahead = env_u32("GXZ_LA", p->lookahead);
	p->fwd_cap = env_u32("GXZ_FWD", p->fwd_cap);
	p->long_rep = env_u32("GXZ_LONGREP", p->long_rep);
	p->snp_take = env_u32("GXZ_SNP", p->snp_take);
	p->min_match = env_u32("GXZ_MINM", p->min_match);
	p->indel_max = env_u32("GXZ_INDEL", p->indel_max);
	p->indel_min = env_u32("GXZ_INDELMIN", p->indel_min);
	p->text_depth = env_u32("GXZ_TDEPTH", p->text_depth);
	p->text_nice = env_u32("GXZ_TNICE", p->text_nice);
	p->text_dp = env_u32("GXZ_TDP", p->text_dp);
	p->text_lcap = env_u32("GXZ_TLCAP", p->text_lcap);
	if (p->text_depth > 256)
		p->text_depth = 256;
	if (p->text_nice > LZ_MATCH_LEN_MAX)
		p->text_nice = LZ_MATCH_LEN_MAX;
	if (p->samp_bits + p->cov_bits > 24)
		gxz_die("invalid sampling parameters");
	if (p->lc + p->lp > 4 || p->pb > 4 || p->samp_bits > 12
			|| p->bucket_bits < 10 || p->bucket_bits > 28)
		gxz_die("invalid LZMA/index parameters");
}

// ---------------------------------------------------------------------------
// Byte helpers
// ---------------------------------------------------------------------------

static inline uint64_t
ld64(const uint8_t *p)
{
	uint64_t v;
	memcpy(&v, p, 8);
	return v;
}

static inline uint32_t
ld32(const uint8_t *p)
{
	uint32_t v;
	memcpy(&v, p, 4);
	return v;
}

/// Forward common-prefix length of a[] and b[] (at most max).
static inline uint32_t
mlen(const uint8_t *a, const uint8_t *b, uint32_t max)
{
	uint32_t n = 0;
	while (n + 8 <= max) {
		const uint64_t d = ld64(a + n) ^ ld64(b + n);
		if (d)
			return n + ((uint32_t)__builtin_ctzll(d) >> 3);
		n += 8;
	}
	while (n < max && a[n] == b[n])
		++n;
	return n;
}

/// Backward common-suffix length of a[-1..] and b[-1..] (at most max).
static inline uint32_t
mlen_back(const uint8_t *a, const uint8_t *b, uint32_t max)
{
	uint32_t n = 0;
	while (n + 8 <= max) {
		const uint64_t d = ld64(a - n - 8) ^ ld64(b - n - 8);
		if (d)
			return n + ((uint32_t)__builtin_clzll(d) >> 3);
		n += 8;
	}
	while (n < max && a[-(int64_t)n - 1] == b[-(int64_t)n - 1])
		++n;
	return n;
}

static inline const uint8_t *
P(const gc_comp *c, uint64_t x)
{
	return c->sb + (x - c->base);
}

// ---------------------------------------------------------------------------
// Text index: hash chains over text positions only
// ---------------------------------------------------------------------------

struct gc_text_index {
	uint32_t *head;
	uint64_t *rec;       // low 32: position, high 32: previous record id + 1
	uint32_t count;
};

typedef struct {
	uint32_t len;
	uint32_t dist;
} tmatch;

static inline uint32_t
text_hash(const uint8_t *p)
{
	return (ld32(p) * 2654435761u) >> (32 - TEXT_HEAD_BITS);
}

static inline void
text_insert(gc_comp *c, uint64_t x)
{
	gc_text_index *t = c->txt;
	const uint32_t h = text_hash(P(c, x));
	const uint32_t id = t->count++;
	t->rec[id & ((1u << TEXT_RING_BITS) - 1)]
			= ((uint64_t)t->head[h] << 32) | (uint32_t)x;
	t->head[h] = id + 1;
}

/// Find matches at x (strictly increasing lengths, shortest distance first
/// for each length). Returns count.
__attribute__((noinline)) static uint32_t
text_search(gc_comp *c, uint64_t x, uint32_t maxlen, tmatch *m)
{
	if (maxlen < 2)
		return 0;
	gc_text_index *t = c->txt;
	const uint8_t *px = P(c, x);
	uint32_t cand = t->head[text_hash(px)];
	uint32_t best = 1, n = 0;
	for (uint32_t depth = c->par.text_depth; depth && cand; --depth) {
		const uint32_t id = cand - 1;
		if ((uint32_t)(t->count - id) > (1u << TEXT_RING_BITS))
			break;
		const uint64_t r = t->rec[id & ((1u << TEXT_RING_BITS) - 1)];
		const uint32_t d = (uint32_t)x - (uint32_t)r;
		if (d == 0 || d > c->par.dict || d > x)
			break;
		const uint8_t *py = px - d;
		if (py[best] == px[best]) {
			const uint32_t l = mlen(px, py, maxlen);
			if (l > best) {
				best = l;
				m[n].len = l;
				m[n].dist = d;
				++n;
				if (l >= maxlen)
					break;
			}
		}
		cand = (uint32_t)(r >> 32);
	}
	return n;
}

// ---------------------------------------------------------------------------
// Text parse
// ---------------------------------------------------------------------------

enum { K_LIT = 0, K_SHORTREP = 1, K_REP = 2, K_MATCH = 3 };

typedef struct {
	uint32_t price;
	uint32_t prev;
	uint16_t kind;
	uint16_t len;
	uint32_t arg;        // rep index or actual distance
	uint32_t state;
	uint32_t reps[4];
} opt_t;

static uint32_t
price_lit_ex(const gc_comp *c, uint64_t x, uint32_t state, uint32_t rep0)
{
	const lz_enc *e = &c->e;
	const uint32_t ps = (uint32_t)x & e->pos_mask;
	uint32_t price = price0(e->m.is_match[state][ps]);
	const uint32_t prev = x ? P(c, x)[-1] : 0;
	const uint32_t ctx = (((uint32_t)x & e->lit_pos_mask) << e->lc)
			+ (prev >> (8 - e->lc));
	const prob_t *probs = e->m.literal + 0x300 * ctx;
	uint32_t sym = P(c, x)[0];
	if (state < LZ_LIT_STATES) {
		sym += 0x100;
		do {
			price += price_bit(probs[sym >> 1], sym & 1);
			sym >>= 1;
		} while (sym != 1);
	} else {
		uint32_t match_byte = P(c, x)[-(int64_t)rep0 - 1];
		uint32_t offset = 0x100;
		sym += 0x100;
		do {
			match_byte <<= 1;
			const uint32_t match_bit = match_byte & offset;
			const uint32_t idx = offset + match_bit + (sym >> 8);
			const uint32_t bit = (sym >> 7) & 1;
			price += price_bit(probs[idx], bit);
			sym <<= 1;
			offset &= ~(match_byte ^ sym);
		} while (sym < 0x10000);
	}
	return price;
}

static void
emit_rep_or_match(lz_enc *e, uint32_t dist, uint32_t len)
{
	for (uint32_t i = 0; i < LZ_REPS; ++i)
		if (e->reps[i] == dist - 1) {
			lz_rep(e, i, len);
			return;
		}
	lz_match(e, dist, len);
}

static opt_t *g_opt;    // DP scratch (single-threaded per gc_comp in v1)

static void
text_emit_path(gc_comp *c, uint32_t end)
{
	opt_t *opt = g_opt;
	// Reverse the back-pointer chain into forward order using prev fields.
	uint32_t cur = end, next = UINT32_MAX;
	while (cur != 0) {
		const uint32_t pr = opt[cur].prev;
		opt[cur].prev = next;   // now "next" pointer
		next = cur;
		cur = pr;
	}
	lz_enc *e = &c->e;
	for (uint32_t k = next; k != UINT32_MAX; k = opt[k].prev) {
		switch (opt[k].kind) {
		case K_LIT:
			lz_literal(e);
			break;
		case K_SHORTREP:
		case K_REP: {
			// The DP mirrors the encoder's rep state exactly; verify.
			const uint32_t d = e->reps[opt[k].arg] + 1;
			const uint32_t l = opt[k].len;
			const uint8_t *px = P(c, e->pos);
			if (d > e->pos || mlen(px, px - d, l) != l)
				gxz_die("internal error: DP rep state diverged");
			lz_rep(e, opt[k].kind == K_SHORTREP ? 0 : opt[k].arg, l);
			break;
		}
		default:
			lz_match(e, opt[k].arg, opt[k].len);
			break;
		}
	}
}

static inline void
relax(opt_t *o, uint32_t price, uint32_t from, uint16_t kind, uint16_t len,
		uint32_t arg)
{
	if (price < o->price) {
		o->price = price;
		o->prev = from;
		o->kind = kind;
		o->len = len;
		o->arg = arg;
		o->state = UINT32_MAX;   // derived lazily
	}
}

static void
derive_state(opt_t *opt, uint32_t k)
{
	opt_t *o = &opt[k];
	if (o->state != UINT32_MAX)
		return;
	const opt_t *f = &opt[o->prev];
	const uint32_t s = f->state;
	memcpy(o->reps, f->reps, sizeof(o->reps));
	switch (o->kind) {
	case K_LIT:
		o->state = LZ_UPDATE_LIT(s);
		break;
	case K_SHORTREP:
		o->state = LZ_UPDATE_SHORTREP(s);
		break;
	case K_REP: {
		const uint32_t i = o->arg;
		const uint32_t d = f->reps[i];
		for (uint32_t j = i; j > 0; --j)
			o->reps[j] = f->reps[j - 1];
		o->reps[0] = d;
		o->state = LZ_UPDATE_REP(s);
		break;
	}
	default:
		o->reps[3] = f->reps[2];
		o->reps[2] = f->reps[1];
		o->reps[1] = f->reps[0];
		o->reps[0] = o->arg - 1;
		o->state = LZ_UPDATE_MATCH(s);
		break;
	}
}

static void
text_parse_dp(gc_comp *c, uint64_t y)
{
	lz_enc *e = &c->e;
	opt_t *opt = g_opt;
	tmatch m[256];
	const uint32_t lcap = c->par.text_lcap ? c->par.text_lcap : LZ_MATCH_LEN_MAX;
	while (e->pos < y) {
		const uint64_t s0 = e->pos;
		const uint32_t n = (y - s0) > OPT_MAX ? OPT_MAX : (uint32_t)(y - s0);
		opt[0].price = 0;
		opt[0].state = e->state;
		memcpy(opt[0].reps, e->reps, sizeof(e->reps));
		uint32_t inited = 0;   // opt[1..inited] initialized
		uint32_t k;
		bool forced = false;
		for (k = 0; k < n; ++k) {
			const uint64_t x = s0 + k;
			const uint32_t room = n - k;
			const uint32_t maxl = room > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX : room;
			uint32_t nm = text_search(c, x, maxl, m);
			derive_state(opt, k);
			const opt_t *o = &opt[k];
			const uint32_t st = o->state;
			const uint32_t ps = (uint32_t)x & e->pos_mask;
			const uint8_t *px = P(c, x);
			uint32_t rl[4];
			uint32_t longest = nm ? m[nm - 1].len : 0;
			int longest_rep = -1;
			for (uint32_t i = 0; i < 4; ++i) {
				const uint32_t d = o->reps[i] + 1;
				rl[i] = (d <= x && maxl >= 2) ? mlen(px, px - d, maxl) : 0;
				if (rl[i] >= longest && rl[i] >= 2) {
					if (rl[i] > longest || longest_rep < 0) {
						longest = rl[i];
						longest_rep = (int)i;
					}
				}
			}
			if (longest >= c->par.text_nice && k > 0) {
				// Close the DP at k; the long match is taken next round.
				forced = true;
				break;
			}
			if (longest >= c->par.text_nice) {
				// k == 0: emit the long match directly.
				uint32_t L = longest;
				if (longest_rep >= 0 && rl[longest_rep] == L)
					lz_rep(e, (uint32_t)longest_rep, L);
				else
					emit_rep_or_match(e, m[nm - 1].dist, L);
				for (uint64_t z = x; z < x + L; ++z)
					text_insert(c, z);
				forced = true;
				k = UINT32_MAX;
				break;
			}
			text_insert(c, x);
			{
				uint32_t need = k + (longest > 1 ? longest : 1);
				if (need > n)
					need = n;
				while (inited < need)
					opt[++inited].price = PRICE_INF;
			}
			const uint32_t base_price = o->price;
			// literal
			relax(&opt[k + 1], base_price + price_lit_ex(c, x, st, o->reps[0]),
					k, K_LIT, 1, 0);
			// short rep
			if (o->reps[0] + 1 <= x && px[0] == px[-(int64_t)o->reps[0] - 1])
				relax(&opt[k + 1], base_price
						+ lz_price_shortrep(e, st, ps),
						k, K_SHORTREP, 1, 0);
			const uint32_t m1 = price1(e->m.is_match[st][ps]);
			// reps
			const uint32_t rbase = base_price + m1 + price1(e->m.is_rep[st]);
			for (uint32_t i = 0; i < 4; ++i) {
				if (rl[i] < 2)
					continue;
				uint32_t rp = rbase;
				if (i == 0) {
					rp += price0(e->m.is_rep0[st])
						+ price1(e->m.is_rep0_long[st][ps]);
				} else {
					rp += price1(e->m.is_rep0[st]);
					if (i == 1)
						rp += price0(e->m.is_rep1[st]);
					else
						rp += price1(e->m.is_rep1[st])
							+ price_bit(e->m.is_rep2[st], i - 2);
				}
				const uint32_t *lp = e->len_prices[1][ps];
				const uint32_t lend = rl[i] > lcap ? lcap : rl[i];
				for (uint32_t l = 2; l <= lend; ++l)
					relax(&opt[k + l], rp + lp[l], k, K_REP,
							(uint16_t)l, i);
				if (rl[i] > lend)
					relax(&opt[k + rl[i]], rp + lp[rl[i]], k, K_REP,
							(uint16_t)rl[i], i);
			}
			// matches
			if (nm) {
				const uint32_t mb = base_price + m1 + price0(e->m.is_rep[st]);
				const uint32_t *lp = e->len_prices[0][ps];
				uint32_t l = 2;
				for (uint32_t j = 0; j < nm; ++j) {
					const uint32_t d = m[j].dist - 1;
					uint32_t dp[4];
					for (uint32_t ls = 0; ls < 4; ++ls)
						dp[ls] = d < LZ_FULL_DISTANCES
							? e->dist_prices[ls][d]
							: e->slot_prices[ls][lz_dist_slot(d)]
							  + e->align_prices[d & 15];
					const uint32_t lend = m[j].len > lcap ? lcap : m[j].len;
					for (; l <= lend; ++l)
						relax(&opt[k + l], mb + lp[l]
								+ dp[l < 5 ? l - 2 : 3],
								k, K_MATCH, (uint16_t)l,
								m[j].dist);
					if (m[j].len > lend) {
						const uint32_t L = m[j].len;
						relax(&opt[k + L], mb + lp[L] + dp[3],
								k, K_MATCH, (uint16_t)L,
								m[j].dist);
						l = L + 1;
					}
				}
			}
		}
		if (k == UINT32_MAX)
			continue;   // long match emitted at s0
		const uint32_t end = forced ? k : n;
		text_emit_path(c, end);
		(void)forced;
	}
}

static void
text_parse_greedy(gc_comp *c, uint64_t y)
{
	lz_enc *e = &c->e;
	tmatch m[256];
	while (e->pos < y) {
		const uint64_t x = e->pos;
		const uint32_t room = (uint32_t)((y - x) > LZ_MATCH_LEN_MAX
				? LZ_MATCH_LEN_MAX : (y - x));
		uint32_t nm = text_search(c, x, room, m);
		text_insert(c, x);
		const uint8_t *px = P(c, x);
		uint32_t best_len = 0, best_rep = 0;
		for (uint32_t i = 0; i < 4; ++i) {
			const uint32_t d = e->reps[i] + 1;
			if (d > x || room < 2)
				continue;
			uint32_t l = mlen(px, px - d, room);
			if (l > best_len) {
				best_len = l;
				best_rep = i;
			}
		}
		const uint32_t ps = (uint32_t)x & e->pos_mask;
		uint32_t mlen_best = nm ? m[nm - 1].len : 0;
		if (best_len >= 2 && best_len + 1 >= mlen_best) {
			lz_rep(e, best_rep, best_len);
			for (uint64_t z = x + 1; z < x + best_len; ++z)
				text_insert(c, z);
		} else if (mlen_best >= 3 && lz_price_match(e, m[nm - 1].dist,
				mlen_best, e->state, ps) < mlen_best * 6 * 16) {
			lz_match(e, m[nm - 1].dist, mlen_best);
			for (uint64_t z = x + 1; z < x + mlen_best; ++z)
				text_insert(c, z);
		} else {
			lz_literal(e);
		}
	}
}

static inline uint64_t
out_now(const gc_comp *c)
{
	return c->w.file_bytes + c->e.out_len + c->e.cpos + c->e.cache_size;
}

static void
text_parse(gc_comp *c, uint64_t y)
{
	double t0 = gxz_verbose ? gxz_now() : 0;
	const uint64_t o0 = out_now(c), p0 = c->e.pos, q0 = c->e.dbg_price;
	if (c->par.text_dp)
		text_parse_dp(c, y);
	else
		text_parse_greedy(c, y);
	c->bytes_text += out_now(c) - o0;
	c->price_text += c->e.dbg_price - q0;
	c->raw_text += c->e.pos - p0;
	if (gxz_verbose)
		c->t_parse_text += gxz_now() - t0;
}

// ---------------------------------------------------------------------------
// DNA anchor index
// ---------------------------------------------------------------------------

struct gc_dna_index {
	uint64_t *tab;       // buckets of 8 entries: (kmer16 << 32) | pos32
	uint32_t bshift;     // 32 - bucket_bits
	uint64_t *sq;        // sample positions (absolute) of current interval
	uint64_t *sh;        // (kmer16 << 32) | mix32(kmer16)
	size_t ns, scap;
};

// 2-bit nucleotide code without a table: A/a->0, C/c->1, G/g->2, T/t->3
// (N and IUPAC codes alias onto these; candidates are byte-verified).
#define NT2(ch) ((((uint32_t)(ch) >> 1) ^ ((uint32_t)(ch) >> 2)) & 3u)
#define KMIX(k) ((uint32_t)(k) * 0x9E3779B1u)

/// Content-defined sampling of 16-mers in [a, b): position q is sampled iff
/// the top samp_bits bits of mix(kmer16(q)) are zero. Homopolymer 16-mers
/// (incl. N runs) are skipped.
__attribute__((noinline)) static void
compute_samples(gc_comp *c, uint64_t a, uint64_t b)
{
	gc_dna_index *d = c->dna;
	d->ns = 0;
	if (b - a < 16)
		return;
	const size_t n = (size_t)(b - a);
	const uint32_t sb = c->par.samp_bits;
	// Expected n >> sb samples; allow 4x slack, grow if exceeded.
	const size_t need = (n >> (sb > 2 ? sb - 2 : 0)) + 64;
	if (need > d->scap) {
		d->scap = need * 2;
		free(d->sq);
		free(d->sh);
		d->sq = gxz_malloc(d->scap * sizeof(uint64_t));
		d->sh = gxz_malloc(d->scap * sizeof(uint64_t));
	}
	const uint8_t *s = P(c, a);
	uint32_t k = 0;
	for (size_t i = 0; i < 15; ++i)
		k = (k << 2) | NT2(s[i]);
	size_t ns = 0;
	uint64_t *sq = d->sq, *sh = d->sh;
	if (sb == 0) {
		for (size_t i = 15; i < n; ++i) {
			k = (k << 2) | NT2(s[i]);
			sq[ns] = i - 15;
			sh[ns] = k;
			++ns;
		}
	} else {
		const uint32_t shift = 32 - sb;
		size_t i = 15;
		for (;;) {
			// Block so that ns cannot overflow the buffer mid-block.
			size_t lim = i + (d->scap - ns - 8);
			if (lim > n)
				lim = n;
			for (; i < lim; ++i) {
				k = (k << 2) | NT2(s[i]);
				sq[ns] = i - 15;
				sh[ns] = k;
				ns += (KMIX(k) >> shift) == 0;
			}
			if (i >= n)
				break;
			d->scap *= 2;
			d->sq = sq = gxz_realloc(d->sq, d->scap * sizeof(uint64_t));
			d->sh = sh = gxz_realloc(d->sh, d->scap * sizeof(uint64_t));
		}
	}
	size_t m = 0;
	for (size_t j = 0; j < ns; ++j) {
		const uint32_t km = (uint32_t)sh[j];
		if (km == 0 || km == 0x55555555u || km == 0xAAAAAAAAu
				|| km == 0xFFFFFFFFu)
			continue;
		sq[m] = a + sq[j];
		sh[m] = ((uint64_t)km << 32) | KMIX(km);
		++m;
	}
	d->ns = m;
}

static inline uint64_t *
dna_bucket(const gc_dna_index *d, uint64_t h)
{
	const uint32_t km = (uint32_t)(h >> 32);
	return d->tab + ((size_t)((km * 0xC2B2AE35u) >> d->bshift) << 3);
}

static inline void
dna_insert(gc_dna_index *d, uint64_t q, uint64_t h)
{
	uint64_t *b = dna_bucket(d, h);
	memmove(b + 1, b, 7 * sizeof(uint64_t));
	b[0] = (h & 0xFFFFFFFF00000000ull) | (uint32_t)q;
}

typedef struct {
	uint64_t ij;          // next sample index to insert
	uint64_t lj;          // next sample index to look up
	bool pend;            // pending anchor candidate
	uint64_t pm;          // match start
	uint32_t pd;          // distance
	uint64_t pl;          // length from pm
	uint64_t cov_lo, cov_hi;   // most recent long copy [lo, hi)
} dna_cursor;

/// Insert samples < x. Samples whose 16-mer lies inside the most recent
/// long copy are thinned to 1/2^cov_bits (their content is already indexed
/// at the copy source; a sparse subset keeps recent copies findable).
__attribute__((noinline)) static void
dna_insert_until(gc_comp *c, dna_cursor *cur, uint64_t x)
{
	gc_dna_index *d = c->dna;
	size_t j = cur->ij;
	const size_t ns = d->ns;
	const uint32_t cb = c->par.cov_bits;
	const uint32_t cshift = 32 - c->par.samp_bits - cb;
	const uint32_t cmask = (1u << cb) - 1;
	while (j < ns && d->sq[j] < x) {
		if (j + 8 < ns)
			__builtin_prefetch(dna_bucket(d, d->sh[j + 8]), 1);
		const uint64_t q = d->sq[j];
		const uint64_t h = d->sh[j];
		if (!(cb && q >= cur->cov_lo && q + 16 <= cur->cov_hi
				&& (((uint32_t)h >> cshift) & cmask) != 0))
			dna_insert(d, q, h);
		++j;
	}
	cur->ij = j;
}

/// Look for anchors at samples in [x, x + lookahead) not examined yet.
__attribute__((noinline)) static void
dna_anchor_search(gc_comp *c, dna_cursor *cur, uint64_t x, uint64_t b)
{
	gc_dna_index *d = c->dna;
	size_t j = cur->lj;
	while (j < d->ns && d->sq[j] < x)
		++j;
	const uint64_t lim = x + c->par.lookahead;
	int64_t best_score = INT64_MIN;
	for (; j < d->ns && d->sq[j] < lim; ++j) {
		const uint64_t q = d->sq[j];
		const uint64_t h = d->sh[j];
		const uint64_t *bk = dna_bucket(d, h);
		const uint32_t chk = (uint32_t)(h >> 32);
		++c->n_anchor_lookups;
		const uint8_t *pq = P(c, q);
		for (int i = 0; i < 8; ++i) {
			const uint64_t ent = bk[i];
			if ((uint32_t)(ent >> 32) != chk)
				continue;
			const uint32_t dist = (uint32_t)q - (uint32_t)ent;
			if (dist == 0 || dist > c->par.dict || dist > q)
				continue;
			const uint8_t *pr = pq - dist;
			uint64_t fcap = b - q;
			if (fcap > c->par.fwd_cap)
				fcap = c->par.fwd_cap;
			const uint32_t fw = mlen(pq, pr, (uint32_t)fcap);
			if (fw < 16)
				continue;
			const uint32_t bw = mlen_back(pq, pr, (uint32_t)(q - x));
			const uint64_t start = q - bw;
			const uint64_t len = bw + fw;
			const int64_t score = (int64_t)len - 2 * (int64_t)(start - x);
			if (score > best_score || (score == best_score
					&& dist < cur->pd)) {
				best_score = score;
				cur->pend = true;
				cur->pm = start;
				cur->pd = dist;
				cur->pl = len;
			}
		}
		if (cur->pend) {
			++c->n_anchor_hits;
			++j;
			break;
		}
	}
	cur->lj = j;
}

/// Test distances r0 - k (deletion in the current sequence: match at x) and
/// r0 + k (insertion of k bases: match resumes at x + k against the
/// reference position x - r0). Replaces the pending candidate if better.
static void
dna_indel_search(gc_comp *c, dna_cursor *cur, uint64_t x, uint64_t b,
		uint32_t r0)
{
	const uint8_t *px = P(c, x);
	const uint64_t rem = b - x;
	const uint32_t kmax = c->par.indel_max;
	const uint32_t cap = rem > c->par.fwd_cap ? c->par.fwd_cap : (uint32_t)rem;
	int64_t best = cur->pend ? (int64_t)cur->pl - 2 * (int64_t)(cur->pm - x)
			: INT64_MIN;
	for (uint32_t k = 1; k <= kmax && k < rem; ++k) {
		if (r0 > k) {
			const uint32_t d = r0 - k;
			const uint32_t l = mlen(px, px - d, cap);
			if (l >= c->par.indel_min && (int64_t)l > best) {
				best = l;
				cur->pend = true;
				cur->pm = x;
				cur->pd = d;
				cur->pl = l;
			}
		}
		const uint32_t d = r0 + k;
		if (d <= c->par.dict && d <= x + k) {
			const uint32_t l = mlen(px + k, px - r0, cap - k);
			const int64_t sc = (int64_t)l - 2 * (int64_t)k;
			if (l >= c->par.indel_min && sc > best) {
				best = sc;
				cur->pend = true;
				cur->pm = x + k;
				cur->pd = d;
				cur->pl = l;
			}
		}
	}
}

__attribute__((noinline)) static void
dna_parse(gc_comp *c, uint64_t a, uint64_t b)
{
	double t0 = gxz_verbose ? gxz_now() : 0;
	lz_enc *e = &c->e;
	const gc_params *par = &c->par;
	const uint64_t o0 = out_now(c), p0 = e->pos, q0 = e->dbg_price;
	compute_samples(c, a, b);
	dna_cursor cur;
	memset(&cur, 0, sizeof(cur));
	while (e->pos < b) {
		const uint64_t x = e->pos;
		const uint64_t rem = b - x;
		dna_insert_until(c, &cur, x);
		const uint8_t *px = P(c, x);
		const uint32_t r0 = e->reps[0] + 1;
		uint64_t L0 = 0;
		if (r0 <= x) {
			// Long rep0 runs: extend in 1 MiB steps (contigs can be long).
			const uint8_t *py = px - r0;
			uint64_t n = 0;
			for (;;) {
				const uint64_t step = (rem - n) > (1u << 20)
						? (1u << 20) : (rem - n);
				const uint32_t l = mlen(px + n, py + n, (uint32_t)step);
				n += l;
				if (l < step || n >= rem)
					break;
			}
			L0 = n;
		}
		if (L0 >= par->long_rep) {
			lz_copy(e, r0, L0);
			cur.pend = false;
			cur.cov_lo = x;
			cur.cov_hi = x + L0;
			continue;
		}
		// SNP continuation: a literal at x after which rep0 resumes.
		uint32_t L0s = 0;
		if (L0 == 0 && r0 <= x && rem > 1) {
			const uint64_t cap1 = (rem - 1) > par->fwd_cap
					? par->fwd_cap : rem - 1;
			L0s = mlen(px + 1, px + 1 - r0, (uint32_t)cap1);
			if (L0s >= par->snp_take) {
				lz_literal(e);
				continue;
			}
		}
		// Pending anchor no longer reachable?
		if (cur.pend && cur.pm < x)
			cur.pend = false;
		if (!cur.pend) {
			dna_anchor_search(c, &cur, x, b);
			// Small-indel recovery around the rep0 alignment.
			if (par->indel_max && L0 < 8 && r0 <= x)
				dna_indel_search(c, &cur, x, b, r0);
		}
		// Rep candidates.
		uint32_t best_rep_len = (uint32_t)L0, best_rep = 0;
		const uint32_t cap = rem > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX : (uint32_t)rem;
		for (uint32_t i = 1; i < 4; ++i) {
			const uint32_t d = e->reps[i] + 1;
			if (d > x)
				continue;
			const uint32_t l = mlen(px, px - d, cap);
			if (l > best_rep_len) {
				best_rep_len = l;
				best_rep = i;
			}
		}
		const uint32_t ps = (uint32_t)x & e->pos_mask;
		// Gains (in 1/16 bit) relative to coding the covered bytes as
		// literals: rep, SNP (literal + rep0) and anchor options.
		int64_t g_rep = INT64_MIN, g_snp = INT64_MIN, g_anc = INT64_MIN;
		if (best_rep_len >= 2)
			g_rep = (int64_t)best_rep_len * LIT_EST
				- lz_price_rep(e, best_rep, best_rep_len, e->state, ps);
		if (L0s >= 2) {
			const uint32_t l = L0s > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX : L0s;
			g_snp = (int64_t)(L0s + 1) * LIT_EST - 3 * 16
				- lz_price_rep(e, 0, l, LZ_UPDATE_LIT(e->state), ps);
		}
		if (cur.pend && cur.pm == x && cur.pl >= par->min_match) {
			const uint32_t l = cur.pl > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX
					: (uint32_t)cur.pl;
			g_anc = (int64_t)cur.pl * LIT_EST
				- lz_price_match(e, cur.pd, l, e->state, ps);
		}
		if (g_anc > 0 && g_anc >= g_rep && g_anc > g_snp) {
			// Anchor match: extend fully (beyond fwd_cap) and emit.
			const uint32_t dist = cur.pd;
			uint64_t L = cur.pl;
			{
				const uint8_t *py = px - dist;
				uint64_t n = L;
				for (;;) {
					const uint64_t step = (rem - n) > (1u << 20)
							? (1u << 20) : (rem - n);
					if (step == 0)
						break;
					const uint32_t l = mlen(px + n, py + n, (uint32_t)step);
					n += l;
					if (l < step)
						break;
				}
				L = n;
			}
			lz_copy(e, dist, L);
			cur.pend = false;
			if (L >= par->long_rep) {
				cur.cov_lo = x;
				cur.cov_hi = x + L;
			}
			continue;
		}
		if (g_rep > 0 && g_rep >= g_snp) {
			lz_rep(e, best_rep, best_rep_len);
			continue;
		}
		lz_literal(e);
	}
	dna_insert_until(c, &cur, b);
	c->bytes_dna += out_now(c) - o0;
	c->price_dna += e->dbg_price - q0;
	c->raw_dna += e->pos - p0;
	if (gxz_verbose)
		c->t_parse_dna += gxz_now() - t0;
}

// ---------------------------------------------------------------------------
// Stream management
// ---------------------------------------------------------------------------

void
gc_open(gc_comp *c, const gc_params *par, const char *path)
{
	memset(c, 0, sizeof(*c));
	c->par = *par;
	c->cap = (size_t)par->dict + (256u << 20);
	c->sb = gxz_malloc(c->cap + 64);
	c->base = 0;
	c->end = 0;
	lz_init(&c->e, par->lc, par->lp, par->pb, 0xE0);
	c->e.buf = c->sb;
	c->e.base = 0;

	c->txt = gxz_malloc(sizeof(*c->txt));
	c->txt->head = calloc((size_t)1 << TEXT_HEAD_BITS, sizeof(uint32_t));
	c->txt->rec = calloc((size_t)1 << TEXT_RING_BITS, sizeof(uint64_t));
	if (!c->txt->head || !c->txt->rec)
		gxz_die("out of memory (text index)");
	c->txt->count = 0;

	c->dna = gxz_malloc(sizeof(*c->dna));
	memset(c->dna, 0, sizeof(*c->dna));
	const size_t nb = (size_t)1 << par->bucket_bits;
	if (posix_memalign((void **)&c->dna->tab, 64, nb * 64) != 0)
		gxz_die("out of memory (DNA index)");
	memset(c->dna->tab, 0, nb * 64);
	c->dna->bshift = 32 - par->bucket_bits;

	if (g_opt == NULL)
		g_opt = gxz_malloc((OPT_MAX + 2) * sizeof(opt_t));

	gxz_xzw_open(&c->w, path, par->dict, par->lc, par->lp, par->pb);
}

static void
ensure_space(gc_comp *c, size_t need)
{
	if ((size_t)(c->end - c->base) + need <= c->cap)
		return;
	// Keep the last dictionary window before the encoder position.
	uint64_t keep = c->e.pos > c->par.dict ? c->e.pos - c->par.dict : 0;
	if (keep < c->base)
		keep = c->base;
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
	c->e.buf = c->sb;
	c->e.base = c->base;
}

static void
iv_push(gc_comp *c, uint64_t a, uint64_t b)
{
	if (b <= a)
		return;
	if (c->iv_n + 2 > c->iv_cap) {
		c->iv_cap = c->iv_cap ? c->iv_cap * 2 : 1024;
		c->iv = gxz_realloc(c->iv, c->iv_cap * 2 * sizeof(uint64_t));
	}
	c->iv[2 * c->iv_n] = a;
	c->iv[2 * c->iv_n + 1] = b;
	++c->iv_n;
}

static void
hdr_cb(void *ctx, size_t hs, size_t he)
{
	gc_comp *c = ctx;
	// Sequence of the previous record ends at hs - 1 ('\n').
	const uint64_t s = c->last_seq_start;
	if (hs > 0 && c->payload_at + hs - 1 > s)
		iv_push(c, s, c->payload_at + hs - 1);
	c->last_seq_start = c->payload_at + he + 1;
}

static void
encode_to(gc_comp *c, uint64_t limit)
{
	lz_enc *e = &c->e;
	while (e->pos < limit) {
		if (c->iv_head < c->iv_n) {
			const uint64_t a = c->iv[2 * c->iv_head];
			const uint64_t b = c->iv[2 * c->iv_head + 1];
			if (e->pos < a)
				text_parse(c, a);
			if (e->pos < b)
				dna_parse(c, e->pos, b);
			++c->iv_head;
		} else {
			text_parse(c, limit);
		}
	}
	c->iv_n = c->iv_head = 0;
	if (e->out_len) {
		gxz_xzw_lzma2(&c->w, e->out, e->out_len);
		lz_consume_out(e);
	}
}

size_t
gc_add_member(gc_comp *c, const char *name, const uint8_t *raw, size_t raw_len)
{
	uint8_t hdrbuf[4 * GXZ_TAR_BLOCK + 8192];
	const size_t hl = gxz_tar_header(hdrbuf, sizeof(hdrbuf), name, 0);
	const size_t bound = gxz_norm_bound(raw_len);
	ensure_space(c, hl + bound + GXZ_TAR_BLOCK + 2048);
	const uint64_t start = c->end;
	c->payload_at = start + hl;
	c->last_seq_start = c->payload_at;
	uint8_t *dst = c->sb + (c->payload_at - c->base);
	const size_t len = gxz_normalize(raw, raw_len, dst, hdr_cb, c);
	if (len > 0 && c->payload_at + len - 1 > c->last_seq_start)
		iv_push(c, c->last_seq_start, c->payload_at + len - 1);
	gxz_tar_header(c->sb + (start - c->base), hl, name, len);
	const size_t pad = (GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK) % GXZ_TAR_BLOCK;
	memset(dst + len, 0, pad + 64);
	c->end = c->payload_at + len + pad;
	gxz_xzw_data(&c->w, c->sb + (start - c->base), (size_t)(c->end - start));
#ifdef GXZ_DBG_STATS
	const uint64_t pt0 = c->price_text, pd0 = c->price_dna;
	const uint64_t l0 = c->e.n_lit;
#endif
	encode_to(c, c->end);
#ifdef GXZ_DBG_STATS
	if (getenv("GXZ_TRACE"))
		fprintf(stderr, "member %llu text %.0f dna %.0f lit %llu\n",
				(unsigned long long)c->n_members++,
				(c->price_text - pt0) / 128.0,
				(c->price_dna - pd0) / 128.0,
				(unsigned long long)(c->e.n_lit - l0));
#endif
	return len;
}

uint64_t
gc_out_bytes(const gc_comp *c)
{
	return c->w.file_bytes + c->e.out_len
			+ (c->e.chunk_open ? lz_chunk_bytes(&c->e) : 0);
}

uint64_t
gc_close(gc_comp *c)
{
	ensure_space(c, 2048);
	memset(c->sb + (c->end - c->base), 0, 1024 + 64);
	gxz_xzw_data(&c->w, c->sb + (c->end - c->base), 1024);
	c->end += 1024;
	encode_to(c, c->end);
	lz_finish(&c->e, true);
	gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
	lz_consume_out(&c->e);
	gxz_xzw_close(&c->w);
	const uint64_t bytes = c->w.file_bytes;
	if (gxz_verbose) {
		const lz_enc *e = &c->e;
		fprintf(stderr, "gxz: symbols lit=%llu match=%llu rep0=%llu rep1=%llu "
				"rep2=%llu rep3=%llu shortrep=%llu; anchors %llu/%llu; "
				"text %.2f s, dna %.2f s; text %llu->%llu B, dna %llu->%llu B\n",
				(unsigned long long)e->n_lit,
				(unsigned long long)e->n_match,
				(unsigned long long)e->n_rep[0],
				(unsigned long long)e->n_rep[1],
				(unsigned long long)e->n_rep[2],
				(unsigned long long)e->n_rep[3],
				(unsigned long long)e->n_shortrep,
				(unsigned long long)c->n_anchor_hits,
				(unsigned long long)c->n_anchor_lookups,
				c->t_parse_text, c->t_parse_dna,
				(unsigned long long)c->raw_text,
				(unsigned long long)c->bytes_text,
				(unsigned long long)c->raw_dna,
				(unsigned long long)c->bytes_dna);
#ifdef GXZ_DBG_STATS
		fprintf(stderr, "gxz-stats text %.0f B (price), dna %.0f B (price)\n",
				c->price_text / 128.0, c->price_dna / 128.0);
#endif
	}
	lz_free(&c->e);
	free(c->sb);
	free(c->iv);
	free(c->txt->head);
	free(c->txt->rec);
	free(c->txt);
	free(c->dna->tab);
	free(c->dna->sq);
	free(c->dna->sh);
	free(c->dna);
	memset(c, 0, sizeof(*c));
	return bytes;
}
