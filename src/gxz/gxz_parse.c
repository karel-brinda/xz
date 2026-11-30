// SPDX-License-Identifier: 0BSD
// gxz: text (optimal) and DNA (anchor) parsers driving an lz_enc.
//
//   * text: hash chains over text bytes only + forward DP over LZMA prices
//     (liblzma normal-mode semantics) with a nice-length cut;
//   * DNA: content-defined sampled 16-mers chained to their previous
//     occurrences; backward/forward anchor extension; explicit gain model
//     over rep0, SNP (literal + rep0), reps 1-3 and anchors.

#include "gxz_parse.h"

#include <stdlib.h>
#include <string.h>

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "gxz currently assumes a little-endian host"
#endif

#define OPT_MAX 4096

#ifdef GXZ_PROFILE
uint64_t gxz_prof[8];   // 0 search, 1 replens, 2 litprice, 3 relax-rep, 4 relax-match, 5 emit
#define PROF_T0() const uint64_t _pt0 = __builtin_readcyclecounter()
#define PROF_ADD(i) gxz_prof[i] += __builtin_readcyclecounter() - _pt0
#else
#define PROF_T0() do { } while (0)
#define PROF_ADD(i) do { } while (0)
#endif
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
	p->head_bits = 24;
	p->anchor_depth = 8;
	p->lookahead = 64;
	p->fwd_cap = 16384;
	p->long_rep = 32;
	p->snp_take = 256;
	p->min_match = 16;
	p->inherit_min = 64;
	p->head_refresh = 4;
	p->lazy_index = 0;
	p->text_depth = 16;
	p->text_nice = 64;
	p->text_dp = 1;
	p->run_probe = 1;
	if (preset == 2 || preset == 0) {   // fast; the default mode aliases it
		// 1/16 sampling halves the per-sample index work (linking,
		// ring traffic); the deeper candidate walk (cheap with the early
		// exit in dna_anchor_search) recovers and exceeds the ratio of
		// 1/8 sampling at depth 4 on clonal collections.
		p->samp_bits = 4;
		// 2^23 head slots (32 MiB): fewer slot collisions on the anchor
		// chain walk; -11% time on full dustbin_01 on the M1 vs. 2^22,
		// clonal collections unchanged (milestone 13).
		p->head_bits = 23;
		p->anchor_depth = 16;
		p->lookahead = 128;
		p->fwd_cap = 1024;
		p->snp_take = 128;
		p->text_depth = 4;
		p->text_nice = 32;
	} else if (preset == 1) {   // small
		p->fwd_cap = 65536;
		p->snp_take = 65536;
		p->anchor_depth = 64;
		p->text_depth = 64;
		p->text_nice = 128;
	}
	// Developer overrides for parameter sweeps.
	p->lc = env_u32("GXZ_LC", p->lc);
	p->lp = env_u32("GXZ_LP", p->lp);
	p->pb = env_u32("GXZ_PB", p->pb);
	p->samp_bits = env_u32("GXZ_SAMP", p->samp_bits);
	p->head_bits = env_u32("GXZ_HEAD", p->head_bits);
	p->anchor_depth = env_u32("GXZ_ADEPTH", p->anchor_depth);
	p->lookahead = env_u32("GXZ_LA", p->lookahead);
	p->fwd_cap = env_u32("GXZ_FWD", p->fwd_cap);
	p->long_rep = env_u32("GXZ_LONGREP", p->long_rep);
	p->snp_take = env_u32("GXZ_SNP", p->snp_take);
	p->min_match = env_u32("GXZ_MINM", p->min_match);
	p->inherit_min = env_u32("GXZ_INHERIT", p->inherit_min);
	p->head_refresh = env_u32("GXZ_REFRESH", p->head_refresh);
	p->lazy_index = env_u32("GXZ_LAZY", p->lazy_index);
	p->text_depth = env_u32("GXZ_TDEPTH", p->text_depth);
	p->text_nice = env_u32("GXZ_TNICE", p->text_nice);
	p->text_dp = env_u32("GXZ_TDP", p->text_dp);
	p->run_probe = env_u32("GXZ_PROBE", p->run_probe);
	p->text_lcap = env_u32("GXZ_TLCAP", p->text_lcap);
	p->text_skip = env_u32("GXZ_TSKIP", p->text_skip);
	if (p->text_depth > 256)
		p->text_depth = 256;
	if (p->text_nice > LZ_MATCH_LEN_MAX)
		p->text_nice = LZ_MATCH_LEN_MAX;
	if (p->lc + p->lp > 4 || p->pb > 4 || p->samp_bits > 12
			|| p->head_bits < 12 || p->head_bits > 28)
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

/// Exact match length up to `rem` (may exceed 2^32 in principle).
static inline uint64_t
mlen_long(const uint8_t *a, const uint8_t *b, uint64_t from, uint64_t rem)
{
	uint64_t n = from;
	while (n < rem) {
		const uint64_t step = (rem - n) > (1u << 20) ? (1u << 20) : (rem - n);
		const uint32_t l = mlen(a + n, b + n, (uint32_t)step);
		n += l;
		if (l < step)
			break;
	}
	return n;
}

static inline const uint8_t *
P(const gx_parse *ps, uint64_t x)
{
	return ps->sb + (x - ps->base);
}

static inline uint64_t
out_now(const gx_parse *ps)
{
	return ps->e->out_total + ps->e->cpos + ps->e->cache_size;
}

// ---------------------------------------------------------------------------
// Text parse
// ---------------------------------------------------------------------------

typedef struct {
	uint32_t len;
	uint32_t dist;
} tmatch;

enum { K_LIT = 0, K_SHORTREP = 1, K_REP = 2, K_MATCH = 3 };

struct gx_opt {
	uint32_t price;
	uint32_t prev;
	uint16_t kind;
	uint16_t len;
	uint32_t arg;        // rep index or actual distance
	uint32_t state;
	uint32_t reps[4];
};
typedef struct gx_opt opt_t;

void
gx_parse_init(gx_parse *ps, const gc_params *par, gx_index *ix, lz_enc *e)
{
	memset(ps, 0, sizeof(*ps));
	ps->par = par;
	ps->ix = ix;
	ps->e = e;
	ps->opt = gxz_malloc((OPT_MAX + 2) * sizeof(opt_t));
}

void
gx_parse_free(gx_parse *ps)
{
	free(ps->opt);
	ps->opt = NULL;
}

/// Matches at x (strictly increasing lengths; for each length the most
/// recent, i.e. shortest, distance). `tid` is the text record id of x.
static uint32_t
text_search(gx_parse *ps, uint64_t x, uint64_t tid, uint32_t maxlen, tmatch *m)
{
	if (maxlen < 2)
		return 0;
	const gx_index *ix = ps->ix;
	const uint8_t *px = P(ps, x);
	const uint32_t tmask = ix->t_mask;
	uint32_t cand = ix->t_rec[tid & tmask].prev;
	uint32_t best = 1, n = 0;
	const uint32_t dict = ps->par->dict;
	for (uint32_t depth = ps->par->text_depth; depth && cand; --depth) {
		const uint32_t id = cand - 1;
		if ((uint32_t)((uint32_t)(ps->t_lim ? ps->t_lim : ix->t_count) - id)
				> tmask + 1u)
			break;
		const gx_trec *tr = &ix->t_rec[id & tmask];
		const uint32_t d = (uint32_t)x - tr->pos;
		if (d == 0 || d > dict || d > x)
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
		cand = tr->prev;
	}
	return n;
}

static uint32_t
price_lit_ex(const gx_parse *ps, uint64_t x, uint32_t state, uint32_t rep0)
{
	const lz_enc *e = ps->e;
	const uint32_t pst = (uint32_t)x & e->pos_mask;
	uint32_t price = price0(e->m.is_match[state][pst]);
	const uint8_t *px = P(ps, x);
	const uint32_t prev = x ? px[-1] : 0;
	const uint32_t ctx = (((uint32_t)x & e->lit_pos_mask) << e->lc)
			+ (prev >> (8 - e->lc));
	const prob_t *probs = e->m.literal + 0x300 * ctx;
	uint32_t sym = px[0];
	if (state < LZ_LIT_STATES) {
		sym += 0x100;
		do {
			price += price_bit(probs[sym >> 1], sym & 1);
			sym >>= 1;
		} while (sym != 1);
	} else {
		uint32_t match_byte = px[-(int64_t)rep0 - 1];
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

static void
text_emit_path(gx_parse *ps, uint32_t end)
{
	opt_t *opt = ps->opt;
	uint32_t cur = end, next = UINT32_MAX;
	while (cur != 0) {
		const uint32_t pr = opt[cur].prev;
		opt[cur].prev = next;   // now "next" pointer
		next = cur;
		cur = pr;
	}
	lz_enc *e = ps->e;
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
			const uint8_t *px = P(ps, e->pos);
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
text_parse_dp(gx_parse *ps, uint64_t y, uint64_t tid0)
{
	lz_enc *e = ps->e;
	opt_t *opt = ps->opt;
	tmatch m[256];
	const gc_params *par = ps->par;
	const uint32_t lcap = par->text_lcap ? par->text_lcap : LZ_MATCH_LEN_MAX;
	const uint64_t x0 = e->pos;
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
			derive_state(opt, k);
			const opt_t *o = &opt[k];
			// Optional: skip the hash-chain search where a rep already
			// matches >= text_skip bytes (header lines follow the
			// previous header through reps).
			uint32_t nm = 0;
			{
				bool skip = false;
				if (par->text_skip && maxl >= par->text_skip) {
					const uint8_t *pxs = P(ps, x);
					for (uint32_t i = 0; i < 4 && !skip; ++i) {
						const uint32_t d = o->reps[i] + 1;
						if (d <= x && mlen(pxs, pxs - d, par->text_skip)
								>= par->text_skip)
							skip = true;
					}
				}
				if (!skip) {
					// The counter read (mrs CNTVCT on arm64) costs as
					// much as a short search: only when timing.
					if (ps->timing) {
						const uint64_t c0 = __builtin_readcyclecounter();
						nm = text_search(ps, x, tid0 + (x - x0), maxl, m);
						ps->cyc_search += __builtin_readcyclecounter() - c0;
					} else {
						nm = text_search(ps, x, tid0 + (x - x0), maxl, m);
					}
				}
			}
			const uint32_t st = o->state;
			const uint32_t pst = (uint32_t)x & e->pos_mask;
			const uint8_t *px = P(ps, x);
			uint32_t rl[4];
			uint32_t longest = nm ? m[nm - 1].len : 0;
			int longest_rep = -1;
			{ PROF_T0();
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
			PROF_ADD(1); }
			if (longest >= par->text_nice && k > 0) {
				// Close the DP at k; the long match is taken next round.
				forced = true;
				break;
			}
			if (longest >= par->text_nice) {
				// k == 0: emit the long match directly.
				const uint32_t L = longest;
				if (longest_rep >= 0 && rl[longest_rep] == L)
					lz_rep(e, (uint32_t)longest_rep, L);
				else
					emit_rep_or_match(e, m[nm - 1].dist, L);
				forced = true;
				k = UINT32_MAX;
				break;
			}
			{
				uint32_t need = k + (longest > 1 ? longest : 1);
				if (need > n)
					need = n;
				while (inited < need)
					opt[++inited].price = PRICE_INF;
			}
			const uint32_t base_price = o->price;
			// literal
			{ PROF_T0();
			relax(&opt[k + 1], base_price + price_lit_ex(ps, x, st, o->reps[0]),
					k, K_LIT, 1, 0);
			PROF_ADD(2); }
			PROF_T0();
			// short rep
			if (o->reps[0] + 1 <= x && px[0] == px[-(int64_t)o->reps[0] - 1])
				relax(&opt[k + 1], base_price
						+ lz_price_shortrep(e, st, pst),
						k, K_SHORTREP, 1, 0);
			const uint32_t m1 = price1(e->m.is_match[st][pst]);
			// reps
			const uint32_t rbase = base_price + m1 + price1(e->m.is_rep[st]);
			for (uint32_t i = 0; i < 4; ++i) {
				if (rl[i] < 2)
					continue;
				uint32_t rp = rbase;
				if (i == 0) {
					rp += price0(e->m.is_rep0[st])
						+ price1(e->m.is_rep0_long[st][pst]);
				} else {
					rp += price1(e->m.is_rep0[st]);
					if (i == 1)
						rp += price0(e->m.is_rep1[st]);
					else
						rp += price1(e->m.is_rep1[st])
							+ price_bit(e->m.is_rep2[st], i - 2);
				}
				const uint32_t *lp = e->len_prices[1][pst];
				const uint32_t lend = rl[i] > lcap ? lcap : rl[i];
				for (uint32_t l = 2; l <= lend; ++l)
					relax(&opt[k + l], rp + lp[l], k, K_REP,
							(uint16_t)l, i);
				if (rl[i] > lend)
					relax(&opt[k + rl[i]], rp + lp[rl[i]], k, K_REP,
							(uint16_t)rl[i], i);
			}
			PROF_ADD(3);
			// matches
			if (nm) {
				PROF_T0();
				const uint32_t mb = base_price + m1 + price0(e->m.is_rep[st]);
				const uint32_t *lp = e->len_prices[0][pst];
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
				PROF_ADD(4);
			}
		}
		if (k == UINT32_MAX)
			continue;   // long match emitted at s0
		{ PROF_T0();
		text_emit_path(ps, forced ? k : n);
		PROF_ADD(5); }
	}
}

static void
text_parse_greedy(gx_parse *ps, uint64_t y, uint64_t tid0)
{
	lz_enc *e = ps->e;
	tmatch m[256];
	const uint64_t x0 = e->pos;
	while (e->pos < y) {
		const uint64_t x = e->pos;
		const uint32_t room = (uint32_t)((y - x) > LZ_MATCH_LEN_MAX
				? LZ_MATCH_LEN_MAX : (y - x));
		const uint32_t nm = text_search(ps, x, tid0 + (x - x0), room, m);
		const uint8_t *px = P(ps, x);
		uint32_t best_len = 0, best_rep = 0;
		for (uint32_t i = 0; i < 4; ++i) {
			const uint32_t d = e->reps[i] + 1;
			if (d > x || room < 2)
				continue;
			const uint32_t l = mlen(px, px - d, room);
			if (l > best_len) {
				best_len = l;
				best_rep = i;
			}
		}
		const uint32_t pst = (uint32_t)x & e->pos_mask;
		const uint32_t mlen_best = nm ? m[nm - 1].len : 0;
		if (best_len >= 2 && best_len + 1 >= mlen_best) {
			lz_rep(e, best_rep, best_len);
		} else if (mlen_best >= 3 && lz_price_match(e, m[nm - 1].dist,
				mlen_best, e->state, pst) < mlen_best * 6 * 16) {
			lz_match(e, m[nm - 1].dist, mlen_best);
		} else {
			lz_literal(e);
		}
	}
}

// Distance pair heuristic of liblzma's fast mode (0-based distances there;
// actual distances here, the threshold shifts by one).
static inline bool
change_pair(uint32_t small_dist, uint32_t big_dist)
{
	return (big_dist >> 7) > small_dist;
}

/// Heuristic (non-DP) text parse after liblzma `lzma_lzma_optimum_fast()`
/// (lzma_encoder_optimum_fast.c): longest rep vs. longest match with
/// distance-aware length thresholds and a one-byte lazy look-ahead.
static void
text_parse_fast(gx_parse *ps, uint64_t y, uint64_t tid0)
{
	lz_enc *e = ps->e;
	tmatch m[256], m2[256];
	const uint32_t nice = ps->par->text_nice;
	const uint64_t x0 = e->pos;
	uint32_t nm = 0;
	bool have = false;     // m[] already holds the matches at e->pos
	while (e->pos < y) {
		const uint64_t x = e->pos;
		const uint64_t avail = y - x;
		const uint32_t room = avail > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX
				: (uint32_t)avail;
		if (!have)
			nm = text_search(ps, x, tid0 + (x - x0), room, m);
		have = false;
		if (room < 2) {
			lz_literal(e);
			continue;
		}
		const uint8_t *px = P(ps, x);
		uint32_t rep_len = 0, rep_idx = 0;
		bool done = false;
		for (uint32_t i = 0; i < LZ_REPS; ++i) {
			const uint32_t d = e->reps[i] + 1;
			if (d > x || px[0] != px[-(int64_t)d] || px[1] != px[1 - (int64_t)d])
				continue;
			const uint32_t l = mlen(px, px - d, room);
			if (l >= nice) {
				lz_rep(e, i, l);
				done = true;
				break;
			}
			if (l > rep_len) {
				rep_len = l;
				rep_idx = i;
			}
		}
		if (done)
			continue;
		uint32_t len_main = nm ? m[nm - 1].len : 0;
		uint32_t back_main = nm ? m[nm - 1].dist : 0;
		if (len_main >= nice) {
			emit_rep_or_match(e, back_main, len_main);
			continue;
		}
		if (len_main >= 2) {
			while (nm > 1 && len_main == m[nm - 2].len + 1u) {
				if (!change_pair(m[nm - 2].dist, back_main))
					break;
				--nm;
				len_main = m[nm - 1].len;
				back_main = m[nm - 1].dist;
			}
			if (len_main == 2 && back_main > 0x80)
				len_main = 1;
		}
		if (rep_len >= 2 && (rep_len + 1 >= len_main
				|| (rep_len + 2 >= len_main && back_main > (1u << 9) + 1)
				|| (rep_len + 3 >= len_main && back_main > (1u << 15) + 1))) {
			lz_rep(e, rep_idx, rep_len);
			continue;
		}
		if (len_main < 2 || room <= 2) {
			lz_literal(e);
			continue;
		}
		// Matches at the next byte: a better one makes this byte a literal.
		const uint32_t nm2 = text_search(ps, x + 1, tid0 + (x + 1 - x0),
				room - 1, m2);
		bool lit = false;
		if (nm2) {
			const uint32_t l2 = m2[nm2 - 1].len, d2 = m2[nm2 - 1].dist;
			lit = (l2 >= len_main && d2 < back_main)
					|| (l2 == len_main + 1 && !change_pair(back_main, d2))
					|| l2 > len_main + 1
					|| (l2 + 1 >= len_main && len_main >= 3
						&& change_pair(d2, back_main));
		}
		if (!lit) {
			const uint32_t limit = len_main - 1 > 2 ? len_main - 1 : 2;
			for (uint32_t i = 0; i < LZ_REPS && !lit; ++i) {
				const uint32_t d = e->reps[i] + 1;
				if (d <= x + 1 && limit <= room - 1
						&& memcmp(px + 1, px + 1 - d, limit) == 0)
					lit = true;
			}
		}
		if (lit) {
			lz_literal(e);
			memcpy(m, m2, nm2 * sizeof(m[0]));
			nm = nm2;
			have = true;
			continue;
		}
		emit_rep_or_match(e, back_main, len_main);
	}
}

void
gx_parse_text(gx_parse *ps, uint64_t y, uint64_t tid)
{
	const double t0 = ps->timing ? gxz_now() : 0;
	const uint64_t cy0 = __builtin_readcyclecounter();
	const uint64_t o0 = out_now(ps), p0 = ps->e->pos, q0 = ps->e->dbg_price;
	if (ps->par->text_dp == 1)
		text_parse_dp(ps, y, tid);
	else if (ps->par->text_dp == 2)
		text_parse_fast(ps, y, tid);
	else
		text_parse_greedy(ps, y, tid);
	ps->bytes_text += out_now(ps) - o0;
	ps->price_text += ps->e->dbg_price - q0;
	ps->raw_text += ps->e->pos - p0;
	ps->cyc_text += __builtin_readcyclecounter() - cy0;
	if (ps->timing)
		ps->t_text += gxz_now() - t0;
}

// ---------------------------------------------------------------------------
// DNA parse
// ---------------------------------------------------------------------------

typedef struct {
	uint64_t lj;          // next sample id to look up
	bool pend;            // pending anchor candidate
	uint64_t pm;          // match start
	uint32_t pd;          // distance
	uint64_t pl;          // length from pm
	uint64_t pid;         // sample record id of the candidate (source hint)
	uint64_t pq;          // anchor sample position
	uint64_t pf;          // last sample id whose chain head was prefetched
} dna_cursor;

/// Look for anchors at samples in [x, x + lookahead) not examined yet;
/// candidates are the previous occurrences of each sample's 16-mer.
static void
dna_anchor_search(gx_parse *ps, dna_cursor *cur, uint64_t x, uint64_t b,
		uint64_t s1)
{
	const gx_index *ix = ps->ix;
	const uint64_t slim = ps->s_lim ? ps->s_lim : ix->s_count;
	if (s1 > slim)
		s1 = slim;
	const gc_params *par = ps->par;
	const uint32_t smask = ix->s_mask;
	const uint32_t ring = smask + 1u;
	const uint32_t scount = (uint32_t)slim;
	uint64_t j = cur->lj;
	while (j < s1 && gx_abs(x, ix->s_rec[j & smask].pos) < x)
		++j;
	const uint64_t lim = x + par->lookahead;
	// The first chain record of each sample in the window is a random
	// (mostly DRAM) access: issue them together.
	if (j > cur->pf) {
		for (uint64_t k = j; k < s1; ++k) {
			const gx_srec *sr = &ix->s_rec[k & smask];
			if (gx_abs(x, sr->pos) >= lim)
				break;
			if (sr->prev)
				__builtin_prefetch(&ix->s_rec[(sr->prev - 1) & smask]);
			cur->pf = k;
		}
	}
	int64_t best_score = INT64_MIN;
	for (; j < s1; ++j) {
		const uint64_t q = gx_abs(x, ix->s_rec[j & smask].pos);
		// Samples beyond the parse limit exist when a slice boundary cuts
		// the interval (MT): never anchor past b.
		if (q >= lim || q + 16 > b)
			break;
		++ps->n_anchor_lookups;
		const uint8_t *pq = P(ps, q);
		uint64_t fcap = b - q;
		if (fcap > par->fwd_cap)
			fcap = par->fwd_cap;
		const uint32_t qkey = ix->s_rec[j & smask].key;
		uint32_t cand = ix->s_rec[j & smask].prev;
		for (uint32_t depth = par->anchor_depth; depth && cand; --depth) {
			const uint32_t id = cand - 1;
			if ((uint32_t)(scount - id) > ring)
				break;
			const gx_srec *rr = &ix->s_rec[id & smask];
			const uint32_t dist = (uint32_t)q - rr->pos;
			// Chains run backwards in position: everything from here on
			// is out of the window (checked before the key, so that
			// stale collision entries are not walked).
			if (dist > par->dict)
				break;
			cand = rr->prev;
			if (rr->key != qkey)
				continue;   // head-slot collision: no data access
			if (dist == 0 || dist > q)
				continue;
			const uint8_t *pr = pq - dist;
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
				cur->pid = id;
				cur->pq = q;
			}
			// Maximal score (starts at x, reaches the forward cap): older
			// candidates can only tie at a larger distance.
			if (start == x && fw >= fcap)
				break;
		}
		if (cur->pend) {
			++ps->n_anchor_hits;
			++j;
			break;
		}
	}
	cur->lj = j;
}

/// True if sample j (k-mer at q) has no candidate that the anchor search
/// would examine (no earlier occurrence of its 16-mer within the window and
/// the first anchor_depth chain entries).
static inline bool
dna_probe_none(const gx_parse *ps, uint64_t j, uint64_t q, uint64_t slim)
{
	const gx_index *ix = ps->ix;
	const uint32_t smask = ix->s_mask;
	const uint32_t ring = smask + 1u;
	const uint32_t scount = (uint32_t)slim;
	const uint32_t dict = ps->par->dict;
	const uint32_t qkey = ix->s_rec[j & smask].key;
	uint32_t cand = ix->s_rec[j & smask].prev;
	for (uint32_t depth = ps->par->anchor_depth; depth && cand; --depth) {
		const uint32_t id = cand - 1;
		if ((uint32_t)(scount - id) > ring)
			break;
		const gx_srec *rr = &ix->s_rec[id & smask];
		const uint32_t dist = (uint32_t)q - rr->pos;
		if (dist > dict)
			break;
		if (rr->key == qkey && dist != 0 && dist <= q)
			return false;
		cand = rr->prev;
	}
	return true;
}

void
gx_parse_dna(gx_parse *ps, uint64_t b, uint64_t s0, uint64_t s1, gx_lazy *lz)
{
	const double t0 = ps->timing ? gxz_now() : 0;
	lz_enc *e = ps->e;
	const gc_params *par = ps->par;
	const uint64_t o0 = out_now(ps), p0 = e->pos, q0 = e->dbg_price;
	dna_cursor cur;
	memset(&cur, 0, sizeof(cur));
	cur.lj = s0;
	while (e->pos < b) {
		const uint64_t x = e->pos;
		const uint64_t rem = b - x;
		const uint8_t *px = P(ps, x);
		const uint32_t r0 = e->reps[0] + 1;
		uint64_t L0 = 0;
		if (r0 <= x)
			L0 = mlen_long(px, px - r0, 0, rem);
		if (L0 >= par->long_rep) {
			lz_copy(e, r0, L0);
			cur.pend = false;
			if (lz && L0 >= par->inherit_min)
				gx_lazy_inherit(ps->ix, lz, ps->sb, ps->base, x, L0, r0,
						UINT64_MAX);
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
			if (lz) {
				gx_lazy_sample(ps->ix, lz, ps->sb, ps->base,
						x + par->lookahead);
				s1 = ps->ix->s_count;
			}
			dna_anchor_search(ps, &cur, x, b, s1);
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
		const uint32_t pst = (uint32_t)x & e->pos_mask;
		// Gains (1/16 bit) relative to coding the covered bytes as
		// literals: rep, SNP (literal + rep0) and anchor options.
		int64_t g_rep = INT64_MIN, g_snp = INT64_MIN, g_anc = INT64_MIN;
		if (best_rep_len >= 2)
			g_rep = (int64_t)best_rep_len * LIT_EST
				- lz_price_rep(e, best_rep, best_rep_len, e->state, pst);
		if (L0s >= 2) {
			const uint32_t l = L0s > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX : L0s;
			g_snp = (int64_t)(L0s + 1) * LIT_EST - 3 * 16
				- lz_price_rep(e, 0, l, LZ_UPDATE_LIT(e->state), pst);
		}
		if (cur.pend && cur.pm == x && cur.pl >= par->min_match) {
			const uint32_t l = cur.pl > LZ_MATCH_LEN_MAX ? LZ_MATCH_LEN_MAX
					: (uint32_t)cur.pl;
			g_anc = (int64_t)cur.pl * LIT_EST
				- lz_price_match(e, cur.pd, l, e->state, pst);
		}
		if (g_anc > 0 && g_anc >= g_rep && g_anc > g_snp) {
			const uint32_t dist = cur.pd;
			const uint64_t L = mlen_long(px, px - dist, cur.pl, rem);
			lz_copy(e, dist, L);
			cur.pend = false;
			if (lz && L >= par->inherit_min) {
				// The candidate record sits at the anchor sample's source;
				// step back to cover the copy start.
				uint64_t hint = cur.pid;
				const uint32_t mask = ps->ix->s_mask;
				while (hint > 0 && (uint32_t)(ps->ix->s_count - (hint - 1)) <= mask
						&& gx_abs(x, ps->ix->s_rec[(hint - 1) & mask].pos) >= x - dist)
					--hint;
				gx_lazy_inherit(ps->ix, lz, ps->sb, ps->base, x, L, dist, hint);
			}
			continue;
		}
		if (g_rep > 0 && g_rep >= g_snp) {
			lz_rep(e, best_rep, best_rep_len);
			continue;
		}
		lz_literal(e);
		// Literal run (novel sequence): emit literals in a tight loop until
		// a rep distance shows a 4-byte match or the next unexamined sample
		// enters the anchor lookahead window.
		if (!cur.pend && L0s < 2) {
			uint64_t stop = b;
			if (cur.lj < (lz ? ps->ix->s_count : s1)) {
				const uint64_t qn = gx_abs(x, ps->ix->s_rec[cur.lj
						& ps->ix->s_mask].pos);
				const uint64_t t = qn > par->lookahead
						? qn - par->lookahead + 1 : 0;
				if (t < stop)
					stop = t;
			} else if (lz) {
				stop = e->pos;   // lazy sampling may still add samples
			}
			if (stop + 4 > b)
				stop = b > 4 ? b - 4 : 0;
			// Find the run first (reps are fixed during a literal run),
			// then code it in one batch.
			uint64_t y = e->pos;
			const uint64_t slim = ps->s_lim ? ps->s_lim : ps->ix->s_count;
			const uint64_t jlim = s1 < slim ? s1 : slim;
			for (;;) {
				bool hit = false;
				while (y < stop) {
					const uint8_t *py = P(ps, y);
					const uint32_t w = ld32(py);
					for (uint32_t i = 0; i < 4; ++i) {
						const uint32_t d = e->reps[i] + 1;
						if (d <= y && ld32(py - d) == w) {
							hit = true;
							break;
						}
					}
					if (hit)
						break;
					++y;
				}
				// The next sample enters the lookahead window: if it has no
				// candidate at all (the common case in novel sequence),
				// mark it examined and extend the run instead of returning
				// to the main loop.
				if (hit || lz || !par->run_probe || cur.lj >= jlim)
					break;
				const uint64_t qn = gx_abs(y, ps->ix->s_rec[cur.lj
						& ps->ix->s_mask].pos);
				if (qn < y || qn + 16 > b
						|| !dna_probe_none(ps, cur.lj, qn, slim))
					break;
				++cur.lj;
				++ps->n_anchor_lookups;
				stop = b;
				if (cur.lj < jlim) {
					const uint64_t q2 = gx_abs(y, ps->ix->s_rec[cur.lj
							& ps->ix->s_mask].pos);
					const uint64_t t = q2 > par->lookahead
							? q2 - par->lookahead + 1 : 0;
					if (t < stop)
						stop = t;
				}
				if (stop + 4 > b)
					stop = b > 4 ? b - 4 : 0;
				if (stop <= y)
					break;
			}
			lz_literals(e, y - e->pos);
		}
	}
	if (lz)
		gx_lazy_sample(ps->ix, lz, ps->sb, ps->base, b);
	ps->bytes_dna += out_now(ps) - o0;
	ps->price_dna += e->dbg_price - q0;
	ps->raw_dna += e->pos - p0;
	if (ps->timing)
		ps->t_dna += gxz_now() - t0;
}
