// SPDX-License-Identifier: 0BSD
// gxz: direct LZMA symbol encoder emitting LZMA2 chunks.
//
// The model, range coder, and chunk syntax follow the LZMA/LZMA2 format as
// implemented by liblzma (lzma_encoder.c, lzma2_encoder.c, range_encoder.h;
// Igor Pavlov, Lasse Collin; 0BSD). Unlike liblzma, symbols are range-coded
// immediately (no symbol queue) and the caller (a parser that knows the
// FASTA/ustar structure) chooses every symbol.

#ifndef GXZ_LZMA_H
#define GXZ_LZMA_H

#include "gxz.h"

#define LZ_STATES 12
#define LZ_LIT_STATES 7
#define LZ_POS_STATES_MAX 16
#define LZ_MATCH_LEN_MIN 2
#define LZ_MATCH_LEN_MAX 273
#define LZ_LEN_LOW 8
#define LZ_LEN_MID 8
#define LZ_LEN_HIGH 256
#define LZ_DIST_STATES 4
#define LZ_DIST_SLOTS 64
#define LZ_DIST_MODEL_START 4
#define LZ_DIST_MODEL_END 14
#define LZ_FULL_DISTANCES 128
#define LZ_ALIGN_BITS 4
#define LZ_ALIGN_SIZE 16
#define LZ_REPS 4

#define LZMA2_UNC_MAX (1u << 21)
#define LZMA2_CHUNK_MAX (1u << 16)

#define RC_TOP (1u << 24)
#define RC_PROB_BITS 11
#define RC_PROB_ONE (1u << RC_PROB_BITS)
#define RC_MOVE 5

// Prices are in 1/16 bit units (as liblzma).
#define PRICE_SHIFT 4
#define PRICE_INF (1u << 30)

typedef uint16_t prob_t;

typedef struct {
	prob_t choice;
	prob_t choice2;
	prob_t low[LZ_POS_STATES_MAX][LZ_LEN_LOW];
	prob_t mid[LZ_POS_STATES_MAX][LZ_LEN_MID];
	prob_t high[LZ_LEN_HIGH];
} lz_len_model;

typedef struct {
	prob_t is_match[LZ_STATES][LZ_POS_STATES_MAX];
	prob_t is_rep[LZ_STATES];
	prob_t is_rep0[LZ_STATES];
	prob_t is_rep1[LZ_STATES];
	prob_t is_rep2[LZ_STATES];
	prob_t is_rep0_long[LZ_STATES][LZ_POS_STATES_MAX];
	prob_t dist_slot[LZ_DIST_STATES][LZ_DIST_SLOTS];
	prob_t dist_special[LZ_FULL_DISTANCES - LZ_DIST_MODEL_END];
	prob_t dist_align[LZ_ALIGN_SIZE];
	lz_len_model match_len;
	lz_len_model rep_len;
	prob_t literal[0x300 * 16];
} lz_model;

typedef struct {
	// Stream data: byte at absolute position p is buf[p - base].
	const uint8_t *buf;
	uint64_t base;

	// Model and coder state.
	lz_model m;
	uint32_t state;
	uint32_t reps[LZ_REPS];       // coded distances (actual - 1)
	uint32_t lc, lp, pb;
	uint32_t pos_mask, lit_pos_mask;

	// Range coder.
	uint64_t low;
	uint32_t range;
	uint8_t cache;
	uint64_t cache_size;

	// Current chunk.
	uint8_t *cbuf;                // payload buffer (>= LZMA2_CHUNK_MAX + slack)
	size_t cpos;
	uint64_t chunk_start;         // absolute uncompressed start of chunk
	uint64_t pos;                 // absolute position of next symbol
	uint8_t next_ctrl;            // control byte class for next chunk header
	                              // (0xE0 dict reset, 0xC0/0xA0 state reset, 0x80)
	bool chunk_open;

	// LZMA2 output (headers + payloads), appended by chunk flushes.
	uint8_t *out;
	size_t out_len, out_cap;
	uint64_t out_total;           // LZMA2 bytes produced so far (all chunks)

	// Price tables (refreshed periodically).
	uint32_t len_prices[2][LZ_POS_STATES_MAX][LZ_MATCH_LEN_MAX + 1];
	uint32_t len_price_count;
	uint32_t slot_prices[LZ_DIST_STATES][LZ_DIST_SLOTS];
	uint32_t dist_prices[LZ_DIST_STATES][LZ_FULL_DISTANCES];
	uint32_t align_prices[LZ_ALIGN_SIZE];
	uint32_t dist_price_count;

	// Dry-run / recording mode (parallel slice parsers): no LZMA2 output is
	// kept, symbols are appended to `rec` as (distance, length | kind << 16)
	// pairs; kind 0 = match, 1 + i = rep i (len 1 = short rep); distance 0
	// = literal run whose second word is the full 32-bit run length.
	bool dry;
	struct lz_rec *rec;

	// Model pass (MT, with dry): probabilities/state/reps only, plus a
	// price-based estimate of the open chunk's compressed size (1/16 bit)
	// that places chunk boundaries; chunk_cb(ctx, 1) runs when a chunk
	// opens (before its first symbol), chunk_cb(ctx, 0) when it closes.
	bool model;
	uint64_t est;
	uint32_t est_shift;     // debug: under-estimate by 2^est_shift (tests)
	void (*chunk_cb)(void *ctx, int open);
	void *chunk_ctx;


	// Statistics.
	uint64_t dbg_price;   // sum of coded bit prices (GXZ_DBG_STATS builds)
	uint64_t n_lit, n_match, n_rep[4], n_shortrep;
} lz_enc;

typedef struct lz_rec {
	uint32_t *v;          // pairs: dist, len
	size_t n, cap;        // number of uint32 used / capacity
} lz_rec;

static inline void
lz_rec_push(lz_rec *r, uint32_t dist, uint32_t len)
{
	if (dist == 0 && r->n >= 2 && r->v[r->n - 2] == 0) {
		r->v[r->n - 1] += len;
		return;
	}
	if (r->n + 2 > r->cap) {
		r->cap = r->cap ? 2 * r->cap : 4096;
		r->v = gxz_realloc(r->v, r->cap * sizeof(uint32_t));
	}
	r->v[r->n++] = dist;
	r->v[r->n++] = len;
}

extern const uint8_t gxz_rc_prices[128];

static inline uint32_t
price_bit(prob_t p, uint32_t bit)
{
	return gxz_rc_prices[(p ^ ((0u - bit) & (RC_PROB_ONE - 1))) >> 4];
}
static inline uint32_t price0(prob_t p) { return gxz_rc_prices[p >> 4]; }
static inline uint32_t price1(prob_t p) { return gxz_rc_prices[(p ^ (RC_PROB_ONE - 1)) >> 4]; }

/// Initialize encoder. `first_ctrl` is 0xE0 for a stream start (dictionary
/// reset) or 0xC0 for a slice that continues an existing dictionary with a
/// state reset.
void lz_init(lz_enc *e, uint32_t lc, uint32_t lp, uint32_t pb, uint8_t first_ctrl);
void lz_free(lz_enc *e);
/// Reset probabilities/state (as an LZMA2 state reset).
void lz_reset_state(lz_enc *e);

/// Symbol encoders. `e->pos` must equal the symbol's absolute position.
void lz_literal(lz_enc *e);
/// n consecutive literals (batched chunk checks; one record).
void lz_literals(lz_enc *e, uint64_t n);
void lz_match(lz_enc *e, uint32_t dist, uint32_t len);   // dist >= 1 (actual)
void lz_rep(lz_enc *e, uint32_t rep, uint32_t len);      // rep 0..3, len >= 1
/// Encode a long copy at actual distance `dist` (>= 1) of arbitrary length
/// (>= 2): first piece as rep/match as appropriate, rest as rep0 pieces.
void lz_copy(lz_enc *e, uint32_t dist, uint64_t len);

/// Close the open chunk (if any) and append LZMA2 end marker if `final`.
void lz_finish(lz_enc *e, bool final);

/// Move already-produced LZMA2 bytes out (returns pointer and length; the
/// caller writes them and then calls lz_consume_out()).
static inline void lz_consume_out(lz_enc *e) { e->out_len = 0; }

/// Bytes the decoder needs for the open chunk so far (approx.).
/// In a model pass: the estimate plus a 4 KiB safety margin, so that the
/// size checks place boundaries that real coding keeps below 64 KiB.
#define LZ_MODEL_MARGIN 4096u
static inline size_t lz_chunk_bytes(const lz_enc *e)
{
	if (e->model)
		return (size_t)(e->est >> (PRICE_SHIFT + 3 + e->est_shift))
				+ LZ_MODEL_MARGIN;
	return e->cpos + e->cache_size + 4;
}


// Prices -------------------------------------------------------------------

void lz_update_len_prices(lz_enc *e);
void lz_update_dist_prices(lz_enc *e);
uint32_t lz_price_literal(const lz_enc *e, uint64_t pos, uint32_t state);
uint32_t lz_price_match(const lz_enc *e, uint32_t dist, uint32_t len,
		uint32_t state, uint32_t pos_state);
uint32_t lz_price_rep(const lz_enc *e, uint32_t rep, uint32_t len,
		uint32_t state, uint32_t pos_state);
uint32_t lz_price_shortrep(const lz_enc *e, uint32_t state, uint32_t pos_state);

static inline uint32_t
lz_dist_slot(uint32_t d)   // d = coded distance (actual - 1)
{
	if (d < 4)
		return d;
	uint32_t n = 31 - (uint32_t)__builtin_clz(d);
	return (n << 1) | ((d >> (n - 1)) & 1);
}

#define LZ_UPDATE_LIT(s) ((s) < 4 ? 0 : ((s) < 10 ? (s) - 3 : (s) - 6))
#define LZ_UPDATE_MATCH(s) ((s) < 7 ? 7 : 10)
#define LZ_UPDATE_REP(s) ((s) < 7 ? 8 : 11)
#define LZ_UPDATE_SHORTREP(s) ((s) < 7 ? 9 : 11)

#endif
