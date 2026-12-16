// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       lz_encoder_mf_gxz.c
/// \brief      Zero-collision 2-bit DNA radix + haplotype-deduplicating
///             rolling minimizer match finders (LZMA_MF_GXZ_SMALL / FAST)
//
///////////////////////////////////////////////////////////////////////////////

#include "lz_encoder.h"
#include "memcmplen.h"

#if defined(__ARM_NEON)
#	include <arm_neon.h>
#endif

// Normalize 256 MiB before UINT32_MAX so bulk skips up to 64 MiB never wrap.
#define GXZ_NORM_THRESHOLD UINT32_C(0xF0000000)

// Evaluate normalization threshold on the 32-bit modular stream position
// (mf->read_pos + mf->offset), matching upstream lz_encoder_mf.c when
// mf->offset wraps mod 2^32 after normalization with mf->read_pos > cyclic_size.
static lzma_always_inline bool
gxz_needs_norm(const lzma_mf *mf, uint32_t extra)
{
	const uint32_t cur_pos = mf->read_pos + mf->offset;
	return (uint64_t)cur_pos + (uint64_t)extra >= GXZ_NORM_THRESHOLD;
}

// Multi-scale zero-collision 2-bit DNA + rolling minimizer hierarchy:
//
//   LZMA_MF_GXZ_SMALL (~337.13 MiB slab + ~100 MiB window = ~440 MB peak RSS,
//   well within the 1,000 MB -T1 memory cap):
//     h2:  4,096 x 1      = 16 KiB    (L1d: 2-B ASCII/NUL/RLE <= 128 B)
//     h3:  8,192 x 1      = 32 KiB    (L1d: 3-B ASCII/ustar/FASTA <= 1 KiB)
//     d5:  1,024 x 4      = 16 KiB    (L1d: exact 4^5 5-mer DNA / 4-B ASCII)
//     d6:  4,096 x 4      = 64 KiB    (L1d: exact 4^6 6-mer DNA / 6-B ASCII)
//     d8:  65,536 x 4     = 1 MiB     (L2:  exact 4^8 8-mer DNA / 8-B ASCII)
//     d10: 1,048,576 x 4  = 16 MiB    (SLC: exact 4^10 10-mer DNA / 10-B ASCII)
//     d12: 16,777,216 x 4 = 256 MiB   (exact 4^12 12-mer DNA across 64 MiB!)
//     b20: 2,097,152 x 8  = 64 MiB    ((w=5, k=16) 20-bp rolling minimizer)
//
//   LZMA_MF_GXZ_FAST (~48.56 MiB slab + ~100 MiB window = ~159 MB peak RSS):
//     h2:  4,096 x 1      = 16 KiB    (L1d)
//     d5:  1,024 x 2      = 8 KiB     (L1d: 2-way 5-mer DNA)
//     d6:  4,096 x 2      = 32 KiB    (L1d: 2-way 6-mer DNA)
//     d8:  65,536 x 2     = 512 KiB   (L2:  2-way exact 8-mer DNA)
//     d12: 2,097,152 x 2  = 16 MiB    (SLC: 2-way 12-mer DNA)
//     b24: 2,097,152 x 4  = 32 MiB    ((w=9, k=16) 24-bp rolling minimizer)

#define GXZ_H2_BITS        12
#define GXZ_H2_SIZE        (UINT32_C(1) << GXZ_H2_BITS)
#define GXZ_H3_BITS        13
#define GXZ_H3_SIZE        (UINT32_C(1) << GXZ_H3_BITS)
#define GXZ_D5_BITS        10
#define GXZ_D5_SIZE        (UINT32_C(1) << GXZ_D5_BITS)
#define GXZ_D6_BITS        12
#define GXZ_D6_SIZE        (UINT32_C(1) << GXZ_D6_BITS)
#define GXZ_D8_BITS        16
#define GXZ_D8_SIZE        (UINT32_C(1) << GXZ_D8_BITS)

// --small table dimensions
#define GXZ_S_D5_WAYS      4
#define GXZ_S_D6_WAYS      4
#define GXZ_S_D8_WAYS      4
#define GXZ_S_D10_BITS     20
#define GXZ_S_D10_SIZE     (UINT32_C(1) << GXZ_S_D10_BITS)
#define GXZ_S_D10_WAYS     4
#define GXZ_S_D12_BITS     24
#define GXZ_S_D12_SIZE     (UINT32_C(1) << GXZ_S_D12_BITS)
#define GXZ_S_D12_WAYS     4
#define GXZ_S_B20_BITS     21
#define GXZ_S_B20_WAYS     8

// --fast table dimensions
#define GXZ_F_D5_WAYS      2
#define GXZ_F_D6_WAYS      2
#define GXZ_F_D8_WAYS      2
#define GXZ_F_D12_BITS     21
#define GXZ_F_D12_SIZE     (UINT32_C(1) << GXZ_F_D12_BITS)
#define GXZ_F_D12_WAYS     2
#define GXZ_F_B24_BITS     21
#define GXZ_F_B24_WAYS     4

struct lzma_gxz_mf_s {
	lzma_match_finder mf_type;
	void *raw_alloc;
	uint32_t *slab;
	size_t slab_u32_count;

	uint32_t *h2;
	uint32_t *h3;
	uint32_t *d5;
	uint32_t *d6;
	uint32_t *d8;
	uint32_t *d10;   // d12 in FAST
	uint32_t *d12;   // exact 4^12 in SMALL, unused in FAST
	uint32_t *b_min; // b20 in SMALL, b24 in FAST

	uint32_t last_min_pos;
	uint32_t cached_min_slots[8];

	uint32_t ring_pos;
	uint32_t ring_idx;
	uint32_t ring_min_abs;
	uint64_t ring_min_h;
	uint64_t ring_h16[18];
};

static lzma_always_inline uint64_t
gxz_wymix(uint64_t a, uint64_t b)
{
#if defined(__SIZEOF_INT128__)
	unsigned __int128 r = (unsigned __int128)a * (unsigned __int128)b;
	return (uint64_t)r ^ (uint64_t)(r >> 64);
#else
	uint64_t x = (a * UINT64_C(0x9E3779B97F4A7C15))
			^ (b * UINT64_C(0xBF58476D1CE4E5B9));
	x ^= x >> 30;
	x *= UINT64_C(0xBF58476D1CE4E5B9);
	x ^= x >> 27;
	return x;
#endif
}

static lzma_always_inline uint64_t
gxz_hash16_pair(uint64_t lo, uint64_t hi)
{
	return gxz_wymix(lo ^ UINT64_C(0xA0761D6478BD642F),
			hi ^ UINT64_C(0xE7037ED1A0B428DB));
}

static lzma_always_inline uint64_t
gxz_load64_at(const uint8_t *p)
{
#ifdef TUKLIB_FAST_UNALIGNED_ACCESS
	return read64ne(p);
#else
	uint64_t v = 0;
	memcpy(&v, p, 8);
	return v;
#endif
}

static lzma_always_inline uint32_t
gxz_load32_at(const uint8_t *p)
{
#ifdef TUKLIB_FAST_UNALIGNED_ACCESS
	return read32ne(p);
#else
	uint32_t v = 0;
	memcpy(&v, p, 4);
	return v;
#endif
}

static lzma_always_inline uint16_t
gxz_load16_at(const uint8_t *p)
{
#ifdef TUKLIB_FAST_UNALIGNED_ACCESS
	return read16ne(p);
#else
	uint16_t v = 0;
	memcpy(&v, p, 2);
	return v;
#endif
}

// SWAR 8-byte guard: true on uppercase ACGT, false if any byte is 'N', '\n',
// '\0', '>', digit, lowercase, or punctuation.
static lzma_always_inline bool
gxz_is_acgt8(uint64_t u)
{
	return (u & UINT64_C(0xE8E8E8E8E8E8E8E8))
			== UINT64_C(0x4040404040404040);
}

static lzma_always_inline bool
gxz_is_acgt4(uint32_t w)
{
	return (w & UINT32_C(0xE8E8E8E8)) == UINT32_C(0x40404040);
}

// Branchless SWAR 2-bit DNA packing of 8 bytes u0 into 16 bits [15:0]:
// Maps 'A'(0x41)->0, 'C'(0x43)->1, 'T'(0x54)->2, 'G'(0x47)->3 via bits [2:1].
static lzma_always_inline uint32_t
gxz_dna_pack8(uint64_t u0)
{
	uint64_t x = (u0 >> 1) & UINT64_C(0x0303030303030303);
	x = (x | (x >> 6)) & UINT64_C(0x000F000F000F000F);
	x = (x | (x >> 12)) & UINT64_C(0x000000FF000000FF);
	return (uint32_t)((x | (x >> 24)) & UINT64_C(0xFFFF));
}

static lzma_always_inline uint32_t
gxz_dna_pack4(uint32_t w4)
{
	uint32_t x = (w4 >> 1) & UINT32_C(0x03030303);
	x = (x | (x >> 6)) & UINT32_C(0x000F000F);
	return (x | (x >> 12)) & 0xFFu;
}

// O(1) rolling (w=5, k=16) minimizer over 20 bytes cur[0..19] for --small.
static lzma_always_inline void
gxz_calc_m20_rolling(lzma_gxz_mf *g, const uint8_t *cur, uint32_t pos,
		uint64_t u0, uint64_t u1,
		uint64_t *min_hash_out, uint32_t *min_pos_out)
{
	if (likely(g->ring_pos != 0 && pos == g->ring_pos + 1)) {
		const uint64_t h4 = gxz_hash16_pair(
				gxz_load64_at(cur + 4),
				gxz_load64_at(cur + 12));
		const uint32_t old_idx = g->ring_idx;
		g->ring_h16[old_idx] = h4;
		g->ring_h16[old_idx + 5] = h4;
		const uint32_t idx = (old_idx == 4) ? 0u : (old_idx + 1u);
		g->ring_idx = idx;
		g->ring_pos = pos;

		if (likely(g->ring_min_abs >= pos)) {
			if (unlikely(h4 < g->ring_min_h)) {
				g->ring_min_h = h4;
				g->ring_min_abs = pos + 4u;
			}
		} else {
			const uint64_t *const r = g->ring_h16 + idx;
			uint64_t mh = r[0];
			uint32_t mj = 0;
			for (uint32_t j = 1; j < 5; ++j) {
				if (r[j] < mh) {
					mh = r[j];
					mj = j;
				}
			}
			g->ring_min_h = mh;
			g->ring_min_abs = pos + mj;
		}

		*min_hash_out = g->ring_min_h;
		*min_pos_out = g->ring_min_abs;
		return;
	}

#if defined(__SIZEOF_INT128__) && defined(TUKLIB_FAST_UNALIGNED_ACCESS) \
		&& !defined(WORDS_BIGENDIAN)
	const uint64_t u_tail = gxz_load64_at(cur + 12);
	const unsigned __int128 v01 = ((unsigned __int128)u1 << 64) | u0;

	uint64_t min_h = gxz_hash16_pair(u0, u1);
	uint32_t min_j = 0;
	g->ring_h16[0] = min_h;
	g->ring_h16[5] = min_h;

	for (uint32_t j = 1; j < 4; ++j) {
		const uint64_t lo_ = (uint64_t)(v01 >> (8 * j));
		const uint64_t hi_ = gxz_load64_at(cur + 8 + j);
		const uint64_t h_ = gxz_hash16_pair(lo_, hi_);
		g->ring_h16[j] = h_;
		g->ring_h16[j + 5] = h_;
		if (h_ < min_h) {
			min_h = h_;
			min_j = j;
		}
	}

	const uint64_t h4 = gxz_hash16_pair((uint64_t)(v01 >> 32), u_tail);
	g->ring_h16[4] = h4;
	g->ring_h16[9] = h4;
	if (h4 < min_h) {
		min_h = h4;
		min_j = 4;
	}
#else
	(void)u0;
	(void)u1;
	uint64_t min_h = UINT64_MAX;
	uint32_t min_j = 0;
	for (uint32_t j = 0; j < 5; ++j) {
		const uint64_t h = gxz_hash16_pair(
				gxz_load64_at(cur + j),
				gxz_load64_at(cur + j + 8));
		g->ring_h16[j] = h;
		g->ring_h16[j + 5] = h;
		if (h < min_h) {
			min_h = h;
			min_j = j;
		}
	}
#endif

	g->ring_idx = 0;
	g->ring_pos = pos;
	g->ring_min_h = min_h;
	g->ring_min_abs = pos + min_j;
	*min_hash_out = min_h;
	*min_pos_out = pos + min_j;
}

static lzma_always_inline void
gxz_calc_m20_cold(const uint8_t *cur, uint64_t *min_hash_out, uint32_t *min_j_out)
{
	uint64_t min_h = UINT64_MAX;
	uint32_t min_j = 0;
	for (uint32_t j = 0; j < 5; ++j) {
		const uint64_t h = gxz_hash16_pair(
				gxz_load64_at(cur + j),
				gxz_load64_at(cur + j + 8));
		if (h < min_h) {
			min_h = h;
			min_j = j;
		}
	}
	*min_hash_out = min_h;
	*min_j_out = min_j;
}

// O(1) rolling (w=9, k=16) minimizer over 24 bytes cur[0..23] for --fast.
static lzma_always_inline void
gxz_calc_m24_rolling(lzma_gxz_mf *g, const uint8_t *cur, uint32_t pos,
		uint64_t u0, uint64_t u1, uint64_t u2,
		uint64_t *min_hash_out, uint32_t *min_pos_out)
{
	if (likely(g->ring_pos != 0 && pos == g->ring_pos + 1)) {
		const uint64_t h8 = gxz_hash16_pair(u1, u2);
		const uint32_t old_idx = g->ring_idx;
		g->ring_h16[old_idx] = h8;
		g->ring_h16[old_idx + 9] = h8;
		const uint32_t idx = (old_idx == 8) ? 0u : (old_idx + 1u);
		g->ring_idx = idx;
		g->ring_pos = pos;

		if (likely(g->ring_min_abs >= pos)) {
			if (unlikely(h8 < g->ring_min_h)) {
				g->ring_min_h = h8;
				g->ring_min_abs = pos + 8u;
			}
		} else {
			const uint64_t *const r = g->ring_h16 + idx;
			uint64_t mh = r[0];
			uint32_t mj = 0;
			for (uint32_t j = 1; j < 9; ++j) {
				if (r[j] < mh) {
					mh = r[j];
					mj = j;
				}
			}
			g->ring_min_h = mh;
			g->ring_min_abs = pos + mj;
		}

		*min_hash_out = g->ring_min_h;
		*min_pos_out = g->ring_min_abs;
		return;
	}

#if defined(__SIZEOF_INT128__) && defined(TUKLIB_FAST_UNALIGNED_ACCESS) \
		&& !defined(WORDS_BIGENDIAN)
	(void)cur;
	const unsigned __int128 v01 = ((unsigned __int128)u1 << 64) | u0;
	const unsigned __int128 v12 = ((unsigned __int128)u2 << 64) | u1;

	uint64_t min_h = gxz_hash16_pair(u0, u1);
	uint32_t min_j = 0;
	g->ring_h16[0] = min_h;
	g->ring_h16[9] = min_h;

#	define GXZ_INIT_M24(J) do { \
		const uint64_t lo_ = (uint64_t)(v01 >> (8 * (J))); \
		const uint64_t hi_ = (uint64_t)(v12 >> (8 * (J))); \
		const uint64_t h_ = gxz_hash16_pair(lo_, hi_); \
		g->ring_h16[(J)] = h_; \
		g->ring_h16[(J) + 9] = h_; \
		if (h_ < min_h) { \
			min_h = h_; \
			min_j = (J); \
		} \
	} while (0)

	GXZ_INIT_M24(1);
	GXZ_INIT_M24(2);
	GXZ_INIT_M24(3);
	GXZ_INIT_M24(4);
	GXZ_INIT_M24(5);
	GXZ_INIT_M24(6);
	GXZ_INIT_M24(7);
#	undef GXZ_INIT_M24

	const uint64_t h8 = gxz_hash16_pair(u1, u2);
	g->ring_h16[8] = h8;
	g->ring_h16[17] = h8;
	if (h8 < min_h) {
		min_h = h8;
		min_j = 8;
	}
#else
	(void)u0;
	(void)u1;
	(void)u2;
	uint64_t min_h = UINT64_MAX;
	uint32_t min_j = 0;
	for (uint32_t j = 0; j < 9; ++j) {
		const uint64_t h = gxz_hash16_pair(
				gxz_load64_at(cur + j),
				gxz_load64_at(cur + j + 8));
		g->ring_h16[j] = h;
		g->ring_h16[j + 9] = h;
		if (h < min_h) {
			min_h = h;
			min_j = j;
		}
	}
#endif

	g->ring_idx = 0;
	g->ring_pos = pos;
	g->ring_min_h = min_h;
	g->ring_min_abs = pos + min_j;
	*min_hash_out = min_h;
	*min_pos_out = pos + min_j;
}

static lzma_always_inline void
gxz_calc_m24_cold(const uint8_t *cur, uint64_t u0, uint64_t u1, uint64_t u2,
		uint64_t *min_hash_out, uint32_t *min_j_out)
{
#if defined(__SIZEOF_INT128__) && defined(TUKLIB_FAST_UNALIGNED_ACCESS) \
		&& !defined(WORDS_BIGENDIAN)
	(void)cur;
	const unsigned __int128 v01 = ((unsigned __int128)u1 << 64) | u0;
	const unsigned __int128 v12 = ((unsigned __int128)u2 << 64) | u1;

	uint64_t min_h = gxz_hash16_pair(u0, u1);
	uint32_t min_j = 0;

#	define GXZ_STEP_M24(J) do { \
		const uint64_t lo_ = (uint64_t)(v01 >> (8 * (J))); \
		const uint64_t hi_ = (uint64_t)(v12 >> (8 * (J))); \
		const uint64_t h_ = gxz_hash16_pair(lo_, hi_); \
		if (h_ < min_h) { \
			min_h = h_; \
			min_j = (J); \
		} \
	} while (0)

	GXZ_STEP_M24(1);
	GXZ_STEP_M24(2);
	GXZ_STEP_M24(3);
	GXZ_STEP_M24(4);
	GXZ_STEP_M24(5);
	GXZ_STEP_M24(6);
	GXZ_STEP_M24(7);
#	undef GXZ_STEP_M24

	const uint64_t h8 = gxz_hash16_pair(u1, u2);
	if (h8 < min_h) {
		min_h = h8;
		min_j = 8;
	}
#else
	(void)u0;
	(void)u1;
	(void)u2;
	uint64_t min_h = UINT64_MAX;
	uint32_t min_j = 0;
	for (uint32_t j = 0; j < 9; ++j) {
		const uint64_t h = gxz_hash16_pair(
				gxz_load64_at(cur + j),
				gxz_load64_at(cur + j + 8));
		if (h < min_h) {
			min_h = h;
			min_j = j;
		}
	}
#endif
	*min_hash_out = min_h;
	*min_j_out = min_j;
}

static lzma_always_inline void
bucket_push8(uint32_t *b, uint32_t val)
{
	if (b[0] == val)
		return;
	b[7] = b[6];
	b[6] = b[5];
	b[5] = b[4];
	b[4] = b[3];
	b[3] = b[2];
	b[2] = b[1];
	b[1] = b[0];
	b[0] = val;
}

static lzma_always_inline void
bucket_push4(uint32_t *b, uint32_t val)
{
	if (b[0] == val)
		return;
	b[3] = b[2];
	b[2] = b[1];
	b[1] = b[0];
	b[0] = val;
}

static lzma_always_inline void
bucket_push2(uint32_t *b, uint32_t val)
{
	if (b[0] == val)
		return;
	b[1] = b[0];
	b[0] = val;
}

static lzma_always_inline bool
gxz_has_snp_bridge(const uint8_t *pb, const uint8_t *cur,
		uint32_t len, uint32_t len_limit)
{
	return len + 5 <= len_limit
			&& gxz_load32_at(pb + len + 1)
				== gxz_load32_at(cur + len + 1);
}

// Maintain strictly increasing len and dist Pareto frontier in matches[].
static lzma_always_inline void
pareto_insert_match(lzma_match *matches, uint32_t *count_ptr,
		uint32_t len, uint32_t dist)
{
	const uint32_t n = *count_ptr;
	for (uint32_t i = 0; i < n; ++i) {
		if (matches[i].len >= len && matches[i].dist <= dist)
			return;
	}

	uint32_t dst = 0;
	for (uint32_t i = 0; i < n; ++i) {
		if (!(matches[i].len <= len && matches[i].dist >= dist))
			matches[dst++] = matches[i];
	}

	uint32_t ins = dst;
	while (ins > 0 && matches[ins - 1].len > len) {
		matches[ins] = matches[ins - 1];
		--ins;
	}
	matches[ins].len = len;
	matches[ins].dist = dist;
	*count_ptr = dst + 1;
}

static size_t
gxz_slab_u32_total(lzma_match_finder mf_type)
{
	if (mf_type == LZMA_MF_GXZ_FAST) {
		size_t n = GXZ_H2_SIZE;
		n += (size_t)GXZ_D5_SIZE * GXZ_F_D5_WAYS;
		n += (size_t)GXZ_D6_SIZE * GXZ_F_D6_WAYS;
		n += (size_t)GXZ_D8_SIZE * GXZ_F_D8_WAYS;
		n += (size_t)GXZ_F_D12_SIZE * GXZ_F_D12_WAYS;
		n += ((size_t)1 << GXZ_F_B24_BITS) * GXZ_F_B24_WAYS;
		return n;
	} else {
		size_t n = GXZ_H2_SIZE + GXZ_H3_SIZE;
		n += (size_t)GXZ_D5_SIZE * GXZ_S_D5_WAYS;
		n += (size_t)GXZ_D6_SIZE * GXZ_S_D6_WAYS;
		n += (size_t)GXZ_D8_SIZE * GXZ_S_D8_WAYS;
		n += (size_t)GXZ_S_D10_SIZE * GXZ_S_D10_WAYS;
		n += (size_t)GXZ_S_D12_SIZE * GXZ_S_D12_WAYS;
		n += ((size_t)1 << GXZ_S_B20_BITS) * GXZ_S_B20_WAYS;
		return n;
	}
}

extern uint64_t
lzma_mf_gxz_memusage(lzma_match_finder mf_type)
{
	return (uint64_t)gxz_slab_u32_total(mf_type) * sizeof(uint32_t)
			+ sizeof(lzma_gxz_mf) + 128;
}

extern void
lzma_mf_gxz_free(lzma_mf *mf, const lzma_allocator *allocator)
{
	if (mf->gxz != NULL) {
		lzma_free(mf->gxz->raw_alloc, allocator);
		lzma_free(mf->gxz, allocator);
		mf->gxz = NULL;
	}
}

extern bool
lzma_mf_gxz_init(lzma_mf *mf, const lzma_allocator *allocator,
		lzma_match_finder mf_type, const void *shared_history)
{
	(void)shared_history;
	const size_t total_u32 = gxz_slab_u32_total(mf_type);

	if (mf->gxz != NULL && mf->gxz->mf_type != mf_type)
		lzma_mf_gxz_free(mf, allocator);

	if (mf->gxz == NULL) {
		lzma_gxz_mf *g = lzma_alloc(sizeof(lzma_gxz_mf), allocator);
		if (g == NULL)
			return true;

		const size_t alloc_bytes = total_u32 * sizeof(uint32_t) + 128;
		void *raw = lzma_alloc_zero(alloc_bytes, allocator);
		if (raw == NULL) {
			lzma_free(g, allocator);
			return true;
		}

		uintptr_t aligned = ((uintptr_t)raw + 127u) & ~(uintptr_t)127u;
		g->mf_type = mf_type;
		g->raw_alloc = raw;
		g->slab = (uint32_t *)aligned;
		g->slab_u32_count = total_u32;

		uint32_t *p = g->slab;
		g->h2 = p;
		p += GXZ_H2_SIZE;

		if (mf_type == LZMA_MF_GXZ_FAST) {
			g->h3 = NULL;
			g->d5 = p;
			p += (size_t)GXZ_D5_SIZE * GXZ_F_D5_WAYS;
			g->d6 = p;
			p += (size_t)GXZ_D6_SIZE * GXZ_F_D6_WAYS;
			g->d8 = p;
			p += (size_t)GXZ_D8_SIZE * GXZ_F_D8_WAYS;
			g->d10 = p;
			p += (size_t)GXZ_F_D12_SIZE * GXZ_F_D12_WAYS;
			g->d12 = NULL;
			g->b_min = p;
		} else {
			g->h3 = p;
			p += GXZ_H3_SIZE;
			g->d5 = p;
			p += (size_t)GXZ_D5_SIZE * GXZ_S_D5_WAYS;
			g->d6 = p;
			p += (size_t)GXZ_D6_SIZE * GXZ_S_D6_WAYS;
			g->d8 = p;
			p += (size_t)GXZ_D8_SIZE * GXZ_S_D8_WAYS;
			g->d10 = p;
			p += (size_t)GXZ_S_D10_SIZE * GXZ_S_D10_WAYS;
			g->d12 = p;
			p += (size_t)GXZ_S_D12_SIZE * GXZ_S_D12_WAYS;
			g->b_min = p;
		}

		mf->gxz = g;
	} else {
		memzero(mf->gxz->slab, total_u32 * sizeof(uint32_t));
	}

	mf->gxz->last_min_pos = 0;
	mf->gxz->ring_pos = 0;
	mf->gxz->ring_idx = 0;
	mf->gxz->ring_min_abs = 0;
	mf->gxz->ring_min_h = 0;
	memzero(mf->gxz->cached_min_slots, sizeof(mf->gxz->cached_min_slots));
	mf->gxz_rep0_hint = 0;
	return false;
}

static void
gxz_normalize(lzma_mf *mf)
{
	lzma_gxz_mf *g = mf->gxz;
	const uint32_t cur_pos = mf->read_pos + mf->offset;
	if (cur_pos <= mf->cyclic_size)
		return;
	const uint32_t sub = cur_pos - mf->cyclic_size;

	uint32_t *slab = g->slab;
	const size_t n = g->slab_u32_count;
	size_t i = 0;
#if defined(__ARM_NEON)
	const uint32x4_t vsub = vdupq_n_u32(sub);
	for (; i + 16 <= n; i += 16) {
		const uint32x4_t v0 = vld1q_u32(slab + i);
		const uint32x4_t v1 = vld1q_u32(slab + i + 4);
		const uint32x4_t v2 = vld1q_u32(slab + i + 8);
		const uint32x4_t v3 = vld1q_u32(slab + i + 12);
		vst1q_u32(slab + i,      vqsubq_u32(v0, vsub));
		vst1q_u32(slab + i + 4,  vqsubq_u32(v1, vsub));
		vst1q_u32(slab + i + 8,  vqsubq_u32(v2, vsub));
		vst1q_u32(slab + i + 12, vqsubq_u32(v3, vsub));
	}
#endif
	for (; i < n; ++i) {
		const uint32_t v = slab[i];
		slab[i] = v > sub ? (v - sub) : 0;
	}

	g->last_min_pos = 0;
	g->ring_pos = 0;
	mf->offset -= sub;
}

static lzma_always_inline uint32_t
gxz_h2_idx(uint32_t w4)
{
	return ((w4 & 0xFFu) ^ (((w4 >> 8) & 0xFFu) << 4)) & (GXZ_H2_SIZE - 1);
}

static lzma_always_inline uint32_t
gxz_h3_idx(uint32_t w4)
{
	return ((w4 & 0xFFFFFFu) * UINT32_C(0x9E3779B1)) >> (32 - GXZ_H3_BITS);
}

// Compute exact zero-collision 2-bit DNA radix keys (i5, i6, i8, i10, i12)
// for --small across cur[0..11]!
static lzma_always_inline void
gxz_calc_keys12_exact(const uint8_t *p, uint64_t u0, uint32_t w_hi, bool is_dna,
		uint32_t *i5, uint32_t *i6, uint32_t *i8,
		uint32_t *i10, uint32_t *i12)
{
	if (likely(is_dna)) {
		const uint32_t k8 = gxz_dna_pack8(u0);
		const uint32_t k4 = gxz_dna_pack4(w_hi);
		const uint32_t k12 = k8 | (k4 << 16); // exact 24-bit 12-mer!
		*i5  = k8 & (GXZ_D5_SIZE - 1);
		*i6  = k8 & (GXZ_D6_SIZE - 1);
		*i8  = k8;
		*i10 = k12 & (GXZ_S_D10_SIZE - 1);    // exact 20-bit 10-mer!
		*i12 = k12;                           // exact 24-bit 12-mer!
	} else {
		const uint32_t w4 = (uint32_t)u0;
		const uint64_t h8 = u0 * UINT64_C(0x9E3779B97F4A7C15);
		const uint64_t h10 = gxz_wymix(u0, (uint64_t)(w_hi & 0xFFFFu));
		const uint64_t h12 = gxz_wymix(u0 ^ UINT64_C(0x8EBC6AF09C88C6E3),
				(uint64_t)w_hi ^ UINT64_C(0x589965CC75374CC3));
		(void)p;
		*i5  = (w4 * UINT32_C(0x9E3779B1)) >> (32 - GXZ_D5_BITS);
		*i6  = (uint32_t)(((u0 & UINT64_C(0xFFFFFFFFFFFF))
				* UINT64_C(0x9E3779B97F4A7C15)) >> (64 - GXZ_D6_BITS));
		*i8  = (uint32_t)(h8 >> (64 - GXZ_D8_BITS));
		*i10 = (uint32_t)(h10 >> (64 - GXZ_S_D10_BITS));
		*i12 = (uint32_t)(h12 >> (64 - GXZ_S_D12_BITS));
	}
}

static lzma_always_inline void
gxz_calc_keys12_fast(const uint8_t *p, uint64_t u0, uint32_t w_hi, bool is_dna,
		uint32_t *i5, uint32_t *i6, uint32_t *i8, uint32_t *i12)
{
	(void)p;
	if (likely(is_dna)) {
		const uint32_t k8 = gxz_dna_pack8(u0);
		const uint32_t k4 = gxz_dna_pack4(w_hi);
		const uint32_t k12 = k8 | (k4 << 16);
		*i5  = k8 & (GXZ_D5_SIZE - 1);
		*i6  = k8 & (GXZ_D6_SIZE - 1);
		*i8  = k8;
		*i12 = (k12 * UINT32_C(0x9E3779B1)) >> (32 - GXZ_F_D12_BITS);
	} else {
		const uint32_t w4 = (uint32_t)u0;
		const uint64_t h8 = u0 * UINT64_C(0x9E3779B97F4A7C15);
		const uint64_t h12 = gxz_wymix(u0 ^ UINT64_C(0x8EBC6AF09C88C6E3),
				(uint64_t)w_hi ^ UINT64_C(0x589965CC75374CC3));
		*i5  = (w4 * UINT32_C(0x9E3779B1)) >> (32 - GXZ_D5_BITS);
		*i6  = (uint32_t)(((u0 & UINT64_C(0xFFFFFFFFFFFF))
				* UINT64_C(0x9E3779B97F4A7C15)) >> (64 - GXZ_D6_BITS));
		*i8  = (uint32_t)(h8 >> (64 - GXZ_D8_BITS));
		*i12 = (uint32_t)(h12 >> (64 - GXZ_F_D12_BITS));
	}
}

// ============================================================================
// LZMA_MF_GXZ_SMALL (Zero-collision exact 4^12/4^10 + haplotype-dedup b20)
// ============================================================================

static lzma_always_inline void
gxz_small_update_local(lzma_gxz_mf *g, const uint8_t *p, uint32_t pos,
		uint32_t avail)
{
	if (likely(avail >= 12)) {
		const uint64_t u0 = gxz_load64_at(p);
		const uint32_t w_hi = gxz_load32_at(p + 8);
		const bool is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
		uint32_t i5, i6, i8, i10, i12;
		gxz_calc_keys12_exact(p, u0, w_hi, is_dna, &i5, &i6, &i8, &i10, &i12);
		if (!is_dna) {
			const uint32_t w4 = (uint32_t)u0;
			g->h2[gxz_h2_idx(w4)] = pos;
			g->h3[gxz_h3_idx(w4)] = pos;
		}
		bucket_push4(g->d5 + (size_t)i5 * GXZ_S_D5_WAYS, pos);
		bucket_push4(g->d6 + (size_t)i6 * GXZ_S_D6_WAYS, pos);
		bucket_push4(g->d8 + (size_t)i8 * GXZ_S_D8_WAYS, pos);
		bucket_push4(g->d10 + (size_t)i10 * GXZ_S_D10_WAYS, pos);
		bucket_push4(g->d12 + (size_t)i12 * GXZ_S_D12_WAYS, pos);
	} else if (avail >= 4) {
		const uint32_t w4 = gxz_load32_at(p);
		g->h2[gxz_h2_idx(w4)] = pos;
		g->h3[gxz_h3_idx(w4)] = pos;
		bucket_push4(g->d5 + ((size_t)((w4 * UINT32_C(0x9E3779B1))
				>> (32 - GXZ_D5_BITS)) * GXZ_S_D5_WAYS), pos);
	}
}

extern uint32_t
lzma_mf_gxz_small_find(lzma_mf *mf, lzma_match *matches)
{
	if (unlikely(gxz_needs_norm(mf, 0)))
		gxz_normalize(mf);

	const uint32_t avail = mf_avail(mf);
	const uint32_t len_limit = avail >= mf->nice_len ? mf->nice_len : avail;
	if (unlikely(len_limit < 4 || mf->action == LZMA_SYNC_FLUSH)) {
		++mf->read_pos;
		++mf->pending;
		return 0;
	}

	lzma_gxz_mf *const g = mf->gxz;
	const uint8_t *const cur = mf->buffer + mf->read_pos;
	const uint32_t pos = mf->read_pos + mf->offset;
	const uint32_t max_delta = my_min(mf->cyclic_size, mf->read_pos + 1);
	uint32_t count = 0;

	const uint32_t w4 = gxz_load32_at(cur);

	uint64_t u0 = 0;
	uint32_t w_hi = 0;
	uint32_t cur_m20_pos = 0;
	uint32_t *b20_ptr = NULL;
	bool is_dna = false;
	uint32_t i5 = 0, i6 = 0, i8 = 0, i10 = 0, i12 = 0;
	uint32_t *p12 = NULL;
	uint32_t *p10 = NULL;
	const bool have_12 = likely(avail >= 12);

	// Overlap b20 (64 MiB), exact d12 (256 MiB), and exact d10 (16 MiB)
	// cache prefetches in parallel before ALU work!
	if (likely(avail >= 20)) {
		u0 = gxz_load64_at(cur);
		const uint64_t u1 = gxz_load64_at(cur + 8);
		w_hi = (uint32_t)u1;
		uint64_t m20_h;
		gxz_calc_m20_rolling(g, cur, pos, u0, u1, &m20_h, &cur_m20_pos);
		if (cur_m20_pos != g->last_min_pos) {
			b20_ptr = g->b_min + ((size_t)(m20_h >> (64 - GXZ_S_B20_BITS))
					* GXZ_S_B20_WAYS);
			__builtin_prefetch(b20_ptr, 1, 1);
		}
	} else if (have_12) {
		u0 = gxz_load64_at(cur);
		w_hi = gxz_load32_at(cur + 8);
	} else if (avail >= 8) {
		u0 = gxz_load64_at(cur);
	}

	if (have_12) {
		is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
		gxz_calc_keys12_exact(cur, u0, w_hi, is_dna, &i5, &i6, &i8, &i10, &i12);
		p12 = g->d12 + (size_t)i12 * GXZ_S_D12_WAYS;
		p10 = g->d10 + (size_t)i10 * GXZ_S_D10_WAYS;
		__builtin_prefetch(p12, 1, 1);
		__builtin_prefetch(p10, 1, 2);
	}

	// 1. GDC2 co-linear 1-2 bp indel candidate probing around reps[0] (L1 hit).
	const uint32_t rep0 = mf->gxz_rep0_hint;
	if (rep0 >= 2) {
		static const int8_t indel_shifts[4] = { -1, +1, -2, +2 };
		for (int s = 0; s < 4; ++s) {
			const uint32_t d = (uint32_t)((int32_t)rep0 + indel_shifts[s]);
			const uint32_t delta = d + 1;
			if (delta >= 1 && delta < max_delta
					&& gxz_load32_at(cur - delta) == w4) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 4, len_limit);
				pareto_insert_match(matches, &count, len, d);
				if (len == len_limit) {
					if (have_12) {
						bucket_push4(p12, pos);
						bucket_push4(p10, pos);
						bucket_push4(g->d8 + (size_t)i8 * GXZ_S_D8_WAYS, pos);
						bucket_push4(g->d6 + (size_t)i6 * GXZ_S_D6_WAYS, pos);
						bucket_push4(g->d5 + (size_t)i5 * GXZ_S_D5_WAYS, pos);
					}
					++mf->read_pos;
					return count;
				}
			}
		}
	}

	// 2. Long-scale (w=5, k=16) 20-bp minimizer with haplotype-dedup insertion.
	if (likely(avail >= 20)) {
		if (b20_ptr != NULL) {
			memcpy(g->cached_min_slots, b20_ptr,
					8 * sizeof(uint32_t));
			g->last_min_pos = cur_m20_pos;
		}

		bool hap0_match = false;
		for (uint32_t i = 0; i < GXZ_S_B20_WAYS; ++i) {
			const uint32_t slot = g->cached_min_slots[i];
			if (slot == 0)
				break;
			if (cur_m20_pos <= slot)
				continue;
			const uint32_t delta = cur_m20_pos - slot;
			if (delta >= max_delta)
				continue;

			const uint8_t *const pb = cur - delta;
			const uint32_t best_so_far
					= count ? matches[count - 1].len : 7;
			if (gxz_load64_at(pb) == u0
					&& (best_so_far < 8
						|| pb[best_so_far]
							== cur[best_so_far])) {
				const uint32_t len = lzma_memcmplen(
						pb, cur, 8, len_limit);
				if (i == 0 && len >= 24)
					hap0_match = true;
				pareto_insert_match(matches, &count,
						len, delta - 1);
				if (len == len_limit) {
					if (b20_ptr != NULL) {
						if (hap0_match)
							b20_ptr[0] = cur_m20_pos;
						else
							bucket_push8(b20_ptr, cur_m20_pos);
					}
					if (have_12) {
						p12[0] = pos;
						bucket_push4(p10, pos);
						bucket_push4(g->d8 + (size_t)i8 * GXZ_S_D8_WAYS, pos);
						bucket_push4(g->d6 + (size_t)i6 * GXZ_S_D6_WAYS, pos);
						bucket_push4(g->d5 + (size_t)i5 * GXZ_S_D5_WAYS, pos);
					}
					++mf->read_pos;
					return count;
				}
			}
		}

		if (b20_ptr != NULL) {
			if (hap0_match)
				b20_ptr[0] = cur_m20_pos;
			else
				bucket_push8(b20_ptr, cur_m20_pos);
		}
	}

	// 3. Zero-collision exact 2-bit DNA radix tables (d12, d10, d8, d6, d5) + h3/h2
	if (have_12) {
		// d12: 256 MiB exact 4^12 12-mer table across 64 MiB (~4 occurrences/64MiB!)
		uint32_t c12[4];
		memcpy(c12, p12, 4 * sizeof(uint32_t));
		bool hap12_0 = false;

		for (int i = 0; i < 4; ++i) {
			const uint32_t slot = c12[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta) {
				const uint8_t *const pb = cur - delta;
				if (gxz_load64_at(pb) == u0
						&& gxz_load32_at(pb + 8) == w_hi) {
					const uint32_t len = lzma_memcmplen(
							pb, cur, 12, len_limit);
					if (i == 0 && len >= 20)
						hap12_0 = true;
					if (len >= 13 || delta <= (UINT32_C(1) << 24)
							|| !is_dna
							|| gxz_has_snp_bridge(pb, cur, len, len_limit)) {
						pareto_insert_match(matches, &count,
								len, delta - 1);
						if (len == len_limit) {
							if (hap12_0)
								p12[0] = pos;
							else
								bucket_push4(p12, pos);
							bucket_push4(p10, pos);
							bucket_push4(g->d8 + (size_t)i8 * GXZ_S_D8_WAYS, pos);
							bucket_push4(g->d6 + (size_t)i6 * GXZ_S_D6_WAYS, pos);
							bucket_push4(g->d5 + (size_t)i5 * GXZ_S_D5_WAYS, pos);
							++mf->read_pos;
							return count;
						}
					}
				}
			}
		}
		if (hap12_0)
			p12[0] = pos;
		else
			bucket_push4(p12, pos);

		// d10: 16 MiB SLC-resident exact 4^10 10-mer table
		uint32_t c10[4];
		memcpy(c10, p10, 4 * sizeof(uint32_t));
		bucket_push4(p10, pos);
		const uint16_t tail10 = (uint16_t)w_hi;
		for (int i = 0; i < 4; ++i) {
			const uint32_t slot = c10[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta) {
				const uint8_t *const pb = cur - delta;
				if (gxz_load64_at(pb) == u0
						&& gxz_load16_at(pb + 8) == tail10) {
					const uint32_t len = lzma_memcmplen(
							pb, cur, 10, len_limit);
					const bool ok = !is_dna
							|| len >= 12
							|| (len == 11 && delta <= (UINT32_C(1) << 23))
							|| (len == 10 && delta <= (UINT32_C(1) << 20))
							|| gxz_has_snp_bridge(pb, cur, len, len_limit);
					if (ok)
						pareto_insert_match(matches, &count,
								len, delta - 1);
				}
			}
		}

		// d8: 1 MiB L2-resident 4-way exact 4^8 8-mer table
		uint32_t *const p8 = g->d8 + (size_t)i8 * GXZ_S_D8_WAYS;
		uint32_t c8[4];
		memcpy(c8, p8, 4 * sizeof(uint32_t));
		bucket_push4(p8, pos);
		for (int i = 0; i < 4; ++i) {
			const uint32_t slot = c8[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& gxz_load64_at(cur - delta) == u0) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 8, len_limit);
				const bool ok = !is_dna
						|| len >= 10
						|| (len == 9 && delta <= (UINT32_C(1) << 19))
						|| (len == 8 && delta <= (UINT32_C(1) << 16))
						|| (delta <= (UINT32_C(1) << 22)
							&& gxz_has_snp_bridge(cur - delta, cur, len, len_limit));
				if (ok)
					pareto_insert_match(matches, &count,
							len, delta - 1);
			}
		}

		// d6: 64 KiB L1d-resident 4-way exact 4^6 6-mer table
		uint32_t *const p6 = g->d6 + (size_t)i6 * GXZ_S_D6_WAYS;
		uint32_t c6[4];
		memcpy(c6, p6, 4 * sizeof(uint32_t));
		bucket_push4(p6, pos);
		const uint64_t w6 = u0 & UINT64_C(0xFFFFFFFFFFFF);
		for (int i = 0; i < 4; ++i) {
			const uint32_t slot = c6[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& (gxz_load64_at(cur - delta)
						& UINT64_C(0xFFFFFFFFFFFF)) == w6) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 6, len_limit);
				const bool ok = !is_dna
						? (len >= 7 || delta <= (UINT32_C(1) << 20))
						: (len >= 8
							|| (len == 7 && delta <= (UINT32_C(1) << 14))
							|| (len == 6 && delta <= (UINT32_C(1) << 12)));
				if (ok)
					pareto_insert_match(matches, &count,
							len, delta - 1);
			}
		}

		// d5: 16 KiB L1d-resident 4-way exact 4^5 5-mer / 4-B table
		uint32_t *const p5 = g->d5 + (size_t)i5 * GXZ_S_D5_WAYS;
		uint32_t c5[4];
		memcpy(c5, p5, 4 * sizeof(uint32_t));
		bucket_push4(p5, pos);
		for (int i = 0; i < 4; ++i) {
			const uint32_t slot = c5[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& gxz_load32_at(cur - delta) == w4) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 4, len_limit);
				const bool ok = !is_dna
						? (len >= 5 ? delta <= (UINT32_C(1) << 18)
							: delta <= (UINT32_C(1) << 15))
						: ((len >= 6 && delta <= 4096)
							|| (len == 5 && delta <= 1024)
							|| (len == 4 && delta <= 64));
				if (ok)
					pareto_insert_match(matches, &count,
							len, delta - 1);
			}
		}

		if (!is_dna) {
			const uint32_t idx3 = gxz_h3_idx(w4);
			const uint32_t s3 = g->h3[idx3];
			g->h3[idx3] = pos;
			if (s3 != 0) {
				const uint32_t d3 = pos - s3;
				if (d3 >= 1 && d3 < max_delta && d3 <= 1024
						&& (gxz_load32_at(cur - d3) & 0xFFFFFFu)
							== (w4 & 0xFFFFFFu)) {
					const uint32_t len = lzma_memcmplen(
							cur - d3, cur, 3, len_limit);
					pareto_insert_match(matches, &count,
							len, d3 - 1);
				}
			}

			const uint32_t idx2 = gxz_h2_idx(w4);
			const uint32_t s2 = g->h2[idx2];
			g->h2[idx2] = pos;
			if (s2 != 0) {
				const uint32_t d2 = pos - s2;
				if (d2 >= 1 && d2 < max_delta && d2 <= 128
						&& gxz_load16_at(cur - d2) == (uint16_t)w4) {
					const uint32_t len = lzma_memcmplen(
							cur - d2, cur, 2, len_limit);
					pareto_insert_match(matches, &count,
							len, d2 - 1);
				}
			}
		}
	} else {
		const uint32_t idx5 = (w4 * UINT32_C(0x9E3779B1)) >> (32 - GXZ_D5_BITS);
		uint32_t *const p5 = g->d5 + (size_t)idx5 * GXZ_S_D5_WAYS;
		const uint32_t s0 = p5[0];
		bucket_push4(p5, pos);
		if (s0 != 0) {
			const uint32_t d = pos - s0;
			if (d >= 1 && d < max_delta && d <= 4096
					&& gxz_load32_at(cur - d) == w4) {
				const uint32_t len = lzma_memcmplen(
						cur - d, cur, 4, len_limit);
				pareto_insert_match(matches, &count, len, d - 1);
			}
		}
	}

	++mf->read_pos;
	return count;
}

extern void
lzma_mf_gxz_small_skip(lzma_mf *mf, uint32_t amount)
{
	if (amount == 0)
		return;

	while (amount > 0) {
		const uint32_t step = amount > (UINT32_C(64) << 20)
				? (UINT32_C(64) << 20) : amount;

		if (unlikely(gxz_needs_norm(mf, step)))
			gxz_normalize(mf);

		const uint32_t avail_start = mf_avail(mf);
		if (unlikely(avail_start < 20 || mf->action == LZMA_SYNC_FLUSH)) {
			for (uint32_t k = 0; k < step; ++k) {
				const uint32_t av = mf_avail(mf);
				if (av < 4 || mf->action == LZMA_SYNC_FLUSH) {
					++mf->read_pos;
					++mf->pending;
				} else {
					gxz_small_update_local(mf->gxz,
							mf->buffer + mf->read_pos,
							mf->read_pos + mf->offset, av);
					++mf->read_pos;
				}
			}
			mf->gxz->last_min_pos = 0;
			mf->gxz->ring_pos = 0;
			amount -= step;
			continue;
		}

		lzma_gxz_mf *const g = mf->gxz;
		const uint32_t safe_end = avail_start >= step + 20
				? step : (avail_start - 19);
		const uint8_t *const base_ptr = mf->buffer + mf->read_pos;
		const uint32_t base_pos = mf->read_pos + mf->offset;

		gxz_small_update_local(g, base_ptr, base_pos, avail_start);
		if (step >= 2 && avail_start - (step - 1) >= 4)
			gxz_small_update_local(g, base_ptr + step - 1,
					base_pos + step - 1, avail_start - (step - 1));

		// Stride-2 exact d12/d10/d8 updates so even unaligned skipped anchors stay indexed
		for (uint32_t k = 2; k + 12 <= step && avail_start - k >= 12; k += 2) {
			const uint8_t *const p = base_ptr + k;
			const uint64_t u0 = gxz_load64_at(p);
			const uint32_t w_hi = gxz_load32_at(p + 8);
			const bool is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
			uint32_t i5, i6, i8, i10, i12;
			gxz_calc_keys12_exact(p, u0, w_hi, is_dna, &i5, &i6, &i8, &i10, &i12);
			bucket_push4(g->d10 + (size_t)i10 * GXZ_S_D10_WAYS, base_pos + k);
			bucket_push4(g->d12 + (size_t)i12 * GXZ_S_D12_WAYS, base_pos + k);
			if ((k & 2u) == 0)
				bucket_push4(g->d8 + (size_t)i8 * GXZ_S_D8_WAYS, base_pos + k);
		}

		// Exact streaming (w=5, k=16) minimizer over [0 .. safe_end - 1]
		if (safe_end > 0) {
			uint64_t ring16[5];
			for (uint32_t j = 0; j < 5; ++j)
				ring16[j] = gxz_hash16_pair(
						gxz_load64_at(base_ptr + j),
						gxz_load64_at(base_ptr + j + 8));

			uint64_t min20_h = ring16[0];
			uint32_t min20_abs = base_pos;
			for (uint32_t j = 1; j < 5; ++j) {
				if (ring16[j] < min20_h) {
					min20_h = ring16[j];
					min20_abs = base_pos + j;
				}
			}
			bucket_push8(g->b_min + ((size_t)(min20_h >> (64 - GXZ_S_B20_BITS))
					* GXZ_S_B20_WAYS), min20_abs);

			for (uint32_t k = 1; k < safe_end; ++k) {
				const uint32_t p_cur = base_pos + k;
				const uint8_t *const p16 = base_ptr + k + 4;
				const uint64_t h16_new = gxz_hash16_pair(
						gxz_load64_at(p16),
						gxz_load64_at(p16 + 8));
				ring16[(k + 4) % 5] = h16_new;

				if (min20_abs >= p_cur) {
					if (unlikely(h16_new < min20_h)) {
						min20_h = h16_new;
						min20_abs = p_cur + 4;
						bucket_push8(g->b_min + ((size_t)(min20_h
								>> (64 - GXZ_S_B20_BITS))
								* GXZ_S_B20_WAYS), min20_abs);
					}
				} else {
					min20_h = UINT64_MAX;
					for (uint32_t j = 0; j < 5; ++j) {
						const uint64_t hj = ring16[(k + j) % 5];
						if (hj < min20_h) {
							min20_h = hj;
							min20_abs = p_cur + j;
						}
					}
					bucket_push8(g->b_min + ((size_t)(min20_h
							>> (64 - GXZ_S_B20_BITS))
							* GXZ_S_B20_WAYS), min20_abs);
				}
			}
		}

		for (uint32_t k = safe_end; k < step; ++k) {
			if (avail_start - k < 4)
				++mf->pending;
		}

		mf->read_pos += step;
		g->last_min_pos = 0;
		g->ring_pos = 0;
		amount -= step;
	}
}

// ============================================================================
// LZMA_MF_GXZ_FAST (Throughput-champion L1/L2 2-bit DNA + hap-dedup m24)
// ============================================================================

static lzma_always_inline void
gxz_fast_update_local(lzma_gxz_mf *g, const uint8_t *p, uint32_t pos,
		uint32_t avail)
{
	if (likely(avail >= 12)) {
		const uint64_t u0 = gxz_load64_at(p);
		const uint32_t w_hi = gxz_load32_at(p + 8);
		const bool is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
		uint32_t i5, i6, i8, i12;
		gxz_calc_keys12_fast(p, u0, w_hi, is_dna, &i5, &i6, &i8, &i12);
		if (!is_dna)
			g->h2[gxz_h2_idx((uint32_t)u0)] = pos;
		bucket_push2(g->d5 + (size_t)i5 * GXZ_F_D5_WAYS, pos);
		bucket_push2(g->d6 + (size_t)i6 * GXZ_F_D6_WAYS, pos);
		bucket_push2(g->d8 + (size_t)i8 * GXZ_F_D8_WAYS, pos);
		bucket_push2(g->d10 + (size_t)i12 * GXZ_F_D12_WAYS, pos);
	} else if (avail >= 4) {
		const uint32_t w4 = gxz_load32_at(p);
		g->h2[gxz_h2_idx(w4)] = pos;
		bucket_push2(g->d5 + ((size_t)((w4 * UINT32_C(0x9E3779B1))
				>> (32 - GXZ_D5_BITS)) * GXZ_F_D5_WAYS), pos);
	}
}

extern uint32_t
lzma_mf_gxz_fast_find(lzma_mf *mf, lzma_match *matches)
{
	if (unlikely(gxz_needs_norm(mf, 0)))
		gxz_normalize(mf);

	const uint32_t avail = mf_avail(mf);
	const uint32_t len_limit = avail >= mf->nice_len ? mf->nice_len : avail;
	if (unlikely(len_limit < 4 || mf->action == LZMA_SYNC_FLUSH)) {
		++mf->read_pos;
		++mf->pending;
		return 0;
	}

	lzma_gxz_mf *const g = mf->gxz;
	const uint8_t *const cur = mf->buffer + mf->read_pos;
	const uint32_t pos = mf->read_pos + mf->offset;
	const uint32_t max_delta = my_min(mf->cyclic_size, mf->read_pos + 1);
	uint32_t count = 0;

	const uint32_t w4 = gxz_load32_at(cur);

	uint64_t u0 = 0;
	uint32_t w_hi = 0;
	uint32_t cur_m24_pos = 0;
	uint32_t *b24_ptr = NULL;
	bool is_dna = false;
	uint32_t i5 = 0, i6 = 0, i8 = 0, i12 = 0;
	uint32_t *p12 = NULL;
	const bool have_12 = likely(avail >= 12);

	if (likely(avail >= 24)) {
		u0 = gxz_load64_at(cur);
		const uint64_t u1 = gxz_load64_at(cur + 8);
		const uint64_t u2 = gxz_load64_at(cur + 16);
		w_hi = (uint32_t)u1;

		uint64_t m24_h;
		gxz_calc_m24_rolling(g, cur, pos, u0, u1, u2,
				&m24_h, &cur_m24_pos);
		if (cur_m24_pos != g->last_min_pos) {
			b24_ptr = g->b_min + ((size_t)(m24_h >> (64 - GXZ_F_B24_BITS))
					* GXZ_F_B24_WAYS);
			__builtin_prefetch(b24_ptr, 1, 1);
		}
	} else if (have_12) {
		u0 = gxz_load64_at(cur);
		w_hi = gxz_load32_at(cur + 8);
	} else if (avail >= 8) {
		u0 = gxz_load64_at(cur);
	}

	if (have_12) {
		is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
		gxz_calc_keys12_fast(cur, u0, w_hi, is_dna, &i5, &i6, &i8, &i12);
		p12 = g->d10 + (size_t)i12 * GXZ_F_D12_WAYS;
		__builtin_prefetch(p12, 1, 2);
	}

	// 1. GDC2 co-linear +/-1 indel check in L1 cache
	const uint32_t rep0 = mf->gxz_rep0_hint;
	if (rep0 >= 2) {
		static const int8_t shifts[2] = { -1, +1 };
		for (int s = 0; s < 2; ++s) {
			const uint32_t d = (uint32_t)((int32_t)rep0 + shifts[s]);
			const uint32_t delta = d + 1;
			if (delta >= 1 && delta < max_delta
					&& gxz_load32_at(cur - delta) == w4) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 4, len_limit);
				pareto_insert_match(matches, &count, len, d);
				if (len == len_limit) {
					if (have_12) {
						bucket_push2(g->d5 + (size_t)i5 * GXZ_F_D5_WAYS, pos);
						bucket_push2(g->d6 + (size_t)i6 * GXZ_F_D6_WAYS, pos);
						bucket_push2(g->d8 + (size_t)i8 * GXZ_F_D8_WAYS, pos);
						bucket_push2(p12, pos);
					}
					++mf->read_pos;
					return count;
				}
			}
		}
	}

	// 2. Long-scale (w=9, k=16) minimizer with haplotype-deduplicating update
	if (likely(avail >= 24)) {
		if (b24_ptr != NULL) {
			memcpy(g->cached_min_slots, b24_ptr,
					4 * sizeof(uint32_t));
			g->last_min_pos = cur_m24_pos;
		}

		bool hap0_match = false;
		for (uint32_t i = 0; i < GXZ_F_B24_WAYS; ++i) {
			const uint32_t slot = g->cached_min_slots[i];
			if (slot == 0)
				break;
			if (cur_m24_pos <= slot)
				continue;
			const uint32_t delta = cur_m24_pos - slot;
			if (delta >= max_delta)
				continue;

			const uint8_t *const pb = cur - delta;
			if (gxz_load64_at(pb) == u0) {
				const uint32_t len = lzma_memcmplen(
						pb, cur, 8, len_limit);
				if (i == 0 && len >= 24)
					hap0_match = true;
				pareto_insert_match(matches, &count,
						len, delta - 1);
				if (len >= 26 || len == len_limit) {
					if (b24_ptr != NULL) {
						if (hap0_match)
							b24_ptr[0] = cur_m24_pos;
						else
							bucket_push4(b24_ptr, cur_m24_pos);
					}
					if (have_12) {
						p12[0] = pos;
						bucket_push2(g->d8 + (size_t)i8 * GXZ_F_D8_WAYS, pos);
						bucket_push2(g->d6 + (size_t)i6 * GXZ_F_D6_WAYS, pos);
						bucket_push2(g->d5 + (size_t)i5 * GXZ_F_D5_WAYS, pos);
					}
					++mf->read_pos;
					return count;
				}
			}
		}

		if (b24_ptr != NULL) {
			if (hap0_match)
				b24_ptr[0] = cur_m24_pos;
			else
				bucket_push4(b24_ptr, cur_m24_pos);
		}
	}

	// 3. 100% L1/L2-resident 2-bit DNA / ASCII tables (d12=4MB, d8=512KB, d6=32KB, d5=8KB)
	if (have_12) {
		const uint32_t s12_0 = p12[0];
		const uint32_t s12_1 = p12[1];
		const uint32_t c12[2] = { s12_0, s12_1 };
		bool hap12_0 = false;

		for (int i = 0; i < 2; ++i) {
			const uint32_t slot = c12[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta) {
				const uint8_t *const pb = cur - delta;
				if (gxz_load64_at(pb) == u0
						&& gxz_load32_at(pb + 8) == w_hi) {
					const uint32_t len = lzma_memcmplen(
							pb, cur, 12, len_limit);
					if (i == 0 && len >= 20)
						hap12_0 = true;
					if (len >= 14 || delta <= (UINT32_C(1) << 22)
							|| !is_dna
							|| gxz_has_snp_bridge(pb, cur, len, len_limit)) {
						pareto_insert_match(matches, &count,
								len, delta - 1);
						if (len >= 22 || len == len_limit) {
							if (hap12_0)
								p12[0] = pos;
							else
								bucket_push2(p12, pos);
							bucket_push2(g->d8 + (size_t)i8 * GXZ_F_D8_WAYS, pos);
							bucket_push2(g->d6 + (size_t)i6 * GXZ_F_D6_WAYS, pos);
							bucket_push2(g->d5 + (size_t)i5 * GXZ_F_D5_WAYS, pos);
							++mf->read_pos;
							return count;
						}
					}
				}
			}
		}
		if (hap12_0)
			p12[0] = pos;
		else
			bucket_push2(p12, pos);

		uint32_t *const p8 = g->d8 + (size_t)i8 * GXZ_F_D8_WAYS;
		const uint32_t s8_0 = p8[0];
		const uint32_t s8_1 = p8[1];
		bucket_push2(p8, pos);
		const uint32_t c8[2] = { s8_0, s8_1 };
		for (int i = 0; i < 2; ++i) {
			const uint32_t slot = c8[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& gxz_load64_at(cur - delta) == u0) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 8, len_limit);
				if (!is_dna || len >= 10
						|| (len == 9 && delta <= (UINT32_C(1) << 18))
						|| (len == 8 && delta <= (UINT32_C(1) << 15))) {
					pareto_insert_match(matches, &count,
							len, delta - 1);
					if (len >= 16) {
						bucket_push2(g->d6 + (size_t)i6 * GXZ_F_D6_WAYS, pos);
						bucket_push2(g->d5 + (size_t)i5 * GXZ_F_D5_WAYS, pos);
						++mf->read_pos;
						return count;
					}
				}
			}
		}

		uint32_t *const p6 = g->d6 + (size_t)i6 * GXZ_F_D6_WAYS;
		const uint32_t s6_0 = p6[0];
		const uint32_t s6_1 = p6[1];
		bucket_push2(p6, pos);
		const uint64_t w6 = u0 & UINT64_C(0xFFFFFFFFFFFF);
		const uint32_t c6[2] = { s6_0, s6_1 };
		for (int i = 0; i < 2; ++i) {
			const uint32_t slot = c6[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& (gxz_load64_at(cur - delta)
						& UINT64_C(0xFFFFFFFFFFFF)) == w6) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 6, len_limit);
				if (!is_dna
						? (len >= 7 || delta <= (UINT32_C(1) << 19))
						: (len >= 8
							|| (len == 7 && delta <= (UINT32_C(1) << 13))
							|| (len == 6 && delta <= (UINT32_C(1) << 11))))
					pareto_insert_match(matches, &count,
							len, delta - 1);
			}
		}

		uint32_t *const p5 = g->d5 + (size_t)i5 * GXZ_F_D5_WAYS;
		const uint32_t s5_0 = p5[0];
		const uint32_t s5_1 = p5[1];
		bucket_push2(p5, pos);
		const uint32_t c5[2] = { s5_0, s5_1 };
		for (int i = 0; i < 2; ++i) {
			const uint32_t slot = c5[i];
			if (slot == 0)
				break;
			const uint32_t delta = pos - slot;
			if (delta >= 1 && delta < max_delta
					&& gxz_load32_at(cur - delta) == w4) {
				const uint32_t len = lzma_memcmplen(
						cur - delta, cur, 4, len_limit);
				const bool ok = !is_dna
						? (delta <= (UINT32_C(1) << 15))
						: ((len >= 5 && delta <= 512)
							|| (len == 4 && delta <= 32));
				if (ok)
					pareto_insert_match(matches, &count,
							len, delta - 1);
			}
		}

		if (!is_dna) {
			const uint32_t idx2 = gxz_h2_idx(w4);
			const uint32_t s2 = g->h2[idx2];
			g->h2[idx2] = pos;
			if (s2 != 0) {
				const uint32_t d2 = pos - s2;
				if (d2 >= 1 && d2 < max_delta && d2 <= 128
						&& gxz_load16_at(cur - d2) == (uint16_t)w4) {
					const uint32_t len = lzma_memcmplen(
							cur - d2, cur, 2, len_limit);
					pareto_insert_match(matches, &count,
							len, d2 - 1);
				}
			}
		}
	}

	++mf->read_pos;
	return count;
}

extern void
lzma_mf_gxz_fast_skip(lzma_mf *mf, uint32_t amount)
{
	if (amount == 0)
		return;

	lzma_gxz_mf *const g = mf->gxz;

	// O(1) single-byte skip fast path preserving rolling minimizer ring!
	if (amount == 1 && likely(mf_avail(mf) >= 24 && mf->action != LZMA_SYNC_FLUSH
			&& !gxz_needs_norm(mf, 1))) {
		const uint8_t *const cur = mf->buffer + mf->read_pos;
		const uint32_t pos = mf->read_pos + mf->offset;
		const uint64_t u0 = gxz_load64_at(cur);
		const uint64_t u1 = gxz_load64_at(cur + 8);
		const uint64_t u2 = gxz_load64_at(cur + 16);
		uint64_t m24_h;
		uint32_t cur_m24_pos;
		gxz_calc_m24_rolling(g, cur, pos, u0, u1, u2, &m24_h, &cur_m24_pos);
		if (cur_m24_pos != g->last_min_pos) {
			uint32_t *const b24_ptr = g->b_min
					+ ((size_t)(m24_h >> (64 - GXZ_F_B24_BITS))
						* GXZ_F_B24_WAYS);
			memcpy(g->cached_min_slots, b24_ptr, 4 * sizeof(uint32_t));
			bucket_push4(b24_ptr, cur_m24_pos);
			g->last_min_pos = cur_m24_pos;
		}
		gxz_fast_update_local(g, cur, pos, 24);
		++mf->read_pos;
		return;
	}

	while (amount > 0) {
		const uint32_t step = amount > (UINT32_C(64) << 20)
				? (UINT32_C(64) << 20) : amount;

		if (unlikely(gxz_needs_norm(mf, step)))
			gxz_normalize(mf);

		const uint32_t avail_start = mf_avail(mf);
		if (unlikely(avail_start < 24 || mf->action == LZMA_SYNC_FLUSH)) {
			for (uint32_t k = 0; k < step; ++k) {
				const uint32_t av = mf_avail(mf);
				if (av < 4 || mf->action == LZMA_SYNC_FLUSH) {
					++mf->read_pos;
					++mf->pending;
				} else {
					gxz_fast_update_local(g,
							mf->buffer + mf->read_pos,
							mf->read_pos + mf->offset, av);
					++mf->read_pos;
				}
			}
			g->last_min_pos = 0;
			g->ring_pos = 0;
			amount -= step;
			continue;
		}

		const uint32_t safe_end = avail_start >= step + 24
				? step : (avail_start - 23);
		const uint8_t *const base_ptr = mf->buffer + mf->read_pos;
		const uint32_t base_pos = mf->read_pos + mf->offset;

		gxz_fast_update_local(g, base_ptr, base_pos, avail_start);
		if (step >= 8 && avail_start - (step - 1) >= 12)
			gxz_fast_update_local(g, base_ptr + step - 1,
					base_pos + step - 1, avail_start - (step - 1));

		for (uint32_t k = 0; k < safe_end; k += 12) {
			const uint8_t *const p = base_ptr + k;
			const uint64_t u0 = gxz_load64_at(p);
			const uint64_t u1 = gxz_load64_at(p + 8);
			const uint64_t u2 = gxz_load64_at(p + 16);

			uint64_t m24_h;
			uint32_t m24_j;
			gxz_calc_m24_cold(p, u0, u1, u2, &m24_h, &m24_j);
			bucket_push4(g->b_min + ((size_t)(m24_h >> (64 - GXZ_F_B24_BITS))
					* GXZ_F_B24_WAYS), base_pos + k + m24_j);

			if (k > 0) {
				const uint32_t w_hi = (uint32_t)u1;
				const bool is_dna = gxz_is_acgt8(u0) && gxz_is_acgt4(w_hi);
				uint32_t i5, i6, i8, i12;
				gxz_calc_keys12_fast(p, u0, w_hi, is_dna, &i5, &i6, &i8, &i12);
				bucket_push2(g->d10 + (size_t)i12 * GXZ_F_D12_WAYS, base_pos + k);
			}
		}

		for (uint32_t k = safe_end; k < step; ++k) {
			if (avail_start - k < 4)
				++mf->pending;
		}

		mf->read_pos += step;
		g->last_min_pos = 0;
		g->ring_pos = 0;
		amount -= step;
	}
}

extern void
lzma_mf_gxz_skip_matched(lzma_mf *mf, uint32_t amount, uint32_t match_dist)
{
	if (amount == 0)
		return;

	if (mf->gxz == NULL) {
		mf_skip(mf, amount);
		return;
	}

	lzma_gxz_mf *const g = mf->gxz;
	const bool is_fast = (g->mf_type == LZMA_MF_GXZ_FAST);
	// Refresh donors older than 16 MiB in --fast (32 MiB in --small) so long
	// multi-GB clonal chains (>100 sliding windows) never age out without a
	// fresh indexed representative in the 64 MiB window.
	const uint32_t dist_thresh = is_fast
			? (mf->cyclic_size >> 2)          // 16 MiB in --fast
			: (mf->cyclic_size >> 1);         // 32 MiB in --small
	const uint32_t min_amount = is_fast ? 12u : 16u;

	if (match_dist >= dist_thresh
			|| amount < min_amount
			|| mf->action == LZMA_SYNC_FLUSH
			|| mf_avail(mf) < amount + 24) {
		mf_skip(mf, amount);
		return;
	}

	if (unlikely(gxz_needs_norm(mf, amount)))
		gxz_normalize(mf);

	const uint8_t *const base_ptr = mf->buffer + mf->read_pos;
	const uint32_t base_pos = mf->read_pos + mf->offset;
	const uint32_t avail_start = mf_avail(mf);

	if (!is_fast) {
		gxz_small_update_local(g, base_ptr, base_pos, avail_start);
		gxz_small_update_local(g, base_ptr + amount - 1,
				base_pos + amount - 1, avail_start - (amount - 1));

		for (uint32_t k = 32; k + 20 <= amount; k += 64) {
			const uint8_t *const p = base_ptr + k;
			uint64_t m20_h;
			uint32_t m20_j;
			gxz_calc_m20_cold(p, &m20_h, &m20_j);
			bucket_push8(g->b_min + ((size_t)(m20_h >> (64 - GXZ_S_B20_BITS))
					* GXZ_S_B20_WAYS), base_pos + k + m20_j);
		}
	} else {
		gxz_fast_update_local(g, base_ptr, base_pos, avail_start);
		gxz_fast_update_local(g, base_ptr + amount - 1,
				base_pos + amount - 1, avail_start - (amount - 1));
		for (uint32_t k = 32; k + 24 <= amount; k += 64) {
			const uint8_t *const p = base_ptr + k;
			uint64_t m24_h;
			uint32_t m24_j;
			gxz_calc_m24_cold(p, gxz_load64_at(p), gxz_load64_at(p + 8),
					gxz_load64_at(p + 16), &m24_h, &m24_j);
			bucket_push4(g->b_min + ((size_t)(m24_h >> (64 - GXZ_F_B24_BITS))
					* GXZ_F_B24_WAYS), base_pos + k + m24_j);
		}
	}

	mf->read_pos += amount;
	mf->read_ahead += amount;
	g->last_min_pos = 0;
	g->ring_pos = 0;
}
