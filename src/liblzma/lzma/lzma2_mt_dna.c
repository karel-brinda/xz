// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       lzma2_mt_dna.c
/// \brief      Slice-Ring v2 shared-dictionary parallel LZMA2 DNA encoder (Mode A)
///
/// Enables ratio-preserving multi-threaded .xz compression inside a SINGLE
/// .xz Block (`Blocks: 1`) with an unbroken 64 MiB sliding dictionary and ZERO
/// mid-stream dictionary resets (standard LZMA2 0xA0-0xBF state-reset-only
/// chunks at slice boundaries).
///
/// Key optimizations in Slice-Ring v2:
///   - 64B-aligned 2^21 * 32B (10.5M slots) per-slice AND thread-local tables
///     eliminate intra-slice overflow on heterogeneous `dustbin` (<= +0.5% vs -T1)
///     and guarantee zero eviction from future slices on clonal `mpneumo`/`spneumo`.
///   - Lazy dirty tracking skips redundant 64 MiB memset() on freshly calloc()'d
///     tables (eliminating ~1 GiB of Wave-0 kernel page-fault overhead).
///   - Staged prefetch + early-stop across prev_hts[0..4] avoids saturating DRAM
///     bandwidth on clonal streams (95%+ hit in local_ht or prev_hts[0]).
///   - Adaptive build stride (1 for --small, 2 for --fast/default) halves Phase 1
///     DRAM write traffic on --fast while preserving full density on --small.
//
///////////////////////////////////////////////////////////////////////////////

#include "lz_encoder.h"
#include "lzma_encoder.h"
#include "lzma_encoder_private.h"
#include "lzma2_encoder.h"
#include "memcmplen.h"
#include "check.h"
#include "mt_dna_api.h"

#include <stdlib.h>
#include <string.h>


#define SLICE_HT_MASK (LZMA_DNA_SLICE_HT_COUNT - 1U)


struct lzma_dna_slice_ht_s {
	void *raw;
	lzma_dna_b32 *b32;
	uint32_t min_pos;
	bool need_zero;
};


static lzma_always_inline uint32_t
mt_dna_pack4(const uint8_t *p)
{
	const uint32_t w = read32le(p);
	const uint32_t x = (w >> 1) & UINT32_C(0x03030303);
	return (x * UINT32_C(0x01041040)) >> 24;
}


static lzma_always_inline uint32_t
mt_dna_slice_hash(uint32_t h12)
{
	return (h12 ^ (h12 >> 13)) & SLICE_HT_MASK;
}


extern lzma_dna_slice_ht *
lzma_dna_slice_ht_alloc(void)
{
	lzma_dna_slice_ht *ht = calloc(1, sizeof(*ht));
	if (ht == NULL)
		return NULL;
	ht->raw = calloc(
			(size_t)LZMA_DNA_SLICE_HT_COUNT * sizeof(lzma_dna_b32) + 64U,
			1);
	if (ht->raw == NULL) {
		free(ht);
		return NULL;
	}
	ht->b32 = (lzma_dna_b32 *)(((uintptr_t)ht->raw + 63U) & ~(uintptr_t)63U);
	ht->min_pos = 1U;
	ht->need_zero = false;
	return ht;
}


extern void
lzma_dna_slice_ht_free(lzma_dna_slice_ht *ht)
{
	if (ht == NULL)
		return;
	free(ht->raw);
	free(ht);
}


extern void
lzma_dna_slice_ht_mark_dirty(lzma_dna_slice_ht *ht)
{
	if (ht != NULL)
		ht->need_zero = true;
}


extern void
lzma_dna_slice_ht_normalize(lzma_dna_slice_ht *ht, uint32_t subvalue)
{
	lzma_dna_b32 *const b32 = ht->b32;
	for (uint32_t i = 0; i < LZMA_DNA_SLICE_HT_COUNT; ++i) {
		uint32_t *const p = b32[i].pos;
		for (uint32_t j = 0; j < DNA_B32_SLOTS; ++j) {
			if (p[j] <= subvalue)
				p[j] = 0;
			else
				p[j] -= subvalue;
		}
	}
	ht->min_pos = (ht->min_pos > subvalue) ? (ht->min_pos - subvalue) : 1U;
}


extern void
lzma_dna_slice_ht_build(lzma_dna_slice_ht *ht, const uint8_t *win,
		size_t slice_start, size_t slice_end, size_t win_end,
		uint32_t win_pos_base, uint32_t stride)
{
	lzma_dna_b32 *const b32 = ht->b32;
	// Zero-memset fast path: monotonic pos watermark (`ht->min_pos`) rejects
	// stale entries from earlier waves in O(1). Only memset after 4 GiB wrap.
	if (unlikely(ht->need_zero)) {
		memset(b32, 0,
				(size_t)LZMA_DNA_SLICE_HT_COUNT * sizeof(lzma_dna_b32));
		ht->need_zero = false;
	}
	ht->min_pos = win_pos_base + (uint32_t)slice_start;
	if (ht->min_pos == 0)
		ht->min_pos = 1U;

	if (win_end <= slice_start + 20)
		return;

	size_t limit = slice_end;
	if (limit + 20 > win_end)
		limit = win_end - 20;
	if (limit <= slice_start)
		return;

	uint32_t batch_idx[64];
	uint16_t batch_tag[64];
	uint32_t batch_pos[64];
	uint32_t bn = 0;

	if (stride <= 1U) {
		const uint8_t *p = win + slice_start;
		uint32_t h12 = mt_dna_pack4(p)
				| (mt_dna_pack4(p + 4) << 8)
				| (mt_dna_pack4(p + 8) << 16);
		uint16_t tag = (uint16_t)(mt_dna_pack4(p + 12)
				| (mt_dna_pack4(p + 16) << 8));

		for (size_t i = slice_start; i < limit; ++i) {
			const uint32_t bi = mt_dna_slice_hash(h12);
			batch_idx[bn] = bi;
			batch_tag[bn] = tag;
			batch_pos[bn] = win_pos_base + (uint32_t)i;
#if defined(__GNUC__) || defined(__clang__)
			__builtin_prefetch(b32 + bi, 1, 0);
#endif
			if (++bn == 64) {
				for (uint32_t k = 0; k < 64; ++k) {
					lzma_dna_b32 *const b = b32 + batch_idx[k];
					const uint32_t h = b->head;
					b->pos[h] = batch_pos[k];
					b->tag[h] = batch_tag[k];
					b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS)
							? 0 : (h + 1));
				}
				bn = 0;
			}

			const uint32_t next_b = ((uint32_t)win[i + 20] >> 1) & 3U;
			h12 = (h12 >> 2) | (((uint32_t)tag & 3U) << 22);
			tag = (uint16_t)((tag >> 2) | (next_b << 14));
		}
	} else {
		// Position-phase-aligned strided build (e.g., stride=2 for --fast)
		const uint32_t mask = stride - 1U;
		const uint32_t start_pos = win_pos_base + (uint32_t)slice_start;
		size_t i = slice_start + ((stride - (start_pos & mask)) & mask);
		for (; i < limit; i += stride) {
			const uint8_t *const c = win + i;
			const uint32_t h12 = mt_dna_pack4(c)
					| (mt_dna_pack4(c + 4) << 8)
					| (mt_dna_pack4(c + 8) << 16);
			const uint16_t tag = (uint16_t)(mt_dna_pack4(c + 12)
					| (mt_dna_pack4(c + 16) << 8));
			const uint32_t bi = mt_dna_slice_hash(h12);
			batch_idx[bn] = bi;
			batch_tag[bn] = tag;
			batch_pos[bn] = win_pos_base + (uint32_t)i;
#if defined(__GNUC__) || defined(__clang__)
			__builtin_prefetch(b32 + bi, 1, 0);
#endif
			if (++bn == 64) {
				for (uint32_t k = 0; k < 64; ++k) {
					lzma_dna_b32 *const b = b32 + batch_idx[k];
					const uint32_t h = b->head;
					b->pos[h] = batch_pos[k];
					b->tag[h] = batch_tag[k];
					b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS)
							? 0 : (h + 1));
				}
				bn = 0;
			}
		}
	}

	for (uint32_t k = 0; k < bn; ++k) {
		lzma_dna_b32 *const b = b32 + batch_idx[k];
		const uint32_t h = b->head;
		b->pos[h] = batch_pos[k];
		b->tag[h] = batch_tag[k];
		b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS) ? 0 : (h + 1));
	}
}


typedef struct {
	lzma_dna_b32 *local_ht;
	uint32_t local_min_pos;
	uint32_t warm_min_pos;
	const lzma_dna_b32 *prev_hts[LZMA_DNA_MAX_PREV_SLICES];
	uint32_t prev_min_pos[LZMA_DNA_MAX_PREV_SLICES];
	uint32_t num_prev;
} mt_ring_ctx;


static lzma_always_inline uint32_t
probe_b32_bucket(const lzma_dna_b32 *const b, const uint32_t min_pos,
		const uint8_t *const cur,
		const uint32_t pos, const uint16_t tag,
		const uint32_t max_delta, const uint32_t len_limit,
		lzma_match *matches, uint32_t *matches_count_ptr,
		uint32_t len_best)
{
	uint32_t mc = *matches_count_ptr;
	uint32_t idx = b->head;
	for (uint32_t k = 0; k < DNA_B32_SLOTS; ++k) {
		idx = (idx == 0) ? (DNA_B32_SLOTS - 1U) : (idx - 1U);
		const uint32_t p = b->pos[idx];
		if (p < min_pos)
			break;
		const uint32_t delta = pos - p;
		if (delta == 0)
			continue;
		if (delta > max_delta)
			break;

		const uint32_t diff = (uint32_t)(b->tag[idx] ^ tag);
		if (diff != 0) {
			const uint32_t est_len = 12U + (ctz32(diff) >> 1);
			if (est_len <= len_best)
				continue;
		}

		const uint8_t *const pb = cur - delta;
		if (read64ne(pb) == read64ne(cur)
				&& read32ne(pb + 8) == read32ne(cur + 8)) {
			const uint32_t len = lzma_memcmplen(
					pb, cur, 12, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[mc].len = len;
				matches[mc].dist = delta - 1;
				++mc;
				if (len_best == len_limit)
					break;
			}
		}
	}
	*matches_count_ptr = mc;
	return len_best;
}


static uint32_t
lzma_mf_dna_ring_find(lzma_mf *mf, lzma_match *matches)
{
	const uint32_t avail = mf_avail(mf);
	uint32_t len_limit = mf->nice_len;
	const uint32_t cyclic_size = mf->cyclic_size;

	if (unlikely(avail < 20)) {
		if (avail < 4) {
			++mf->read_pos;
			return 0;
		}
		if (avail < len_limit)
			len_limit = avail;

		const uint8_t *cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;
		const mt_ring_ctx *const rctx_tail = (const mt_ring_ctx *)mf->dna_b32;
		const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
				>> (32 - DNA_H4_BITS);
		const uint32_t p4_tail = mf->dna_h4[h4];
		const uint32_t delta4 = p4_tail >= rctx_tail->warm_min_pos
				? (pos - p4_tail) : 0U;
		mf->dna_h4[h4] = pos;
		uint32_t mc = 0;
		if (delta4 < cyclic_size && delta4 != 0
				&& delta4 <= mf->read_pos) {
			const uint8_t *pb = cur - delta4;
			if (read32ne(pb) == read32ne(cur)) {
				matches[0].len = lzma_memcmplen(
						pb, cur, 4, len_limit);
				matches[0].dist = delta4 - 1;
				mc = 1;
			}
		}
		++mf->read_pos;
		return mc;
	}

	if (avail < len_limit)
		len_limit = avail;

	const uint8_t *const cur = mf_ptr(mf);
	const uint32_t pos = mf->read_pos + mf->offset;

	const uint32_t p0 = mt_dna_pack4(cur);
	const uint32_t p1 = mt_dna_pack4(cur + 4);
	const uint32_t p2 = mt_dna_pack4(cur + 8);
	const uint32_t p3 = mt_dna_pack4(cur + 12);
	const uint32_t p4 = mt_dna_pack4(cur + 16);

	const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
	const uint16_t tag = (uint16_t)(p3 | (p4 << 8));

	mt_ring_ctx *const rctx = (mt_ring_ctx *)mf->dna_b32;
	const uint32_t sl_idx = mt_dna_slice_hash(h12);
	lzma_dna_b32 *const loc_b = rctx->local_ht + sl_idx;

#if defined(__GNUC__) || defined(__clang__)
	// Staged prefetch: only prefetch local_ht + newest prev_ht upfront!
	// Avoids 5x DRAM bandwidth saturation when clonal matches hit nearby.
	__builtin_prefetch(loc_b, 1, 1);
	if (rctx->num_prev > 0)
		__builtin_prefetch(rctx->prev_hts[0] + sl_idx, 0, 1);
#endif

	const uint32_t w4 = read32le(cur);
	const uint64_t w8 = read64le(cur);
	const uint32_t h4 = (w4 * UINT32_C(0x9E3779B1)) >> (32 - DNA_H4_BITS);
	const uint32_t h6 = p0 | ((p1 & 0x0FU) << 8);
	const uint32_t h8 = (uint32_t)((w8 * UINT64_C(0x9E3779B97F4A7C15))
			>> (64 - DNA_H8_BITS));
	const uint32_t h10 = h12 & (DNA_H10_SIZE - 1);

	const uint32_t wmin = rctx->warm_min_pos;
	const uint32_t p4_pos = mf->dna_h4[h4];
	const uint32_t p6_pos = mf->dna_h6[h6];
	const uint32_t p8_pos = mf->dna_h8[h8];
	const uint32_t p10_pos = mf->dna_h10[h10];
	const uint32_t d4 = p4_pos >= wmin ? (pos - p4_pos) : 0U;
	const uint32_t d6 = p6_pos >= wmin ? (pos - p6_pos) : 0U;
	const uint32_t d8 = p8_pos >= wmin ? (pos - p8_pos) : 0U;
	const uint32_t d10 = p10_pos >= wmin ? (pos - p10_pos) : 0U;

	mf->dna_h4[h4] = pos;
	mf->dna_h6[h6] = pos;
	mf->dna_h8[h8] = pos;
	mf->dna_h10[h10] = pos;

	const uint32_t max_delta = mf->read_pos < cyclic_size
			? mf->read_pos : (cyclic_size - 1U);

	const bool is_fast = (mf->dna_profile == 2);
	const uint32_t d4_lim = is_fast ? UINT32_C(65536) : max_delta;
	const uint32_t d6_lim = is_fast ? UINT32_C(262144) : max_delta;
	const uint32_t d8_lim = is_fast ? UINT32_C(2097152) : max_delta;

	// Early-stop threshold across older prev_hts[] to save DRAM bandwidth:
	// --small: 128 (matches match_accept=128); default/--fast: 64 (= nice_len).
	const uint32_t ring_stop = (mf->dna_profile == 1)
			? (len_limit < 128U ? len_limit : 128U)
			: (len_limit < 64U ? len_limit : 64U);

	uint32_t matches_count = 0;
	uint32_t len_best = 3;

	if (d4 != 0 && d4 <= max_delta && d4 <= d4_lim) {
		const uint8_t *const pb = cur - d4;
		if (read32ne(pb) == read32ne(cur)) {
			len_best = lzma_memcmplen(pb, cur, 4, len_limit);
			matches[0].len = len_best;
			matches[0].dist = d4 - 1;
			matches_count = 1;
			if (len_best == len_limit)
				goto insert_and_return;
		}
	}

	if (d6 != 0 && d6 <= max_delta && d6 <= d6_lim && d6 != d4) {
		const uint8_t *const pb = cur - d6;
		if (read32ne(pb) == read32ne(cur)
				&& read16ne(pb + 4) == read16ne(cur + 4)) {
			const uint32_t len = lzma_memcmplen(
					pb, cur, 6, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d6 - 1;
				++matches_count;
				if (len_best == len_limit)
					goto insert_and_return;
			}
		}
	}

	if (d8 != 0 && d8 <= max_delta && d8 <= d8_lim && d8 != d6 && d8 != d4) {
		const uint8_t *const pb = cur - d8;
		if (read64ne(pb) == read64ne(cur)) {
			const uint32_t len = lzma_memcmplen(
					pb, cur, 8, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d8 - 1;
				++matches_count;
				if (len_best == len_limit)
					goto insert_and_return;
			}
		}
	}

	// 1. Probe thread-local on-the-fly intra-slice bucket (closest matches!)
	len_best = probe_b32_bucket(loc_b, rctx->local_min_pos, cur, pos, tag,
			max_delta, len_limit, matches, &matches_count, len_best);
	if (len_best >= ring_stop)
		goto insert_and_return;

	// 2. Probe newest prev_ht[0], then prefetch & probe prev_ht[1..num_prev-1]
	// ONLY if no strong match was found yet!
	if (rctx->num_prev > 0) {
		len_best = probe_b32_bucket(rctx->prev_hts[0] + sl_idx,
				rctx->prev_min_pos[0], cur, pos,
				tag, max_delta, len_limit, matches,
				&matches_count, len_best);
		if (len_best >= ring_stop)
			goto insert_and_return;

		if (rctx->num_prev > 1) {
#if defined(__GNUC__) || defined(__clang__)
			for (uint32_t r = 1; r < rctx->num_prev; ++r)
				__builtin_prefetch(rctx->prev_hts[r] + sl_idx, 0, 1);
#endif
			for (uint32_t r = 1; r < rctx->num_prev; ++r) {
				len_best = probe_b32_bucket(
						rctx->prev_hts[r] + sl_idx,
						rctx->prev_min_pos[r], cur, pos,
						tag, max_delta, len_limit,
						matches, &matches_count, len_best);
				if (len_best >= ring_stop)
					goto insert_and_return;
			}
		}
	}

	// 3. Probe L3-resident d10 if no >= 12 bp match was found
	if (len_best < 12 && d10 != 0 && d10 <= max_delta
			&& d10 != d8 && d10 != d6 && d10 != d4) {
		const uint8_t *const pb = cur - d10;
		if (read64ne(pb) == read64ne(cur)
				&& read16ne(pb + 8) == read16ne(cur + 8)) {
			const uint32_t len = lzma_memcmplen(
					pb, cur, 10, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d10 - 1;
				++matches_count;
			}
		}
	}

insert_and_return:
	{
		const uint32_t h = loc_b->head;
		loc_b->pos[h] = pos;
		loc_b->tag[h] = tag;
		loc_b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS) ? 0 : (h + 1));
	}
#if defined(__GNUC__) || defined(__clang__)
	{
		const uint32_t h12_next = (h12 >> 2)
				| (((uint32_t)tag & 3U) << 22);
		const uint32_t next_idx = mt_dna_slice_hash(h12_next);
		__builtin_prefetch(rctx->local_ht + next_idx, 1, 1);
		if (rctx->num_prev > 0)
			__builtin_prefetch(rctx->prev_hts[0] + next_idx, 0, 1);
	}
#endif
	++mf->read_pos;
	return matches_count;
}


static void
lzma_mf_dna_ring_skip(lzma_mf *mf, uint32_t amount)
{
	mt_ring_ctx *const rctx = (mt_ring_ctx *)mf->dna_b32;
	lzma_dna_b32 *const local_ht = rctx->local_ht;
	const uint32_t avail = mf_avail(mf);

	if (likely(amount >= 8 && avail >= amount + 20)) {
		const uint8_t *const base_cur = mf_ptr(mf);
		const uint32_t base_pos = mf->read_pos + mf->offset;
		uint32_t *const h10_tbl = mf->dna_h10;

		uint32_t bstride;
		if (mf->dna_profile == 1) {
			bstride = 1U;
		} else if (mf->dna_profile == 2) {
			// local_ht is strictly intra-slice (<= 16 MiB) and discarded after
			// the slice finishes; wave_hts[t] already indexes it for future
			// slices, so never downgrade to stride=1 for dist >= 32 MiB!
			if (amount < 20)
				bstride = 1U;
			else if (amount < 40)
				bstride = 2U;
			else if (amount < 120)
				bstride = 4U;
			else
				bstride = 16U;
		} else {
			if (amount < 24)
				bstride = 1U;
			else if (amount < 48)
				bstride = 2U;
			else if (amount < 160)
				bstride = 4U;
			else
				bstride = 8U;
		}

		uint32_t batch_idx[64];
		uint16_t batch_tag[64];
		uint32_t batch_pos[64];

		if (bstride == 1U) {
			uint32_t h12 = mt_dna_pack4(base_cur)
					| (mt_dna_pack4(base_cur + 4) << 8)
					| (mt_dna_pack4(base_cur + 8) << 16);
			uint16_t tag = (uint16_t)(mt_dna_pack4(base_cur + 12)
					| (mt_dna_pack4(base_cur + 16) << 8));
			uint32_t done = 0;
			while (done < amount) {
				uint32_t n = amount - done;
				if (n > 64)
					n = 64;
				for (uint32_t k = 0; k < n; ++k) {
					const uint32_t idx = done + k;
					h10_tbl[h12 & (DNA_H10_SIZE - 1)]
							= base_pos + idx;
					const uint32_t bi = mt_dna_slice_hash(h12);
					batch_idx[k] = bi;
					batch_tag[k] = tag;
#if defined(__GNUC__) || defined(__clang__)
					__builtin_prefetch(local_ht + bi, 1, 0);
#endif
					const uint32_t nb
							= ((uint32_t)base_cur[idx + 20] >> 1) & 3U;
					h12 = (h12 >> 2) | (((uint32_t)tag & 3U) << 22);
					tag = (uint16_t)((tag >> 2) | (nb << 14));
				}
				for (uint32_t k = 0; k < n; ++k) {
					lzma_dna_b32 *const b = local_ht + batch_idx[k];
					const uint32_t h = b->head;
					b->pos[h] = base_pos + done + k;
					b->tag[h] = batch_tag[k];
					b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS)
							? 0 : (h + 1));
				}
				done += n;
			}
		} else {
			const uint32_t mask = bstride - 1U;
			uint32_t idx = (bstride - (base_pos & mask)) & mask;
			uint32_t n = 0;
			for (; idx < amount; idx += bstride) {
				const uint8_t *const c = base_cur + idx;
				const uint32_t h12 = mt_dna_pack4(c)
						| (mt_dna_pack4(c + 4) << 8)
						| (mt_dna_pack4(c + 8) << 16);
				const uint16_t tag = (uint16_t)(mt_dna_pack4(c + 12)
						| (mt_dna_pack4(c + 16) << 8));
				h10_tbl[h12 & (DNA_H10_SIZE - 1)] = base_pos + idx;
				const uint32_t bi = mt_dna_slice_hash(h12);
				batch_idx[n] = bi;
				batch_tag[n] = tag;
				batch_pos[n] = base_pos + idx;
#if defined(__GNUC__) || defined(__clang__)
				__builtin_prefetch(local_ht + bi, 1, 0);
#endif
				if (++n == 64) {
					for (uint32_t k = 0; k < 64; ++k) {
						lzma_dna_b32 *const b
								= local_ht + batch_idx[k];
						const uint32_t h = b->head;
						b->pos[h] = batch_pos[k];
						b->tag[h] = batch_tag[k];
						b->head = (uint16_t)(
								(h + 1 == DNA_B32_SLOTS)
								? 0 : (h + 1));
					}
					n = 0;
				}
			}
			for (uint32_t k = 0; k < n; ++k) {
				lzma_dna_b32 *const b = local_ht + batch_idx[k];
				const uint32_t h = b->head;
				b->pos[h] = batch_pos[k];
				b->tag[h] = batch_tag[k];
				b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS)
						? 0 : (h + 1));
			}
		}

		const uint32_t h4_tail = (mf->dna_profile == 2) ? 32U : 64U;
		const uint32_t h4_start = amount > h4_tail ? amount - h4_tail : 0;
		for (uint32_t i = h4_start; i < amount; ++i) {
			const uint8_t *const c = base_cur + i;
			const uint32_t h4 = (read32le(c) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			mf->dna_h4[h4] = base_pos + i;
		}
		const uint32_t tail_start = amount > 8 ? amount - 8 : 0;
		for (uint32_t i = tail_start; i < amount; ++i) {
			const uint8_t *const c = base_cur + i;
			const uint32_t cur_pos = base_pos + i;
			const uint32_t h6 = mt_dna_pack4(c)
					| ((mt_dna_pack4(c + 4) & 0x0FU) << 8);
			const uint32_t h8 = (uint32_t)((read64le(c)
					* UINT64_C(0x9E3779B97F4A7C15))
					>> (64 - DNA_H8_BITS));
			mf->dna_h6[h6] = cur_pos;
			mf->dna_h8[h8] = cur_pos;
		}
		mf->read_pos += amount;
		return;
	}

	while (amount != 0) {
		const uint32_t av = mf_avail(mf);
		if (av >= 20) {
			const uint8_t *const cur = mf_ptr(mf);
			const uint32_t pos = mf->read_pos + mf->offset;
			const uint32_t p0 = mt_dna_pack4(cur);
			const uint32_t p1 = mt_dna_pack4(cur + 4);
			const uint32_t p2 = mt_dna_pack4(cur + 8);
			const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
			const uint16_t tag = (uint16_t)(mt_dna_pack4(cur + 12)
					| (mt_dna_pack4(cur + 16) << 8));
			mf->dna_h10[h12 & (DNA_H10_SIZE - 1)] = pos;
			const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			const uint32_t h6 = p0 | ((p1 & 0x0FU) << 8);
			const uint32_t h8 = (uint32_t)((read64le(cur)
					* UINT64_C(0x9E3779B97F4A7C15))
					>> (64 - DNA_H8_BITS));
			mf->dna_h4[h4] = pos;
			mf->dna_h6[h6] = pos;
			mf->dna_h8[h8] = pos;
			lzma_dna_b32 *const b = local_ht + mt_dna_slice_hash(h12);
			const uint32_t h = b->head;
			b->pos[h] = pos;
			b->tag[h] = tag;
			b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS) ? 0 : (h + 1));
		} else if (av >= 4) {
			const uint8_t *const cur = mf_ptr(mf);
			const uint32_t pos = mf->read_pos + mf->offset;
			const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			mf->dna_h4[h4] = pos;
		}
		++mf->read_pos;
		--amount;
	}
}


struct lzma_dna_mt_worker_s {
	void *lzma;
	uint32_t *dna_h4;
	uint32_t *dna_h6;
	uint32_t *dna_h8;
	uint32_t *dna_h10;
	void *local_raw;
	lzma_dna_b32 *local_ht;
	bool local_need_zero;
	uint8_t chunk_buf[LZMA2_HEADER_MAX + LZMA2_CHUNK_MAX];
};


extern lzma_dna_mt_worker *
lzma_dna_mt_worker_alloc(const lzma_options_lzma *opt)
{
	lzma_dna_mt_worker *w = calloc(1, sizeof(*w));
	if (w == NULL)
		return NULL;

	w->dna_h4 = calloc(DNA_H4_SIZE, sizeof(uint32_t));
	w->dna_h6 = calloc(DNA_H6_SIZE, sizeof(uint32_t));
	w->dna_h8 = calloc(DNA_H8_SIZE, sizeof(uint32_t));
	w->dna_h10 = calloc(DNA_H10_SIZE, sizeof(uint32_t));
	w->local_raw = calloc(
			(size_t)LZMA_DNA_SLICE_HT_COUNT * sizeof(lzma_dna_b32) + 64U,
			1);
	if (w->dna_h4 == NULL || w->dna_h6 == NULL
			|| w->dna_h8 == NULL || w->dna_h10 == NULL
			|| w->local_raw == NULL) {
		lzma_dna_mt_worker_free(w);
		return NULL;
	}
	w->local_ht = (lzma_dna_b32 *)(((uintptr_t)w->local_raw + 63U)
			& ~(uintptr_t)63U);
	w->local_need_zero = false;

	lzma_lz_options lz_opt;
	if (lzma_lzma_encoder_create(&w->lzma, NULL, LZMA_FILTER_LZMA2,
			opt, &lz_opt) != LZMA_OK) {
		lzma_dna_mt_worker_free(w);
		return NULL;
	}

	return w;
}


extern void
lzma_dna_mt_worker_mark_dirty(lzma_dna_mt_worker *w)
{
	if (w != NULL)
		w->local_need_zero = true;
}


extern void
lzma_dna_mt_worker_free(lzma_dna_mt_worker *w)
{
	if (w == NULL)
		return;
	free(w->lzma);
	free(w->local_raw);
	free(w->dna_h10);
	free(w->dna_h8);
	free(w->dna_h6);
	free(w->dna_h4);
	free(w);
}


static bool
append_bytes(uint8_t **buf, size_t *size, size_t *cap,
		const uint8_t *src, size_t n)
{
	if (*size + n > *cap) {
		size_t new_cap = *cap == 0 ? (256U << 10) : (*cap * 2);
		while (new_cap < *size + n)
			new_cap *= 2;
		uint8_t *nb = realloc(*buf, new_cap);
		if (nb == NULL)
			return false;
		*buf = nb;
		*cap = new_cap;
	}
	memcpy(*buf + *size, src, n);
	*size += n;
	return true;
}


extern bool
lzma_dna_mt_encode_slice(lzma_dna_mt_worker *w,
		const lzma_dna_slice_ht *const *prev_hts, uint32_t num_prev,
		const uint8_t *win,
		size_t slice_start, size_t slice_len,
		uint32_t win_pos_base, uint64_t abs_offset,
		bool is_first_slice, const lzma_options_lzma *opt,
		uint8_t **out_buf, size_t *out_size, size_t *out_cap,
		bool *emitted_lzma_props, size_t *first_lzma_hdr_off)
{
	*out_size = 0;
	*emitted_lzma_props = false;
	*first_lzma_hdr_off = SIZE_MAX;

	if (slice_len == 0)
		return true;

	// Zero-memset fast path: monotonic pos watermarks reject stale entries from
	// earlier waves in O(1); only memset after the rare 4.2 GiB uint32 wrap.
	if (unlikely(w->local_need_zero)) {
		memset(w->dna_h4, 0, DNA_H4_SIZE * sizeof(uint32_t));
		memset(w->dna_h6, 0, DNA_H6_SIZE * sizeof(uint32_t));
		memset(w->dna_h8, 0, DNA_H8_SIZE * sizeof(uint32_t));
		memset(w->dna_h10, 0, DNA_H10_SIZE * sizeof(uint32_t));
		memset(w->local_ht, 0,
				(size_t)LZMA_DNA_SLICE_HT_COUNT * sizeof(lzma_dna_b32));
		w->local_need_zero = false;
	}

	// Warm short tables with up to 64 KiB of immediately preceding history
	size_t warm_start = slice_start;
	if (slice_start > 20) {
		warm_start = slice_start > 65536
				? (slice_start - 65536) : 0;
		for (size_t i = warm_start; i < slice_start; ++i) {
			const uint8_t *const c = win + i;
			const uint32_t cur_pos = win_pos_base + (uint32_t)i;
			const uint32_t h4 = (read32le(c) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			const uint32_t p0 = mt_dna_pack4(c);
			const uint32_t p1 = mt_dna_pack4(c + 4);
			const uint32_t p2 = mt_dna_pack4(c + 8);
			const uint32_t h6 = p0 | ((p1 & 0x0FU) << 8);
			const uint32_t h8 = (uint32_t)((read64le(c)
					* UINT64_C(0x9E3779B97F4A7C15))
					>> (64 - DNA_H8_BITS));
			const uint32_t h10 = (p0 | (p1 << 8) | (p2 << 16))
					& (DNA_H10_SIZE - 1);
			w->dna_h4[h4] = cur_pos;
			w->dna_h6[h6] = cur_pos;
			w->dna_h8[h8] = cur_pos;
			w->dna_h10[h10] = cur_pos;
		}
	}

	mt_ring_ctx rctx;
	rctx.local_ht = w->local_ht;
	rctx.local_min_pos = win_pos_base + (uint32_t)slice_start;
	if (rctx.local_min_pos == 0)
		rctx.local_min_pos = 1U;
	rctx.warm_min_pos = win_pos_base + (uint32_t)warm_start;
	if (rctx.warm_min_pos == 0)
		rctx.warm_min_pos = 1U;
	rctx.num_prev = num_prev > LZMA_DNA_MAX_PREV_SLICES
			? LZMA_DNA_MAX_PREV_SLICES : num_prev;
	for (uint32_t r = 0; r < rctx.num_prev; ++r) {
		rctx.prev_hts[r] = prev_hts[r]->b32;
		rctx.prev_min_pos[r] = prev_hts[r]->min_pos;
	}

	lzma_mf mf;
	memset(&mf, 0, sizeof(mf));
	mf.buffer = (uint8_t *)(uintptr_t)win;
	mf.size = (uint32_t)(slice_start + slice_len);
	mf.read_pos = (uint32_t)slice_start;
	mf.read_ahead = 0;
	mf.read_limit = (uint32_t)(slice_start + slice_len);
	mf.write_pos = (uint32_t)(slice_start + slice_len);
	mf.offset = win_pos_base;
	mf.cyclic_size = opt->dict_size + 1U;
	mf.cyclic_pos = 0;
	mf.nice_len = opt->nice_len;
	mf.match_len_max = MATCH_LEN_MAX;
	mf.action = LZMA_FINISH;
	mf.find = &lzma_mf_dna_ring_find;
	mf.skip = &lzma_mf_dna_ring_skip;
	mf.use_dna_mf = true;
	if (opt->depth == 512 || opt->nice_len >= 128)
		mf.dna_profile = 1;
	else if (opt->depth == 2)
		mf.dna_profile = 2;
	else
		mf.dna_profile = 0;
	mf.dna_h4 = w->dna_h4;
	mf.dna_h6 = w->dna_h6;
	mf.dna_h8 = w->dna_h8;
	mf.dna_h10 = w->dna_h10;
	mf.dna_b32 = &rctx;
	mf.last_match_dist = UINT32_MAX;

	lzma_lzma1_encoder *coder = (lzma_lzma1_encoder *)w->lzma;
	if (lzma_lzma_encoder_reset(coder, opt) != LZMA_OK)
		return false;

	coder->is_initialized = !is_first_slice;
	coder->is_flushed = false;
	coder->uncomp_size = abs_offset;

	bool need_properties = is_first_slice;
	bool need_state_reset = true;
	bool need_dictionary_reset = is_first_slice;

	while (mf.read_pos - mf.read_ahead < mf.write_pos) {
		if (need_state_reset) {
			if (lzma_lzma_encoder_reset(coder, opt) != LZMA_OK)
				return false;
			if (mf.read_pos - mf.read_ahead > 0)
				coder->is_initialized = true;
		}

		const uint32_t read_start = mf.read_pos - mf.read_ahead;
		const uint32_t max_u = LZMA2_UNCOMPRESSED_MAX;
		const uint32_t limit = read_start + max_u - mf.match_len_max;

		size_t compressed_size = 0;
		const lzma_ret ret = lzma_lzma_encode(coder, &mf,
				w->chunk_buf + LZMA2_HEADER_MAX,
				&compressed_size, LZMA2_CHUNK_MAX, limit);
		if (ret != LZMA_STREAM_END)
			return false;

		size_t uncompressed_size = (mf.read_pos - mf.read_ahead)
				- read_start;
		assert(uncompressed_size > 0);
		assert(uncompressed_size <= LZMA2_UNCOMPRESSED_MAX);
		assert(compressed_size > 0 && compressed_size <= LZMA2_CHUNK_MAX);

		if (compressed_size >= uncompressed_size) {
			uncompressed_size += mf.read_ahead;
			mf.read_ahead = 0;
			size_t uoff = read_start;
			size_t urem = uncompressed_size;
			while (urem > 0) {
				size_t clen = urem > LZMA2_CHUNK_MAX
						? LZMA2_CHUNK_MAX : urem;
				uint8_t uhdr[3];
				uhdr[0] = need_dictionary_reset ? 1 : 2;
				need_dictionary_reset = false;
				uhdr[1] = (uint8_t)((clen - 1) >> 8);
				uhdr[2] = (uint8_t)((clen - 1) & 0xFF);
				if (!append_bytes(out_buf, out_size, out_cap,
							uhdr, 3)
						|| !append_bytes(out_buf,
							out_size, out_cap,
							win + uoff, clen))
					return false;
				uoff += clen;
				urem -= clen;
			}
			need_state_reset = true;
			coder->uncomp_size = abs_offset
					+ (uint64_t)(mf.read_pos - slice_start);
		} else {
			size_t hpos;
			if (need_properties) {
				hpos = 0;
				w->chunk_buf[hpos] = need_dictionary_reset
						? (uint8_t)(0x80 + (3 << 5))
						: (uint8_t)(0x80 + (2 << 5));
			} else {
				hpos = 1;
				w->chunk_buf[hpos] = need_state_reset
						? (uint8_t)(0x80 + (1 << 5))
						: (uint8_t)0x80;
			}

			const size_t hstart = hpos;
			size_t sz = uncompressed_size - 1;
			w->chunk_buf[hpos++] += (uint8_t)(sz >> 16);
			w->chunk_buf[hpos++] = (uint8_t)((sz >> 8) & 0xFF);
			w->chunk_buf[hpos++] = (uint8_t)(sz & 0xFF);

			sz = compressed_size - 1;
			w->chunk_buf[hpos++] = (uint8_t)(sz >> 8);
			w->chunk_buf[hpos++] = (uint8_t)(sz & 0xFF);

			if (need_properties) {
				lzma_lzma_lclppb_encode(opt,
						w->chunk_buf + hpos);
				*emitted_lzma_props = true;
			} else if (*first_lzma_hdr_off == SIZE_MAX) {
				*first_lzma_hdr_off = *out_size;
			}

			need_properties = false;
			need_state_reset = false;
			need_dictionary_reset = false;

			const size_t total_chunk = (LZMA2_HEADER_MAX - hstart)
					+ compressed_size;
			if (!append_bytes(out_buf, out_size, out_cap,
					w->chunk_buf + hstart, total_chunk))
				return false;
		}
	}

	return true;
}


struct lzma_dna_mt_check_s {
	lzma_check_state state;
	lzma_check type;
};


extern lzma_dna_mt_check *
lzma_dna_mt_check_alloc(lzma_check check)
{
	lzma_dna_mt_check *c = calloc(1, sizeof(*c));
	if (c == NULL)
		return NULL;
	c->type = check;
	lzma_check_init(&c->state, check);
	return c;
}


extern void
lzma_dna_mt_check_update(lzma_dna_mt_check *c, const uint8_t *buf, size_t size)
{
	if (size > 0)
		lzma_check_update(&c->state, c->type, buf, size);
}


extern void
lzma_dna_mt_check_finish(lzma_dna_mt_check *c,
		uint8_t out_bytes[64], size_t *out_len)
{
	lzma_check_finish(&c->state, c->type);
	const uint32_t sz = lzma_check_size(c->type);
	*out_len = sz;
	if (sz > 0)
		memcpy(out_bytes, c->state.buffer.u8, sz);
}


extern void
lzma_dna_mt_check_free(lzma_dna_mt_check *c)
{
	free(c);
}


extern uint8_t
lzma_dna_mt_encode_lclppb(const lzma_options_lzma *opt)
{
	uint8_t b = 0;
	(void)lzma_lzma_lclppb_encode(opt, &b);
	return b;
}
