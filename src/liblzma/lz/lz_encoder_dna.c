// SPDX-License-Identifier: 0BSD
#include "lz_encoder.h"
#include "lz_encoder_hash.h"
#include "memcmplen.h"
#include "bxz_mf.h"

static lzma_always_inline uint32_t
dna_hash_u64(uint64_t v0, uint32_t bits)
{
	uint64_t x = v0 * UINT64_C(0xBF58476D1CE4E5B9);
	return ((uint32_t)(x ^ (x >> 32))) >> (32 - bits);
}

static lzma_always_inline uint32_t
dna_hash_12(uint64_t v0, uint32_t v1, uint32_t bits)
{
	uint64_t x = (v0 * UINT64_C(0xBF58476D1CE4E5B9))
			^ ((uint64_t)v1 * UINT64_C(0x94D049BB133111EB));
	return ((uint32_t)(x ^ (x >> 32))) >> (32 - bits);
}

static lzma_always_inline void
dna_advance_batch(lzma_mf *mf, uint32_t step)
{
	uint32_t cp = mf->cyclic_pos + step;
	if (cp >= mf->cyclic_size)
		cp -= mf->cyclic_size;
	mf->cyclic_pos = cp;
	mf->read_pos += step;
	assert(mf->read_pos <= mf->write_pos);
}

///////////////////////////////////////////////////////////////////////////////
// FAST match finder: zero son[] array, L2-resident 4-way H8 + 2-way H12
///////////////////////////////////////////////////////////////////////////////

extern uint32_t
lzma_mf_dna_fast_find(lzma_mf *mf, lzma_match *matches)
{
	uint32_t len_limit = mf_avail(mf);
	if (mf->nice_len <= len_limit) {
		len_limit = mf->nice_len;
	} else if (len_limit < 4) {
		lzma_mf_move_pending(mf);
		return 0;
	}

	const uint8_t *const cur = mf_ptr(mf);
	const uint32_t pos = mf->read_pos + mf->offset;
	const uint32_t cyclic_size = mf->cyclic_size;
	uint32_t *const hash = mf->hash;

	uint32_t h12_best_len = 0;
	uint32_t h12_best_dist = 0;
	uint64_t v0 = 0;

	if (likely(len_limit >= 12)) {
		v0 = read64le(cur);
		const uint32_t v1 = read32le(cur + 8);
		const uint32_t h12 = dna_hash_12(v0, v1, BXZ_DNA_FAST_H12_BUCKETS_BITS);
		uint32_t *const b12 = hash + BXZ_DNA_FAST_H12_OFF + (h12 << 1);

		const uint32_t s0 = b12[0];
		const uint32_t s1 = b12[1];
		b12[1] = s0;
		b12[0] = pos;

		const uint32_t slots[2] = { s0, s1 };
		for (uint32_t k = 0; k < 2; ++k) {
			const uint32_t m = slots[k];
			if (m == 0)
				break;
			const uint32_t delta = pos - m;
			if (delta >= cyclic_size)
				break;

			const uint8_t *const pb = cur - delta;
			if (read64le(pb) == v0 && read32le(pb + 8) == v1) {
				if (h12_best_len >= 12 && pb[h12_best_len] != cur[h12_best_len])
					continue;
				const uint32_t len = lzma_memcmplen(pb, cur, 12, len_limit);
				if (len > h12_best_len) {
					h12_best_len = len;
					h12_best_dist = delta - 1;
					if (len >= 20) {
						matches[0].len = len;
						matches[0].dist = h12_best_dist;
						lzma_mf_move_pos(mf);
						return 1;
					}
				}
			}
		}
	} else if (len_limit >= 8) {
		v0 = read64le(cur);
	}

	uint32_t matches_count = 0;
	uint32_t len_best = 1;

	const uint32_t temp = hash_table[cur[0]] ^ cur[1];
	const uint32_t hash_2_value = temp & HASH_2_MASK;
	const uint32_t hash_3_value = (temp ^ ((uint32_t)(cur[2]) << 8)) & HASH_3_MASK;
	const uint32_t hash_4_value = (temp ^ ((uint32_t)(cur[2]) << 8)
			^ (hash_table[cur[3]] << 5)) & HASH_3_MASK;

	uint32_t delta2 = pos - hash[BXZ_DNA_H2_OFF + hash_2_value];
	const uint32_t delta3 = pos - hash[BXZ_DNA_H3_OFF + hash_3_value];
	const uint32_t delta4 = pos - hash[BXZ_DNA_H4_OFF + hash_4_value];

	hash[BXZ_DNA_H2_OFF + hash_2_value] = pos;
	hash[BXZ_DNA_H3_OFF + hash_3_value] = pos;
	hash[BXZ_DNA_H4_OFF + hash_4_value] = pos;

	if (delta2 < cyclic_size && *(cur - delta2) == *cur) {
		len_best = 2;
		matches[0].len = 2;
		matches[0].dist = delta2 - 1;
		matches_count = 1;
	}

	if (delta2 != delta3 && delta3 < cyclic_size && *(cur - delta3) == *cur) {
		len_best = 3;
		matches[matches_count++].dist = delta3 - 1;
		delta2 = delta3;
	}

	if (matches_count != 0) {
		len_best = lzma_memcmplen(cur - delta2, cur, len_best, len_limit);
		matches[matches_count - 1].len = len_best;
		if (len_best == len_limit) {
			lzma_mf_move_pos(mf);
			return matches_count;
		}
	}

	if (len_best < 3)
		len_best = 3;

	if (delta4 < cyclic_size) {
		const uint8_t *const pb4 = cur - delta4;
		if (pb4[len_best] == cur[len_best] && read32ne(pb4) == read32ne(cur)) {
			const uint32_t len4 = lzma_memcmplen(pb4, cur, 4, len_limit);
			if (len4 > len_best) {
				len_best = len4;
				matches[matches_count].len = len4;
				matches[matches_count].dist = delta4 - 1;
				++matches_count;
				if (len4 == len_limit) {
					lzma_mf_move_pos(mf);
					return matches_count;
				}
			}
		}
	}

	if (likely(len_limit >= 8)) {
		const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_FAST_H8_BUCKETS_BITS);
		uint32_t *const b8 = hash + BXZ_DNA_H8_OFF + (h8 << 2);

		const uint32_t s0 = b8[0];
		const uint32_t s1 = b8[1];
		const uint32_t s2 = b8[2];
		const uint32_t s3 = b8[3];
		b8[3] = s2;
		b8[2] = s1;
		b8[1] = s0;
		b8[0] = pos;

		const uint32_t cur4 = read32ne(cur);
		const uint32_t slots8[4] = { s0, s1, s2, s3 };
		for (uint32_t k = 0; k < 4; ++k) {
			const uint32_t m = slots8[k];
			if (m == 0)
				break;
			const uint32_t delta = pos - m;
			if (delta >= cyclic_size)
				break;

			const uint8_t *const pb = cur - delta;
			if (pb[len_best] == cur[len_best] && read32ne(pb) == cur4) {
				const uint32_t len = lzma_memcmplen(pb, cur, 4, len_limit);
				if (len > len_best) {
					len_best = len;
					matches[matches_count].len = len;
					matches[matches_count].dist = delta - 1;
					++matches_count;
					if (len == len_limit)
						break;
				}
			}
		}
	}

	if (h12_best_len > len_best) {
		matches[matches_count].len = h12_best_len;
		matches[matches_count].dist = h12_best_dist;
		++matches_count;
	}

	lzma_mf_move_pos(mf);
	return matches_count;
}

extern void
lzma_mf_dna_fast_skip(lzma_mf *mf, uint32_t amount)
{
	uint32_t *const hash = mf->hash;

	if (amount >= 8) {
		const uint32_t stride = 8;
		while (amount >= stride && mf_avail(mf) >= 12 + stride
				&& mf->read_pos + mf->offset < UINT32_MAX - stride - 16) {
			const uint8_t *const cur = mf_ptr(mf);
			const uint32_t pos = mf->read_pos + mf->offset;
			const uint64_t v0 = read64le(cur);
			const uint32_t v1 = read32le(cur + 8);
			const uint32_t h12 = dna_hash_12(v0, v1, BXZ_DNA_FAST_H12_BUCKETS_BITS);
			uint32_t *const b12 = hash + BXZ_DNA_FAST_H12_OFF + (h12 << 1);
			b12[1] = b12[0];
			b12[0] = pos;

			dna_advance_batch(mf, stride);
			amount -= stride;
		}
		if (amount == 0)
			return;
	}

	do {
		const uint32_t avail = mf_avail(mf);
		if (avail < 4) {
			lzma_mf_move_pending(mf);
			continue;
		}

		const uint8_t *const cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;

		const uint32_t temp = hash_table[cur[0]] ^ cur[1];
		hash[BXZ_DNA_H2_OFF + (temp & HASH_2_MASK)] = pos;
		hash[BXZ_DNA_H3_OFF + ((temp ^ ((uint32_t)(cur[2]) << 8)) & HASH_3_MASK)] = pos;
		hash[BXZ_DNA_H4_OFF + ((temp ^ ((uint32_t)(cur[2]) << 8)
				^ (hash_table[cur[3]] << 5)) & HASH_3_MASK)] = pos;

		if (avail >= 8) {
			const uint64_t v0 = read64le(cur);
			const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_FAST_H8_BUCKETS_BITS);
			uint32_t *const b8 = hash + BXZ_DNA_H8_OFF + (h8 << 2);
			b8[3] = b8[2];
			b8[2] = b8[1];
			b8[1] = b8[0];
			b8[0] = pos;

			if (avail >= 12) {
				const uint32_t v1 = read32le(cur + 8);
				const uint32_t h12 = dna_hash_12(v0, v1, BXZ_DNA_FAST_H12_BUCKETS_BITS);
				uint32_t *const b12 = hash + BXZ_DNA_FAST_H12_OFF + (h12 << 1);
				b12[1] = b12[0];
				b12[0] = pos;
			}
		}

		lzma_mf_move_pos(mf);
	} while (--amount != 0);
}

///////////////////////////////////////////////////////////////////////////////
// SMALL match finder: H2/H3/H4 + H8 son[] chain (depth 24) + 4-way H12
///////////////////////////////////////////////////////////////////////////////

extern uint32_t
lzma_mf_dna_small_find(lzma_mf *mf, lzma_match *matches)
{
	uint32_t len_limit = mf_avail(mf);
	if (mf->nice_len <= len_limit) {
		len_limit = mf->nice_len;
	} else if (len_limit < 4) {
		lzma_mf_move_pending(mf);
		return 0;
	}

	const uint8_t *const cur = mf_ptr(mf);
	const uint32_t pos = mf->read_pos + mf->offset;
	const uint32_t cyclic_pos = mf->cyclic_pos;
	const uint32_t cyclic_size = mf->cyclic_size;
	uint32_t *const hash = mf->hash;
	uint32_t *const son = mf->son;
	const uint32_t max_depth = mf->depth ? mf->depth : 24;

	uint32_t h12_best_len = 0;
	uint32_t h12_best_dist = 0;
	uint64_t v0 = 0;
	if (likely(len_limit >= 12)) {
		v0 = read64le(cur);
		const uint32_t v1 = read32le(cur + 8);
		const uint32_t h12 = dna_hash_12(v0, v1, BXZ_DNA_SMALL_H12_BUCKETS_BITS);
		uint32_t *const bucket = hash + BXZ_DNA_SMALL_H12_OFF + (h12 << 2);

		const uint32_t s0 = bucket[0];
		const uint32_t s1 = bucket[1];
		const uint32_t s2 = bucket[2];
		const uint32_t s3 = bucket[3];

		bucket[3] = s2;
		bucket[2] = s1;
		bucket[1] = s0;
		bucket[0] = pos;

		const uint32_t slots[4] = { s0, s1, s2, s3 };
		for (uint32_t k = 0; k < 4; ++k) {
			const uint32_t m = slots[k];
			if (m == 0)
				break;
			const uint32_t delta = pos - m;
			if (delta >= cyclic_size)
				break;

			const uint8_t *const pb = cur - delta;
			if (read64le(pb) == v0 && read32le(pb + 8) == v1) {
				if (h12_best_len >= 12 && pb[h12_best_len] != cur[h12_best_len])
					continue;
				const uint32_t len = lzma_memcmplen(pb, cur, 12, len_limit);
				if (len > h12_best_len) {
					h12_best_len = len;
					h12_best_dist = delta - 1;
					if (len == len_limit) {
						const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_SMALL_H8_BITS);
						son[cyclic_pos] = hash[BXZ_DNA_H8_OFF + h8];
						hash[BXZ_DNA_H8_OFF + h8] = pos;
						matches[0].len = len;
						matches[0].dist = h12_best_dist;
						lzma_mf_move_pos(mf);
						return 1;
					}
				}
			}
		}
	} else if (len_limit >= 8) {
		v0 = read64le(cur);
	}

	uint32_t matches_count = 0;
	uint32_t len_best = 1;

	const uint32_t temp = hash_table[cur[0]] ^ cur[1];
	const uint32_t hash_2_value = temp & HASH_2_MASK;
	const uint32_t hash_3_value = (temp ^ ((uint32_t)(cur[2]) << 8)) & HASH_3_MASK;
	const uint32_t hash_4_value = (temp ^ ((uint32_t)(cur[2]) << 8)
			^ (hash_table[cur[3]] << 5)) & HASH_3_MASK;

	uint32_t delta2 = pos - hash[BXZ_DNA_H2_OFF + hash_2_value];
	const uint32_t delta3 = pos - hash[BXZ_DNA_H3_OFF + hash_3_value];
	const uint32_t delta4 = pos - hash[BXZ_DNA_H4_OFF + hash_4_value];

	hash[BXZ_DNA_H2_OFF + hash_2_value] = pos;
	hash[BXZ_DNA_H3_OFF + hash_3_value] = pos;
	hash[BXZ_DNA_H4_OFF + hash_4_value] = pos;

	if (delta2 < cyclic_size && *(cur - delta2) == *cur) {
		len_best = 2;
		matches[0].len = 2;
		matches[0].dist = delta2 - 1;
		matches_count = 1;
	}

	if (delta2 != delta3 && delta3 < cyclic_size && *(cur - delta3) == *cur) {
		len_best = 3;
		matches[matches_count++].dist = delta3 - 1;
		delta2 = delta3;
	}

	if (matches_count != 0) {
		len_best = lzma_memcmplen(cur - delta2, cur, len_best, len_limit);
		matches[matches_count - 1].len = len_best;
		if (len_best == len_limit) {
			if (likely(len_limit >= 8)) {
				const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_SMALL_H8_BITS);
				son[cyclic_pos] = hash[BXZ_DNA_H8_OFF + h8];
				hash[BXZ_DNA_H8_OFF + h8] = pos;
			}
			lzma_mf_move_pos(mf);
			return matches_count;
		}
	}

	if (len_best < 3)
		len_best = 3;

	if (delta4 < cyclic_size) {
		const uint8_t *const pb4 = cur - delta4;
		if (pb4[len_best] == cur[len_best] && read32ne(pb4) == read32ne(cur)) {
			const uint32_t len4 = lzma_memcmplen(pb4, cur, 4, len_limit);
			if (len4 > len_best) {
				len_best = len4;
				matches[matches_count].len = len4;
				matches[matches_count].dist = delta4 - 1;
				++matches_count;
				if (len4 == len_limit) {
					if (likely(len_limit >= 8)) {
						const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_SMALL_H8_BITS);
						son[cyclic_pos] = hash[BXZ_DNA_H8_OFF + h8];
						hash[BXZ_DNA_H8_OFF + h8] = pos;
					}
					lzma_mf_move_pos(mf);
					return matches_count;
				}
			}
		}
	}

	if (likely(len_limit >= 8)) {
		const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_SMALL_H8_BITS);
		uint32_t cur_match = hash[BXZ_DNA_H8_OFF + h8];
		son[cyclic_pos] = cur_match;
		hash[BXZ_DNA_H8_OFF + h8] = pos;

		const uint32_t cur4 = read32ne(cur);
		for (uint32_t d = 0; d < max_depth; ++d) {
			const uint32_t delta = pos - cur_match;
			if (cur_match == 0 || delta >= cyclic_size)
				break;

			const uint8_t *const pb = cur - delta;
			cur_match = son[cyclic_pos - delta
					+ (delta > cyclic_pos ? cyclic_size : 0)];

			if (pb[len_best] == cur[len_best] && read32ne(pb) == cur4) {
				const uint32_t len = lzma_memcmplen(pb, cur, 4, len_limit);
				if (len > len_best) {
					len_best = len;
					matches[matches_count].len = len;
					matches[matches_count].dist = delta - 1;
					++matches_count;
					if (len == len_limit)
						break;
				}
			}
		}
	}

	if (h12_best_len > len_best) {
		matches[matches_count].len = h12_best_len;
		matches[matches_count].dist = h12_best_dist;
		++matches_count;
	}

	lzma_mf_move_pos(mf);
	return matches_count;
}

extern void
lzma_mf_dna_small_skip(lzma_mf *mf, uint32_t amount)
{
	uint32_t *const hash = mf->hash;
	const bool long_skip = (amount >= 8);
	uint32_t idx = 0;

	do {
		const uint32_t avail = mf_avail(mf);
		if (avail < 4) {
			lzma_mf_move_pending(mf);
			++idx;
			continue;
		}

		const uint8_t *const cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;

		const uint32_t temp = hash_table[cur[0]] ^ cur[1];
		hash[BXZ_DNA_H2_OFF + (temp & HASH_2_MASK)] = pos;
		hash[BXZ_DNA_H3_OFF + ((temp ^ ((uint32_t)(cur[2]) << 8)) & HASH_3_MASK)] = pos;
		hash[BXZ_DNA_H4_OFF + ((temp ^ ((uint32_t)(cur[2]) << 8)
				^ (hash_table[cur[3]] << 5)) & HASH_3_MASK)] = pos;

		if (avail >= 8) {
			const uint64_t v0 = read64le(cur);
			const uint32_t h8 = dna_hash_u64(v0, BXZ_DNA_SMALL_H8_BITS);
			mf->son[mf->cyclic_pos] = hash[BXZ_DNA_H8_OFF + h8];
			hash[BXZ_DNA_H8_OFF + h8] = pos;

			if (avail >= 12 && (!long_skip || (idx & 1u) == 0)) {
				const uint32_t v1 = read32le(cur + 8);
				const uint32_t h12 = dna_hash_12(v0, v1, BXZ_DNA_SMALL_H12_BUCKETS_BITS);
				uint32_t *const bucket = hash + BXZ_DNA_SMALL_H12_OFF + (h12 << 2);
				bucket[3] = bucket[2];
				bucket[2] = bucket[1];
				bucket[1] = bucket[0];
				bucket[0] = pos;
			}
		}

		lzma_mf_move_pos(mf);
		++idx;
	} while (--amount != 0);
}
