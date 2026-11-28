// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       lzma_encoder_optimum_fast.c
//
//  Author:     Igor Pavlov
//              Domain GXZ fast parser: bit-cost-guided lazy + GDC2 SNP/indel
//              bridging for bacterial genome FASTA + ustar streams
//
///////////////////////////////////////////////////////////////////////////////

#include "lzma_encoder_private.h"
#include "memcmplen.h"


#define change_pair(small_dist, big_dist) \
	(((big_dist) >> 7) > (small_dist))


// Approximate bit cost (in 1/8-bit units) of encoding a normal match (len, dist)
// vs. DNA/header literals (~2.15 bits/byte = 17/8-bit units per byte).
static inline int32_t
gxz_score_normal_match(uint32_t len, uint32_t dist, const uint8_t *cur,
		const uint8_t *pb, uint32_t limit)
{
	// Approximate distance bits: ~6 bits for <128, else ~4 + log2(dist)
	uint32_t dist_bits;
	if (dist < 128) {
		dist_bits = 6;
	} else {
		dist_bits = 34u - (uint32_t)__builtin_clz(dist);
	}
	const uint32_t len_bits = len < 10 ? 4 : (len < 18 ? 6 : 10);
	const int32_t match_cost8 = (int32_t)(2 + len_bits + dist_bits) * 8;
	int32_t lit_cost8 = (int32_t)len * 18; // ~2.25 bits/byte

	// Look ahead across a 1-bp SNP at cur[len] (Match + Lit + Rep0):
	// if establishing this distance immediately unlocks a post-SNP rep0
	// continuation of >= 5 bp, credit the saved distance bits!
	if (len + 6 <= limit && memcmp(cur + len + 1, pb + len + 1, 5) == 0) {
		const uint32_t post_len = lzma_memcmplen(
				cur, pb, len + 6, limit) - (len + 1);
		lit_cost8 += (int32_t)my_min(post_len, 24u) * 10;
	}

	return lit_cost8 - match_cost8;
}


static void
lzma_lzma_optimum_gxz_fast(lzma_lzma1_encoder *restrict coder,
		lzma_mf *restrict mf,
		uint32_t *restrict back_res, uint32_t *restrict len_res)
{
	// 1. Drain queued multi-token SNP/MNP bridge symbols if present
	if (coder->gxz_fast_qpos < coder->gxz_fast_qend) {
		const uint8_t idx = coder->gxz_fast_qpos++;
		*back_res = coder->gxz_fast_back[idx];
		*len_res = coder->gxz_fast_len[idx];
		if (coder->gxz_fast_qpos == coder->gxz_fast_qend) {
			coder->gxz_fast_qpos = 0;
			coder->gxz_fast_qend = 0;
		}
		return;
	}

	const uint32_t nice_len = mf->nice_len;

	// 2. Zero-hash L1 fast paths when read_ahead == 0:
	//    (a) reps[0..3] continuation
	//    (b) GDC2 1-bp SNP bridge (lit + rep0)
	//    (c) GDC2 2-bp MNP/codon bridge (lit + lit + rep0)
	//    (d) GDC2 1-2 bp indel bridge (reps[0] +/- {1,2})
	uint32_t rep_len = 0;
	uint32_t rep_index = 0;

	if (mf->read_ahead == 0) {
		const uint32_t avail0 = mf_avail(mf);
		if (unlikely(avail0 < 2)) {
			// Must advance mf by 1 byte before returning literal
			uint32_t dummy_count = 0;
			(void)mf_find(mf, &dummy_count, coder->matches);
			*back_res = UINT32_MAX;
			*len_res = 1;
			return;
		}

		const uint8_t *const cur0 = mf_ptr(mf);
		const uint32_t limit0 = my_min(avail0, MATCH_LEN_MAX);

		for (uint32_t i = 0; i < REPS; ++i) {
			if (unlikely(coder->reps[i] >= mf->read_pos))
				continue;
			const uint8_t *const back0 = cur0 - coder->reps[i] - 1;
			if (not_equal_16(cur0, back0))
				continue;
			const uint32_t len = lzma_memcmplen(cur0, back0, 2, limit0);
			if (len >= 16 || len == limit0) {
				*back_res = i;
				*len_res = len;
				lzma_mf_gxz_skip_matched(mf, len, coder->reps[i]);
				return;
			}
			if (len > rep_len) {
				rep_index = i;
				rep_len = len;
			}
		}

		// GDC2 1-bp SNP bridge on reps[0]: cur0[0] differs, cur0[1..1+L] matches
		const uint32_t r0 = coder->reps[0];
		if (rep_len < 4 && r0 < mf->read_pos) {
			const uint8_t *const back0 = cur0 - r0 - 1;
			if (cur0[0] != back0[0] && limit0 >= 6
					&& memcmp(cur0 + 1, back0 + 1, 5) == 0) {
				const uint32_t post_len = lzma_memcmplen(
						cur0, back0, 6, my_min(avail0, MATCH_LEN_MAX)) - 1;
				const uint32_t take_rep = my_min(post_len, MATCH_LEN_MAX - 1);
				lzma_mf_gxz_skip_matched(mf, 1 + take_rep, r0);
				coder->gxz_fast_back[0] = 0;
				coder->gxz_fast_len[0] = take_rep;
				coder->gxz_fast_qpos = 0;
				coder->gxz_fast_qend = 1;
				*back_res = UINT32_MAX;
				*len_res = 1;
				return;
			}

			// GDC2 2-bp MNP / codon bridge on reps[0]: cur0[2..2+L] matches (L >= 9)
			if (cur0[0] != back0[0] && limit0 >= 11
					&& memcmp(cur0 + 2, back0 + 2, 9) == 0) {
				const uint32_t post_len = lzma_memcmplen(
						cur0, back0, 11, my_min(avail0, MATCH_LEN_MAX)) - 2;
				const uint32_t take_rep = my_min(post_len, MATCH_LEN_MAX - 2);
				lzma_mf_gxz_skip_matched(mf, 2 + take_rep, r0);
				coder->gxz_fast_back[0] = UINT32_MAX;
				coder->gxz_fast_len[0] = 1;
				coder->gxz_fast_back[1] = 0;
				coder->gxz_fast_len[1] = take_rep;
				coder->gxz_fast_qpos = 0;
				coder->gxz_fast_qend = 2;
				*back_res = UINT32_MAX;
				*len_res = 1;
				return;
			}

			// GDC2 1-2 bp indel bridge around reps[0] (L >= 6)
			if (r0 >= 2 && limit0 >= 6) {
				static const int8_t shifts[4] = { -1, +1, -2, +2 };
				uint32_t best_indel_len = 5;
				uint32_t best_indel_dist = 0;
				for (int s = 0; s < 4; ++s) {
					const uint32_t d = (uint32_t)((int32_t)r0 + shifts[s]);
					if (d < mf->read_pos) {
						const uint8_t *const pb = cur0 - d - 1;
						if (memcmp(cur0, pb, 6) == 0) {
							const uint32_t ilen = lzma_memcmplen(
									cur0, pb, 6, limit0);
							if (ilen > best_indel_len) {
								best_indel_len = ilen;
								best_indel_dist = d;
							}
						}
					}
				}
				if (best_indel_len >= 6) {
					*back_res = best_indel_dist + REPS;
					*len_res = best_indel_len;
					lzma_mf_gxz_skip_matched(mf, best_indel_len,
							best_indel_dist);
					return;
				}
			}
		}

		if (rep_len >= 4) {
			*back_res = rep_index;
			*len_res = rep_len;
			lzma_mf_gxz_skip_matched(mf, rep_len,
					coder->reps[rep_index]);
			return;
		}

		mf->gxz_rep0_hint = r0;
	}

	uint32_t len_main;
	uint32_t matches_count;
	if (mf->read_ahead == 0) {
		len_main = mf_find(mf, &matches_count, coder->matches);
	} else {
		assert(mf->read_ahead == 1);
		len_main = coder->longest_match_length;
		matches_count = coder->matches_count;
	}

	const uint8_t *buf = mf_ptr(mf) - 1;
	const uint32_t buf_avail = my_min(mf_avail(mf) + 1, MATCH_LEN_MAX);

	if (buf_avail < 2) {
		*back_res = UINT32_MAX;
		*len_res = 1;
		return;
	}

	if (rep_len == 0) {
		for (uint32_t i = 0; i < REPS; ++i) {
			if (unlikely(coder->reps[i] >= (uint32_t)(buf - mf->buffer)))
				continue;
			const uint8_t *const buf_back = buf - coder->reps[i] - 1;
			if (not_equal_16(buf, buf_back))
				continue;
			const uint32_t len = lzma_memcmplen(
					buf, buf_back, 2, buf_avail);
			if (len >= 16) {
				*back_res = i;
				*len_res = len;
				lzma_mf_gxz_skip_matched(mf, len - 1,
						coder->reps[i]);
				return;
			}
			if (len > rep_len) {
				rep_index = i;
				rep_len = len;
			}
		}
	}

	if (len_main >= nice_len) {
		const uint32_t mdist = coder->matches[matches_count - 1].dist;
		*back_res = mdist + REPS;
		*len_res = len_main;
		lzma_mf_gxz_skip_matched(mf, len_main - 1, mdist);
		return;
	}

	// Score all Pareto match candidates by true bit savings vs. literals
	int32_t best_gain = 0;
	uint32_t best_len = 0;
	uint32_t best_dist = 0;

	for (uint32_t i = 0; i < matches_count; ++i) {
		const uint32_t mlen = coder->matches[i].len;
		const uint32_t mdist = coder->matches[i].dist;
		const int32_t gain = gxz_score_normal_match(
				mlen, mdist, buf, buf - mdist - 1, buf_avail);
		if (gain > best_gain) {
			best_gain = gain;
			best_len = mlen;
			best_dist = mdist;
		}
	}

	// Compare rep match (rep_len >= 2, costing ~6 bits = 48 units) against best normal match
	if (rep_len >= 2) {
		const int32_t rep_gain = (int32_t)rep_len * 18 - 44;
		if (rep_gain >= best_gain && rep_gain > 0) {
			*back_res = rep_index;
			*len_res = rep_len;
			lzma_mf_gxz_skip_matched(mf, rep_len - 1,
					coder->reps[rep_index]);
			return;
		}
	}

	if (best_gain <= 0 || best_len < 2 || buf_avail <= 2) {
		// Short rep0 (1-byte repeat) when current byte matches rep0 byte after a match
		if (!is_literal_state(coder->state)
				&& coder->reps[0] < (uint32_t)(buf - mf->buffer)
				&& *buf == *(buf - coder->reps[0] - 1)) {
			*back_res = 0;
			*len_res = 1;
			return;
		}
		*back_res = UINT32_MAX;
		*len_res = 1;
		return;
	}

	// If match is already strong (>= 20 bp), emit directly without lazy lookahead
	if (best_len >= 20) {
		*back_res = best_dist + REPS;
		*len_res = best_len;
		lzma_mf_gxz_skip_matched(mf, best_len - 1, best_dist);
		return;
	}

	// 1-step lazy lookahead for shorter matches (2..19 bp)
	mf->gxz_rep0_hint = coder->reps[0];
	coder->longest_match_length = mf_find(mf,
			&coder->matches_count, coder->matches);

	const uint8_t *const next_buf = buf + 1;
	const uint32_t next_avail = my_min(mf_avail(mf) + 1, MATCH_LEN_MAX);

	for (uint32_t i = 0; i < REPS; ++i) {
		if (coder->reps[i] < (uint32_t)(next_buf - mf->buffer)
				&& next_avail >= best_len
				&& memcmp(next_buf, next_buf - coder->reps[i] - 1,
					my_max(2u, best_len)) == 0) {
			*back_res = UINT32_MAX;
			*len_res = 1;
			return;
		}
	}

	if (coder->longest_match_length >= 2) {
		const uint32_t nlen = coder->longest_match_length;
		const uint32_t ndist = coder->matches[coder->matches_count - 1].dist;
		const int32_t next_gain = gxz_score_normal_match(
				nlen, ndist, next_buf, next_buf - ndist - 1, next_avail);
		if (next_gain > best_gain + 20) {
			*back_res = UINT32_MAX;
			*len_res = 1;
			return;
		}
	}

	*back_res = best_dist + REPS;
	*len_res = best_len;
	lzma_mf_gxz_skip_matched(mf, best_len - 2, best_dist);
}


extern void
lzma_lzma_optimum_fast(lzma_lzma1_encoder *restrict coder,
		lzma_mf *restrict mf,
		uint32_t *restrict back_res, uint32_t *restrict len_res)
{
	if (coder->gxz_mode != 0) {
		lzma_lzma_optimum_gxz_fast(coder, mf, back_res, len_res);
		return;
	}

	const uint32_t nice_len = mf->nice_len;

	uint32_t len_main;
	uint32_t matches_count;
	if (mf->read_ahead == 0) {
		len_main = mf_find(mf, &matches_count, coder->matches);
	} else {
		assert(mf->read_ahead == 1);
		len_main = coder->longest_match_length;
		matches_count = coder->matches_count;
	}

	const uint8_t *buf = mf_ptr(mf) - 1;
	const uint32_t buf_avail = my_min(mf_avail(mf) + 1, MATCH_LEN_MAX);

	if (buf_avail < 2) {
		// There's not enough input left to encode a match.
		*back_res = UINT32_MAX;
		*len_res = 1;
		return;
	}

	// Look for repeated matches; scan the previous four match distances
	uint32_t rep_len = 0;
	uint32_t rep_index = 0;

	for (uint32_t i = 0; i < REPS; ++i) {
		// Pointer to the beginning of the match candidate
		const uint8_t *const buf_back = buf - coder->reps[i] - 1;

		// If the first two bytes (2 == MATCH_LEN_MIN) do not match,
		// this rep is not useful.
		if (not_equal_16(buf, buf_back))
			continue;

		// The first two bytes matched.
		// Calculate the length of the match.
		const uint32_t len = lzma_memcmplen(
				buf, buf_back, 2, buf_avail);

		// If we have found a repeated match that is at least
		// nice_len long, return it immediately.
		if (len >= nice_len) {
			*back_res = i;
			*len_res = len;
			mf_skip(mf, len - 1);
			return;
		}

		if (len > rep_len) {
			rep_index = i;
			rep_len = len;
		}
	}

	// We didn't find a long enough repeated match. Encode it as a normal
	// match if the match length is at least nice_len.
	if (len_main >= nice_len) {
		*back_res = coder->matches[matches_count - 1].dist + REPS;
		*len_res = len_main;
		mf_skip(mf, len_main - 1);
		return;
	}

	uint32_t back_main = 0;
	if (len_main >= 2) {
		back_main = coder->matches[matches_count - 1].dist;

		while (matches_count > 1 && len_main ==
				coder->matches[matches_count - 2].len + 1) {
			if (!change_pair(coder->matches[
						matches_count - 2].dist,
					back_main))
				break;

			--matches_count;
			len_main = coder->matches[matches_count - 1].len;
			back_main = coder->matches[matches_count - 1].dist;
		}

		if (len_main == 2 && back_main >= 0x80)
			len_main = 1;
	}

	if (rep_len >= 2) {
		if (rep_len + 1 >= len_main
				|| (rep_len + 2 >= len_main
					&& back_main > (UINT32_C(1) << 9))
				|| (rep_len + 3 >= len_main
					&& back_main > (UINT32_C(1) << 15))) {
			*back_res = rep_index;
			*len_res = rep_len;
			mf_skip(mf, rep_len - 1);
			return;
		}
	}

	if (len_main < 2 || buf_avail <= 2) {
		*back_res = UINT32_MAX;
		*len_res = 1;
		return;
	}

	// Get the matches for the next byte. If we find a better match,
	// the current byte is encoded as a literal.
	coder->longest_match_length = mf_find(mf,
			&coder->matches_count, coder->matches);

	if (coder->longest_match_length >= 2) {
		const uint32_t new_dist = coder->matches[
				coder->matches_count - 1].dist;

		if ((coder->longest_match_length >= len_main
					&& new_dist < back_main)
				|| (coder->longest_match_length == len_main + 1
					&& !change_pair(back_main, new_dist))
				|| (coder->longest_match_length > len_main + 1)
				|| (coder->longest_match_length + 1 >= len_main
					&& len_main >= 3
					&& change_pair(new_dist, back_main))) {
			*back_res = UINT32_MAX;
			*len_res = 1;
			return;
		}
	}

	// In contrast to LZMA SDK, dictionary could not have been moved
	// between mf_find() calls, thus it is safe to just increment
	// the old buf pointer instead of recalculating it with mf_ptr().
	++buf;

	const uint32_t limit = my_max(2, len_main - 1);

	for (uint32_t i = 0; i < REPS; ++i) {
		if (memcmp(buf, buf - coder->reps[i] - 1, limit) == 0) {
			*back_res = UINT32_MAX;
			*len_res = 1;
			return;
		}
	}

	*back_res = back_main + REPS;
	*len_res = len_main;
	mf_skip(mf, len_main - 2);
	return;
}
