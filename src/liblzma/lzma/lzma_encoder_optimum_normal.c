// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       lzma_encoder_optimum_normal.c
//
//  Author:     Igor Pavlov
//
///////////////////////////////////////////////////////////////////////////////

#include "lzma_encoder_private.h"
#include "fastpos.h"
#include "memcmplen.h"


////////////
// Prices //
////////////

static inline uint32_t
get_literal_price(const lzma_lzma1_encoder *const coder, const uint32_t pos,
		const uint32_t prev_byte, const bool match_mode,
		uint32_t match_byte, uint32_t symbol)
{
	const probability *const subcoder = literal_subcoder(coder->literal,
			coder->literal_context_bits, coder->literal_mask,
			pos, prev_byte);

	if (!match_mode) {
		uint32_t price = 0;
		uint32_t s = symbol + (UINT32_C(1) << 8);
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[s >> 1], s & 1); s >>= 1;
		price += rc_bit_price(subcoder[1], s & 1);
		return price;
	} else {
		uint32_t price = 0;
		uint32_t offset = 0x100;
		symbol += UINT32_C(1) << 8;

		do {
			match_byte <<= 1;

			const uint32_t match_bit = match_byte & offset;
			const uint32_t subcoder_index
					= offset + match_bit + (symbol >> 8);
			const uint32_t bit = (symbol >> 7) & 1;
			price += rc_bit_price(subcoder[subcoder_index], bit);

			symbol <<= 1;
			offset &= ~(match_byte ^ symbol);

		} while (symbol < (UINT32_C(1) << 16));

		return price;
	}
}


static inline uint32_t
get_len_price(const lzma_length_encoder *const lencoder,
		const uint32_t len, const uint32_t pos_state)
{
	// NOTE: Unlike the other price tables, length prices are updated
	// in lzma_encoder.c
	return lencoder->prices[pos_state][len - MATCH_LEN_MIN];
}


static inline uint32_t
get_short_rep_price(const lzma_lzma1_encoder *const coder,
		const lzma_lzma_state state, const uint32_t pos_state)
{
	return rc_bit_0_price(coder->is_rep0[state])
		+ rc_bit_0_price(coder->is_rep0_long[state][pos_state]);
}


static inline uint32_t
get_pure_rep_price(const lzma_lzma1_encoder *const coder, const uint32_t rep_index,
		const lzma_lzma_state state, uint32_t pos_state)
{
	uint32_t price;

	if (rep_index == 0) {
		price = rc_bit_0_price(coder->is_rep0[state]);
		price += rc_bit_1_price(coder->is_rep0_long[state][pos_state]);
	} else {
		price = rc_bit_1_price(coder->is_rep0[state]);

		if (rep_index == 1) {
			price += rc_bit_0_price(coder->is_rep1[state]);
		} else {
			price += rc_bit_1_price(coder->is_rep1[state]);
			price += rc_bit_price(coder->is_rep2[state],
					rep_index - 2);
		}
	}

	return price;
}


static inline uint32_t
get_rep_price(const lzma_lzma1_encoder *const coder, const uint32_t rep_index,
		const uint32_t len, const lzma_lzma_state state,
		const uint32_t pos_state)
{
	return get_len_price(&coder->rep_len_encoder, len, pos_state)
		+ get_pure_rep_price(coder, rep_index, state, pos_state);
}


static inline uint32_t
get_dist_len_price(const lzma_lzma1_encoder *const coder, const uint32_t dist,
		const uint32_t len, const uint32_t pos_state)
{
	const uint32_t dist_state = get_dist_state(len);
	uint32_t price;

	if (dist < FULL_DISTANCES) {
		price = coder->dist_prices[dist_state][dist];
	} else {
		const uint32_t dist_slot = get_dist_slot_2(dist);
		price = coder->dist_slot_prices[dist_state][dist_slot]
				+ coder->align_prices[dist & ALIGN_MASK];
	}

	price += get_len_price(&coder->match_len_encoder, len, pos_state);

	return price;
}


static void
fill_dist_prices(lzma_lzma1_encoder *coder)
{
	for (uint32_t dist_state = 0; dist_state < DIST_STATES; ++dist_state) {

		uint32_t *const dist_slot_prices
				= coder->dist_slot_prices[dist_state];

		// Price to encode the dist_slot.
		for (uint32_t dist_slot = 0;
				dist_slot < coder->dist_table_size; ++dist_slot)
			dist_slot_prices[dist_slot] = rc_bittree_price(
					coder->dist_slot[dist_state],
					DIST_SLOT_BITS, dist_slot);

		// For matches with distance >= FULL_DISTANCES, add the price
		// of the direct bits part of the match distance. (Align bits
		// are handled by fill_align_prices()).
		for (uint32_t dist_slot = DIST_MODEL_END;
				dist_slot < coder->dist_table_size;
				++dist_slot)
			dist_slot_prices[dist_slot] += rc_direct_price(
					((dist_slot >> 1) - 1) - ALIGN_BITS);

		// Distances in the range [0, 3] are fully encoded with
		// dist_slot, so they are used for coder->dist_prices
		// as is.
		for (uint32_t i = 0; i < DIST_MODEL_START; ++i)
			coder->dist_prices[dist_state][i]
					= dist_slot_prices[i];
	}

	// Distances in the range [4, 127] depend on dist_slot and
	// dist_special. We do this in a loop separate from the above
	// loop to avoid redundant calls to get_dist_slot().
	for (uint32_t i = DIST_MODEL_START; i < FULL_DISTANCES; ++i) {
		const uint32_t dist_slot = get_dist_slot(i);
		const uint32_t footer_bits = ((dist_slot >> 1) - 1);
		const uint32_t base = (2 | (dist_slot & 1)) << footer_bits;
		const uint32_t price = rc_bittree_reverse_price(
				coder->dist_special + base - dist_slot - 1,
				footer_bits, i - base);

		for (uint32_t dist_state = 0; dist_state < DIST_STATES;
				++dist_state)
			coder->dist_prices[dist_state][i]
					= price + coder->dist_slot_prices[
						dist_state][dist_slot];
	}

	coder->match_price_count = 0;
	return;
}


static void
fill_align_prices(lzma_lzma1_encoder *coder)
{
	for (uint32_t i = 0; i < ALIGN_SIZE; ++i)
		coder->align_prices[i] = rc_bittree_reverse_price(
				coder->dist_align, ALIGN_BITS, i);

	coder->align_price_count = 0;
	return;
}


/////////////
// Optimal //
/////////////

static inline void
make_literal(lzma_optimal *optimal)
{
	optimal->back_prev = UINT32_MAX;
	optimal->prev_1_is_literal = false;
}


static inline void
make_short_rep(lzma_optimal *optimal)
{
	optimal->back_prev = 0;
	optimal->prev_1_is_literal = false;
}


#define is_short_rep(optimal) \
	((optimal).back_prev == 0)


static void
backward(lzma_lzma1_encoder *restrict coder, uint32_t *restrict len_res,
		uint32_t *restrict back_res, uint32_t cur)
{
	coder->opts_end_index = cur;

	uint32_t pos_mem = coder->opts[cur].pos_prev;
	uint32_t back_mem = coder->opts[cur].back_prev;

	do {
		if (coder->opts[cur].prev_1_is_literal) {
			make_literal(&coder->opts[pos_mem]);
			coder->opts[pos_mem].pos_prev = pos_mem - 1;

			if (coder->opts[cur].prev_2) {
				coder->opts[pos_mem - 1].prev_1_is_literal
						= false;
				coder->opts[pos_mem - 1].pos_prev
						= coder->opts[cur].pos_prev_2;
				coder->opts[pos_mem - 1].back_prev
						= coder->opts[cur].back_prev_2;
			}
		}

		const uint32_t pos_prev = pos_mem;
		const uint32_t back_cur = back_mem;

		back_mem = coder->opts[pos_prev].back_prev;
		pos_mem = coder->opts[pos_prev].pos_prev;

		coder->opts[pos_prev].back_prev = back_cur;
		coder->opts[pos_prev].pos_prev = cur;
		cur = pos_prev;

	} while (cur != 0);

	coder->opts_current_index = coder->opts[0].pos_prev;
	*len_res = coder->opts[0].pos_prev;
	*back_res = coder->opts[0].back_prev;

	return;
}


//////////
// Main //
//////////

static inline uint32_t
helper1(lzma_lzma1_encoder *restrict coder, lzma_mf *restrict mf,
		uint32_t *restrict back_res, uint32_t *restrict len_res,
		uint32_t position)
{
	const uint32_t nice_len = mf->nice_len;

	uint32_t len_main;
	uint32_t matches_count;

	if (mf->read_ahead == 0) {
		const uint32_t avail_pre = mf_avail(mf);
		if (avail_pre >= nice_len) {
			const uint32_t max_len = my_min(avail_pre, MATCH_LEN_MAX);
			const uint8_t *const buf_pre = mf_ptr(mf);
			uint32_t best_rep_len = 0;
			uint32_t best_rep_idx = 0;

			// Check rep0 first; if it hits MATCH_LEN_MAX we can skip reps 1..3.
			const uint8_t *const b0 = buf_pre - coder->reps[0] - 1;
			if (!not_equal_16(buf_pre, b0)) {
				best_rep_len = lzma_memcmplen(buf_pre, b0, 2, max_len);
				if (best_rep_len == max_len) {
					*back_res = 0;
					*len_res = best_rep_len;
					mf->last_match_dist = coder->reps[0];
					mf_skip(mf, best_rep_len);
					return UINT32_MAX;
				}
			}

			for (uint32_t i = 1; i < REPS; ++i) {
				const uint8_t *const bi = buf_pre - coder->reps[i] - 1;
				if (not_equal_16(buf_pre, bi))
					continue;
				const uint32_t rlen = lzma_memcmplen(buf_pre, bi, 2, max_len);
				if (rlen > best_rep_len) {
					best_rep_len = rlen;
					best_rep_idx = i;
					if (rlen == max_len)
						break;
				}
			}

			const uint32_t rep_fast_min = !mf->use_dna_mf ? nice_len
					: (mf->dna_profile == 1 ? 128U
						: (mf->dna_profile == 2 ? 12U : 16U));
			if (best_rep_len >= rep_fast_min
					|| (mf->use_dna_mf && mf->dna_profile != 1
						&& best_rep_idx == 0
						&& best_rep_len >= 8
						&& best_rep_len + 10 <= max_len
						&& read64ne(buf_pre + best_rep_len + 1)
							== read64ne(b0 + best_rep_len + 1))) {
				*back_res = best_rep_idx;
				*len_res = best_rep_len;
				mf->last_match_dist = coder->reps[best_rep_idx];
				mf_skip(mf, best_rep_len);
				return UINT32_MAX;
			}

			// Clonal DNA mutation fast paths (ZERO mf_find / ZERO DRAM misses):
			// Disabled in --small (dna_profile == 1) for full optimal DP.
			if (mf->use_dna_mf && mf->dna_profile != 1
					&& best_rep_len < 6 && buf_pre[0] != b0[0]
					&& max_len >= 28) {
				// 1-bp, 2-bp, or 3-bp SNP followed by >=24 bp rep0 continuation
				if ((read64ne(buf_pre + 1) == read64ne(b0 + 1)
							&& read64ne(buf_pre + 9) == read64ne(b0 + 9)
							&& read64ne(buf_pre + 17) == read64ne(b0 + 17))
						|| (read64ne(buf_pre + 2) == read64ne(b0 + 2)
							&& read64ne(buf_pre + 10) == read64ne(b0 + 10)
							&& read64ne(buf_pre + 18) == read64ne(b0 + 18))
						|| (read64ne(buf_pre + 3) == read64ne(b0 + 3)
							&& read64ne(buf_pre + 11) == read64ne(b0 + 11)
							&& read64ne(buf_pre + 19) == read64ne(b0 + 19))) {
					*back_res = UINT32_MAX;
					*len_res = 1;
					mf->last_match_dist = coder->reps[0];
					mf_skip(mf, 1);
					return UINT32_MAX;
				}
				// 1-bp deletion (dist = reps[0] - 1)
				if (coder->reps[0] >= 1
						&& read64ne(buf_pre) == read64ne(b0 + 1)
						&& read64ne(buf_pre + 8) == read64ne(b0 + 9)
						&& read64ne(buf_pre + 16) == read64ne(b0 + 17)) {
					const uint32_t dlen = lzma_memcmplen(
							buf_pre, b0 + 1, 24, max_len);
					const uint32_t ndist = coder->reps[0] - 1;
					*back_res = ndist + REPS;
					*len_res = dlen;
					mf->last_match_dist = ndist;
					mf_skip(mf, dlen);
					return UINT32_MAX;
				}
				// 1-bp insertion landing (dist = reps[0] + 1)
				if (coder->reps[0] + 2 <= mf->read_pos
						&& coder->reps[0] + 2 < mf->cyclic_size) {
					if (read64ne(buf_pre) == read64ne(b0 - 1)
							&& read64ne(buf_pre + 8) == read64ne(b0 + 7)
							&& read64ne(buf_pre + 16) == read64ne(b0 + 15)) {
						const uint32_t dlen = lzma_memcmplen(
								buf_pre, b0 - 1, 24, max_len);
						const uint32_t ndist = coder->reps[0] + 1;
						*back_res = ndist + REPS;
						*len_res = dlen;
						mf->last_match_dist = ndist;
						mf_skip(mf, dlen);
						return UINT32_MAX;
					}
					if (read64ne(buf_pre + 1) == read64ne(b0)
							&& read64ne(buf_pre + 9) == read64ne(b0 + 8)
							&& read64ne(buf_pre + 17) == read64ne(b0 + 16)) {
						*back_res = UINT32_MAX;
						*len_res = 1;
						mf->last_match_dist = coder->reps[0] + 1;
						mf_skip(mf, 1);
						return UINT32_MAX;
					}
				}
			}
		}

		len_main = mf_find(mf, &matches_count, coder->matches);
	} else {
		assert(mf->read_ahead == 1);
		len_main = coder->longest_match_length;
		matches_count = coder->matches_count;
	}

	const uint32_t buf_avail = my_min(mf_avail(mf) + 1, MATCH_LEN_MAX);
	if (buf_avail < 2) {
		*back_res = UINT32_MAX;
		*len_res = 1;
		return UINT32_MAX;
	}

	const uint8_t *const buf = mf_ptr(mf) - 1;

	uint32_t rep_lens[REPS];
	uint32_t rep_max_index = 0;

	for (uint32_t i = 0; i < REPS; ++i) {
		const uint8_t *const buf_back = buf - coder->reps[i] - 1;

		if (not_equal_16(buf, buf_back)) {
			rep_lens[i] = 0;
			continue;
		}

		rep_lens[i] = lzma_memcmplen(buf, buf_back, 2, buf_avail);

		if (rep_lens[i] > rep_lens[rep_max_index])
			rep_max_index = i;
	}

	const uint32_t rep_accept = !mf->use_dna_mf ? nice_len
			: (mf->dna_profile == 1 ? 128U
				: (mf->dna_profile == 2 ? 12U : 16U));
	const uint32_t match_accept = (mf->use_dna_mf && mf->dna_profile == 1)
			? 128U : nice_len;

	if (rep_lens[rep_max_index] >= rep_accept) {
		*back_res = rep_max_index;
		*len_res = rep_lens[rep_max_index];
		mf->last_match_dist = coder->reps[rep_max_index];
		mf_skip(mf, *len_res - 1);
		return UINT32_MAX;
	}


	if (len_main >= match_accept) {
		const uint32_t dist_main = coder->matches[matches_count - 1].dist;
		*back_res = dist_main + REPS;
		*len_res = len_main;
		mf->last_match_dist = dist_main;
		mf_skip(mf, len_main - 1);
		return UINT32_MAX;
	}

	// Medium match 1-byte lazy fast accept (disabled in --small for full DP).
	// Balanced (profile 0): len >= 16.
	// --fast (profile 2): len >= 16, or distance-gated len >= 14 (dist < 512 KiB).
	const bool lazy_ok = mf->use_dna_mf && mf->dna_profile != 1
			&& matches_count > 0 && buf_avail > 2 && mf_avail(mf) >= 1
			&& rep_lens[rep_max_index] + 4 < len_main
			&& (len_main >= 16U
				|| (mf->dna_profile == 2 && len_main >= 14U
					&& coder->matches[matches_count - 1].dist < (UINT32_C(1) << 19)));
	if (lazy_ok) {
		uint32_t mlen = len_main;
		uint32_t dist_main = coder->matches[matches_count - 1].dist;
		if (matches_count > 1 && mlen < nice_len
				&& mlen == coder->matches[matches_count - 2].len + 1
				&& coder->matches[matches_count - 2].dist < (dist_main >> 7)) {
			mlen = coder->matches[matches_count - 2].len;
			dist_main = coder->matches[matches_count - 2].dist;
		}

		bool pos0_has_snp_ext = false;
		if (mlen + 10 <= buf_avail) {
			const uint8_t *const bb0 = buf - dist_main - 1;
			if (read64ne(buf + mlen + 1) == read64ne(bb0 + mlen + 1))
				pos0_has_snp_ext = true;
		}

		uint32_t next_mc;
		const uint32_t next_len = mf_find(mf, &next_mc, coder->matches);
		coder->longest_match_length = next_len;
		coder->matches_count = next_mc;

		bool pos1_better = false;
		if (!pos0_has_snp_ext) {
			pos1_better = (next_len > mlen + 1)
					|| (next_len == mlen + 1 && next_mc > 0
						&& coder->matches[next_mc - 1].dist < dist_main)
					|| (next_len == mlen && next_mc > 0
						&& coder->matches[next_mc - 1].dist < (dist_main >> 7));

			if (!pos1_better && next_len >= 10 && next_mc > 0
					&& next_len + 11 <= buf_avail) {
				const uint8_t *const buf1 = buf + 1;
				const uint8_t *const bb1 = buf1
						- coder->matches[next_mc - 1].dist - 1;
				if (read64ne(buf1 + next_len + 1)
						== read64ne(bb1 + next_len + 1))
					pos1_better = true;
			}
		}

		if (!pos1_better) {
			const uint8_t *const buf1 = buf + 1;
			const uint32_t b1_avail = buf_avail - 1;
			for (uint32_t i = 0; i < REPS; ++i) {
				const uint8_t *const bb = buf1 - coder->reps[i] - 1;
				if (!not_equal_16(buf1, bb)) {
					const uint32_t rl = lzma_memcmplen(
							buf1, bb, 2, b1_avail);
					if (rl + 4 >= mlen
							|| (rl >= 8 && rl + 10 <= b1_avail
								&& read64ne(buf1 + rl + 1)
									== read64ne(bb + rl + 1))) {
						pos1_better = true;
						break;
					}
				}
			}
		}

		if (pos1_better) {
			const uint8_t cb = *buf;
			const uint8_t mb = *(buf - coder->reps[0] - 1);
			if (cb == mb) {
				const uint32_t ps = position & coder->pos_mask;
				const uint32_t lp = rc_bit_0_price(
						coder->is_match[coder->state][ps])
						+ get_literal_price(coder, position, buf[-1],
							!is_literal_state(coder->state), mb, cb);
				const uint32_t sp = rc_bit_1_price(
						coder->is_match[coder->state][ps])
						+ rc_bit_1_price(coder->is_rep[coder->state])
						+ get_short_rep_price(coder, coder->state, ps);
				*back_res = (sp < lp) ? 0 : UINT32_MAX;
			} else {
				*back_res = UINT32_MAX;
			}
			*len_res = 1;
			return UINT32_MAX;
		}

		*back_res = dist_main + REPS;
		*len_res = mlen;
		mf->last_match_dist = dist_main;
		mf_skip(mf, mlen - 2);
		return UINT32_MAX;
	}

	const uint8_t current_byte = *buf;
	const uint8_t match_byte = *(buf - coder->reps[0] - 1);

	if (len_main < 2 && current_byte != match_byte
			&& rep_lens[rep_max_index] < 2) {
		*back_res = UINT32_MAX;
		*len_res = 1;
		return UINT32_MAX;
	}

	coder->opts[0].state = coder->state;

	const uint32_t pos_state = position & coder->pos_mask;

	coder->opts[1].price = rc_bit_0_price(
				coder->is_match[coder->state][pos_state])
			+ get_literal_price(coder, position, buf[-1],
				!is_literal_state(coder->state),
				match_byte, current_byte);

	make_literal(&coder->opts[1]);

	const uint32_t match_price = rc_bit_1_price(
			coder->is_match[coder->state][pos_state]);
	const uint32_t rep_match_price = match_price
			+ rc_bit_1_price(coder->is_rep[coder->state]);

	if (match_byte == current_byte) {
		const uint32_t short_rep_price = rep_match_price
				+ get_short_rep_price(
					coder, coder->state, pos_state);

		if (short_rep_price < coder->opts[1].price) {
			coder->opts[1].price = short_rep_price;
			make_short_rep(&coder->opts[1]);
		}
	}

	const uint32_t len_end = my_max(len_main, rep_lens[rep_max_index]);

	if (len_end < 2) {
		*back_res = coder->opts[1].back_prev;
		*len_res = 1;
		return UINT32_MAX;
	}

	coder->opts[1].pos_prev = 0;

	for (uint32_t i = 0; i < REPS; ++i)
		coder->opts[0].backs[i] = coder->reps[i];

	uint32_t len = len_end;
	do {
		coder->opts[len].price = RC_INFINITY_PRICE;
	} while (--len >= 2);


	for (uint32_t i = 0; i < REPS; ++i) {
		uint32_t rep_len = rep_lens[i];
		if (rep_len < 2)
			continue;

		const uint32_t price = rep_match_price + get_pure_rep_price(
				coder, i, coder->state, pos_state);

		do {
			const uint32_t cur_and_len_price = price
					+ get_len_price(
						&coder->rep_len_encoder,
						rep_len, pos_state);

			if (cur_and_len_price < coder->opts[rep_len].price) {
				coder->opts[rep_len].price = cur_and_len_price;
				coder->opts[rep_len].pos_prev = 0;
				coder->opts[rep_len].back_prev = i;
				coder->opts[rep_len].prev_1_is_literal = false;
			}
		} while (--rep_len >= 2);
	}


	const uint32_t normal_match_price = match_price
			+ rc_bit_0_price(coder->is_rep[coder->state]);

	len = rep_lens[0] >= 2 ? rep_lens[0] + 1 : 2;
	if (len <= len_main) {
		uint32_t i = 0;
		while (len > coder->matches[i].len)
			++i;

		for(; ; ++len) {
			const uint32_t dist = coder->matches[i].dist;
			const uint32_t cur_and_len_price = normal_match_price
					+ get_dist_len_price(coder,
						dist, len, pos_state);

			if (cur_and_len_price < coder->opts[len].price) {
				coder->opts[len].price = cur_and_len_price;
				coder->opts[len].pos_prev = 0;
				coder->opts[len].back_prev = dist + REPS;
				coder->opts[len].prev_1_is_literal = false;
			}

			if (len == coder->matches[i].len)
				if (++i == matches_count)
					break;
		}
	}

	return len_end;
}


static inline uint32_t
helper2(lzma_lzma1_encoder *coder, uint32_t *reps, const uint8_t *buf,
		uint32_t len_end, uint32_t position, const uint32_t cur,
		const uint32_t nice_len, const uint32_t buf_avail_full,
		const bool fast_dp)
{
	uint32_t matches_count = coder->matches_count;
	uint32_t new_len = coder->longest_match_length;
	uint32_t pos_prev = coder->opts[cur].pos_prev;
	lzma_lzma_state state;

	if (coder->opts[cur].prev_1_is_literal) {
		--pos_prev;

		if (coder->opts[cur].prev_2) {
			state = coder->opts[coder->opts[cur].pos_prev_2].state;

			if (coder->opts[cur].back_prev_2 < REPS)
				update_long_rep(state);
			else
				update_match(state);

		} else {
			state = coder->opts[pos_prev].state;
		}

		update_literal(state);

	} else {
		state = coder->opts[pos_prev].state;
	}

	if (pos_prev == cur - 1) {
		if (is_short_rep(coder->opts[cur]))
			update_short_rep(state);
		else
			update_literal(state);
	} else {
		uint32_t pos;
		if (coder->opts[cur].prev_1_is_literal
				&& coder->opts[cur].prev_2) {
			pos_prev = coder->opts[cur].pos_prev_2;
			pos = coder->opts[cur].back_prev_2;
			update_long_rep(state);
		} else {
			pos = coder->opts[cur].back_prev;
			if (pos < REPS)
				update_long_rep(state);
			else
				update_match(state);
		}

		if (pos < REPS) {
			reps[0] = coder->opts[pos_prev].backs[pos];

			uint32_t i;
			for (i = 1; i <= pos; ++i)
				reps[i] = coder->opts[pos_prev].backs[i - 1];

			for (; i < REPS; ++i)
				reps[i] = coder->opts[pos_prev].backs[i];

		} else {
			reps[0] = pos - REPS;

			for (uint32_t i = 1; i < REPS; ++i)
				reps[i] = coder->opts[pos_prev].backs[i - 1];
		}
	}

	coder->opts[cur].state = state;

	for (uint32_t i = 0; i < REPS; ++i)
		coder->opts[cur].backs[i] = reps[i];

	const uint32_t cur_price = coder->opts[cur].price;

	const uint8_t current_byte = *buf;
	const uint8_t match_byte = *(buf - reps[0] - 1);

	const uint32_t pos_state = position & coder->pos_mask;

	const uint32_t cur_and_1_price = cur_price
			+ rc_bit_0_price(coder->is_match[state][pos_state])
			+ get_literal_price(coder, position, buf[-1],
			!is_literal_state(state), match_byte, current_byte);

	bool next_is_literal = false;

	if (cur_and_1_price < coder->opts[cur + 1].price) {
		coder->opts[cur + 1].price = cur_and_1_price;
		coder->opts[cur + 1].pos_prev = cur;
		make_literal(&coder->opts[cur + 1]);
		next_is_literal = true;
	}

	const uint32_t match_price = cur_price
			+ rc_bit_1_price(coder->is_match[state][pos_state]);
	const uint32_t rep_match_price = match_price
			+ rc_bit_1_price(coder->is_rep[state]);

	if (match_byte == current_byte
			&& !(coder->opts[cur + 1].pos_prev < cur
				&& coder->opts[cur + 1].back_prev == 0)) {

		const uint32_t short_rep_price = rep_match_price
				+ get_short_rep_price(coder, state, pos_state);

		if (short_rep_price <= coder->opts[cur + 1].price) {
			coder->opts[cur + 1].price = short_rep_price;
			coder->opts[cur + 1].pos_prev = cur;
			make_short_rep(&coder->opts[cur + 1]);
			next_is_literal = true;
		}
	}

	if (buf_avail_full < 2)
		return len_end;

	const uint32_t buf_avail = my_min(buf_avail_full, nice_len);

	if (!next_is_literal && match_byte != current_byte) { // speed optimization
		// try literal + rep0
		const uint8_t *const buf_back = buf - reps[0] - 1;
		const uint32_t limit = my_min(buf_avail_full, nice_len + 1);

		const uint32_t len_test = lzma_memcmplen(buf, buf_back, 1, limit) - 1;

		if (len_test >= 2) {
			lzma_lzma_state state_2 = state;
			update_literal(state_2);

			const uint32_t pos_state_next = (position + 1) & coder->pos_mask;
			const uint32_t next_rep_match_price = cur_and_1_price
					+ rc_bit_1_price(coder->is_match[state_2][pos_state_next])
					+ rc_bit_1_price(coder->is_rep[state_2]);

			//for (; len_test >= 2; --len_test) {
			const uint32_t offset = cur + 1 + len_test;

			while (len_end < offset)
				coder->opts[++len_end].price = RC_INFINITY_PRICE;

			const uint32_t cur_and_len_price = next_rep_match_price
					+ get_rep_price(coder, 0, len_test,
						state_2, pos_state_next);

			if (cur_and_len_price < coder->opts[offset].price) {
				coder->opts[offset].price = cur_and_len_price;
				coder->opts[offset].pos_prev = cur + 1;
				coder->opts[offset].back_prev = 0;
				coder->opts[offset].prev_1_is_literal = true;
				coder->opts[offset].prev_2 = false;
			}
			//}
		}
	}


	uint32_t start_len = 2; // speed optimization

	for (uint32_t rep_index = 0; rep_index < REPS; ++rep_index) {
		const uint8_t *const buf_back = buf - reps[rep_index] - 1;
		if (not_equal_16(buf, buf_back))
			continue;

		uint32_t len_test = lzma_memcmplen(buf, buf_back, 2, buf_avail);

		while (len_end < cur + len_test)
			coder->opts[++len_end].price = RC_INFINITY_PRICE;

		const uint32_t len_test_temp = len_test;
		const uint32_t price = rep_match_price + get_pure_rep_price(
				coder, rep_index, state, pos_state);

		do {
			const uint32_t cur_and_len_price = price
					+ get_len_price(&coder->rep_len_encoder,
							len_test, pos_state);

			if (cur_and_len_price < coder->opts[cur + len_test].price) {
				coder->opts[cur + len_test].price = cur_and_len_price;
				coder->opts[cur + len_test].pos_prev = cur;
				coder->opts[cur + len_test].back_prev = rep_index;
				coder->opts[cur + len_test].prev_1_is_literal = false;
			}
		} while (--len_test >= 2);

		len_test = len_test_temp;

		if (rep_index == 0)
			start_len = len_test + 1;


		uint32_t len_test_2 = len_test + 1;
		const uint32_t limit = my_min(buf_avail_full,
				len_test_2 + nice_len);
		// Fast 2-byte guard avoids memcmplen when next bytes mismatch
		if (len_test_2 + 1 < limit
				&& !not_equal_16(buf + len_test_2, buf_back + len_test_2)) {
			len_test_2 = lzma_memcmplen(buf, buf_back,
					len_test_2 + 2, limit) - (len_test + 1);
		} else {
			len_test_2 = 0;
		}

		if (len_test_2 >= 2) {
			lzma_lzma_state state_2 = state;
			update_long_rep(state_2);

			uint32_t pos_state_next = (position + len_test) & coder->pos_mask;

			const uint32_t cur_and_len_literal_price = price
					+ get_len_price(&coder->rep_len_encoder,
						len_test, pos_state)
					+ rc_bit_0_price(coder->is_match[state_2][pos_state_next])
					+ get_literal_price(coder, position + len_test,
						buf[len_test - 1], true,
						buf_back[len_test], buf[len_test]);

			update_literal(state_2);

			pos_state_next = (position + len_test + 1) & coder->pos_mask;

			const uint32_t next_rep_match_price = cur_and_len_literal_price
					+ rc_bit_1_price(coder->is_match[state_2][pos_state_next])
					+ rc_bit_1_price(coder->is_rep[state_2]);

			//for(; len_test_2 >= 2; len_test_2--) {
			const uint32_t offset = cur + len_test + 1 + len_test_2;

			while (len_end < offset)
				coder->opts[++len_end].price = RC_INFINITY_PRICE;

			const uint32_t cur_and_len_price = next_rep_match_price
					+ get_rep_price(coder, 0, len_test_2,
						state_2, pos_state_next);

			if (cur_and_len_price < coder->opts[offset].price) {
				coder->opts[offset].price = cur_and_len_price;
				coder->opts[offset].pos_prev = cur + len_test + 1;
				coder->opts[offset].back_prev = 0;
				coder->opts[offset].prev_1_is_literal = true;
				coder->opts[offset].prev_2 = true;
				coder->opts[offset].pos_prev_2 = cur;
				coder->opts[offset].back_prev_2 = rep_index;
			}
			//}
		}
	}


	//for (uint32_t len_test = 2; len_test <= new_len; ++len_test)
	if (new_len > buf_avail) {
		new_len = buf_avail;

		matches_count = 0;
		while (new_len > coder->matches[matches_count].len)
			++matches_count;

		coder->matches[matches_count++].len = new_len;
	}


	if (new_len >= start_len) {
		const uint32_t normal_match_price = match_price
				+ rc_bit_0_price(coder->is_rep[state]);

		while (len_end < cur + new_len)
			coder->opts[++len_end].price = RC_INFINITY_PRICE;

		uint32_t i = 0;
		while (start_len > coder->matches[i].len)
			++i;

		// Hoist distance price per match candidate (dist_state=3 is constant
		// for all len_test >= 5, avoiding repeated get_dist_slot_2 lookups!)
		const uint32_t *const mlen_prices
				= coder->match_len_encoder.prices[pos_state];
		uint32_t len_test = start_len;
		for (; i < matches_count; ++i) {
			const uint32_t cur_back = coder->matches[i].dist;
			const uint32_t cur_mlen = coder->matches[i].len;
			const uint32_t dist_base_3 = normal_match_price
					+ (cur_back < FULL_DISTANCES
						? coder->dist_prices[DIST_STATES - 1][cur_back]
						: (coder->dist_slot_prices[DIST_STATES - 1][
								get_dist_slot_2(cur_back)]
							+ coder->align_prices[cur_back & ALIGN_MASK]));

			// Skip futile len 2..4 when distance is large (>= 1024),
			// and futile len 5..7 when distance >= 16 KiB!
			if (len_test < 5 && cur_back >= 1024 && cur_mlen >= 5)
				len_test = 5;
			if (len_test < 8 && cur_back >= 16384 && cur_mlen >= 8)
				len_test = 8;

			uint32_t cur_and_len_price = 0;
			for (; len_test <= cur_mlen; ++len_test) {
				if (len_test < 5) {
					cur_and_len_price = normal_match_price
							+ get_dist_len_price(coder,
								cur_back, len_test, pos_state);
				} else {
					cur_and_len_price = dist_base_3
							+ mlen_prices[len_test - MATCH_LEN_MIN];
				}

				if (cur_and_len_price < coder->opts[cur + len_test].price) {
					coder->opts[cur + len_test].price = cur_and_len_price;
					coder->opts[cur + len_test].pos_prev = cur;
					coder->opts[cur + len_test].back_prev
							= cur_back + REPS;
					coder->opts[cur + len_test].prev_1_is_literal = false;
				}
			}

			// Try Match + Literal + Rep0 at cur_mlen (essential for DNA SNPs!)
			if (cur_mlen >= 6) {
				(void)fast_dp;
				const uint8_t *const buf_back = buf - cur_back - 1;
				uint32_t len_test_2 = cur_mlen + 1;
				const uint32_t limit = my_min(buf_avail_full,
						len_test_2 + nice_len);

				if (len_test_2 + 1 < limit
						&& !not_equal_16(buf + len_test_2,
							buf_back + len_test_2)) {
					len_test_2 = lzma_memcmplen(buf, buf_back,
							len_test_2 + 2, limit) - (cur_mlen + 1);

					lzma_lzma_state state_2 = state;
					update_match(state_2);
					uint32_t pos_state_next
							= (position + cur_mlen) & coder->pos_mask;

					const uint32_t cur_and_len_literal_price = cur_and_len_price
							+ rc_bit_0_price(
								coder->is_match[state_2][pos_state_next])
							+ get_literal_price(coder,
								position + cur_mlen,
								buf[cur_mlen - 1],
								true,
								buf_back[cur_mlen],
								buf[cur_mlen]);

					update_literal(state_2);
					pos_state_next = (pos_state_next + 1) & coder->pos_mask;

					const uint32_t next_rep_match_price
							= cur_and_len_literal_price
							+ rc_bit_1_price(
								coder->is_match[state_2][pos_state_next])
							+ rc_bit_1_price(coder->is_rep[state_2]);

					const uint32_t offset = cur + cur_mlen + 1 + len_test_2;

					while (len_end < offset)
						coder->opts[++len_end].price = RC_INFINITY_PRICE;

					const uint32_t cand_price = next_rep_match_price
							+ get_rep_price(coder, 0, len_test_2,
								state_2, pos_state_next);

					if (cand_price < coder->opts[offset].price) {
						coder->opts[offset].price = cand_price;
						coder->opts[offset].pos_prev = cur + cur_mlen + 1;
						coder->opts[offset].back_prev = 0;
						coder->opts[offset].prev_1_is_literal = true;
						coder->opts[offset].prev_2 = true;
						coder->opts[offset].pos_prev_2 = cur;
						coder->opts[offset].back_prev_2
								= cur_back + REPS;
					}
				}
			}
		}
	}

	return len_end;
}


extern void
lzma_lzma_optimum_normal(lzma_lzma1_encoder *restrict coder,
		lzma_mf *restrict mf,
		uint32_t *restrict back_res, uint32_t *restrict len_res,
		uint32_t position)
{
	// If we have symbols pending, return the next pending symbol.
	if (coder->opts_end_index != coder->opts_current_index) {
		assert(mf->read_ahead > 0);
		*len_res = coder->opts[coder->opts_current_index].pos_prev
				- coder->opts_current_index;
		*back_res = coder->opts[coder->opts_current_index].back_prev;
		coder->opts_current_index = coder->opts[
				coder->opts_current_index].pos_prev;
		return;
	}

	// Update the price tables.
	if (mf->read_ahead == 0) {
		if (coder->match_price_count >= (1 << 7))
			fill_dist_prices(coder);

		if (coder->align_price_count >= ALIGN_SIZE)
			fill_align_prices(coder);
	}

	uint32_t len_end = helper1(coder, mf, back_res, len_res, position);
	if (len_end == UINT32_MAX)
		return;

	uint32_t reps[REPS];
	memcpy(reps, coder->reps, sizeof(reps));

	const uint32_t break_len = !mf->use_dna_mf ? mf->nice_len
			: (mf->dna_profile == 1 ? 128U
				: (mf->dna_profile == 2 ? 20U : 24U));
	const bool fast_dp = (mf->use_dna_mf && mf->dna_profile == 2);

	uint32_t cur;
	for (cur = 1; cur < len_end; ++cur) {
		assert(cur < OPTS);

		coder->longest_match_length = mf_find(
				mf, &coder->matches_count, coder->matches);

		if (coder->longest_match_length >= break_len)
			break;

		len_end = helper2(coder, reps, mf_ptr(mf) - 1, len_end,
				position + cur, cur, mf->nice_len,
				my_min(mf_avail(mf) + 1, OPTS - 1 - cur),
				fast_dp);
	}

	backward(coder, len_res, back_res, cur);
	return;
}
