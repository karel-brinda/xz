// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       lz_encoder_mf.c
/// \brief      Match finders
///
//  Authors:    Igor Pavlov
//              Lasse Collin
//
///////////////////////////////////////////////////////////////////////////////

#include "lz_encoder.h"
#include "lz_encoder_hash.h"
#include "memcmplen.h"


/// \brief      Find matches starting from the current byte
///
/// \return     The length of the longest match found
extern uint32_t
lzma_mf_find(lzma_mf *mf, uint32_t *count_ptr, lzma_match *matches)
{
	// Call the match finder. It returns the number of length-distance
	// pairs found.
	// FIXME: Minimum count is zero, what _exactly_ is the maximum?
	const uint32_t count = mf->find(mf, matches);

	// Length of the longest match; assume that no matches were found
	// and thus the maximum length is zero.
	uint32_t len_best = 0;

	if (count > 0) {
#ifndef NDEBUG
		// Validate the matches.
		for (uint32_t i = 0; i < count; ++i) {
			assert(matches[i].len <= mf->nice_len);
			assert(matches[i].dist < mf->read_pos);
			assert(memcmp(mf_ptr(mf) - 1,
				mf_ptr(mf) - matches[i].dist - 2,
				matches[i].len) == 0);
		}
#endif

		// The last used element in the array contains
		// the longest match.
		len_best = matches[count - 1].len;

		// If a match of maximum search length was found, try to
		// extend the match to maximum possible length.
		if (len_best == mf->nice_len) {
			// The limit for the match length is either the
			// maximum match length supported by the LZ-based
			// encoder or the number of bytes left in the
			// dictionary, whichever is smaller.
			uint32_t limit = mf_avail(mf) + 1;
			if (limit > mf->match_len_max)
				limit = mf->match_len_max;

			// Pointer to the byte we just ran through
			// the match finder.
			const uint8_t *p1 = mf_ptr(mf) - 1;

			// Pointer to the beginning of the match. We need -1
			// here because the match distances are zero based.
			const uint8_t *p2 = p1 - matches[count - 1].dist - 1;

			len_best = lzma_memcmplen(p1, p2, len_best, limit);
		}
	}

	*count_ptr = count;

	// Finally update the read position to indicate that match finder was
	// run for this dictionary offset.
	++mf->read_ahead;

	return len_best;
}


/// Hash value to indicate unused element in the hash. Since we start the
/// positions from dict_size + 1, zero is always too far to qualify
/// as usable match position.
#define EMPTY_HASH_VALUE 0


/// Normalization must be done when lzma_mf.offset + lzma_mf.read_pos
/// reaches MUST_NORMALIZE_POS.
#define MUST_NORMALIZE_POS UINT32_MAX


/// \brief      Normalizes hash values
///
/// The hash arrays store positions of match candidates. The positions are
/// relative to an arbitrary offset that is not the same as the absolute
/// offset in the input stream. The relative position of the current byte
/// is lzma_mf.offset + lzma_mf.read_pos. The distances of the matches are
/// the differences of the current read position and the position found from
/// the hash.
///
/// To prevent integer overflows of the offsets stored in the hash arrays,
/// we need to "normalize" the stored values now and then. During the
/// normalization, we drop values that indicate distance greater than the
/// dictionary size, thus making space for new values.
static void
normalize(lzma_mf *mf)
{
	assert(mf->read_pos + mf->offset == MUST_NORMALIZE_POS);

	// In future we may not want to touch the lowest bits, because there
	// may be match finders that use larger resolution than one byte.
	const uint32_t subvalue
			= (MUST_NORMALIZE_POS - mf->cyclic_size);
				// & ~((UINT32_C(1) << 10) - 1);

	if (mf->use_dna_mf) {
		for (uint32_t i = 0; i < DNA_H4_SIZE; ++i) {
			if (mf->dna_h4[i] <= subvalue)
				mf->dna_h4[i] = EMPTY_HASH_VALUE;
			else
				mf->dna_h4[i] -= subvalue;
		}
		for (uint32_t i = 0; i < DNA_H6_SIZE; ++i) {
			if (mf->dna_h6[i] <= subvalue)
				mf->dna_h6[i] = EMPTY_HASH_VALUE;
			else
				mf->dna_h6[i] -= subvalue;
		}
		for (uint32_t i = 0; i < DNA_H8_SIZE; ++i) {
			if (mf->dna_h8[i] <= subvalue)
				mf->dna_h8[i] = EMPTY_HASH_VALUE;
			else
				mf->dna_h8[i] -= subvalue;
		}
		for (uint32_t i = 0; i < DNA_H10_SIZE; ++i) {
			if (mf->dna_h10[i] <= subvalue)
				mf->dna_h10[i] = EMPTY_HASH_VALUE;
			else
				mf->dna_h10[i] -= subvalue;
		}
		if (mf->dna_profile == 1) {
			lzma_dna_b64 *const b64 = (lzma_dna_b64 *)mf->dna_b32;
			const uint32_t b64_cnt = mf->dna_b32_count;
			for (uint32_t i = 0; i < b64_cnt; ++i) {
				uint32_t *const p = b64[i].pos;
				for (uint32_t j = 0; j < DNA_B64_SLOTS; ++j) {
					if (p[j] <= subvalue)
						p[j] = EMPTY_HASH_VALUE;
					else
						p[j] -= subvalue;
				}
			}
		} else {
			lzma_dna_b32 *const b32 = (lzma_dna_b32 *)mf->dna_b32;
			const uint32_t b32_cnt = mf->dna_b32_count;
			for (uint32_t i = 0; i < b32_cnt; ++i) {
				uint32_t *const p = b32[i].pos;
				for (uint32_t j = 0; j < DNA_B32_SLOTS; ++j) {
					if (p[j] <= subvalue)
						p[j] = EMPTY_HASH_VALUE;
					else
						p[j] -= subvalue;
				}
			}
		}
		if (mf->dna_last_min_pos <= subvalue)
			mf->dna_last_min_pos = EMPTY_HASH_VALUE;
		else
			mf->dna_last_min_pos -= subvalue;
		mf->offset -= subvalue;
		return;
	}

	for (uint32_t i = 0; i < mf->hash_count; ++i) {
		// If the distance is greater than the dictionary size,
		// we can simply mark the hash element as empty.
		if (mf->hash[i] <= subvalue)
			mf->hash[i] = EMPTY_HASH_VALUE;
		else
			mf->hash[i] -= subvalue;
	}

	for (uint32_t i = 0; i < mf->sons_count; ++i) {
		// Do the same for mf->son.
		//
		// NOTE: There may be uninitialized elements in mf->son.
		// Valgrind may complain that the "if" below depends on
		// an uninitialized value. In this case it is safe to ignore
		// the warning. See also the comments in lz_encoder_init()
		// in lz_encoder.c.
		if (mf->son[i] <= subvalue)
			mf->son[i] = EMPTY_HASH_VALUE;
		else
			mf->son[i] -= subvalue;
	}

	// Update offset to match the new locations.
	mf->offset -= subvalue;

	return;
}


/// Mark the current byte as processed from point of view of the match finder.
static void
move_pos(lzma_mf *mf)
{
	if (++mf->cyclic_pos == mf->cyclic_size)
		mf->cyclic_pos = 0;

	++mf->read_pos;
	assert(mf->read_pos <= mf->write_pos);

	if (unlikely(mf->read_pos + mf->offset == UINT32_MAX))
		normalize(mf);
}


/// When flushing, we cannot run the match finder unless there is nice_len
/// bytes available in the dictionary. Instead, we skip running the match
/// finder (indicating that no match was found), and count how many bytes we
/// have ignored this way.
///
/// When new data is given after the flushing was completed, the match finder
/// is restarted by rewinding mf->read_pos backwards by mf->pending. Then
/// the missed bytes are added to the hash using the match finder's skip
/// function (with small amount of input, it may start using mf->pending
/// again if flushing).
///
/// Due to this rewinding, we don't touch cyclic_pos or test for
/// normalization. It will be done when the match finder's skip function
/// catches up after a flush.
static void
move_pending(lzma_mf *mf)
{
	++mf->read_pos;
	assert(mf->read_pos <= mf->write_pos);
	++mf->pending;
}


/// Calculate len_limit and determine if there is enough input to run
/// the actual match finder code. Sets up "cur" and "pos". This macro
/// is used by all find functions and binary tree skip functions. Hash
/// chain skip function doesn't need len_limit so a simpler code is used
/// in them.
#define header(is_bt, len_min, ret_op) \
	uint32_t len_limit = mf_avail(mf); \
	if (mf->nice_len <= len_limit) { \
		len_limit = mf->nice_len; \
	} else if (len_limit < (len_min) \
			|| (is_bt && mf->action == LZMA_SYNC_FLUSH)) { \
		assert(mf->action != LZMA_RUN); \
		move_pending(mf); \
		ret_op; \
	} \
	const uint8_t *cur = mf_ptr(mf); \
	const uint32_t pos = mf->read_pos + mf->offset


/// Header for find functions. "return 0" indicates that zero matches
/// were found.
#define header_find(is_bt, len_min) \
	header(is_bt, len_min, return 0); \
	uint32_t matches_count = 0


/// Header for a loop in a skip function. "continue" tells to skip the rest
/// of the code in the loop.
#define header_skip(is_bt, len_min) \
	header(is_bt, len_min, continue)


/// Calls hc_find_func() or bt_find_func() and calculates the total number
/// of matches found. Updates the dictionary position and returns the number
/// of matches found.
#define call_find(func, len_best) \
do { \
	matches_count = (uint32_t)(func(len_limit, pos, cur, cur_match, \
				mf->depth, mf->son, \
				mf->cyclic_pos, mf->cyclic_size, \
				matches + matches_count, len_best) \
			- matches); \
	move_pos(mf); \
	return matches_count; \
} while (0)


////////////////
// Hash Chain //
////////////////

#if defined(HAVE_MF_HC3) || defined(HAVE_MF_HC4)
///
///
/// \param      len_limit       Don't look for matches longer than len_limit.
/// \param      pos             lzma_mf.read_pos + lzma_mf.offset
/// \param      cur             Pointer to current byte (mf_ptr(mf))
/// \param      cur_match       Start position of the current match candidate
/// \param      depth           Maximum length of the hash chain
/// \param      son             lzma_mf.son (contains the hash chain)
/// \param      cyclic_pos      lzma_mf.cyclic_pos
/// \param      cyclic_size     lzma_mf_cyclic_size
/// \param      matches         Array to hold the matches.
/// \param      len_best        The length of the longest match found so far.
static lzma_match *
hc_find_func(
		const uint32_t len_limit,
		const uint32_t pos,
		const uint8_t *const cur,
		uint32_t cur_match,
		uint32_t depth,
		uint32_t *const son,
		const uint32_t cyclic_pos,
		const uint32_t cyclic_size,
		lzma_match *matches,
		uint32_t len_best)
{
	son[cyclic_pos] = cur_match;

	while (true) {
		const uint32_t delta = pos - cur_match;
		if (depth-- == 0 || delta >= cyclic_size)
			return matches;

		const uint8_t *const pb = cur - delta;
		cur_match = son[cyclic_pos - delta
				+ (delta > cyclic_pos ? cyclic_size : 0)];

		if (pb[len_best] == cur[len_best] && pb[0] == cur[0]) {
			uint32_t len = lzma_memcmplen(pb, cur, 1, len_limit);

			if (len_best < len) {
				len_best = len;
				matches->len = len;
				matches->dist = delta - 1;
				++matches;

				if (len == len_limit)
					return matches;
			}
		}
	}
}


#define hc_find(len_best) \
	call_find(hc_find_func, len_best)


#define hc_skip() \
do { \
	mf->son[mf->cyclic_pos] = cur_match; \
	move_pos(mf); \
} while (0)

#endif


#ifdef HAVE_MF_HC3
extern uint32_t
lzma_mf_hc3_find(lzma_mf *mf, lzma_match *matches)
{
	header_find(false, 3);

	hash_3_calc();

	const uint32_t delta2 = pos - mf->hash[hash_2_value];
	const uint32_t cur_match = mf->hash[FIX_3_HASH_SIZE + hash_value];

	mf->hash[hash_2_value] = pos;
	mf->hash[FIX_3_HASH_SIZE + hash_value] = pos;

	uint32_t len_best = 2;

	if (delta2 < mf->cyclic_size && *(cur - delta2) == *cur) {
		len_best = lzma_memcmplen(cur - delta2, cur,
				len_best, len_limit);

		matches[0].len = len_best;
		matches[0].dist = delta2 - 1;
		matches_count = 1;

		if (len_best == len_limit) {
			hc_skip();
			return 1; // matches_count
		}
	}

	hc_find(len_best);
}


extern void
lzma_mf_hc3_skip(lzma_mf *mf, uint32_t amount)
{
	do {
		if (mf_avail(mf) < 3) {
			move_pending(mf);
			continue;
		}

		const uint8_t *cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;

		hash_3_calc();

		const uint32_t cur_match
				= mf->hash[FIX_3_HASH_SIZE + hash_value];

		mf->hash[hash_2_value] = pos;
		mf->hash[FIX_3_HASH_SIZE + hash_value] = pos;

		hc_skip();

	} while (--amount != 0);
}
#endif


#ifdef HAVE_MF_HC4
extern uint32_t
lzma_mf_hc4_find(lzma_mf *mf, lzma_match *matches)
{
	header_find(false, 4);

	hash_4_calc();

	uint32_t delta2 = pos - mf->hash[hash_2_value];
	const uint32_t delta3
			= pos - mf->hash[FIX_3_HASH_SIZE + hash_3_value];
	const uint32_t cur_match = mf->hash[FIX_4_HASH_SIZE + hash_value];

	mf->hash[hash_2_value ] = pos;
	mf->hash[FIX_3_HASH_SIZE + hash_3_value] = pos;
	mf->hash[FIX_4_HASH_SIZE + hash_value] = pos;

	uint32_t len_best = 1;

	if (delta2 < mf->cyclic_size && *(cur - delta2) == *cur) {
		len_best = 2;
		matches[0].len = 2;
		matches[0].dist = delta2 - 1;
		matches_count = 1;
	}

	if (delta2 != delta3 && delta3 < mf->cyclic_size
			&& *(cur - delta3) == *cur) {
		len_best = 3;
		matches[matches_count++].dist = delta3 - 1;
		delta2 = delta3;
	}

	if (matches_count != 0) {
		len_best = lzma_memcmplen(cur - delta2, cur,
				len_best, len_limit);

		matches[matches_count - 1].len = len_best;

		if (len_best == len_limit) {
			hc_skip();
			return matches_count;
		}
	}

	if (len_best < 3)
		len_best = 3;

	hc_find(len_best);
}


extern void
lzma_mf_hc4_skip(lzma_mf *mf, uint32_t amount)
{
	do {
		if (mf_avail(mf) < 4) {
			move_pending(mf);
			continue;
		}

		const uint8_t *cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;

		hash_4_calc();

		const uint32_t cur_match
				= mf->hash[FIX_4_HASH_SIZE + hash_value];

		mf->hash[hash_2_value] = pos;
		mf->hash[FIX_3_HASH_SIZE + hash_3_value] = pos;
		mf->hash[FIX_4_HASH_SIZE + hash_value] = pos;

		hc_skip();

	} while (--amount != 0);
}
#endif


/////////////////
// Binary Tree //
/////////////////

#if defined(HAVE_MF_BT2) || defined(HAVE_MF_BT3) || defined(HAVE_MF_BT4)
static lzma_match *
bt_find_func(
		const uint32_t len_limit,
		const uint32_t pos,
		const uint8_t *const cur,
		uint32_t cur_match,
		uint32_t depth,
		uint32_t *const son,
		const uint32_t cyclic_pos,
		const uint32_t cyclic_size,
		lzma_match *matches,
		uint32_t len_best)
{
	uint32_t *ptr0 = son + (cyclic_pos << 1) + 1;
	uint32_t *ptr1 = son + (cyclic_pos << 1);

	uint32_t len0 = 0;
	uint32_t len1 = 0;

	while (true) {
		const uint32_t delta = pos - cur_match;
		if (depth-- == 0 || delta >= cyclic_size) {
			*ptr0 = EMPTY_HASH_VALUE;
			*ptr1 = EMPTY_HASH_VALUE;
			return matches;
		}

		uint32_t *const pair = son + ((cyclic_pos - delta
				+ (delta > cyclic_pos ? cyclic_size : 0))
				<< 1);

		const uint8_t *const pb = cur - delta;
		uint32_t len = my_min(len0, len1);

		if (pb[len] == cur[len]) {
			len = lzma_memcmplen(pb, cur, len + 1, len_limit);

			if (len_best < len) {
				len_best = len;
				matches->len = len;
				matches->dist = delta - 1;
				++matches;

				if (len == len_limit) {
					*ptr1 = pair[0];
					*ptr0 = pair[1];
					return matches;
				}
			}
		}

		if (pb[len] < cur[len]) {
			*ptr1 = cur_match;
			ptr1 = pair + 1;
			cur_match = *ptr1;
			len1 = len;
		} else {
			*ptr0 = cur_match;
			ptr0 = pair;
			cur_match = *ptr0;
			len0 = len;
		}
	}
}


static void
bt_skip_func(
		const uint32_t len_limit,
		const uint32_t pos,
		const uint8_t *const cur,
		uint32_t cur_match,
		uint32_t depth,
		uint32_t *const son,
		const uint32_t cyclic_pos,
		const uint32_t cyclic_size)
{
	uint32_t *ptr0 = son + (cyclic_pos << 1) + 1;
	uint32_t *ptr1 = son + (cyclic_pos << 1);

	uint32_t len0 = 0;
	uint32_t len1 = 0;

	while (true) {
		const uint32_t delta = pos - cur_match;
		if (depth-- == 0 || delta >= cyclic_size) {
			*ptr0 = EMPTY_HASH_VALUE;
			*ptr1 = EMPTY_HASH_VALUE;
			return;
		}

		uint32_t *pair = son + ((cyclic_pos - delta
				+ (delta > cyclic_pos ? cyclic_size : 0))
				<< 1);
		const uint8_t *pb = cur - delta;
		uint32_t len = my_min(len0, len1);

		if (pb[len] == cur[len]) {
			len = lzma_memcmplen(pb, cur, len + 1, len_limit);

			if (len == len_limit) {
				*ptr1 = pair[0];
				*ptr0 = pair[1];
				return;
			}
		}

		if (pb[len] < cur[len]) {
			*ptr1 = cur_match;
			ptr1 = pair + 1;
			cur_match = *ptr1;
			len1 = len;
		} else {
			*ptr0 = cur_match;
			ptr0 = pair;
			cur_match = *ptr0;
			len0 = len;
		}
	}
}


#define bt_find(len_best) \
	call_find(bt_find_func, len_best)

#define bt_skip() \
do { \
	bt_skip_func(len_limit, pos, cur, cur_match, mf->depth, \
			mf->son, mf->cyclic_pos, \
			mf->cyclic_size); \
	move_pos(mf); \
} while (0)

#endif


#ifdef HAVE_MF_BT2
extern uint32_t
lzma_mf_bt2_find(lzma_mf *mf, lzma_match *matches)
{
	header_find(true, 2);

	hash_2_calc();

	const uint32_t cur_match = mf->hash[hash_value];
	mf->hash[hash_value] = pos;

	bt_find(1);
}


extern void
lzma_mf_bt2_skip(lzma_mf *mf, uint32_t amount)
{
	do {
		header_skip(true, 2);

		hash_2_calc();

		const uint32_t cur_match = mf->hash[hash_value];
		mf->hash[hash_value] = pos;

		bt_skip();

	} while (--amount != 0);
}
#endif


#ifdef HAVE_MF_BT3
extern uint32_t
lzma_mf_bt3_find(lzma_mf *mf, lzma_match *matches)
{
	header_find(true, 3);

	hash_3_calc();

	const uint32_t delta2 = pos - mf->hash[hash_2_value];
	const uint32_t cur_match = mf->hash[FIX_3_HASH_SIZE + hash_value];

	mf->hash[hash_2_value] = pos;
	mf->hash[FIX_3_HASH_SIZE + hash_value] = pos;

	uint32_t len_best = 2;

	if (delta2 < mf->cyclic_size && *(cur - delta2) == *cur) {
		len_best = lzma_memcmplen(
				cur, cur - delta2, len_best, len_limit);

		matches[0].len = len_best;
		matches[0].dist = delta2 - 1;
		matches_count = 1;

		if (len_best == len_limit) {
			bt_skip();
			return 1; // matches_count
		}
	}

	bt_find(len_best);
}


extern void
lzma_mf_bt3_skip(lzma_mf *mf, uint32_t amount)
{
	do {
		header_skip(true, 3);

		hash_3_calc();

		const uint32_t cur_match
				= mf->hash[FIX_3_HASH_SIZE + hash_value];

		mf->hash[hash_2_value] = pos;
		mf->hash[FIX_3_HASH_SIZE + hash_value] = pos;

		bt_skip();

	} while (--amount != 0);
}
#endif


#ifdef HAVE_MF_BT4
extern uint32_t
lzma_mf_bt4_find(lzma_mf *mf, lzma_match *matches)
{
	header_find(true, 4);

	hash_4_calc();

	uint32_t delta2 = pos - mf->hash[hash_2_value];
	const uint32_t delta3
			= pos - mf->hash[FIX_3_HASH_SIZE + hash_3_value];
	const uint32_t cur_match = mf->hash[FIX_4_HASH_SIZE + hash_value];

	mf->hash[hash_2_value] = pos;
	mf->hash[FIX_3_HASH_SIZE + hash_3_value] = pos;
	mf->hash[FIX_4_HASH_SIZE + hash_value] = pos;

	uint32_t len_best = 1;

	if (delta2 < mf->cyclic_size && *(cur - delta2) == *cur) {
		len_best = 2;
		matches[0].len = 2;
		matches[0].dist = delta2 - 1;
		matches_count = 1;
	}

	if (delta2 != delta3 && delta3 < mf->cyclic_size
			&& *(cur - delta3) == *cur) {
		len_best = 3;
		matches[matches_count++].dist = delta3 - 1;
		delta2 = delta3;
	}

	if (matches_count != 0) {
		len_best = lzma_memcmplen(
				cur, cur - delta2, len_best, len_limit);

		matches[matches_count - 1].len = len_best;

		if (len_best == len_limit) {
			bt_skip();
			return matches_count;
		}
	}

	if (len_best < 3)
		len_best = 3;

	bt_find(len_best);
}


extern void
lzma_mf_bt4_skip(lzma_mf *mf, uint32_t amount)
{
	do {
		header_skip(true, 4);

		hash_4_calc();

		const uint32_t cur_match
				= mf->hash[FIX_4_HASH_SIZE + hash_value];

		mf->hash[hash_2_value] = pos;
		mf->hash[FIX_3_HASH_SIZE + hash_3_value] = pos;
		mf->hash[FIX_4_HASH_SIZE + hash_value] = pos;

		bt_skip();

	} while (--amount != 0);
}
#endif


//////////////////////////
// DNA Bucket Match Finder (Exact 24-bit 12-mer + 16-bit Tag)
//////////////////////////

static lzma_always_inline uint32_t
dna_pack4(const uint8_t *p)
{
	const uint32_t w = read32le(p);
	const uint32_t x = (w >> 1) & UINT32_C(0x03030303);
	return (x * UINT32_C(0x01041040)) >> 24;
}


extern uint32_t
lzma_mf_dna_find(lzma_mf *mf, lzma_match *matches)
{
	const uint32_t avail = mf_avail(mf);
	uint32_t len_limit = mf->nice_len;
	const uint32_t cyclic_size = mf->cyclic_size;

	if (unlikely(avail < 20)) {
		if (avail < 4 || mf->action == LZMA_SYNC_FLUSH) {
			move_pending(mf);
			return 0;
		}
		if (avail < len_limit)
			len_limit = avail;

		const uint8_t *cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;
		const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
				>> (32 - DNA_H4_BITS);
		const uint32_t delta4 = pos - mf->dna_h4[h4];
		mf->dna_h4[h4] = pos;
		uint32_t mc = 0;
		if (delta4 < cyclic_size && delta4 != 0) {
			const uint8_t *pb = cur - delta4;
			if (read32ne(pb) == read32ne(cur)) {
				const uint32_t len = lzma_memcmplen(
						pb, cur, 4, len_limit);
				matches[0].len = len;
				matches[0].dist = delta4 - 1;
				mc = 1;
			}
		}
		move_pos(mf);
		return mc;
	}

	if (avail < len_limit)
		len_limit = avail;

	const uint8_t *const cur = mf_ptr(mf);
	const uint32_t pos = mf->read_pos + mf->offset;

	const uint32_t p0 = dna_pack4(cur);
	const uint32_t p1 = dna_pack4(cur + 4);
	const uint32_t p2 = dna_pack4(cur + 8);
	const uint32_t p3 = dna_pack4(cur + 12);
	const uint32_t p4 = dna_pack4(cur + 16);

	const uint32_t b32_mask = mf->dna_b32_mask;
	const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
	const uint32_t b32_idx = h12 & b32_mask;
	const uint16_t tag = (uint16_t)(p3 | (p4 << 8));

	lzma_dna_b32 *const b32 = (lzma_dna_b32 *)mf->dna_b32;
	lzma_dna_b32 *const b = b32 + b32_idx;
#if defined(__GNUC__) || defined(__clang__)
	__builtin_prefetch(b, 1, 1);
#endif

	const uint32_t w4 = read32le(cur);
	const uint64_t w8 = read64le(cur);
	const uint32_t h4 = (w4 * UINT32_C(0x9E3779B1)) >> (32 - DNA_H4_BITS);
	const uint32_t h6 = p0 | ((p1 & 0x0FU) << 8);
	const uint32_t h8 = (uint32_t)((w8 * UINT64_C(0x9E3779B97F4A7C15))
			>> (64 - DNA_H8_BITS));
	const uint32_t h10 = h12 & (DNA_H10_SIZE - 1);

	const uint32_t d4 = pos - mf->dna_h4[h4];
	const uint32_t d6 = pos - mf->dna_h6[h6];
	const uint32_t d8 = pos - mf->dna_h8[h8];
	const uint32_t d10 = pos - mf->dna_h10[h10];

	mf->dna_h4[h4] = pos;
	mf->dna_h6[h6] = pos;
	mf->dna_h8[h8] = pos;
	mf->dna_h10[h10] = pos;

	uint32_t matches_count = 0;
	uint32_t len_best = 3;

	const bool is_fast = (mf->dna_profile == 2);
	const uint32_t d4_lim = is_fast ? UINT32_C(65536) : cyclic_size;
	const uint32_t d6_lim = is_fast ? UINT32_C(262144) : cyclic_size;
	const uint32_t d8_lim = is_fast ? UINT32_C(2097152) : cyclic_size;

	if (d4 < d4_lim && d4 < cyclic_size && d4 != 0) {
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

	if (d6 < d6_lim && d6 < cyclic_size && d6 != 0 && d6 != d4) {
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

	if (d8 < d8_lim && d8 < cyclic_size && d8 != 0 && d8 != d6 && d8 != d4) {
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

	// 64B-aligned 32-byte 5-slot exact 24-bit 12-mer bucket (default & --fast)
	{
		uint32_t idx = b->head;
		for (uint32_t k = 0; k < DNA_B32_SLOTS; ++k) {
			idx = (idx == 0) ? (DNA_B32_SLOTS - 1U) : (idx - 1U);
			const uint32_t p = b->pos[idx];
			const uint32_t delta = pos - p;
			if (delta >= cyclic_size)
				break;
			if (delta == 0)
				continue;

			const uint32_t diff = (uint32_t)(b->tag[idx] ^ tag);
			if (diff != 0) {
				const uint32_t est_len
						= 12U + (ctz32(diff) >> 1);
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
					matches[matches_count].len = len;
					matches[matches_count].dist = delta - 1;
					++matches_count;
					if (len_best == len_limit)
						goto insert_and_return;
				}
			}
		}
	}

	// Only probe d10 in buffer[] if b32 didn't already find a >= 12 bp match
	if (len_best < 12 && d10 < cyclic_size && d10 != 0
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
		const uint32_t h = b->head;
		b->pos[h] = pos;
		b->tag[h] = tag;
		b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS) ? 0 : (h + 1));
	}
#if defined(__GNUC__) || defined(__clang__)
	{
		const uint32_t h12_next = (h12 >> 2)
				| (((uint32_t)tag & 3U) << 22);
		__builtin_prefetch(b32 + (h12_next & b32_mask), 1, 1);
		__builtin_prefetch(mf->dna_h10 + (h12_next & (DNA_H10_SIZE - 1)), 1, 1);
	}
#endif
	move_pos(mf);
	return matches_count;
}


extern void
lzma_mf_dna_skip(lzma_mf *mf, uint32_t amount)
{
	lzma_dna_b32 *const b32 = (lzma_dna_b32 *)mf->dna_b32;
	const uint32_t b32_mask = mf->dna_b32_mask;
	const uint32_t avail = mf_avail(mf);
	const uint32_t to_norm = UINT32_MAX - (mf->read_pos + mf->offset);

	// Fast two-phase batched prefetch-then-write path (inspired by MBGC2 MULTI2)
	if (likely(amount >= 8 && mf->action != LZMA_SYNC_FLUSH
			&& avail >= amount + 20 && amount < to_norm)) {
		const uint8_t *const base_cur = mf_ptr(mf);
		const uint32_t base_pos = mf->read_pos + mf->offset;
		uint32_t *const h10_tbl = mf->dna_h10;
		const uint32_t dist = mf->last_match_dist;

		uint32_t bstride;
		if (mf->dna_profile == 2) {
			// --fast: phase-aligned striding capped at 8 (keeps mpneumo <= +8%)
			if (amount < 20 || dist >= (UINT32_C(1) << 25))
				bstride = 1U;
			else if (amount < 40)
				bstride = 2U;
			else if (amount < 120)
				bstride = dist < (UINT32_C(1) << 24) ? 4U : 2U;
			else
				bstride = dist < (UINT32_C(1) << 23) ? 8U : 4U;
		} else {
			// balanced default
			if (amount < 24 || dist >= (UINT32_C(1) << 25))
				bstride = 1U;
			else if (amount < 48)
				bstride = 2U;
			else if (amount < 160)
				bstride = dist < (UINT32_C(1) << 24) ? 4U : 2U;
			else
				bstride = dist < (UINT32_C(1) << 22) ? 8U : 4U;
		}

		uint32_t batch_h12[64];
		uint16_t batch_tag[64];
		uint32_t batch_pos[64];

		if (bstride == 1U) {
			uint32_t h12 = dna_pack4(base_cur)
					| (dna_pack4(base_cur + 4) << 8)
					| (dna_pack4(base_cur + 8) << 16);
			uint16_t tag = (uint16_t)(dna_pack4(base_cur + 12)
					| (dna_pack4(base_cur + 16) << 8));
			uint32_t done = 0;

			while (done < amount) {
				uint32_t n = amount - done;
				if (n > 64)
					n = 64;

				for (uint32_t k = 0; k < n; ++k) {
					const uint32_t idx = done + k;
					h10_tbl[h12 & (DNA_H10_SIZE - 1)]
							= base_pos + idx;
					const uint32_t bi = h12 & b32_mask;
					batch_h12[k] = bi;
					batch_tag[k] = tag;
#if defined(__GNUC__) || defined(__clang__)
					__builtin_prefetch(b32 + bi, 1, 0);
#endif
					const uint32_t next_b
							= ((uint32_t)base_cur[idx + 20] >> 1) & 3U;
					h12 = (h12 >> 2) | (((uint32_t)tag & 3U) << 22);
					tag = (uint16_t)((tag >> 2) | (next_b << 14));
				}

				for (uint32_t k = 0; k < n; ++k) {
					lzma_dna_b32 *const b = b32 + batch_h12[k];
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
				const uint32_t h12 = dna_pack4(c)
						| (dna_pack4(c + 4) << 8)
						| (dna_pack4(c + 8) << 16);
				const uint16_t tag = (uint16_t)(dna_pack4(c + 12)
						| (dna_pack4(c + 16) << 8));
				h10_tbl[h12 & (DNA_H10_SIZE - 1)] = base_pos + idx;
				const uint32_t bi = h12 & b32_mask;
				batch_h12[n] = bi;
				batch_tag[n] = tag;
				batch_pos[n] = base_pos + idx;
#if defined(__GNUC__) || defined(__clang__)
				__builtin_prefetch(b32 + bi, 1, 0);
#endif
				if (++n == 64) {
					for (uint32_t k = 0; k < 64; ++k) {
						lzma_dna_b32 *const b = b32 + batch_h12[k];
						const uint32_t h = b->head;
						b->pos[h] = batch_pos[k];
						b->tag[h] = batch_tag[k];
						b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS)
								? 0 : (h + 1));
					}
					n = 0;
				}
			}
			for (uint32_t k = 0; k < n; ++k) {
				lzma_dna_b32 *const b = b32 + batch_h12[k];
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
			const uint32_t h6 = dna_pack4(c)
					| ((dna_pack4(c + 4) & 0x0FU) << 8);
			const uint32_t h8 = (uint32_t)((read64le(c)
					* UINT64_C(0x9E3779B97F4A7C15))
					>> (64 - DNA_H8_BITS));
			mf->dna_h6[h6] = cur_pos;
			mf->dna_h8[h8] = cur_pos;
		}

		mf->read_pos += amount;
		mf->cyclic_pos += amount;
		if (mf->cyclic_pos >= mf->cyclic_size)
			mf->cyclic_pos -= mf->cyclic_size;
		return;
	}

	while (amount != 0) {
		const uint32_t av = mf_avail(mf);
		if (unlikely(av < 20 || mf->action == LZMA_SYNC_FLUSH)) {
			if (av < 4 || mf->action == LZMA_SYNC_FLUSH) {
				move_pending(mf);
				--amount;
				continue;
			}
			const uint8_t *cur = mf_ptr(mf);
			const uint32_t pos = mf->read_pos + mf->offset;
			const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			mf->dna_h4[h4] = pos;
			move_pos(mf);
			--amount;
			continue;
		}

		const uint8_t *const cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;

		const uint32_t p0 = dna_pack4(cur);
		const uint32_t p1 = dna_pack4(cur + 4);
		const uint32_t p2 = dna_pack4(cur + 8);
		const uint32_t p3 = dna_pack4(cur + 12);
		const uint32_t p4 = dna_pack4(cur + 16);

		const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
		const uint16_t tag = (uint16_t)(p3 | (p4 << 8));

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

		lzma_dna_b32 *const b = b32 + (h12 & b32_mask);
		const uint32_t h = b->head;
		b->pos[h] = pos;
		b->tag[h] = tag;
		b->head = (uint16_t)((h + 1 == DNA_B32_SLOTS) ? 0 : (h + 1));

		move_pos(mf);
		--amount;
	}
}


// --small profile: 64-byte aligned 10-slot cache-line buckets (2^23 * 64B)
// with dense stride-1 indexing for maximum compression ratio (<= baseline!).
extern uint32_t
lzma_mf_dna_small_find(lzma_mf *mf, lzma_match *matches)
{
	const uint32_t avail = mf_avail(mf);
	uint32_t len_limit = mf->nice_len;
	const uint32_t cyclic_size = mf->cyclic_size;

	if (unlikely(avail < 20 || mf->action == LZMA_SYNC_FLUSH)) {
		if (avail < 4 || mf->action == LZMA_SYNC_FLUSH) {
			move_pending(mf);
			return 0;
		}
		if (avail < len_limit)
			len_limit = avail;
		const uint8_t *cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;
		const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
				>> (32 - DNA_H4_BITS);
		const uint32_t delta4 = pos - mf->dna_h4[h4];
		mf->dna_h4[h4] = pos;
		uint32_t mc = 0;
		if (delta4 < cyclic_size && delta4 != 0) {
			const uint8_t *pb = cur - delta4;
			if (read32ne(pb) == read32ne(cur)) {
				matches[0].len = lzma_memcmplen(pb, cur, 4, len_limit);
				matches[0].dist = delta4 - 1;
				mc = 1;
			}
		}
		move_pos(mf);
		return mc;
	}

	if (avail < len_limit)
		len_limit = avail;

	const uint8_t *const cur = mf_ptr(mf);
	const uint32_t pos = mf->read_pos + mf->offset;

	const uint32_t p0 = dna_pack4(cur);
	const uint32_t p1 = dna_pack4(cur + 4);
	const uint32_t p2 = dna_pack4(cur + 8);
	const uint32_t p3 = dna_pack4(cur + 12);
	const uint32_t p4 = dna_pack4(cur + 16);

	const uint32_t b64_mask = mf->dna_b32_mask;
	const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
	const uint32_t b64_idx = h12 & b64_mask;
	const uint16_t tag = (uint16_t)(((p3 | (p4 << 8)) & 0x7FFFU)
			| ((h12 >> 8) & 0x8000U));

	lzma_dna_b64 *const b64 = (lzma_dna_b64 *)mf->dna_b32;
	lzma_dna_b64 *const b = b64 + b64_idx;
#if defined(__GNUC__) || defined(__clang__)
	__builtin_prefetch(b, 1, 1);
#endif

	const uint32_t w4 = read32le(cur);
	const uint64_t w8 = read64le(cur);
	const uint32_t h4 = (w4 * UINT32_C(0x9E3779B1)) >> (32 - DNA_H4_BITS);
	const uint32_t h6 = p0 | ((p1 & 0x0FU) << 8);
	const uint32_t h8 = (uint32_t)((w8 * UINT64_C(0x9E3779B97F4A7C15))
			>> (64 - DNA_H8_BITS));
	const uint32_t h10 = h12 & (DNA_H10_SIZE - 1);

	const uint32_t d4 = pos - mf->dna_h4[h4];
	const uint32_t d6 = pos - mf->dna_h6[h6];
	const uint32_t d8 = pos - mf->dna_h8[h8];
	const uint32_t d10 = pos - mf->dna_h10[h10];

	mf->dna_h4[h4] = pos;
	mf->dna_h6[h6] = pos;
	mf->dna_h8[h8] = pos;
	mf->dna_h10[h10] = pos;

	uint32_t matches_count = 0;
	uint32_t len_best = 3;

	if (d4 < cyclic_size && d4 != 0) {
		const uint8_t *const pb = cur - d4;
		if (read32ne(pb) == read32ne(cur)) {
			len_best = lzma_memcmplen(pb, cur, 4, len_limit);
			matches[0].len = len_best;
			matches[0].dist = d4 - 1;
			matches_count = 1;
			if (len_best == len_limit)
				goto insert_and_return_small;
		}
	}

	if (d6 < cyclic_size && d6 != 0 && d6 != d4) {
		const uint8_t *const pb = cur - d6;
		if (read32ne(pb) == read32ne(cur)
				&& read16ne(pb + 4) == read16ne(cur + 4)) {
			const uint32_t len = lzma_memcmplen(pb, cur, 6, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d6 - 1;
				++matches_count;
				if (len_best == len_limit)
					goto insert_and_return_small;
			}
		}
	}

	if (d8 < cyclic_size && d8 != 0 && d8 != d6 && d8 != d4) {
		const uint8_t *const pb = cur - d8;
		if (read64ne(pb) == read64ne(cur)) {
			const uint32_t len = lzma_memcmplen(pb, cur, 8, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d8 - 1;
				++matches_count;
				if (len_best == len_limit)
					goto insert_and_return_small;
			}
		}
	}

	{
		uint32_t idx = b->head;
		for (uint32_t k = 0; k < DNA_B64_SLOTS; ++k) {
			idx = (idx == 0) ? (DNA_B64_SLOTS - 1U) : (idx - 1U);
			const uint32_t p = b->pos[idx];
			const uint32_t delta = pos - p;
			if (delta >= cyclic_size)
				break;
			if (delta == 0)
				continue;

			const uint32_t diff = (uint32_t)(b->tag[idx] ^ tag);
			if (diff & 0x8000U)
				continue;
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
					matches[matches_count].len = len;
					matches[matches_count].dist = delta - 1;
					++matches_count;
					if (len_best == len_limit)
						goto insert_and_return_small;
				}
			}
		}
	}

	if (len_best < 12 && d10 < cyclic_size && d10 != 0
			&& d10 != d8 && d10 != d6 && d10 != d4) {
		const uint8_t *const pb = cur - d10;
		if (read64ne(pb) == read64ne(cur)
				&& read16ne(pb + 8) == read16ne(cur + 8)) {
			const uint32_t len = lzma_memcmplen(pb, cur, 10, len_limit);
			if (len > len_best) {
				len_best = len;
				matches[matches_count].len = len;
				matches[matches_count].dist = d10 - 1;
				++matches_count;
			}
		}
	}

insert_and_return_small:
	{
		const uint32_t h = b->head;
		b->pos[h] = pos;
		b->tag[h] = tag;
		b->head = (uint16_t)((h + 1 == DNA_B64_SLOTS) ? 0 : (h + 1));
	}
#if defined(__GNUC__) || defined(__clang__)
	{
		const uint32_t h12_next = (h12 >> 2)
				| (((uint32_t)tag & 3U) << 22);
		__builtin_prefetch(b64 + (h12_next & b64_mask), 1, 1);
		__builtin_prefetch(mf->dna_h10 + (h12_next & (DNA_H10_SIZE - 1)), 1, 1);
	}
#endif
	move_pos(mf);
	return matches_count;
}


extern void
lzma_mf_dna_small_skip(lzma_mf *mf, uint32_t amount)
{
	lzma_dna_b64 *const b64 = (lzma_dna_b64 *)mf->dna_b32;
	const uint32_t b64_mask = mf->dna_b32_mask;
	const uint32_t avail = mf_avail(mf);
	const uint32_t to_norm = UINT32_MAX - (mf->read_pos + mf->offset);

	if (likely(amount >= 8 && mf->action != LZMA_SYNC_FLUSH
			&& avail >= amount + 20 && amount < to_norm)) {
		const uint8_t *const base_cur = mf_ptr(mf);
		const uint32_t base_pos = mf->read_pos + mf->offset;
		uint32_t *const h10_tbl = mf->dna_h10;

		uint32_t batch_h12[64];
		uint16_t batch_tag[64];
		uint32_t h12 = dna_pack4(base_cur)
				| (dna_pack4(base_cur + 4) << 8)
				| (dna_pack4(base_cur + 8) << 16);
		uint16_t ext = (uint16_t)(dna_pack4(base_cur + 12)
				| (dna_pack4(base_cur + 16) << 8));
		uint32_t done = 0;

		while (done < amount) {
			uint32_t n = amount - done;
			if (n > 64)
				n = 64;

			for (uint32_t k = 0; k < n; ++k) {
				const uint32_t idx = done + k;
				h10_tbl[h12 & (DNA_H10_SIZE - 1)] = base_pos + idx;
				const uint32_t bi = h12 & b64_mask;
				batch_h12[k] = bi;
				batch_tag[k] = (uint16_t)((ext & 0x7FFFU)
						| ((h12 >> 8) & 0x8000U));
#if defined(__GNUC__) || defined(__clang__)
				__builtin_prefetch(b64 + bi, 1, 0);
#endif
				const uint32_t next_b
						= ((uint32_t)base_cur[idx + 20] >> 1) & 3U;
				h12 = (h12 >> 2) | (((uint32_t)ext & 3U) << 22);
				ext = (uint16_t)((ext >> 2) | (next_b << 14));
			}

			for (uint32_t k = 0; k < n; ++k) {
				lzma_dna_b64 *const b = b64 + batch_h12[k];
				const uint32_t h = b->head;
				b->pos[h] = base_pos + done + k;
				b->tag[h] = batch_tag[k];
				b->head = (uint16_t)((h + 1 == DNA_B64_SLOTS)
						? 0 : (h + 1));
			}

			done += n;
		}

		const uint32_t h4_start = amount > 64 ? amount - 64 : 0;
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
			const uint32_t h6 = dna_pack4(c)
					| ((dna_pack4(c + 4) & 0x0FU) << 8);
			const uint32_t h8 = (uint32_t)((read64le(c)
					* UINT64_C(0x9E3779B97F4A7C15))
					>> (64 - DNA_H8_BITS));
			mf->dna_h6[h6] = cur_pos;
			mf->dna_h8[h8] = cur_pos;
		}

		mf->read_pos += amount;
		mf->cyclic_pos += amount;
		if (mf->cyclic_pos >= mf->cyclic_size)
			mf->cyclic_pos -= mf->cyclic_size;
		return;
	}

	while (amount != 0) {
		const uint32_t av = mf_avail(mf);
		if (unlikely(av < 20 || mf->action == LZMA_SYNC_FLUSH)) {
			if (av < 4 || mf->action == LZMA_SYNC_FLUSH) {
				move_pending(mf);
				--amount;
				continue;
			}
			const uint8_t *cur = mf_ptr(mf);
			const uint32_t pos = mf->read_pos + mf->offset;
			const uint32_t h4 = (read32le(cur) * UINT32_C(0x9E3779B1))
					>> (32 - DNA_H4_BITS);
			mf->dna_h4[h4] = pos;
			move_pos(mf);
			--amount;
			continue;
		}

		const uint8_t *const cur = mf_ptr(mf);
		const uint32_t pos = mf->read_pos + mf->offset;
		const uint32_t p0 = dna_pack4(cur);
		const uint32_t p1 = dna_pack4(cur + 4);
		const uint32_t p2 = dna_pack4(cur + 8);
		const uint32_t p3 = dna_pack4(cur + 12);
		const uint32_t p4 = dna_pack4(cur + 16);

		const uint32_t h12 = p0 | (p1 << 8) | (p2 << 16);
		const uint16_t tag = (uint16_t)(((p3 | (p4 << 8)) & 0x7FFFU)
				| ((h12 >> 8) & 0x8000U));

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

		lzma_dna_b64 *const b = b64 + (h12 & b64_mask);
		const uint32_t h = b->head;
		b->pos[h] = pos;
		b->tag[h] = tag;
		b->head = (uint16_t)((h + 1 == DNA_B64_SLOTS) ? 0 : (h + 1));

		move_pos(mf);
		--amount;
	}
}
