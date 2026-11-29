// SPDX-License-Identifier: 0BSD
// gxz: position-ordered, pre-linked match indexes.
//
// Every indexed item (a content-sampled DNA 16-mer, or a text byte) gets a
// record {pos32, prev} where prev is the id of the previous item with the
// same key (hash chain), linked once in stream order. Because links only
// point backwards, "candidates before position x" is answered for any x by
// walking the chain from x's own record: parsers of different slices can
// query the index concurrently and deterministically (no insert-as-you-go).

#ifndef GXZ_INDEX_H
#define GXZ_INDEX_H

#include "gxz.h"

typedef struct {
	// DNA samples
	uint32_t *s_pos;       // ring: sample position (absolute mod 2^32)
	uint32_t *s_prev;      // ring: previous sample id + 1 with same key (0 = none)
	uint32_t s_mask;
	uint64_t s_count;      // total samples appended
	uint32_t *s_head;      // key slot -> latest sample id + 1
	uint32_t s_hshift;
	uint32_t samp_bits;
	// text bytes
	uint32_t *t_pos;
	uint32_t *t_prev;
	uint32_t t_mask;
	uint64_t t_count;
	uint32_t *t_head;
	uint32_t t_hbits;
	// scratch
	uint32_t *tmp_k, *tmp_off;
	size_t tmp_cap;
	double t_pass1, t_pass2;   // -vv timing
} gx_index;

void gx_index_init(gx_index *ix, uint32_t samp_bits, uint32_t sample_ring_bits,
		uint32_t sample_head_bits, uint32_t text_ring_bits,
		uint32_t text_head_bits);
void gx_index_free(gx_index *ix);

/// Sample and link DNA interval [a, b) (data at buf[x - base]). Returns
/// the first sample id; *end receives one past the last id.
uint64_t gx_dna_add(gx_index *ix, const uint8_t *buf, uint64_t base,
		uint64_t a, uint64_t b, uint64_t *end);

/// Append and link text records for every position in [a, b). Returns the
/// record id of position a (record id of x is that + (x - a)).
uint64_t gx_text_add(gx_index *ix, const uint8_t *buf, uint64_t base,
		uint64_t a, uint64_t b);

/// Absolute position from a 32-bit stored position near `ref`.
static inline uint64_t
gx_abs(uint64_t ref, uint32_t p32)
{
	return ref + (uint64_t)(int64_t)(int32_t)(p32 - (uint32_t)ref);
}

#endif
