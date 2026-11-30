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

/// Sample record (one cache-line fraction per chain step): position
/// (absolute mod 2^32), previous sample id + 1 in the same head slot
/// (0 = none), and the 2-bit 16-mer (filters slot collisions).
typedef struct {
	uint32_t pos, prev, key;
} gx_srec;

/// Text record: position and previous text record id + 1 with same hash.
typedef struct {
	uint32_t pos, prev;
} gx_trec;

typedef struct {
	// DNA samples
	gx_srec *s_rec;        // ring of sample records
	uint32_t s_mask;
	uint64_t s_count;      // total samples appended
	uint32_t *s_head;      // key slot -> latest sample id + 1
	uint32_t s_hshift;
	uint32_t samp_bits;
	// text bytes
	gx_trec *t_rec;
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
		uint32_t text_head_bits, bool with_keys);
void gx_index_free(gx_index *ix);

/// Sample and link DNA interval [a, b) (data at buf[x - base]). Returns
/// the first sample id; *end receives one past the last id.
uint64_t gx_dna_add(gx_index *ix, const uint8_t *buf, uint64_t base,
		uint64_t a, uint64_t b, uint64_t *end);

/// Thread-safe sampling of s[0..n): writes sampled offsets and 2-bit
/// 16-mers (homopolymers removed); returns the count (<= n).
size_t gx_dna_sample(const uint8_t *s, size_t n, uint32_t sb, uint32_t *toff,
		uint32_t *tk);
/// Head slot of a 16-mer key.
uint32_t gx_dna_slot(const gx_index *ix, uint32_t key);
/// Link sample ids [id0, id1) (slots[id - id0] = head slot) whose slot lies
/// in partition `part` of `nparts` (contiguous slot ranges; independent).
void gx_dna_link_part(gx_index *ix, uint64_t id0, uint64_t id1,
		const uint32_t *slots, uint32_t part, uint32_t nparts);
extern size_t gxz_pf_dist;
/// Resolve the SIMD level once (before spawning threads).
void gx_dna_simd_init(void);

/// Append and link text records for every position in [a, b). Returns the
/// record id of position a (record id of x is that + (x - a)). Bytes at or
/// beyond `lim` are hashed as zero.
uint64_t gx_text_add(gx_index *ix, const uint8_t *buf, uint64_t base,
		uint64_t a, uint64_t b, uint64_t lim);

/// Lazy, copy-aware DNA indexing for the single-threaded parser.
/// Samples are created in position order just ahead of the parser
/// (gx_lazy_sample) or, inside long copies, inherited from the copy source
/// (gx_lazy_inherit): an inherited sample has the same 16-mer as its source
/// sample, links to it (prev = source), and refreshes the head slot only on
/// a fixed schedule (one member in `refresh`), which bounds head staleness.
/// The resulting sample set equals that of eager sampling.
typedef struct {
	uint64_t a, b;          // DNA interval
	uint64_t until;         // all samples with k-mer start q < until exist
	uint64_t id0;           // first sample id of the interval
	uint32_t hint_d;        // source cursor for consecutive copies
	uint64_t hint_id;
	uint32_t member;        // member index (head refresh schedule)
	uint32_t refresh;       // refresh period in members (0 = always)
	uint64_t n_hashed, n_inherited;
} gx_lazy;

void gx_lazy_begin(gx_index *ix, gx_lazy *lz, uint64_t a, uint64_t b,
		uint32_t member, uint32_t refresh);
/// Create (hash + link) all samples with k-mer start q < min(upto, b - 15).
void gx_lazy_sample(gx_index *ix, gx_lazy *lz, const uint8_t *buf,
		uint64_t base, uint64_t upto);
/// The parser copied [x, x + len) from distance d: create the samples whose
/// 16-mer lies inside the copy by inheritance. `src_hint` is a sample id
/// at or before the source position (UINT64_MAX if unknown).
void gx_lazy_inherit(gx_index *ix, gx_lazy *lz, const uint8_t *buf,
		uint64_t base, uint64_t x, uint64_t len, uint32_t d,
		uint64_t src_hint);

/// Absolute position from a 32-bit stored position near `ref`.
static inline uint64_t
gx_abs(uint64_t ref, uint32_t p32)
{
	return ref + (uint64_t)(int64_t)(int32_t)(p32 - (uint32_t)ref);
}

#endif
