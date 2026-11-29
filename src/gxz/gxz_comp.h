// SPDX-License-Identifier: 0BSD
// gxz: single-threaded structure-aware compressor (one .xz stream).

#ifndef GXZ_COMP_H
#define GXZ_COMP_H

#include "gxz_lzma.h"
#include "gxz_xz.h"
#include "gxz_index.h"
#include "gxz_parse.h"

/// Segment of the tar stream: text (ustar header, '>' lines, padding) or DNA.
typedef struct {
	uint64_t a, b;          // [a, b)
	uint64_t id0, id1;      // text: first record id; DNA: sample ids [id0, id1)
	int dna;
} gx_seg;

typedef struct {
	gx_seg *v;
	size_t n, cap;
	// scratch for the normalizer callback
	uint64_t payload_at, seq_start;
} gx_segs;

/// Normalize raw FASTA into dst (capacity gxz_norm_bound(raw_len)) whose
/// first byte has stream position payload_at; appends the DNA intervals
/// (sequence lines without their '\n') to `dna`. Returns the length.
size_t gx_normalize_member(const uint8_t *raw, size_t raw_len, uint8_t *dst,
		uint64_t payload_at, gx_segs *dna);
void gx_segs_push(gx_segs *s, uint64_t a, uint64_t b, int dna);

typedef struct {
	gc_params par;
	uint8_t *sb;
	size_t cap;
	uint64_t base;
	uint64_t end;
	lz_enc e;
	gx_index ix;
	gx_parse ps;
	gxz_xzw w;
	gx_segs dna;            // DNA intervals of the member being added
	gx_segs segs;           // all segments of the member (text and DNA)
	uint32_t members;
	uint64_t n_hashed, n_inherited;
} gc_comp;

void gc_open(gc_comp *c, const gc_params *par, const char *path);
size_t gc_add_member(gc_comp *c, const char *name, const uint8_t *raw,
		size_t raw_len);
/// Read a genome file straight into the stream (plain files that are already
/// normalized need no copy) and encode it. Returns the raw input bytes.
uint64_t gc_add_member_file(gc_comp *c, const char *name, const char *path,
		gxz_rawbuf *scratch);
uint64_t gc_out_bytes(const gc_comp *c);
uint64_t gc_close(gc_comp *c);  // returns archive size in bytes

#endif
