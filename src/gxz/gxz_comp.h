// SPDX-License-Identifier: 0BSD
// gxz: structure-aware LZMA2 compressor for MiniPhy ustar streams.

#ifndef GXZ_COMP_H
#define GXZ_COMP_H

#include "gxz_lzma.h"
#include "gxz_xz.h"

typedef struct {
	uint32_t dict;          // dictionary size (64 MiB)
	uint32_t lc, lp, pb;
	// DNA anchor index
	uint32_t samp_bits;     // sampling rate 1/2^samp_bits (content-defined)
	uint32_t bucket_bits;   // 2^bucket_bits buckets of 8 entries (64 B)
	uint32_t cov_bits;      // thin samples inside long copies by 2^cov_bits
	uint32_t lookahead;     // anchor lookahead (bytes)
	uint32_t fwd_cap;       // forward extension cap for candidate scoring
	uint32_t long_rep;      // rep0 length taken without anchor search
	uint32_t snp_take;      // rep0 resuming this long after 1 mismatch: take SNP path
	uint32_t min_match;     // minimum new-match length in DNA
	uint32_t indel_max;     // small-indel recovery: max shift (0 = off)
	uint32_t indel_min;     // minimum match length after a shift
	// text (tar/FASTA header) parser
	uint32_t text_depth;    // hash-chain depth
	uint32_t text_nice;     // stop DP at matches this long
	uint32_t text_dp;       // 1 = optimal parse, 0 = greedy
	uint32_t text_lcap;     // DP: relax lengths <= lcap and the full length (0 = all)
} gc_params;

void gc_params_default(gc_params *p, int preset);

typedef struct gc_dna_index gc_dna_index;
typedef struct gc_text_index gc_text_index;

typedef struct {
	gc_params par;
	// stream buffer: absolute position x is at sb[x - base]
	uint8_t *sb;
	size_t cap;
	uint64_t base;
	uint64_t end;           // absolute end of valid data
	// pending DNA intervals [a, b)
	uint64_t *iv;
	size_t iv_n, iv_head, iv_cap;
	// encoder and indexes
	lz_enc e;
	gc_dna_index *dna;
	gc_text_index *txt;
	gxz_xzw w;
	// header-line callback scratch
	uint64_t payload_at;
	uint64_t last_seq_start;
	// statistics
	uint64_t n_anchor_lookups, n_anchor_hits;
	double t_parse_text, t_parse_dna;
	uint64_t bytes_text, bytes_dna;   // compressed bytes attributed per region
	uint64_t raw_text, raw_dna;
	uint64_t price_text, price_dna;   // GXZ_DBG_STATS builds
	uint64_t n_members;
} gc_comp;

void gc_open(gc_comp *c, const gc_params *par, const char *path);
/// Append one archive member: normalizes raw FASTA into the stream,
/// frames it with a ustar header and padding, and encodes it.
/// Returns the normalized payload length.
size_t gc_add_member(gc_comp *c, const char *name, const uint8_t *raw,
		size_t raw_len);
/// Bytes written to the output file so far (incl. pending chunk estimate).
uint64_t gc_out_bytes(const gc_comp *c);
/// Write the ustar end-of-archive marker, finish the .xz stream.
uint64_t gc_close(gc_comp *c);  // returns archive size in bytes

#endif
