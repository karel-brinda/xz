// SPDX-License-Identifier: 0BSD
// gxz: text (optimal) and DNA (anchor) parsers driving an lz_enc.

#ifndef GXZ_PARSE_H
#define GXZ_PARSE_H

#include "gxz_lzma.h"
#include "gxz_index.h"

typedef struct {
	uint32_t dict;          // dictionary size (64 MiB)
	uint32_t lc, lp, pb;
	// DNA anchor index
	uint32_t samp_bits;     // content-defined sampling rate 1/2^samp_bits
	uint32_t head_bits;     // sample hash-chain head table size
	uint32_t anchor_depth;  // chain candidates per sample
	uint32_t lookahead;     // anchor lookahead (bytes)
	uint32_t fwd_cap;       // forward extension cap for candidate scoring
	uint32_t long_rep;      // rep0 length taken without anchor search
	uint32_t snp_take;      // rep0 resuming this long after 1 mismatch: take SNP path
	uint32_t min_match;     // minimum new-match length in DNA
	uint32_t inherit_min;   // lazy index: inherit samples for copies >= this
	uint32_t head_refresh;  // lazy index: head refresh period (members)
	uint32_t lazy_index;    // T1: lazy copy-aware DNA indexing
	// text (tar/FASTA header) parser
	uint32_t text_depth;    // hash-chain depth
	uint32_t text_nice;     // stop DP at matches this long
	uint32_t text_dp;       // 1 = optimal parse, 2 = fast heuristic, 0 = greedy
	uint32_t text_lcap;     // DP: relax lengths <= lcap and the full length (0 = all)
	uint32_t text_skip;     // DP: skip chain search if a rep matches >= this (0 = off)
	uint32_t run_probe;     // DNA literal runs: skip candidate-free samples in-run
} gc_params;

void gc_params_default(gc_params *p, int preset);

typedef struct gx_opt gx_opt;

typedef struct {
	const gc_params *par;
	const uint8_t *sb;      // stream buffer: position x at sb[x - base]
	uint64_t base;
	gx_index *ix;
	lz_enc *e;
	gx_opt *opt;            // DP scratch
	// statistics
	uint64_t n_anchor_lookups, n_anchor_hits;
	uint64_t bytes_text, bytes_dna, raw_text, raw_dna;
	uint64_t price_text, price_dna;
	double t_text, t_dna;
	uint64_t cyc_text, cyc_search;
	bool timing;
	// Index-count snapshots for concurrent parsers (0 = read the index).
	uint64_t s_lim, t_lim;
} gx_parse;

void gx_parse_init(gx_parse *ps, const gc_params *par, gx_index *ix,
		lz_enc *e);
void gx_parse_free(gx_parse *ps);

/// Parse text bytes from e->pos up to y; `tid` is the text record id of e->pos.
void gx_parse_text(gx_parse *ps, uint64_t y, uint64_t tid);
/// Parse DNA from e->pos up to b; samples of the interval are ids [s0, s1).
/// With `lz` (single-threaded lazy indexing) samples are created on demand
/// and s1 is ignored.
void gx_parse_dna(gx_parse *ps, uint64_t b, uint64_t s0, uint64_t s1,
		gx_lazy *lz);

#endif
