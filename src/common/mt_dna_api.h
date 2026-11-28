// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       mt_dna_api.h
/// \brief      Internal API for Mode A Slice-Ring v2 shared-dictionary LZMA2 DNA encoder
//
///////////////////////////////////////////////////////////////////////////////

#ifndef LZMA_MT_DNA_API_H
#define LZMA_MT_DNA_API_H

#include "lzma.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define LZMA_DNA_SLICE_HT_BITS 21U
#define LZMA_DNA_SLICE_HT_COUNT (UINT32_C(1) << LZMA_DNA_SLICE_HT_BITS)
#define LZMA_DNA_MAX_PREV_SLICES 5U

typedef struct lzma_dna_slice_ht_s lzma_dna_slice_ht;
typedef struct lzma_dna_mt_worker_s lzma_dna_mt_worker;

extern lzma_dna_slice_ht *lzma_dna_slice_ht_alloc(void);
extern void lzma_dna_slice_ht_free(lzma_dna_slice_ht *ht);
extern void lzma_dna_slice_ht_normalize(lzma_dna_slice_ht *ht, uint32_t subvalue);
extern void lzma_dna_slice_ht_mark_dirty(lzma_dna_slice_ht *ht);

// Build a per-slice read-only 5-slot bucket index for win[slice_start .. slice_end).
// Runs completely independently per slice with zero locks or cross-slice writes.
// `stride` = 1 (--small), 2 (diverse --fast / clonal --small), or 8 (clonal --fast).
extern void lzma_dna_slice_ht_build(lzma_dna_slice_ht *ht, const uint8_t *win,
		size_t slice_start, size_t slice_end, size_t win_end,
		uint32_t win_pos_base, uint32_t stride);

extern lzma_dna_mt_worker *lzma_dna_mt_worker_alloc(
		const lzma_options_lzma *opt);
extern void lzma_dna_mt_worker_free(lzma_dna_mt_worker *w);
extern void lzma_dna_mt_worker_mark_dirty(lzma_dna_mt_worker *w);

// Encode slice win[slice_start .. slice_start + slice_len) as standard LZMA2
// chunks (without trailing 0x00 EOPM) against up to LZMA_DNA_MAX_PREV_SLICES
// preceding read-only slice tables `prev_hts[0..num_prev-1]` (newest -> oldest)
// PLUS a 64B-aligned 10.5M-slot thread-local on-the-fly table for intra-slice matches.
extern bool lzma_dna_mt_encode_slice(lzma_dna_mt_worker *w,
		const lzma_dna_slice_ht *const *prev_hts, uint32_t num_prev,
		const uint8_t *win,
		size_t slice_start, size_t slice_len,
		uint32_t win_pos_base, uint64_t abs_offset,
		bool is_first_slice, const lzma_options_lzma *opt,
		uint8_t **out_buf, size_t *out_size, size_t *out_cap,
		bool *emitted_lzma_props, size_t *first_lzma_hdr_off);

// Portable check helper (supports NONE, CRC32, CRC64, SHA256).
typedef struct lzma_dna_mt_check_s lzma_dna_mt_check;
extern lzma_dna_mt_check *lzma_dna_mt_check_alloc(lzma_check check);
extern void lzma_dna_mt_check_update(lzma_dna_mt_check *c,
		const uint8_t *buf, size_t size);
extern void lzma_dna_mt_check_finish(lzma_dna_mt_check *c,
		uint8_t out_bytes[64], size_t *out_len);
extern void lzma_dna_mt_check_free(lzma_dna_mt_check *c);

// Encode single-byte LZMA properties (lc/lp/pb) for 0xA0->0xC0 upgrade if needed.
extern uint8_t lzma_dna_mt_encode_lclppb(const lzma_options_lzma *opt);

#endif
