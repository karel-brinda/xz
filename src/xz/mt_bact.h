// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       mt_bact.h
/// \brief      Multi-threaded bacterial FASTA compression modes
///
/// Implements two complementary parallelization modes for .xz compression:
///   - Mode A (MT_MODE_STREAM, default for -T N): continuous-dictionary,
///     single-block ratio-preserving parallel LZMA2 wave encoding.
///   - Mode B (MT_MODE_BLOCK, -B / --mt-mode=block): genome-aligned
///     equal-sized independent .xz Block parallel encoding.
//
///////////////////////////////////////////////////////////////////////////////

#ifndef XZ_MT_BACT_H
#define XZ_MT_BACT_H

#ifdef MYTHREAD_ENABLED

/// Returns true if the current CLI options should use mt_bact parallel encoding.
extern bool mt_bact_should_use(const lzma_filter *filters, uint32_t threads);

/// Mode B: Genome-aligned equal-block parallel .xz encoder.
/// Returns true on success, false on error (or if caller should fall back to
/// single-threaded coder_normal() when *fallback_single is set to true).
extern bool mt_bact_encode_block(file_pair *pair, const lzma_filter *filters,
		lzma_check check, uint32_t threads, bool *fallback_single);

/// Mode A: Continuous-dictionary (single-block, ratio-preserving) parallel
/// .xz encoder using shared-dictionary LZMA2 state-reset-only (0xA0-0xBF)
/// wave slice encoding.
extern bool mt_bact_encode_stream(file_pair *pair, const lzma_filter *filters,
		lzma_check check, uint32_t threads, bool *fallback_single);

#endif

#endif
