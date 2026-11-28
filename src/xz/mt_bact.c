// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       mt_bact.c
/// \brief      Multi-threaded bacterial FASTA compression modes (Mode A & B)
//
///////////////////////////////////////////////////////////////////////////////

#include "private.h"
#include "mt_bact.h"
#include "mt_dna_api.h"

#ifdef MYTHREAD_ENABLED

#include <pthread.h>
#include <stdlib.h>
#include <string.h>


extern bool
mt_bact_should_use(const lzma_filter *filters, uint32_t threads)
{
	if (opt_mode != MODE_COMPRESS || opt_format != FORMAT_XZ)
		return false;

	if (threads <= 1)
		return false;

	// Preserve exact upstream behavior for explicit block-list,
	// block-size, or flush-timeout options.
	if (opt_block_list != NULL || opt_block_size > 0
			|| opt_flush_timeout != 0)
		return false;

	// Require single LZMA2 filter chain.
	if (filters == NULL || filters[0].id != LZMA_FILTER_LZMA2
			|| filters[1].id != LZMA_VLI_UNKNOWN)
		return false;

	return true;
}


static bool
write_buf_all(file_pair *pair, const uint8_t *data, size_t len)
{
	io_buf tmp;
	size_t off = 0;
	while (off < len) {
		size_t chunk = len - off;
		if (chunk > IO_BUFFER_SIZE)
			chunk = IO_BUFFER_SIZE;
		memcpy(tmp.u8, data + off, chunk);
		if (io_write(pair, &tmp, chunk))
			return true;
		off += chunk;
	}
	return false;
}


static ssize_t
pread_full(int fd, uint8_t *buf, size_t count, off_t offset)
{
	size_t done = 0;
	while (done < count) {
		ssize_t r = pread(fd, buf + done, count - done,
				offset + (off_t)done);
		if (r < 0) {
			if (errno == EINTR)
				continue;
			return -1;
		}
		if (r == 0)
			break;
		done += (size_t)r;
	}
	return (ssize_t)done;
}


// Extract sample prefix from a FASTA header starting right after '>'
// (up to first '.', ' ', '\t', '\r', '\n', capped at 128 bytes).
static size_t
extract_sample_prefix(const uint8_t *buf, size_t len, size_t header_pos,
		char out_prefix[128])
{
	size_t p = header_pos + 1;
	size_t n = 0;
	while (p < len && n < 128) {
		const uint8_t c = buf[p];
		if (c == '.' || c == ' ' || c == '\t' || c == '\r' || c == '\n')
			break;
		out_prefix[n++] = (char)c;
		++p;
	}
	return n;
}


// Find the best genome-start boundary in buf[0..len] at or after `target`.
// Priority 1: '>' header at line start whose sample prefix differs from the
//             preceding header's sample prefix (MiniPhy ><sample_id>.contig).
// Priority 2: First '>' header at line start >= target.
// Priority 3: Raw `target` byte offset (non-FASTA fallback).
static size_t
find_genome_boundary_in_buf(const uint8_t *buf, size_t len, size_t target)
{
	if (target >= len)
		return len;

	char prev_sample[128];
	size_t prev_len = 0;

	// Scan backwards from target to find the preceding '>' header's sample prefix.
	size_t back_p = target;
	while (back_p > 0) {
		--back_p;
		if (buf[back_p] == '>'
				&& (back_p == 0 || buf[back_p - 1] == '\n')) {
			prev_len = extract_sample_prefix(buf, len, back_p,
					prev_sample);
			break;
		}
	}

	size_t first_header = SIZE_MAX;
	size_t p = target;
	while (p < len) {
		const uint8_t *gt = memchr(buf + p, '>', len - p);
		if (gt == NULL)
			break;
		const size_t pos = (size_t)(gt - buf);
		if (pos == 0 || buf[pos - 1] == '\n') {
			if (first_header == SIZE_MAX)
				first_header = pos;

			char cur_sample[128];
			const size_t cur_len = extract_sample_prefix(
					buf, len, pos, cur_sample);
			if (prev_len > 0 && cur_len > 0
					&& (cur_len != prev_len
						|| memcmp(cur_sample, prev_sample,
							cur_len) != 0)) {
				return pos;
			}
			if (cur_len > 0) {
				memcpy(prev_sample, cur_sample, cur_len);
				prev_len = cur_len;
			}
		}
		p = pos + 1;
	}

	if (first_header != SIZE_MAX)
		return first_header;

	return target;
}


// Encode a byte range from either memory (in_mem != NULL) or fd via pread()
// into a complete standard .xz Block (Header + Compressed Data + Padding + Check).
typedef struct {
	int src_fd;
	const uint8_t *in_mem;
	uint64_t start_off;
	uint64_t end_off;

	lzma_filter filters[LZMA_FILTERS_MAX + 1];
	lzma_options_lzma lzma_opt;
	lzma_check check;

	uint8_t header[LZMA_BLOCK_HEADER_SIZE_MAX];
	uint32_t header_size;
	uint8_t *out_data;
	size_t out_size;
	size_t out_cap;

	uint64_t unpadded_size;
	uint64_t uncompressed_size;
	bool ok;
} block_job;


static void *
block_worker(void *arg)
{
	block_job *job = arg;
	job->ok = false;

	const uint64_t total_in = job->end_off - job->start_off;
	// Clamp block dict_size to actual block length (never needs larger than
	// the block itself; saves RAM and page faults on small blocks).
	if (total_in > 0 && total_in < job->lzma_opt.dict_size) {
		uint32_t d = (uint32_t)total_in;
		if (d < LZMA_DICT_SIZE_MIN)
			d = LZMA_DICT_SIZE_MIN;
		job->lzma_opt.dict_size = d;
	}

	lzma_block block;
	memset(&block, 0, sizeof(block));
	block.version = 0;
	block.check = job->check;
	block.filters = job->filters;
	block.compressed_size = LZMA_VLI_UNKNOWN;
	block.uncompressed_size = LZMA_VLI_UNKNOWN;

	if (lzma_block_header_size(&block) != LZMA_OK)
		return NULL;

	lzma_stream bstrm = LZMA_STREAM_INIT;
	if (lzma_block_encoder(&bstrm, &block) != LZMA_OK)
		return NULL;

	size_t cap = (size_t)(total_in / 16 + 1024 * 1024);
	if (cap < 262144)
		cap = 262144;
	if (cap > 64 * 1024 * 1024)
		cap = 64 * 1024 * 1024;

	uint8_t *out = malloc(cap);
	uint8_t *in_chunk = (job->in_mem == NULL) ? malloc(262144) : NULL;
	if (out == NULL || (job->in_mem == NULL && in_chunk == NULL)) {
		free(out);
		free(in_chunk);
		lzma_end(&bstrm);
		return NULL;
	}

	uint64_t cur_off = job->start_off;
	size_t out_pos = 0;
	lzma_action action = LZMA_RUN;

	if (job->in_mem != NULL) {
		bstrm.next_in = job->in_mem + job->start_off;
		bstrm.avail_in = (size_t)total_in;
		action = LZMA_FINISH;
	}

	while (true) {
		if (job->in_mem == NULL && bstrm.avail_in == 0
				&& action == LZMA_RUN) {
			uint64_t rem = job->end_off - cur_off;
			if (rem == 0) {
				action = LZMA_FINISH;
			} else {
				size_t to_read = rem > 262144 ? 262144 : (size_t)rem;
				ssize_t r = pread_full(job->src_fd, in_chunk,
						to_read, (off_t)cur_off);
				if (r <= 0) {
					free(out);
					free(in_chunk);
					lzma_end(&bstrm);
					return NULL;
				}
				cur_off += (uint64_t)r;
				bstrm.next_in = in_chunk;
				bstrm.avail_in = (size_t)r;
				if (cur_off == job->end_off)
					action = LZMA_FINISH;
			}
		}

		if (cap - out_pos < 262144) {
			size_t new_cap = cap * 2;
			if (new_cap < out_pos + 1024 * 1024)
				new_cap = out_pos + 1024 * 1024;
			uint8_t *n = realloc(out, new_cap);
			if (n == NULL) {
				free(out);
				free(in_chunk);
				lzma_end(&bstrm);
				return NULL;
			}
			out = n;
			cap = new_cap;
		}

		bstrm.next_out = out + out_pos;
		bstrm.avail_out = cap - out_pos;

		const lzma_ret ret = lzma_code(&bstrm, action);
		out_pos = cap - bstrm.avail_out;

		if (ret == LZMA_STREAM_END)
			break;
		if (ret != LZMA_OK) {
			free(out);
			free(in_chunk);
			lzma_end(&bstrm);
			return NULL;
		}
	}

	free(in_chunk);
	lzma_end(&bstrm);

	// Recompute Block Header with exact compressed_size and uncompressed_size.
	if (lzma_block_header_size(&block) != LZMA_OK
			|| lzma_block_header_encode(&block, job->header) != LZMA_OK) {
		free(out);
		return NULL;
	}

	job->header_size = block.header_size;
	job->out_data = out;
	job->out_size = out_pos;
	job->out_cap = cap;
	job->unpadded_size = lzma_block_unpadded_size(&block);
	job->uncompressed_size = block.uncompressed_size;
	job->ok = true;
	return NULL;
}


static bool
write_xz_stream_header(file_pair *pair, lzma_check check)
{
	lzma_stream_flags sf = {
		.version = 0,
		.check = check,
	};
	uint8_t hdr[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_header_encode(&sf, hdr) != LZMA_OK)
		return true;
	return write_buf_all(pair, hdr, sizeof(hdr));
}


static bool
write_xz_index_and_footer(file_pair *pair, lzma_index *idx, lzma_check check)
{
	lzma_stream istrm = LZMA_STREAM_INIT;
	if (lzma_index_encoder(&istrm, idx) != LZMA_OK)
		return true;

	uint8_t buf[16384];
	while (true) {
		istrm.next_out = buf;
		istrm.avail_out = sizeof(buf);
		lzma_ret ret = lzma_code(&istrm, LZMA_RUN);
		const size_t written = sizeof(buf) - istrm.avail_out;
		if (written > 0 && write_buf_all(pair, buf, written)) {
			lzma_end(&istrm);
			return true;
		}
		if (ret == LZMA_STREAM_END)
			break;
		if (ret != LZMA_OK) {
			lzma_end(&istrm);
			return true;
		}
	}
	lzma_end(&istrm);

	lzma_stream_flags sf = {
		.version = 0,
		.backward_size = lzma_index_size(idx),
		.check = check,
	};
	uint8_t ftr[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_footer_encode(&sf, ftr) != LZMA_OK)
		return true;
	return write_buf_all(pair, ftr, sizeof(ftr));
}


static bool
encode_block_jobs_parallel(file_pair *pair, block_job *jobs, uint32_t count,
		lzma_index *idx, bool *stream_header_written, lzma_check check)
{
	if (count == 0)
		return true;

	pthread_t *tids = NULL;
	if (count > 1) {
		tids = calloc(count - 1, sizeof(pthread_t));
		if (tids == NULL)
			return false;
	}

	// Launch worker threads for jobs[1..count-1], run jobs[0] on main thread
	// so total active compute threads is strictly <= count <= N.
	uint32_t launched = 0;
	for (uint32_t i = 1; i < count; ++i) {
		if (pthread_create(&tids[i - 1], NULL, block_worker,
				&jobs[i]) != 0)
			break;
		++launched;
	}

	// Run job 0 (and any unlaunched fallback jobs) on main thread.
	block_worker(&jobs[0]);
	for (uint32_t i = 1 + launched; i < count; ++i)
		block_worker(&jobs[i]);

	bool ok = true;
	if (!*stream_header_written) {
		if (write_xz_stream_header(pair, check))
			ok = false;
		*stream_header_written = true;
	}

	for (uint32_t i = 0; i < count; ++i) {
		if (i >= 1 && i <= launched)
			pthread_join(tids[i - 1], NULL);

		if (ok && jobs[i].ok) {
			if (write_buf_all(pair, jobs[i].header,
						jobs[i].header_size)
					|| write_buf_all(pair, jobs[i].out_data,
						jobs[i].out_size)
					|| lzma_index_append(idx, NULL,
						jobs[i].unpadded_size,
						jobs[i].uncompressed_size)
						!= LZMA_OK) {
				ok = false;
			}
		} else {
			ok = false;
		}

		free(jobs[i].out_data);
		jobs[i].out_data = NULL;
	}

	free(tids);
	return ok;
}


static void
init_block_job(block_job *job, int src_fd, const uint8_t *in_mem,
		uint64_t start_off, uint64_t end_off,
		const lzma_filter *filters, lzma_check check)
{
	memset(job, 0, sizeof(*job));
	job->src_fd = src_fd;
	job->in_mem = in_mem;
	job->start_off = start_off;
	job->end_off = end_off;
	job->check = check;
	job->lzma_opt = *(const lzma_options_lzma *)filters[0].options;
	job->filters[0].id = LZMA_FILTER_LZMA2;
	job->filters[0].options = &job->lzma_opt;
	job->filters[1].id = LZMA_VLI_UNKNOWN;
}


// Non-seekable pipe fallback for Mode B: reads genome-aligned streaming blocks
// (or splits a small pipe cleanly into N genome-aligned blocks if EOF arrives
// before the first streaming block fills) and encodes up to N blocks in parallel.
static bool
mt_bact_encode_block_pipe(file_pair *pair, const lzma_filter *filters,
		lzma_check check, uint32_t threads, bool *fallback_single)
{
	const lzma_options_lzma *lopt = filters[0].options;
	uint64_t target_bs = (uint64_t)lopt->dict_size * 3;
	if (target_bs < (UINT64_C(64) << 20))
		target_bs = UINT64_C(64) << 20;
	const size_t scan_extra = 8U << 20;

	// Read first chunk up to target_bs + scan_extra to detect small pipes vs huge pipes.
	size_t cap = (size_t)(target_bs + scan_extra);
	uint8_t *buf = malloc(cap);
	if (buf == NULL) {
		*fallback_single = true;
		return false;
	}

	size_t filled = 0;
	bool eof = false;
	io_buf rtmp;
	while (filled < cap) {
		size_t want = cap - filled;
		if (want > IO_BUFFER_SIZE)
			want = IO_BUFFER_SIZE;
		size_t got = io_read(pair, &rtmp, want);
		if (got == SIZE_MAX) {
			free(buf);
			return false;
		}
		if (got > 0) {
			memcpy(buf + filled, rtmp.u8, got);
			filled += got;
		}
		if (pair->src_eof) {
			eof = true;
			break;
		}
	}

	lzma_index *idx = lzma_index_init(NULL);
	if (idx == NULL) {
		free(buf);
		return false;
	}
	bool hdr_written = false;

	if (eof) {
		if (filled == 0) {
			bool ok = !write_xz_stream_header(pair, check)
					&& !write_xz_index_and_footer(pair, idx, check);
			lzma_index_end(idx, NULL);
			free(buf);
			return ok;
		}

		// Entire pipe fit in first buffer: split into N equal genome-aligned blocks!
		uint32_t nb = threads;
		if (filled < 131072)
			nb = 1;
		else if (filled / 65536 < nb)
			nb = (uint32_t)(filled / 65536);
		if (nb < 1)
			nb = 1;

		uint64_t *splits = calloc(nb + 1, sizeof(uint64_t));
		block_job *jobs = calloc(nb, sizeof(block_job));
		if (splits == NULL || jobs == NULL) {
			free(splits);
			free(jobs);
			lzma_index_end(idx, NULL);
			free(buf);
			return false;
		}

		splits[0] = 0;
		uint32_t actual = 0;
		for (uint32_t k = 1; k < nb; ++k) {
			size_t ideal = (filled * k) / nb;
			size_t pos = find_genome_boundary_in_buf(buf, filled, ideal);
			if (pos > splits[actual] && pos < filled)
				splits[++actual] = pos;
		}
		splits[++actual] = filled;

		for (uint32_t i = 0; i < actual; ++i)
			init_block_job(&jobs[i], -1, buf, splits[i],
					splits[i + 1], filters, check);

		bool ok = encode_block_jobs_parallel(pair, jobs, actual,
				idx, &hdr_written, check);
		if (ok)
			ok = !write_xz_index_and_footer(pair, idx, check);

		free(jobs);
		free(splits);
		lzma_index_end(idx, NULL);
		free(buf);
		return ok;
	}

	// Huge pipe (> target_bs): stream waves of up to `threads` genome-aligned blocks.
	uint8_t **wave_bufs = calloc(threads, sizeof(uint8_t *));
	size_t *wave_lens = calloc(threads, sizeof(size_t));
	block_job *jobs = calloc(threads, sizeof(block_job));
	if (wave_bufs == NULL || wave_lens == NULL || jobs == NULL) {
		free(wave_bufs);
		free(wave_lens);
		free(jobs);
		lzma_index_end(idx, NULL);
		free(buf);
		return false;
	}

	bool ok = true;
	uint8_t *carry = buf;
	size_t carry_len = filled;
	buf = NULL;

	while (ok && (carry_len > 0 || !eof)) {
		uint32_t wn = 0;
		while (wn < threads && (carry_len > 0 || !eof)) {
			// Fill current block buffer up to target_bs + scan_extra
			uint8_t *b = carry;
			size_t blen = carry_len;
			carry = NULL;
			carry_len = 0;

			if (b == NULL) {
				b = malloc(cap);
				if (b == NULL) {
					ok = false;
					break;
				}
			}
			while (!eof && blen < cap) {
				size_t want = cap - blen;
				if (want > IO_BUFFER_SIZE)
					want = IO_BUFFER_SIZE;
				size_t got = io_read(pair, &rtmp, want);
				if (got == SIZE_MAX) {
					ok = false;
					break;
				}
				if (got > 0) {
					memcpy(b + blen, rtmp.u8, got);
					blen += got;
				}
				if (pair->src_eof) {
					eof = true;
					break;
				}
			}
			if (!ok || blen == 0) {
				free(b);
				break;
			}

			size_t split_pos = blen;
			if (!eof && blen > (size_t)target_bs) {
				split_pos = find_genome_boundary_in_buf(
						b, blen, (size_t)target_bs);
				if (split_pos == 0 || split_pos > blen)
					split_pos = (size_t)target_bs;
				carry_len = blen - split_pos;
				if (carry_len > 0) {
					carry = malloc(cap);
					if (carry == NULL) {
						free(b);
						ok = false;
						break;
					}
					memcpy(carry, b + split_pos, carry_len);
				}
			}

			wave_bufs[wn] = b;
			wave_lens[wn] = split_pos;
			init_block_job(&jobs[wn], -1, b, 0, split_pos,
					filters, check);
			++wn;
		}

		if (ok && wn > 0) {
			ok = encode_block_jobs_parallel(pair, jobs, wn,
					idx, &hdr_written, check);
		}
		for (uint32_t i = 0; i < wn; ++i) {
			free(wave_bufs[i]);
			wave_bufs[i] = NULL;
		}
	}

	free(carry);
	if (ok) {
		if (!hdr_written)
			ok = !write_xz_stream_header(pair, check);
		if (ok)
			ok = !write_xz_index_and_footer(pair, idx, check);
	}

	free(wave_bufs);
	free(wave_lens);
	free(jobs);
	lzma_index_end(idx, NULL);
	return ok;
}


extern bool
mt_bact_encode_block(file_pair *pair, const lzma_filter *filters,
		lzma_check check, uint32_t threads, bool *fallback_single)
{
	*fallback_single = false;

	struct stat st;
	off_t cur_off = -1;
	const bool is_reg = (fstat(pair->src_fd, &st) == 0
			&& S_ISREG(st.st_mode)
			&& (cur_off = lseek(pair->src_fd, 0, SEEK_CUR)) >= 0
			&& st.st_size >= cur_off);

	if (!is_reg) {
		return mt_bact_encode_block_pipe(pair, filters, check,
				threads, fallback_single);
	}

	const uint64_t base_off = (uint64_t)cur_off;
	const uint64_t end_off = (uint64_t)st.st_size;
	const uint64_t total_size = end_off - base_off;

	if (total_size < 131072 || threads <= 1) {
		*fallback_single = true;
		return false;
	}

	uint32_t num_blocks = threads;
	if (total_size / 65536 < num_blocks)
		num_blocks = (uint32_t)(total_size / 65536);
	if (num_blocks <= 1) {
		*fallback_single = true;
		return false;
	}

	uint64_t *splits = calloc(num_blocks + 1, sizeof(uint64_t));
	block_job *jobs = calloc(num_blocks, sizeof(block_job));
	const size_t scan_back = 256U << 10;
	const size_t scan_fwd = 8U << 20;
	uint8_t *scan_buf = malloc(scan_back + scan_fwd);
	if (splits == NULL || jobs == NULL || scan_buf == NULL) {
		free(splits);
		free(jobs);
		free(scan_buf);
		*fallback_single = true;
		return false;
	}

	splits[0] = base_off;
	uint32_t actual = 0;

	for (uint32_t k = 1; k < num_blocks; ++k) {
		const uint64_t ideal = base_off + (total_size * k) / num_blocks;
		if (ideal <= splits[actual] || ideal >= end_off)
			continue;

		const uint64_t win_start = (ideal > splits[actual] + scan_back)
				? (ideal - scan_back) : splits[actual];
		const uint64_t next_ideal = base_off
				+ (total_size * (k + 1)) / num_blocks;
		uint64_t win_end = ideal + scan_fwd;
		if (win_end > next_ideal)
			win_end = next_ideal;
		if (win_end > end_off)
			win_end = end_off;

		const size_t win_len = (size_t)(win_end - win_start);
		ssize_t r = pread_full(pair->src_fd, scan_buf, win_len,
				(off_t)win_start);
		uint64_t snapped = ideal;
		if (r > 0 && (uint64_t)r > (ideal - win_start)) {
			const size_t rel = find_genome_boundary_in_buf(
					scan_buf, (size_t)r,
					(size_t)(ideal - win_start));
			snapped = win_start + rel;
		}
		if (snapped > splits[actual] && snapped < end_off)
			splits[++actual] = snapped;
	}
	splits[++actual] = end_off;
	free(scan_buf);

	for (uint32_t i = 0; i < actual; ++i)
		init_block_job(&jobs[i], pair->src_fd, NULL,
				splits[i], splits[i + 1], filters, check);

	lzma_index *idx = lzma_index_init(NULL);
	if (idx == NULL) {
		free(splits);
		free(jobs);
		return false;
	}

	bool hdr_written = false;
	bool ok = encode_block_jobs_parallel(pair, jobs, actual,
			idx, &hdr_written, check);
	if (ok)
		ok = !write_xz_index_and_footer(pair, idx, check);

	// Advance src_fd to EOF cleanly.
	(void)lseek(pair->src_fd, (off_t)end_off, SEEK_SET);
	pair->src_eof = true;

	lzma_index_end(idx, NULL);
	free(splits);
	free(jobs);
	return ok;
}


// ===========================================================================
// Mode A: Continuous-dictionary / ratio-preserving parallel LZMA2 Slice-Ring
// ===========================================================================

typedef struct {
	void *ht;
	const uint8_t *win;
	size_t slice_start;
	size_t slice_end;
	size_t win_end;
	uint32_t win_pos_base;
	uint32_t subvalue;
} mode_a_build_job;


static void *
mode_a_norm_worker(void *arg)
{
	mode_a_build_job *j = arg;
	lzma_dna_slice_ht_normalize(j->ht, j->subvalue);
	return NULL;
}


static void *
mode_a_build_worker(void *arg)
{
	mode_a_build_job *j = arg;
	lzma_dna_slice_ht_build(j->ht, j->win, j->slice_start, j->slice_end,
			j->win_end, j->win_pos_base);
	return NULL;
}


typedef struct {
	lzma_dna_mt_worker *worker;
	const void *prev_hts[LZMA_DNA_MAX_PREV_SLICES];
	uint32_t num_prev;
	const uint8_t *win;
	size_t slice_start;
	size_t slice_len;
	uint32_t win_pos_base;
	uint64_t abs_offset;
	bool is_first_slice;
	lzma_options_lzma opt;

	uint8_t *out_buf;
	size_t out_size;
	size_t out_cap;
	bool emitted_props;
	size_t first_lzma_hdr_off;
	bool ok;
} mode_a_slice_job;


static void *
mode_a_slice_worker(void *arg)
{
	mode_a_slice_job *j = arg;
	j->ok = lzma_dna_mt_encode_slice(j->worker, j->prev_hts, j->num_prev,
			j->win, j->slice_start, j->slice_len,
			j->win_pos_base, j->abs_offset,
			j->is_first_slice, &j->opt,
			&j->out_buf, &j->out_size, &j->out_cap,
			&j->emitted_props, &j->first_lzma_hdr_off);
	return NULL;
}


static void
run_parallel_jobs(void *(*fn)(void *), void *jobs_base, size_t job_stride,
		uint32_t count)
{
	if (count == 0)
		return;
	if (count == 1) {
		fn(jobs_base);
		return;
	}

	pthread_t tids[128];
	pthread_t *tp = tids;
	if (count - 1 > 128)
		tp = malloc((count - 1) * sizeof(pthread_t));

	uint32_t launched = 0;
	if (tp != NULL) {
		for (uint32_t i = 1; i < count; ++i) {
			if (pthread_create(&tp[i - 1], NULL, fn,
					(uint8_t *)jobs_base + i * job_stride)
					!= 0)
				break;
			++launched;
		}
	}

	// Main thread runs job 0 (and any unlaunched jobs) => strictly <= count threads.
	fn(jobs_base);
	for (uint32_t i = 1 + launched; i < count; ++i)
		fn((uint8_t *)jobs_base + i * job_stride);

	for (uint32_t i = 0; i < launched; ++i)
		pthread_join(tp[i], NULL);

	if (tp != tids)
		free(tp);
}


static size_t
read_wave_bytes(file_pair *pair, uint8_t *dst, size_t max_bytes, bool *eof)
{
	size_t filled = 0;
	io_buf rtmp;
	while (filled < max_bytes) {
		size_t want = max_bytes - filled;
		if (want > IO_BUFFER_SIZE)
			want = IO_BUFFER_SIZE;
		size_t got = io_read(pair, &rtmp, want);
		if (got == SIZE_MAX)
			return SIZE_MAX;
		if (got > 0) {
			memcpy(dst + filled, rtmp.u8, got);
			filled += got;
		}
		if (pair->src_eof) {
			*eof = true;
			break;
		}
	}
	return filled;
}


extern bool
mt_bact_encode_stream(file_pair *pair, const lzma_filter *filters,
		lzma_check check, uint32_t threads, bool *fallback_single)
{
	*fallback_single = false;

	const lzma_options_lzma *lopt = filters[0].options;
	if (lopt == NULL || lopt->mf != LZMA_MF_BT4
			|| lopt->dict_size < (UINT32_C(1) << 22)
			|| threads <= 1) {
		*fallback_single = true;
		return false;
	}

	struct stat st;
	off_t cur_off = -1;
	const bool is_reg = (fstat(pair->src_fd, &st) == 0
			&& S_ISREG(st.st_mode)
			&& (cur_off = lseek(pair->src_fd, 0, SEEK_CUR)) >= 0
			&& st.st_size >= cur_off);

	uint64_t total_size = 0;
	if (is_reg) {
		total_size = (uint64_t)(st.st_size - cur_off);
		// Small files (< 8 MiB): run single-threaded (Blocks: 1, zero startup cost).
		if (total_size < (UINT64_C(8) << 20)) {
			*fallback_single = true;
			return false;
		}
	}

	if (threads > 64)
		threads = 64;

	const size_t dict_size = lopt->dict_size;
	// Target 16 MiB per slice so 4 preceding slice tables cover the full 64 MiB dict.
	size_t wave_cap = (size_t)threads * (16U << 20);
	if (wave_cap > (128U << 20))
		wave_cap = 128U << 20;
	if (is_reg && total_size <= wave_cap)
		wave_cap = (size_t)total_size;

	uint8_t *win = malloc(dict_size + wave_cap + 128);
	lzma_dna_mt_check *chk = lzma_dna_mt_check_alloc(check);
	lzma_index *idx = lzma_index_init(NULL);
	mode_a_build_job *bjobs = calloc(threads, sizeof(mode_a_build_job));
	mode_a_slice_job *sjobs = calloc(threads, sizeof(mode_a_slice_job));

	void *ring_hts[LZMA_DNA_MAX_PREV_SLICES];
	uint32_t ring_count = 0;
	void *wave_hts[64];
	void *free_hts[64 + LZMA_DNA_MAX_PREV_SLICES];
	uint32_t free_count = 0;
	memset(ring_hts, 0, sizeof(ring_hts));
	memset(wave_hts, 0, sizeof(wave_hts));
	memset(free_hts, 0, sizeof(free_hts));

	bool ok = (win != NULL && chk != NULL
			&& idx != NULL && bjobs != NULL && sjobs != NULL);
	if (ok) {
		for (uint32_t t = 0; t < threads; ++t) {
			sjobs[t].worker = lzma_dna_mt_worker_alloc(lopt);
			sjobs[t].opt = *lopt;
			if (sjobs[t].worker == NULL) {
				ok = false;
				break;
			}
		}
	}

	if (!ok) {
		if (sjobs != NULL) {
			for (uint32_t t = 0; t < threads; ++t)
				lzma_dna_mt_worker_free(sjobs[t].worker);
		}
		free(sjobs);
		free(bjobs);
		if (idx != NULL)
			lzma_index_end(idx, NULL);
		lzma_dna_mt_check_free(chk);
		free(win);
		*fallback_single = true;
		return false;
	}

	// Prepare single-block .xz headers (compressed/uncompressed sizes unknown).
	lzma_filter bfilters[2];
	lzma_options_lzma bopt = *lopt;
	bfilters[0].id = LZMA_FILTER_LZMA2;
	bfilters[0].options = &bopt;
	bfilters[1].id = LZMA_VLI_UNKNOWN;

	lzma_block block;
	memset(&block, 0, sizeof(block));
	block.version = 0;
	block.check = check;
	block.filters = bfilters;
	block.compressed_size = LZMA_VLI_UNKNOWN;
	block.uncompressed_size = LZMA_VLI_UNKNOWN;

	uint8_t block_hdr[LZMA_BLOCK_HEADER_SIZE_MAX];
	if (lzma_block_header_size(&block) != LZMA_OK
			|| lzma_block_header_encode(&block, block_hdr) != LZMA_OK)
		ok = false;

	bool stream_hdr_written = false;
	bool block_hdr_written = false;
	bool props_emitted = false;
	bool eof = false;

	size_t hist_len = 0;
	uint32_t wave_pos_base = (uint32_t)dict_size + 1U;
	uint64_t total_uncomp = 0;
	uint64_t total_lzma2 = 0;
	const uint8_t props_byte = lzma_dna_mt_encode_lclppb(lopt);

	while (ok && !eof && !user_abort) {
		const size_t wave_len = read_wave_bytes(pair, win + hist_len,
				wave_cap, &eof);
		if (wave_len == SIZE_MAX) {
			ok = false;
			break;
		}
		if (wave_len == 0)
			break;

		// Zero tail padding past end of wave for lzma_memcmplen safety.
		memset(win + hist_len + wave_len, 0, 128);

		// Write Stream Header + single Block Header on first non-empty wave.
		if (!stream_hdr_written) {
			if (write_xz_stream_header(pair, check)) {
				ok = false;
				break;
			}
			stream_hdr_written = true;
		}
		if (!block_hdr_written) {
			if (write_buf_all(pair, block_hdr, block.header_size)) {
				ok = false;
				break;
			}
			block_hdr_written = true;
		}

		// Update integrity check over wave input bytes.
		lzma_dna_mt_check_update(chk, win + hist_len, wave_len);

		// Normalize retained ring tables before uint32 positions approach UINT32_MAX.
		if ((uint64_t)wave_pos_base + wave_len + 64 >= UINT32_MAX) {
			const uint32_t sub = wave_pos_base
					- ((uint32_t)dict_size + 1U);
			for (uint32_t r = 0; r < ring_count; ++r) {
				bjobs[r].ht = ring_hts[r];
				bjobs[r].subvalue = sub;
			}
			run_parallel_jobs(mode_a_norm_worker, bjobs,
					sizeof(mode_a_build_job), ring_count);
			wave_pos_base -= sub;
		}

		const uint32_t win_pos_base = wave_pos_base - (uint32_t)hist_len;

		uint32_t nslices = threads;
		if (wave_len < (1U << 20))
			nslices = 1;
		else if (wave_len / (256U << 10) < nslices)
			nslices = (uint32_t)(wave_len / (256U << 10));
		if (nslices < 1)
			nslices = 1;

		// Compute slice boundaries.
		size_t s_rel[65];
		for (uint32_t t = 0; t <= nslices; ++t)
			s_rel[t] = (wave_len * t) / nslices;

		// Phase 1: Build per-slice read-only 5-slot bucket tables in parallel
		// (zero locks, zero sharding). On the final wave, the last slice's table
		// is never read by any subsequent slice, so skip building it.
		const uint32_t build_count = eof ? (nslices - 1U) : nslices;
		for (uint32_t t = 0; t < build_count; ++t) {
			if (free_count > 0) {
				wave_hts[t] = free_hts[--free_count];
			} else {
				wave_hts[t] = lzma_dna_slice_ht_alloc();
				if (wave_hts[t] == NULL) {
					ok = false;
					break;
				}
			}
			bjobs[t].ht = wave_hts[t];
			bjobs[t].win = win;
			bjobs[t].slice_start = hist_len + s_rel[t];
			bjobs[t].slice_end = hist_len + s_rel[t + 1];
			bjobs[t].win_end = hist_len + wave_len;
			bjobs[t].win_pos_base = win_pos_base;
		}
		if (!ok) {
			for (uint32_t t = 0; t < build_count; ++t) {
				if (wave_hts[t] != NULL) {
					free_hts[free_count++] = wave_hts[t];
					wave_hts[t] = NULL;
				}
			}
			break;
		}
		if (build_count > 0) {
			run_parallel_jobs(mode_a_build_worker, bjobs,
					sizeof(mode_a_build_job), build_count);
		}

		// Phase 2: Parallel LZMA2 slice encoding against unbroken 64 MiB history!
		// Each slice `t` reads its own thread-local intra-slice table + up to
		// LZMA_DNA_MAX_PREV_SLICES immediately preceding read-only slice tables
		// (newest -> oldest), guaranteeing zero eviction from future slices.
		for (uint32_t t = 0; t < nslices; ++t) {
			uint32_t np = 0;
			for (int32_t k = (int32_t)t - 1;
					k >= 0 && np < LZMA_DNA_MAX_PREV_SLICES;
					--k)
				sjobs[t].prev_hts[np++] = wave_hts[k];
			for (uint32_t r = 0;
					r < ring_count && np < LZMA_DNA_MAX_PREV_SLICES;
					++r)
				sjobs[t].prev_hts[np++] = ring_hts[r];
			sjobs[t].num_prev = np;

			sjobs[t].win = win;
			sjobs[t].slice_start = hist_len + s_rel[t];
			sjobs[t].slice_len = s_rel[t + 1] - s_rel[t];
			sjobs[t].win_pos_base = win_pos_base;
			sjobs[t].abs_offset = total_uncomp + s_rel[t];
			sjobs[t].is_first_slice = (total_uncomp == 0 && t == 0);
			sjobs[t].ok = false;
		}
		run_parallel_jobs(mode_a_slice_worker, sjobs,
				sizeof(mode_a_slice_job), nslices);

		// Phase 3: Write encoded LZMA2 slice chunks in deterministic order.
		for (uint32_t t = 0; t < nslices; ++t) {
			if (!sjobs[t].ok) {
				ok = false;
				break;
			}
			if (!props_emitted && !sjobs[t].emitted_props
					&& sjobs[t].first_lzma_hdr_off != SIZE_MAX) {
				const size_t hoff = sjobs[t].first_lzma_hdr_off;
				uint8_t patched[6];
				memcpy(patched, sjobs[t].out_buf + hoff, 5);
				patched[0] = (uint8_t)((patched[0] & 0x1FU) | 0xC0U);
				patched[5] = props_byte;

				if ((hoff > 0 && write_buf_all(pair, sjobs[t].out_buf,
							hoff))
						|| write_buf_all(pair, patched, 6)
						|| write_buf_all(pair,
							sjobs[t].out_buf + hoff + 5,
							sjobs[t].out_size - (hoff + 5))) {
					ok = false;
					break;
				}
				total_lzma2 += sjobs[t].out_size + 1;
				props_emitted = true;
			} else {
				if (sjobs[t].out_size > 0
						&& write_buf_all(pair, sjobs[t].out_buf,
							sjobs[t].out_size)) {
					ok = false;
					break;
				}
				total_lzma2 += sjobs[t].out_size;
				if (sjobs[t].emitted_props)
					props_emitted = true;
			}
		}

		// Phase 4: O(1) slice-ring pointer rotation (retain newest 4 slice tables,
		// recycle all older tables back to free_hts[]).
		if (!eof) {
			void *new_ring[LZMA_DNA_MAX_PREV_SLICES];
			uint32_t new_count = 0;

			// Retain trailing slices of this wave (newest -> oldest).
			uint32_t keep_wave = build_count < LZMA_DNA_MAX_PREV_SLICES
					? build_count : LZMA_DNA_MAX_PREV_SLICES;
			for (uint32_t k = 0; k < keep_wave; ++k) {
				uint32_t idx_w = build_count - 1U - k;
				new_ring[new_count++] = wave_hts[idx_w];
				wave_hts[idx_w] = NULL;
			}
			// Recycle earlier slices of this wave.
			for (uint32_t t = 0; t < build_count - keep_wave; ++t) {
				free_hts[free_count++] = wave_hts[t];
				wave_hts[t] = NULL;
			}
			// Retain oldest needed slices from previous ring; recycle the rest.
			for (uint32_t r = 0; r < ring_count; ++r) {
				if (new_count < LZMA_DNA_MAX_PREV_SLICES)
					new_ring[new_count++] = ring_hts[r];
				else
					free_hts[free_count++] = ring_hts[r];
			}
			for (uint32_t r = 0; r < new_count; ++r)
				ring_hts[r] = new_ring[r];
			ring_count = new_count;
		} else {
			for (uint32_t t = 0; t < build_count; ++t) {
				if (wave_hts[t] != NULL) {
					free_hts[free_count++] = wave_hts[t];
					wave_hts[t] = NULL;
				}
			}
		}

		total_uncomp += wave_len;
		wave_pos_base += (uint32_t)wave_len;

		// Slide trailing dict_size bytes to win[0..new_hist) for next wave.
		if (ok && !eof) {
			const size_t avail_total = hist_len + wave_len;
			const size_t new_hist = avail_total > dict_size
					? dict_size : avail_total;
			memmove(win, win + avail_total - new_hist, new_hist);
			hist_len = new_hist;
		}
	}

	if (ok && !user_abort) {
		if (!stream_hdr_written) {
			// Empty input stream (0 bytes, 0 blocks).
			ok = !write_xz_stream_header(pair, check)
					&& !write_xz_index_and_footer(pair, idx, check);
		} else {
			// Finish single Block: LZMA2 EOPM (0x00) + 0..3 pad + Check.
			uint8_t eopm_pad[4] = { 0, 0, 0, 0 };
			total_lzma2 += 1;
			size_t pad = (size_t)((4 - (total_lzma2 & 3)) & 3);
			uint8_t check_bytes[64];
			size_t check_len = 0;
			lzma_dna_mt_check_finish(chk, check_bytes, &check_len);

			block.compressed_size = total_lzma2;
			block.uncompressed_size = total_uncomp;

			if (write_buf_all(pair, eopm_pad, 1 + pad)
					|| (check_len > 0 && write_buf_all(pair,
						check_bytes, check_len))
					|| lzma_index_append(idx, NULL,
						lzma_block_unpadded_size(&block),
						total_uncomp) != LZMA_OK
					|| write_xz_index_and_footer(pair, idx, check))
				ok = false;
		}
	} else {
		ok = false;
	}

	for (uint32_t r = 0; r < ring_count; ++r)
		lzma_dna_slice_ht_free(ring_hts[r]);
	for (uint32_t f = 0; f < free_count; ++f)
		lzma_dna_slice_ht_free(free_hts[f]);
	for (uint32_t t = 0; t < threads; ++t) {
		free(sjobs[t].out_buf);
		lzma_dna_mt_worker_free(sjobs[t].worker);
	}
	free(sjobs);
	free(bjobs);
	lzma_index_end(idx, NULL);
	lzma_dna_mt_check_free(chk);
	free(win);
	return ok;
}

#endif
