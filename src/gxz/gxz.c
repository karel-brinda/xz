// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       gxz.c
/// \brief      Domain-specialized bacterial genome-to-.tar.xz archiver
///
/// Produces standard MiniPhy-style POSIX ustar .tar.xz archives from ordered
/// lists of bacterial genome FASTA files (raw or .gz), 100% compatible with
/// stock `xz -dc | tar -x` / `tar -xJf`.
///
/// Supports:
///   - Single-threaded (-T1, strictly zero worker threads)
///   - Mode A (-T N, --mt-mode=stream): continuous-dictionary single-block
///     parallel compression (Blocks: 1, zero mid-stream dict resets)
///   - Mode B (-T N -B, --mt-mode=block): genome-aligned equal-block parallel
///     compression (standard multi-block .xz)
//
///////////////////////////////////////////////////////////////////////////////

#define _POSIX_C_SOURCE 200809L

#include "lzma.h"
#include "mt_dna_api.h"

#include <zlib.h>

#include <errno.h>
#include <fcntl.h>
#include <getopt.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>


#define GXZ_IO_BUF_SIZE (256U << 10)
#define GXZ_MAX_THREADS 64U


typedef enum {
	GXZ_MT_STREAM = 0,
	GXZ_MT_BLOCK = 1,
} gxz_mt_mode;


typedef struct {
	char *path;
	char *member_name;
	uint64_t est_size;
	bool is_gz_ext;
} genome_entry;


typedef struct {
	uint8_t *data;
	size_t size;
	size_t cap;
} byte_buf;


static bool
write_all_fd(int fd, const uint8_t *buf, size_t size)
{
	while (size > 0) {
		ssize_t n = write(fd, buf, size);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			fprintf(stderr, "bxz: write error: %s\n",
					strerror(errno));
			return false;
		}
		buf += (size_t)n;
		size -= (size_t)n;
	}
	return true;
}


static bool
buf_reserve(byte_buf *b, size_t need)
{
	if (need <= b->cap)
		return true;
	size_t ncap = b->cap ? b->cap : (256U << 10);
	while (ncap < need) {
		if (ncap > SIZE_MAX / 2) {
			ncap = need;
			break;
		}
		ncap *= 2;
	}
	uint8_t *p = realloc(b->data, ncap);
	if (p == NULL)
		return false;
	b->data = p;
	b->cap = ncap;
	return true;
}


static bool
buf_append(byte_buf *b, const uint8_t *src, size_t len)
{
	if (len == 0)
		return true;
	if (!buf_reserve(b, b->size + len))
		return false;
	memcpy(b->data + b->size, src, len);
	b->size += len;
	return true;
}


static bool
has_gz_suffix(const char *path)
{
	size_t len = strlen(path);
	return len > 3 && strcmp(path + len - 3, ".gz") == 0;
}


static char *
make_member_name(const char *path, const char *dir_prefix)
{
	const char *slash = strrchr(path, '/');
	const char *base = slash ? (slash + 1) : path;
	size_t base_len = strlen(base);
	if (base_len > 3 && strcmp(base + base_len - 3, ".gz") == 0)
		base_len -= 3;

	size_t dir_len = (dir_prefix != NULL) ? strlen(dir_prefix) : 0;
	size_t total = (dir_len > 0 ? (dir_len + 1) : 0) + base_len;
	char *out = malloc(total + 1);
	if (out == NULL)
		return NULL;

	char *p = out;
	if (dir_len > 0) {
		memcpy(p, dir_prefix, dir_len);
		p += dir_len;
		*p++ = '/';
	}
	memcpy(p, base, base_len);
	p[base_len] = '\0';
	return out;
}


// ===========================================================================
// MiniPhy FASTA reading (.fa & .fa.gz) and in-place single-line normalization
// ===========================================================================

// Normalize a raw FASTA buffer in-place into MiniPhy single-line uppercase
// FASTA. Requires `buf` to have capacity >= raw_len + 2.
// - Header lines (`>` at line start): preserved verbatim (only trailing `\r`
//   stripped), always terminated by `\n`.
// - Sequence lines: unwrapped into one line per record (`\r`, `\n`, and blank
//   lines removed), lowercase ASCII letters `'a'..'z'` uppercased to `'A'..'Z'`,
//   all other non-whitespace bytes (including rare non-ACGTN IUPAC codes)
//   preserved losslessly, terminated by a single `\n`.
// - Fast path: if already clean single-line uppercase FASTA, performs zero
//   writes to memory.
static size_t
normalize_fasta_inplace(uint8_t *buf, size_t raw_len)
{
	if (raw_len == 0)
		return 0;

	// Fast check: scan line-by-line assuming already normalized single-line
	// uppercase FASTA. The instant anything deviates (CRLF, multi-line seq,
	// lowercase letter in seq, blank line, missing final '\n'), fall through
	// to the general in-place normalizer from the exact byte offset.
	size_t r = 0;
	size_t w = 0;
	bool in_seq = false;

	while (r < raw_len) {
		if (buf[r] == '>') {
			if (in_seq) {
				// Clean single-line seq always ends with '\n', so
				// if we are here in the clean loop, previous seq already
				// emitted '\n'.
				in_seq = false;
			}
			const uint8_t *nl = memchr(buf + r, '\n', raw_len - r);
			if (nl == NULL)
				goto slow_path;
			size_t line_end = (size_t)(nl - buf);
			if (line_end > r && buf[line_end - 1] == '\r')
				goto slow_path;
			r = line_end + 1;
			w = r;
			continue;
		}

		// Sequence line in fast path: must immediately follow a header (or
		// be the first sequence line), have length >= 1, contain no '\r' and
		// no lowercase 'a'..'z', end with '\n', and next line must be '>' or EOF.
		if (in_seq)
			goto slow_path;

		const uint8_t *nl = memchr(buf + r, '\n', raw_len - r);
		if (nl == NULL)
			goto slow_path;
		size_t line_end = (size_t)(nl - buf);
		if (line_end == r)
			goto slow_path; // blank line

		// Scan sequence bytes for '\r' or lowercase 'a'..'z'.
		size_t i = r;
		bool dirty = false;
		for (; i < line_end; ++i) {
			uint8_t c = buf[i];
			if ((unsigned)(c - 'a') <= (unsigned)('z' - 'a')
					|| c == '\r') {
				dirty = true;
				break;
			}
		}
		if (dirty)
			goto slow_path;

		// Valid single sequence line only if next byte is '>' or EOF.
		if (line_end + 1 < raw_len && buf[line_end + 1] != '>')
			goto slow_path;

		r = line_end + 1;
		w = r;
		in_seq = false;
	}
	return w;

slow_path:
	// General in-place single-pass normalizer starting at (r, w, in_seq).
	// Invariant: w <= r at all points before EOF.
	while (r < raw_len) {
		if (buf[r] == '>') {
			if (in_seq) {
				buf[w++] = '\n';
				in_seq = false;
			}
			const uint8_t *nl = memchr(buf + r, '\n', raw_len - r);
			size_t line_end = (nl != NULL) ? (size_t)(nl - buf) : raw_len;
			size_t copy_end = line_end;
			if (copy_end > r && buf[copy_end - 1] == '\r')
				--copy_end;
			size_t copy_len = copy_end - r;
			if (w != r && copy_len > 0)
				memmove(buf + w, buf + r, copy_len);
			w += copy_len;
			buf[w++] = '\n';
			r = (nl != NULL) ? (line_end + 1) : raw_len;
			continue;
		}

		// Sequence line (or blank line).
		const uint8_t *nl = memchr(buf + r, '\n', raw_len - r);
		size_t line_end = (nl != NULL) ? (size_t)(nl - buf) : raw_len;
		for (size_t i = r; i < line_end; ++i) {
			uint8_t c = buf[i];
			if (c == '\r')
				continue;
			if ((unsigned)(c - 'a') <= (unsigned)('z' - 'a'))
				c = (uint8_t)(c - ('a' - 'A'));
			buf[w++] = c;
			in_seq = true;
		}
		r = (nl != NULL) ? (line_end + 1) : raw_len;
	}

	if (in_seq)
		buf[w++] = '\n';

	return w;
}


static bool
load_and_normalize_genome(const char *path, bool is_gz_ext, byte_buf *out)
{
	out->size = 0;

	int fd = open(path, O_RDONLY);
	if (fd < 0) {
		fprintf(stderr, "bxz: cannot open '%s': %s\n",
				path, strerror(errno));
		return false;
	}

	uint8_t magic[2] = { 0, 0 };
	ssize_t mread = pread(fd, magic, 2, 0);
	bool is_gz = is_gz_ext
			|| (mread == 2 && magic[0] == 0x1FU && magic[1] == 0x8BU);

	if (is_gz) {
		gzFile gz = gzdopen(fd, "rb");
		if (gz == NULL) {
			close(fd);
			fprintf(stderr, "bxz: gzdopen failed on '%s'\n", path);
			return false;
		}
		(void)gzbuffer(gz, 256U << 10);

		if (!buf_reserve(out, 2U << 20)) {
			gzclose(gz);
			fprintf(stderr, "bxz: out of memory reading '%s'\n", path);
			return false;
		}

		for (;;) {
			if (out->cap - out->size < (256U << 10) + 4) {
				if (!buf_reserve(out, out->size + (1U << 20))) {
					gzclose(gz);
					fprintf(stderr,
							"bxz: out of memory reading '%s'\n",
							path);
					return false;
				}
			}
			size_t avail = out->cap - out->size - 4;
			unsigned int want = avail > (1U << 24)
					? (1U << 24) : (unsigned int)avail;
			int got = gzread(gz, out->data + out->size, want);
			if (got < 0) {
				int errnum = 0;
				const char *msg = gzerror(gz, &errnum);
				fprintf(stderr, "bxz: gzip read error on '%s': %s\n",
						path, msg ? msg : "unknown");
				gzclose(gz);
				return false;
			}
			if (got == 0)
				break;
			out->size += (size_t)got;
		}
		if (gzclose(gz) != Z_OK) {
			fprintf(stderr, "bxz: gzip close error on '%s'\n", path);
			return false;
		}
	} else {
		struct stat st;
		if (fstat(fd, &st) != 0) {
			fprintf(stderr, "bxz: fstat failed on '%s': %s\n",
					path, strerror(errno));
			close(fd);
			return false;
		}
		if (S_ISREG(st.st_mode)) {
			size_t fsz = (size_t)st.st_size;
			if (!buf_reserve(out, fsz + 4)) {
				close(fd);
				fprintf(stderr, "bxz: out of memory reading '%s'\n",
						path);
				return false;
			}
			size_t got_total = 0;
			while (got_total < fsz) {
				ssize_t n = read(fd, out->data + got_total,
						fsz - got_total);
				if (n < 0) {
					if (errno == EINTR)
						continue;
					fprintf(stderr, "bxz: read error on '%s': %s\n",
							path, strerror(errno));
					close(fd);
					return false;
				}
				if (n == 0)
					break;
				got_total += (size_t)n;
			}
			out->size = got_total;
		} else {
			if (!buf_reserve(out, 1U << 20)) {
				close(fd);
				return false;
			}
			for (;;) {
				if (out->cap - out->size < (256U << 10) + 4) {
					if (!buf_reserve(out, out->size + (1U << 20))) {
						close(fd);
						return false;
					}
				}
				ssize_t n = read(fd, out->data + out->size,
						out->cap - out->size - 4);
				if (n < 0) {
					if (errno == EINTR)
						continue;
					close(fd);
					return false;
				}
				if (n == 0)
					break;
				out->size += (size_t)n;
			}
		}
		close(fd);
	}

	out->size = normalize_fasta_inplace(out->data, out->size);
	return true;
}


// ===========================================================================
// Deterministic POSIX ustar 512-byte header (matches scripts/make_ustar.py)
// ===========================================================================

static bool
build_ustar_header(uint8_t hdr[512], const char *member_name, uint64_t size)
{
	memset(hdr, 0, 512);

	size_t nlen = strlen(member_name);
	if (nlen <= 100) {
		memcpy(hdr, member_name, nlen);
	} else {
		// Standard POSIX ustar split into prefix (max 155) + '/' + name (max 100).
		const char *split = NULL;
		for (size_t i = nlen > 155 ? 155 : (nlen - 1); i > 0; --i) {
			if (member_name[i] == '/' && (nlen - i - 1) <= 100) {
				split = member_name + i;
				break;
			}
		}
		if (split == NULL) {
			fprintf(stderr,
					"bxz: member path too long for POSIX ustar: '%s'\n",
					member_name);
			return false;
		}
		size_t plen = (size_t)(split - member_name);
		size_t blen = nlen - plen - 1;
		memcpy(hdr, split + 1, blen);
		memcpy(hdr + 345, member_name, plen);
	}

	if (size >= (UINT64_C(1) << 33)) {
		fprintf(stderr, "bxz: genome exceeds 8 GiB ustar limit\n");
		return false;
	}

	memcpy(hdr + 100, "0000644\0", 8);
	memcpy(hdr + 108, "0000000\0", 8);
	memcpy(hdr + 116, "0000000\0", 8);
	snprintf((char *)(hdr + 124), 12, "%011" PRIo64, size);
	hdr[135] = '\0';
	memcpy(hdr + 136, "00000000000\0", 12);
	memset(hdr + 148, ' ', 8);
	hdr[156] = '0';
	memcpy(hdr + 257, "ustar\0", 6);
	memcpy(hdr + 263, "00", 2);

	unsigned int sum = 0;
	for (size_t i = 0; i < 512; ++i)
		sum += hdr[i];

	snprintf((char *)(hdr + 148), 7, "%06o", sum);
	hdr[154] = '\0';
	hdr[155] = ' ';
	return true;
}


// ===========================================================================
// Shared .xz container helpers & thread launcher
// ===========================================================================

static bool
write_xz_stream_header(int out_fd, lzma_check check)
{
	lzma_stream_flags flags;
	memset(&flags, 0, sizeof(flags));
	flags.version = 0;
	flags.check = check;
	uint8_t buf[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_header_encode(&flags, buf) != LZMA_OK)
		return false;
	return write_all_fd(out_fd, buf, sizeof(buf));
}


static bool
write_xz_index_and_footer(int out_fd, const lzma_index *idx, lzma_check check)
{
	lzma_stream strm = LZMA_STREAM_INIT;
	if (lzma_index_encoder(&strm, idx) != LZMA_OK)
		return false;

	uint8_t buf[65536];
	bool ok = true;
	for (;;) {
		strm.next_out = buf;
		strm.avail_out = sizeof(buf);
		lzma_ret ret = lzma_code(&strm, LZMA_RUN);
		size_t produced = sizeof(buf) - strm.avail_out;
		if (produced > 0 && !write_all_fd(out_fd, buf, produced)) {
			ok = false;
			break;
		}
		if (ret == LZMA_STREAM_END)
			break;
		if (ret != LZMA_OK) {
			ok = false;
			break;
		}
	}
	lzma_end(&strm);
	if (!ok)
		return false;

	lzma_stream_flags flags;
	memset(&flags, 0, sizeof(flags));
	flags.version = 0;
	flags.check = check;
	flags.backward_size = lzma_index_size(idx);
	uint8_t footer[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_footer_encode(&flags, footer) != LZMA_OK)
		return false;
	return write_all_fd(out_fd, footer, sizeof(footer));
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

	pthread_t tids[GXZ_MAX_THREADS];
	uint32_t launched = 0;
	for (uint32_t i = 1; i < count; ++i) {
		if (pthread_create(&tids[i - 1], NULL, fn,
				(uint8_t *)jobs_base + i * job_stride) != 0)
			break;
		++launched;
	}

	// Main thread runs job 0 (and any unlaunched jobs) => strictly <= count threads.
	fn(jobs_base);
	for (uint32_t i = 1 + launched; i < count; ++i)
		fn((uint8_t *)jobs_base + i * job_stride);

	for (uint32_t i = 0; i < launched; ++i)
		pthread_join(tids[i], NULL);
}


// ===========================================================================
// Engine 1: Strictly single-threaded (-T1) streaming gxz encoder
// ===========================================================================

static bool
stream_feed(lzma_stream *strm, int out_fd, uint8_t *out_buf, size_t out_cap,
		const uint8_t *in_data, size_t in_size, lzma_action action)
{
	strm->next_in = in_data;
	strm->avail_in = in_size;

	for (;;) {
		strm->next_out = out_buf;
		strm->avail_out = out_cap;
		lzma_ret ret = lzma_code(strm, action);
		size_t produced = out_cap - strm->avail_out;
		if (produced > 0 && !write_all_fd(out_fd, out_buf, produced))
			return false;

		if (action == LZMA_FINISH) {
			if (ret == LZMA_STREAM_END)
				return true;
			if (ret != LZMA_OK) {
				fprintf(stderr, "bxz: lzma_code finish error %d\n",
						(int)ret);
				return false;
			}
		} else {
			if (ret != LZMA_OK) {
				fprintf(stderr, "bxz: lzma_code error %d\n", (int)ret);
				return false;
			}
			if (strm->avail_in == 0 && strm->avail_out > 0)
				return true;
		}
	}
}


static bool
encode_single_thread(const genome_entry *genomes, size_t num_genomes,
		int out_fd, const lzma_options_lzma *lopt_in, lzma_check check)
{
	lzma_options_lzma lopt = *lopt_in;
	lzma_filter filters[2];
	filters[0].id = LZMA_FILTER_LZMA2;
	filters[0].options = &lopt;
	filters[1].id = LZMA_VLI_UNKNOWN;

	lzma_stream strm = LZMA_STREAM_INIT;
	lzma_ret ret = lzma_stream_encoder(&strm, filters, check);
	if (ret != LZMA_OK) {
		fprintf(stderr, "bxz: lzma_stream_encoder init failed (%d)\n",
				(int)ret);
		return false;
	}

	uint8_t *out_buf = malloc(GXZ_IO_BUF_SIZE);
	byte_buf gbuf = { NULL, 0, 0 };
	static const uint8_t zeros[1024] = { 0 };
	uint8_t hdr[512];
	bool ok = (out_buf != NULL);

	for (size_t i = 0; ok && i < num_genomes; ++i) {
		if (!load_and_normalize_genome(genomes[i].path,
				genomes[i].is_gz_ext, &gbuf)) {
			ok = false;
			break;
		}
		if (!build_ustar_header(hdr, genomes[i].member_name, gbuf.size)) {
			ok = false;
			break;
		}
		if (!stream_feed(&strm, out_fd, out_buf, GXZ_IO_BUF_SIZE,
				hdr, 512, LZMA_RUN)) {
			ok = false;
			break;
		}
		if (gbuf.size > 0 && !stream_feed(&strm, out_fd, out_buf,
				GXZ_IO_BUF_SIZE, gbuf.data, gbuf.size, LZMA_RUN)) {
			ok = false;
			break;
		}
		size_t pad = (512U - (gbuf.size & 511U)) & 511U;
		if (pad > 0 && !stream_feed(&strm, out_fd, out_buf,
				GXZ_IO_BUF_SIZE, zeros, pad, LZMA_RUN)) {
			ok = false;
			break;
		}
	}

	if (ok) {
		if (!stream_feed(&strm, out_fd, out_buf, GXZ_IO_BUF_SIZE,
				zeros, sizeof(zeros), LZMA_FINISH))
			ok = false;
	}

	free(gbuf.data);
	free(out_buf);
	lzma_end(&strm);
	return ok;
}


// ===========================================================================
// Engine 2: Mode A (-T N, --mt-mode=stream) Continuous-Dictionary Slice-Ring
// ===========================================================================

typedef struct {
	const genome_entry *genomes;
	size_t idx_start;
	size_t idx_end;
	byte_buf *bufs;
	bool ok;
} load_batch_job;


static void *
load_batch_worker(void *arg)
{
	load_batch_job *j = arg;
	j->ok = true;
	for (size_t i = j->idx_start; i < j->idx_end; ++i) {
		if (!load_and_normalize_genome(j->genomes[i].path,
				j->genomes[i].is_gz_ext, &j->bufs[i])) {
			j->ok = false;
			return NULL;
		}
	}
	return NULL;
}


typedef struct {
	lzma_dna_slice_ht *ht;
	const uint8_t *win;
	size_t slice_start;
	size_t slice_end;
	size_t win_end;
	uint32_t win_pos_base;
	uint32_t stride;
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
			j->win_end, j->win_pos_base, j->stride);
	return NULL;
}


typedef struct {
	lzma_dna_mt_worker *worker;
	const lzma_dna_slice_ht *prev_hts[LZMA_DNA_MAX_PREV_SLICES];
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


typedef struct {
	const genome_entry *genomes;
	size_t num_genomes;
	size_t next_genome;
	bool trailer_emitted;
	uint32_t threads;

	byte_buf spill;
	size_t spill_pos;
} tar_wave_feeder;


static bool
append_to_wave_or_spill(uint8_t *dst, size_t max_bytes, size_t *filled,
		tar_wave_feeder *f, const uint8_t *src, size_t len)
{
	if (len == 0)
		return true;
	size_t avail = max_bytes - *filled;
	size_t take = len < avail ? len : avail;
	if (take > 0) {
		memcpy(dst + *filled, src, take);
		*filled += take;
	}
	if (len > take) {
		if (!buf_append(&f->spill, src + take, len - take))
			return false;
	}
	return true;
}


// Fill `dst[0..max_bytes)` with deterministic ustar tar bytes by loading and
// normalizing batches of genomes in parallel across `f->threads` threads.
static size_t
fill_tar_wave(tar_wave_feeder *f, uint8_t *dst, size_t max_bytes, bool *eof)
{
	size_t filled = 0;
	static const uint8_t zeros[1024] = { 0 };

	// 1. Drain any spillover bytes from the previous wave.
	if (f->spill_pos < f->spill.size) {
		size_t rem = f->spill.size - f->spill_pos;
		size_t take = rem < max_bytes ? rem : max_bytes;
		memcpy(dst, f->spill.data + f->spill_pos, take);
		filled += take;
		f->spill_pos += take;
		if (f->spill_pos == f->spill.size) {
			f->spill.size = 0;
			f->spill_pos = 0;
		}
	}

	// 2. Load genome batches in parallel until the wave buffer is full.
	while (filled < max_bytes && f->next_genome < f->num_genomes) {
		size_t need = max_bytes - filled;
		size_t b_start = f->next_genome;
		size_t b_end = b_start;
		uint64_t est_sum = 0;

		while (b_end < f->num_genomes && (b_end - b_start) < 256) {
			uint64_t esz = f->genomes[b_end].est_size + 1024;
			if (b_end > b_start && est_sum >= need)
				break;
			est_sum += esz;
			++b_end;
		}
		size_t b_cnt = b_end - b_start;
		byte_buf *batch_bufs = calloc(b_cnt, sizeof(byte_buf));
		if (batch_bufs == NULL)
			return SIZE_MAX;

		uint32_t njobs = f->threads;
		if (njobs > (uint32_t)b_cnt)
			njobs = (uint32_t)b_cnt;

		load_batch_job ljobs[GXZ_MAX_THREADS];
		for (uint32_t t = 0; t < njobs; ++t) {
			ljobs[t].genomes = f->genomes + b_start;
			ljobs[t].idx_start = (b_cnt * t) / njobs;
			ljobs[t].idx_end = (b_cnt * (t + 1)) / njobs;
			ljobs[t].bufs = batch_bufs;
			ljobs[t].ok = false;
		}
		run_parallel_jobs(load_batch_worker, ljobs,
				sizeof(load_batch_job), njobs);

		bool batch_ok = true;
		for (uint32_t t = 0; t < njobs; ++t) {
			if (!ljobs[t].ok) {
				batch_ok = false;
				break;
			}
		}

		// Pack normalized genomes + ustar headers in exact input order.
		uint8_t hdr[512];
		for (size_t i = 0; batch_ok && i < b_cnt; ++i) {
			const genome_entry *g = &f->genomes[b_start + i];
			const byte_buf *gb = &batch_bufs[i];
			size_t pad = (512U - (gb->size & 511U)) & 511U;
			if (!build_ustar_header(hdr, g->member_name, gb->size)
					|| !append_to_wave_or_spill(dst, max_bytes,
						&filled, f, hdr, 512)
					|| !append_to_wave_or_spill(dst, max_bytes,
						&filled, f, gb->data, gb->size)
					|| !append_to_wave_or_spill(dst, max_bytes,
						&filled, f, zeros, pad)) {
				batch_ok = false;
				break;
			}
		}

		for (size_t i = 0; i < b_cnt; ++i)
			free(batch_bufs[i].data);
		free(batch_bufs);

		if (!batch_ok)
			return SIZE_MAX;

		f->next_genome = b_end;
	}

	// 3. Emit final 1024-byte NUL tar end-of-archive trailer once all genomes
	// have been consumed.
	if (f->next_genome == f->num_genomes && !f->trailer_emitted) {
		if (!append_to_wave_or_spill(dst, max_bytes, &filled, f,
				zeros, sizeof(zeros)))
			return SIZE_MAX;
		f->trailer_emitted = true;
	}

	if (f->next_genome == f->num_genomes && f->trailer_emitted
			&& f->spill_pos == f->spill.size)
		*eof = true;

	return filled;
}


static bool
encode_mode_a_stream(const genome_entry *genomes, size_t num_genomes,
		uint64_t total_est_bytes, int out_fd,
		const lzma_options_lzma *lopt, lzma_check check,
		uint32_t threads)
{
	if (threads <= 1 || num_genomes == 0
			|| total_est_bytes < (UINT64_C(8) << 20)
			|| lopt->mf != LZMA_MF_BT4
			|| lopt->dict_size < (UINT32_C(1) << 22)) {
		return encode_single_thread(genomes, num_genomes, out_fd,
				lopt, check);
	}

	if (threads > GXZ_MAX_THREADS)
		threads = GXZ_MAX_THREADS;

	const size_t dict_size = lopt->dict_size;
	size_t wave_cap = (size_t)threads * (16U << 20);
	if (wave_cap > (128U << 20))
		wave_cap = 128U << 20;

	const bool is_small = (lopt->depth == 512 || lopt->nice_len >= 128);
	const bool is_fast = (!is_small && lopt->depth == 2);
	uint64_t prev_wave_uncomp = 0;
	uint64_t prev_wave_comp = 0;

	uint8_t *win = malloc(dict_size + wave_cap + 128);
	lzma_dna_mt_check *chk = lzma_dna_mt_check_alloc(check);
	lzma_index *idx = lzma_index_init(NULL);
	mode_a_build_job *bjobs = calloc(threads, sizeof(mode_a_build_job));
	mode_a_slice_job *sjobs = calloc(threads, sizeof(mode_a_slice_job));

	lzma_dna_slice_ht *ring_hts[LZMA_DNA_MAX_PREV_SLICES];
	uint64_t ring_end_off[LZMA_DNA_MAX_PREV_SLICES];
	uint32_t ring_count = 0;
	lzma_dna_slice_ht *wave_hts[GXZ_MAX_THREADS];
	lzma_dna_slice_ht *free_hts[GXZ_MAX_THREADS + LZMA_DNA_MAX_PREV_SLICES];
	uint32_t free_count = 0;
	memset(ring_hts, 0, sizeof(ring_hts));
	memset(ring_end_off, 0, sizeof(ring_end_off));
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
		return encode_single_thread(genomes, num_genomes, out_fd,
				lopt, check);
	}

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

	tar_wave_feeder feeder;
	memset(&feeder, 0, sizeof(feeder));
	feeder.genomes = genomes;
	feeder.num_genomes = num_genomes;
	feeder.threads = threads;

	bool stream_hdr_written = false;
	bool block_hdr_written = false;
	bool props_emitted = false;
	bool eof = false;

	size_t hist_len = 0;
	uint32_t wave_pos_base = (uint32_t)dict_size + 1U;
	uint64_t total_uncomp = 0;
	uint64_t total_lzma2 = 0;
	const uint8_t props_byte = lzma_dna_mt_encode_lclppb(lopt);

	while (ok && !eof) {
		const size_t wave_len = fill_tar_wave(&feeder, win + hist_len,
				wave_cap, &eof);
		if (wave_len == SIZE_MAX) {
			ok = false;
			break;
		}
		if (wave_len == 0)
			break;

		memset(win + hist_len + wave_len, 0, 128);

		if (!stream_hdr_written) {
			if (!write_xz_stream_header(out_fd, check)) {
				ok = false;
				break;
			}
			stream_hdr_written = true;
		}
		if (!block_hdr_written) {
			if (!write_all_fd(out_fd, block_hdr, block.header_size)) {
				ok = false;
				break;
			}
			block_hdr_written = true;
		}

		lzma_dna_mt_check_update(chk, win + hist_len, wave_len);

		// Normalize retained ring tables before uint32 positions wrap (4.2 GiB).
		// Mark recycled/worker tables dirty once so stale ~4e9 entries are zeroed.
		if ((uint64_t)wave_pos_base + wave_len + 64 >= UINT32_MAX) {
			const uint32_t sub = wave_pos_base
					- ((uint32_t)dict_size + 1U);
			for (uint32_t r = 0; r < ring_count; ++r) {
				bjobs[r].ht = ring_hts[r];
				bjobs[r].subvalue = sub;
			}
			run_parallel_jobs(mode_a_norm_worker, bjobs,
					sizeof(mode_a_build_job), ring_count);
			for (uint32_t f = 0; f < free_count; ++f)
				lzma_dna_slice_ht_mark_dirty(free_hts[f]);
			for (uint32_t t = 0; t < threads; ++t)
				lzma_dna_mt_worker_mark_dirty(sjobs[t].worker);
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

		size_t s_rel[GXZ_MAX_THREADS + 1];
		if (total_uncomp == 0 && nslices >= 2) {
			// Wave 0 cold-start load balancing: Slice 0 has no prior history
			// and runs ~2x slower per MiB than warm Slices 1..nslices-1.
			const uint64_t total_w = 2U * nslices - 1U;
			s_rel[0] = 0;
			for (uint32_t t = 1; t < nslices; ++t)
				s_rel[t] = (size_t)(((uint64_t)wave_len * (2U * t - 1U)) / total_w);
			s_rel[nslices] = wave_len;
		} else {
			for (uint32_t t = 0; t <= nslices; ++t)
				s_rel[t] = (wave_len * t) / nslices;
		}

		// Deterministic clonal-adaptive Phase-1 stride driven by exact
		// previous-wave compression ratio: clonal streams (>40x) use sparse
		// Phase-1 indexing (stride 4 on --fast, 2 on --small), while diverse
		// streams keep stride=1 to stay strictly under the +1.0% vs -T1 cap.
		const bool clonal_wave = (prev_wave_uncomp > 0
				&& prev_wave_comp * 40ULL < prev_wave_uncomp);
		uint32_t build_stride;
		if (is_small)
			build_stride = clonal_wave ? 2U : 1U;
		else if (is_fast)
			build_stride = clonal_wave ? 2U : 1U;
		else
			build_stride = clonal_wave ? 2U : 1U;

		// Phase 1: Parallel per-slice bucket table build (zero locks/sharding).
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
			bjobs[t].stride = build_stride;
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
		// Attach only preceding slice tables whose end offset is within dict_size
		// of slice_start (pruning fully-expired 5th slice on 16 MiB waves!).
		for (uint32_t t = 0; t < nslices; ++t) {
			const uint64_t sl_abs = total_uncomp + s_rel[t];
			uint32_t np = 0;
			for (int32_t k = (int32_t)t - 1;
					k >= 0 && np < LZMA_DNA_MAX_PREV_SLICES;
					--k) {
				const uint64_t prev_end = total_uncomp + s_rel[k + 1];
				if (sl_abs >= prev_end + dict_size)
					break;
				sjobs[t].prev_hts[np++] = wave_hts[k];
			}
			for (uint32_t r = 0;
					r < ring_count && np < LZMA_DNA_MAX_PREV_SLICES;
					++r) {
				if (sl_abs >= ring_end_off[r] + dict_size)
					break;
				sjobs[t].prev_hts[np++] = ring_hts[r];
			}
			sjobs[t].num_prev = np;

			sjobs[t].win = win;
			sjobs[t].slice_start = hist_len + s_rel[t];
			sjobs[t].slice_len = s_rel[t + 1] - s_rel[t];
			sjobs[t].win_pos_base = win_pos_base;
			sjobs[t].abs_offset = sl_abs;
			sjobs[t].is_first_slice = (total_uncomp == 0 && t == 0);
			sjobs[t].ok = false;
		}
		run_parallel_jobs(mode_a_slice_worker, sjobs,
				sizeof(mode_a_slice_job), nslices);

		// Phase 3: Write encoded LZMA2 chunks in deterministic order.
		uint64_t wave_comp_bytes = 0;
		for (uint32_t t = 0; t < nslices; ++t) {
			if (!sjobs[t].ok) {
				ok = false;
				break;
			}
			wave_comp_bytes += sjobs[t].out_size;
			if (!props_emitted && !sjobs[t].emitted_props
					&& sjobs[t].first_lzma_hdr_off != SIZE_MAX) {
				const size_t hoff = sjobs[t].first_lzma_hdr_off;
				uint8_t patched[6];
				memcpy(patched, sjobs[t].out_buf + hoff, 5);
				patched[0] = (uint8_t)((patched[0] & 0x1FU) | 0xC0U);
				patched[5] = props_byte;

				if ((hoff > 0 && !write_all_fd(out_fd,
							sjobs[t].out_buf, hoff))
						|| !write_all_fd(out_fd, patched, 6)
						|| !write_all_fd(out_fd,
							sjobs[t].out_buf + hoff + 5,
							sjobs[t].out_size - (hoff + 5))) {
					ok = false;
					break;
				}
				total_lzma2 += sjobs[t].out_size + 1;
				props_emitted = true;
			} else {
				if (sjobs[t].out_size > 0 && !write_all_fd(out_fd,
						sjobs[t].out_buf, sjobs[t].out_size)) {
					ok = false;
					break;
				}
				total_lzma2 += sjobs[t].out_size;
				if (sjobs[t].emitted_props)
					props_emitted = true;
			}
		}

		// Phase 4: O(1) slice-ring pointer rotation.
		if (!eof) {
			lzma_dna_slice_ht *new_ring[LZMA_DNA_MAX_PREV_SLICES];
			uint64_t new_end_off[LZMA_DNA_MAX_PREV_SLICES];
			uint32_t new_count = 0;

			uint32_t keep_wave = build_count < LZMA_DNA_MAX_PREV_SLICES
					? build_count : LZMA_DNA_MAX_PREV_SLICES;
			for (uint32_t k = 0; k < keep_wave; ++k) {
				uint32_t idx_w = build_count - 1U - k;
				new_ring[new_count] = wave_hts[idx_w];
				new_end_off[new_count] = total_uncomp + s_rel[idx_w + 1];
				++new_count;
				wave_hts[idx_w] = NULL;
			}
			for (uint32_t t = 0; t < build_count - keep_wave; ++t) {
				free_hts[free_count++] = wave_hts[t];
				wave_hts[t] = NULL;
			}
			for (uint32_t r = 0; r < ring_count; ++r) {
				if (new_count < LZMA_DNA_MAX_PREV_SLICES) {
					new_ring[new_count] = ring_hts[r];
					new_end_off[new_count] = ring_end_off[r];
					++new_count;
				} else {
					free_hts[free_count++] = ring_hts[r];
				}
			}
			for (uint32_t r = 0; r < new_count; ++r) {
				ring_hts[r] = new_ring[r];
				ring_end_off[r] = new_end_off[r];
			}
			ring_count = new_count;
		} else {
			for (uint32_t t = 0; t < build_count; ++t) {
				if (wave_hts[t] != NULL) {
					free_hts[free_count++] = wave_hts[t];
					wave_hts[t] = NULL;
				}
			}
		}

		prev_wave_uncomp = wave_len;
		prev_wave_comp = wave_comp_bytes;
		total_uncomp += wave_len;
		wave_pos_base += (uint32_t)wave_len;

		if (ok && !eof) {
			const size_t avail_total = hist_len + wave_len;
			const size_t new_hist = avail_total > dict_size
					? dict_size : avail_total;
			memmove(win, win + avail_total - new_hist, new_hist);
			hist_len = new_hist;
		}
	}

	if (ok) {
		if (!stream_hdr_written) {
			ok = write_xz_stream_header(out_fd, check)
					&& write_xz_index_and_footer(out_fd, idx, check);
		} else {
			uint8_t eopm_pad[4] = { 0, 0, 0, 0 };
			total_lzma2 += 1;
			size_t pad = (size_t)((4 - (total_lzma2 & 3)) & 3);
			uint8_t check_bytes[64];
			size_t check_len = 0;
			lzma_dna_mt_check_finish(chk, check_bytes, &check_len);

			block.compressed_size = total_lzma2;
			block.uncompressed_size = total_uncomp;

			if (!write_all_fd(out_fd, eopm_pad, 1 + pad)
					|| (check_len > 0 && !write_all_fd(out_fd,
						check_bytes, check_len))
					|| lzma_index_append(idx, NULL,
						lzma_block_unpadded_size(&block),
						total_uncomp) != LZMA_OK
					|| !write_xz_index_and_footer(out_fd, idx, check))
				ok = false;
		}
	}

	free(feeder.spill.data);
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


// ===========================================================================
// Engine 3: Mode B (-T N -B, --mt-mode=block) Genome-Aligned Equal Blocks
// ===========================================================================

typedef struct {
	const genome_entry *genomes;
	size_t g_start;
	size_t g_end;
	uint64_t est_bytes;
	bool emit_trailer;
	lzma_options_lzma opt;
	lzma_check check;

	byte_buf out;
	uint64_t unpadded_size;
	uint64_t uncompressed_size;
	bool ok;
} mode_b_job;


static bool
block_feed(lzma_stream *strm, byte_buf *out, uint8_t *tmp, size_t tmp_cap,
		const uint8_t *in_data, size_t in_size, lzma_action action)
{
	strm->next_in = in_data;
	strm->avail_in = in_size;

	for (;;) {
		strm->next_out = tmp;
		strm->avail_out = tmp_cap;
		lzma_ret ret = lzma_code(strm, action);
		size_t produced = tmp_cap - strm->avail_out;
		if (produced > 0 && !buf_append(out, tmp, produced))
			return false;

		if (action == LZMA_FINISH) {
			if (ret == LZMA_STREAM_END)
				return true;
			if (ret != LZMA_OK)
				return false;
		} else {
			if (ret != LZMA_OK)
				return false;
			if (strm->avail_in == 0 && strm->avail_out > 0)
				return true;
		}
	}
}


static void *
mode_b_worker(void *arg)
{
	mode_b_job *j = arg;
	j->ok = false;

	lzma_options_lzma lopt = j->opt;
	// Clamp dict_size to this block's estimated uncompressed bytes so small
	// blocks (e.g. ~14 MiB on mpneumo) don't allocate/page-fault 512 MiB hash
	// tables unnecessarily, while keeping full 64 MiB dict on large blocks.
	if (j->est_bytes > 0 && j->est_bytes + (1U << 20) < lopt.dict_size) {
		uint32_t d = (uint32_t)(j->est_bytes + (1U << 20));
		if (d < (UINT32_C(1) << 20))
			d = UINT32_C(1) << 20;
		lopt.dict_size = d;
	}

	lzma_filter filters[2];
	filters[0].id = LZMA_FILTER_LZMA2;
	filters[0].options = &lopt;
	filters[1].id = LZMA_VLI_UNKNOWN;

	lzma_block block;
	memset(&block, 0, sizeof(block));
	block.version = 0;
	block.check = j->check;
	block.filters = filters;
	block.compressed_size = LZMA_VLI_UNKNOWN;
	block.uncompressed_size = LZMA_VLI_UNKNOWN;

	if (lzma_block_header_size(&block) != LZMA_OK)
		return NULL;

	uint8_t block_hdr[LZMA_BLOCK_HEADER_SIZE_MAX];
	if (lzma_block_header_encode(&block, block_hdr) != LZMA_OK)
		return NULL;
	if (!buf_append(&j->out, block_hdr, block.header_size))
		return NULL;

	lzma_stream strm = LZMA_STREAM_INIT;
	if (lzma_block_encoder(&strm, &block) != LZMA_OK)
		return NULL;

	uint8_t *tmp = malloc(GXZ_IO_BUF_SIZE);
	byte_buf gbuf = { NULL, 0, 0 };
	static const uint8_t zeros[1024] = { 0 };
	uint8_t hdr[512];
	bool ok = (tmp != NULL);

	for (size_t i = j->g_start; ok && i < j->g_end; ++i) {
		if (!load_and_normalize_genome(j->genomes[i].path,
				j->genomes[i].is_gz_ext, &gbuf)) {
			ok = false;
			break;
		}
		if (!build_ustar_header(hdr, j->genomes[i].member_name,
				gbuf.size)) {
			ok = false;
			break;
		}
		if (!block_feed(&strm, &j->out, tmp, GXZ_IO_BUF_SIZE,
				hdr, 512, LZMA_RUN)) {
			ok = false;
			break;
		}
		if (gbuf.size > 0 && !block_feed(&strm, &j->out, tmp,
				GXZ_IO_BUF_SIZE, gbuf.data, gbuf.size, LZMA_RUN)) {
			ok = false;
			break;
		}
		size_t pad = (512U - (gbuf.size & 511U)) & 511U;
		if (pad > 0 && !block_feed(&strm, &j->out, tmp,
				GXZ_IO_BUF_SIZE, zeros, pad, LZMA_RUN)) {
			ok = false;
			break;
		}
	}

	if (ok) {
		if (j->emit_trailer) {
			ok = block_feed(&strm, &j->out, tmp, GXZ_IO_BUF_SIZE,
					zeros, sizeof(zeros), LZMA_FINISH);
		} else {
			ok = block_feed(&strm, &j->out, tmp, GXZ_IO_BUF_SIZE,
					NULL, 0, LZMA_FINISH);
		}
	}

	if (ok) {
		j->unpadded_size = lzma_block_unpadded_size(&block);
		j->uncompressed_size = block.uncompressed_size;
		j->ok = true;
	}

	free(gbuf.data);
	free(tmp);
	lzma_end(&strm);
	return NULL;
}


static bool
encode_mode_b_block(const genome_entry *genomes, size_t num_genomes,
		int out_fd, const lzma_options_lzma *lopt, lzma_check check,
		uint32_t threads)
{
	if (threads <= 1 || num_genomes <= 1) {
		return encode_single_thread(genomes, num_genomes, out_fd,
				lopt, check);
	}

	if (threads > GXZ_MAX_THREADS)
		threads = GXZ_MAX_THREADS;

	uint32_t nblocks = threads;
	if (num_genomes < nblocks)
		nblocks = (uint32_t)num_genomes;

	// Build prefix sums of estimated genome byte sizes for equal-sized
	// genome-aligned partitioning.
	uint64_t *pref = calloc(num_genomes + 1, sizeof(uint64_t));
	mode_b_job *jobs = calloc(nblocks, sizeof(mode_b_job));
	if (pref == NULL || jobs == NULL) {
		free(pref);
		free(jobs);
		return encode_single_thread(genomes, num_genomes, out_fd,
				lopt, check);
	}

	for (size_t i = 0; i < num_genomes; ++i) {
		uint64_t w = genomes[i].est_size + 512;
		if (w == 0)
			w = 1;
		pref[i + 1] = pref[i] + w;
	}
	const uint64_t total_w = pref[num_genomes];

	size_t cur = 0;
	for (uint32_t b = 0; b < nblocks; ++b) {
		jobs[b].genomes = genomes;
		jobs[b].g_start = cur;
		jobs[b].opt = *lopt;
		jobs[b].check = check;
		jobs[b].emit_trailer = (b == nblocks - 1U);

		if (b == nblocks - 1U) {
			jobs[b].g_end = num_genomes;
		} else {
			uint64_t target = (total_w * (uint64_t)(b + 1U)) / nblocks;
			size_t min_end = cur + 1;
			size_t max_end = num_genomes - (size_t)(nblocks - 1U - b);
			size_t best = min_end;
			uint64_t best_diff = UINT64_MAX;
			for (size_t e = min_end; e <= max_end; ++e) {
				uint64_t v = pref[e];
				uint64_t diff = v >= target ? (v - target)
						: (target - v);
				if (diff < best_diff) {
					best_diff = diff;
					best = e;
				}
				if (v >= target)
					break;
			}
			jobs[b].g_end = best;
		}
		jobs[b].est_bytes = pref[jobs[b].g_end] - pref[jobs[b].g_start];
		cur = jobs[b].g_end;
	}
	free(pref);

	run_parallel_jobs(mode_b_worker, jobs, sizeof(mode_b_job), nblocks);

	bool ok = true;
	for (uint32_t b = 0; b < nblocks; ++b) {
		if (!jobs[b].ok) {
			ok = false;
			break;
		}
	}

	lzma_index *idx = lzma_index_init(NULL);
	if (idx == NULL)
		ok = false;

	if (ok && !write_xz_stream_header(out_fd, check))
		ok = false;

	for (uint32_t b = 0; ok && b < nblocks; ++b) {
		if (!write_all_fd(out_fd, jobs[b].out.data, jobs[b].out.size)
				|| lzma_index_append(idx, NULL,
					jobs[b].unpadded_size,
					jobs[b].uncompressed_size) != LZMA_OK) {
			ok = false;
			break;
		}
	}

	if (ok && !write_xz_index_and_footer(out_fd, idx, check))
		ok = false;

	if (idx != NULL)
		lzma_index_end(idx, NULL);
	for (uint32_t b = 0; b < nblocks; ++b)
		free(jobs[b].out.data);
	free(jobs);
	return ok;
}


// ===========================================================================
// Input list parsing & CLI
// ===========================================================================

static bool
add_genome_path(genome_entry **list, size_t *count, size_t *cap,
		const char *path, const char *dir_prefix)
{
	if (*count == *cap) {
		size_t ncap = *cap ? (*cap * 2) : 256;
		genome_entry *p = realloc(*list, ncap * sizeof(genome_entry));
		if (p == NULL)
			return false;
		*list = p;
		*cap = ncap;
	}

	genome_entry *e = &(*list)[*count];
	e->path = strdup(path);
	e->member_name = make_member_name(path, dir_prefix);
	e->is_gz_ext = has_gz_suffix(path);
	e->est_size = 0;

	if (e->path == NULL || e->member_name == NULL) {
		free(e->path);
		free(e->member_name);
		return false;
	}

	struct stat st;
	if (stat(path, &st) == 0 && S_ISREG(st.st_mode)) {
		uint64_t sz = (uint64_t)st.st_size;
		// Estimate uncompressed FASTA size for gzipped files (~3.5x).
		e->est_size = e->is_gz_ext ? (sz * 7U / 2U) : sz;
	} else {
		e->est_size = 1U << 20;
	}

	++(*count);
	return true;
}


static bool
read_genome_list_file(const char *list_path, const char *dir_prefix,
		genome_entry **list, size_t *count, size_t *cap)
{
	FILE *fp = fopen(list_path, "r");
	if (fp == NULL) {
		fprintf(stderr, "bxz: cannot open genome list '%s': %s\n",
				list_path, strerror(errno));
		return false;
	}

	char *line = NULL;
	size_t line_cap = 0;
	ssize_t nread;
	bool ok = true;

	while ((nread = getline(&line, &line_cap, fp)) >= 0) {
		size_t len = (size_t)nread;
		while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
			line[--len] = '\0';
		// Skip empty or whitespace-only lines.
		size_t s = 0;
		while (s < len && (line[s] == ' ' || line[s] == '\t'))
			++s;
		if (s == len)
			continue;

		if (!add_genome_path(list, count, cap, line, dir_prefix)) {
			ok = false;
			break;
		}
	}

	free(line);
	fclose(fp);
	return ok;
}


static int
cmp_genome_member(const void *a, const void *b)
{
	const genome_entry *ga = *(const genome_entry *const *)a;
	const genome_entry *gb = *(const genome_entry *const *)b;
	return strcmp(ga->member_name, gb->member_name);
}


static bool
check_duplicate_members(const genome_entry *genomes, size_t num_genomes)
{
	if (num_genomes < 2)
		return true;

	const genome_entry **ptrs = malloc(num_genomes * sizeof(*ptrs));
	if (ptrs == NULL) {
		fprintf(stderr, "bxz: out of memory checking duplicate member paths\n");
		return false;
	}
	for (size_t i = 0; i < num_genomes; ++i)
		ptrs[i] = &genomes[i];

	qsort(ptrs, num_genomes, sizeof(*ptrs), cmp_genome_member);

	bool ok = true;
	for (size_t i = 1; i < num_genomes; ++i) {
		if (strcmp(ptrs[i - 1]->member_name, ptrs[i]->member_name) == 0) {
			fprintf(stderr,
					"bxz: duplicate archive member path '%s' from '%s' and '%s'\n",
					ptrs[i]->member_name,
					ptrs[i - 1]->path,
					ptrs[i]->path);
			ok = false;
			break;
		}
	}
	free(ptrs);
	return ok;
}


static void
print_usage(FILE *fp)
{
	fprintf(fp,
"Usage:\n"
"  bxz [options] <genome_list.txt> <output.tar.xz>\n"
"  bxz [options] -i <genome.fa> <output.tar.xz>\n"
"  bxz [options] -o <output.tar.xz> <g1.fa> [g2.fa ...]\n"
"\n"
"Options:\n"
"  -T, --threads=NUM       compute threads (default: 1; 0 = half logical cores)\n"
"  -d, --dir, --prefix DIR directory prefix inside the tar archive\n"
"      --small             ratio-focused Pareto preset (tightest size, <= baseline)\n"
"      --fast              speed-focused Pareto preset (max speed, <= +10%% size)\n"
"  -i FILE                 direct input genome FASTA file (may be repeated)\n"
"  -o FILE                 output .tar.xz path (use '-' for stdout)\n"
"  -0 .. -9                compression preset (default: -9)\n"
"  -h, --help              show this help\n"
"  -V, --version           show version\n");
}


int
main(int argc, char **argv)
{
	uint32_t threads = 1;
	gxz_mt_mode mt_mode = GXZ_MT_STREAM;
	uint32_t preset = 9;
	int dna_preset_mode = 0; // 0 = balanced default, 1 = --small, 2 = --fast
	char *dir_prefix = NULL;
	const char *out_path = NULL;

	const char **direct_inputs = NULL;
	size_t direct_count = 0;
	size_t direct_cap = 0;

	enum {
		OPT_MT_MODE = 256,
		OPT_SMALL,
		OPT_FAST,
	};

	static const struct option long_opts[] = {
		{ "threads", required_argument, NULL, 'T' },
		{ "dir",     required_argument, NULL, 'd' },
		{ "prefix",  required_argument, NULL, 'd' },
		{ "mt-mode", required_argument, NULL, OPT_MT_MODE },
		{ "small",   no_argument,       NULL, OPT_SMALL },
		{ "fast",    no_argument,       NULL, OPT_FAST },
		{ "help",    no_argument,       NULL, 'h' },
		{ "version", no_argument,       NULL, 'V' },
		{ NULL, 0, NULL, 0 }
	};

	int c;
	while ((c = getopt_long(argc, argv, "0123456789T:d:Bi:o:hV",
			long_opts, NULL)) != -1) {
		switch (c) {
		case '0': case '1': case '2': case '3': case '4':
		case '5': case '6': case '7': case '8': case '9':
			preset = (uint32_t)(c - '0');
			break;
		case 'T': {
			char *end = NULL;
			unsigned long v = strtoul(optarg, &end, 10);
			if (end == optarg || *end != '\0') {
				fprintf(stderr, "bxz: invalid thread count '%s'\n",
						optarg);
				return 1;
			}
			threads = (uint32_t)v;
			break;
		}
		case 'd': {
			free(dir_prefix);
			const char *p = optarg;
			while (*p == '/')
				++p;
			size_t len = strlen(p);
			while (len > 0 && p[len - 1] == '/')
				--len;
			dir_prefix = malloc(len + 1);
			if (dir_prefix == NULL)
				return 1;
			memcpy(dir_prefix, p, len);
			dir_prefix[len] = '\0';
			break;
		}
		case 'B':
			mt_mode = GXZ_MT_BLOCK;
			break;
		case OPT_MT_MODE:
			if (strcmp(optarg, "stream") == 0) {
				mt_mode = GXZ_MT_STREAM;
			} else if (strcmp(optarg, "block") == 0) {
				mt_mode = GXZ_MT_BLOCK;
			} else {
				fprintf(stderr,
						"bxz: invalid --mt-mode '%s' (expected stream or block)\n",
						optarg);
				return 1;
			}
			break;
		case OPT_SMALL:
			dna_preset_mode = 1;
			break;
		case OPT_FAST:
			dna_preset_mode = 2;
			break;
		case 'i': {
			if (direct_count == direct_cap) {
				size_t ncap = direct_cap ? (direct_cap * 2) : 16;
				const char **np = realloc(direct_inputs,
						ncap * sizeof(const char *));
				if (np == NULL)
					return 1;
				direct_inputs = np;
				direct_cap = ncap;
			}
			direct_inputs[direct_count++] = optarg;
			break;
		}
		case 'o':
			out_path = optarg;
			break;
		case 'h':
			print_usage(stdout);
			free(dir_prefix);
			free(direct_inputs);
			return 0;
		case 'V':
			printf("bxz (XZ Utils %s bacterial genome archiver)\n",
					lzma_version_string());
			free(dir_prefix);
			free(direct_inputs);
			return 0;
		default:
			print_usage(stderr);
			free(dir_prefix);
			free(direct_inputs);
			return 1;
		}
	}

	if (threads == 0) {
		uint32_t hw = lzma_cputhreads();
		threads = hw / 2U;
		if (threads == 0)
			threads = 1;
	}

	int pos_argc = argc - optind;
	char **pos_argv = argv + optind;

	genome_entry *genomes = NULL;
	size_t num_genomes = 0;
	size_t cap_genomes = 0;
	bool ok = true;

	if (direct_count > 0) {
		// gxz [options] -i g.fa [<output.tar.xz>] (or -o <output.tar.xz>)
		for (size_t i = 0; ok && i < direct_count; ++i)
			ok = add_genome_path(&genomes, &num_genomes, &cap_genomes,
					direct_inputs[i], dir_prefix);
		if (out_path == NULL) {
			if (pos_argc == 1) {
				out_path = pos_argv[0];
			} else {
				fprintf(stderr,
						"bxz: expected output archive path with -i\n");
				ok = false;
			}
		} else if (pos_argc > 0) {
			for (int i = 0; ok && i < pos_argc; ++i)
				ok = add_genome_path(&genomes, &num_genomes,
						&cap_genomes, pos_argv[i], dir_prefix);
		}
	} else if (out_path != NULL) {
		// gxz [options] -o <output.tar.xz> g1.fa [g2.fa ...]
		if (pos_argc < 1) {
			fprintf(stderr, "bxz: no input genome files specified\n");
			ok = false;
		}
		for (int i = 0; ok && i < pos_argc; ++i)
			ok = add_genome_path(&genomes, &num_genomes, &cap_genomes,
					pos_argv[i], dir_prefix);
	} else {
		// Canonical FOFN: gxz [options] <genome_list.txt> <output.tar.xz>
		if (pos_argc != 2) {
			print_usage(stderr);
			ok = false;
		} else {
			ok = read_genome_list_file(pos_argv[0], dir_prefix,
					&genomes, &num_genomes, &cap_genomes);
			out_path = pos_argv[1];
		}
	}

	if (ok && !check_duplicate_members(genomes, num_genomes))
		ok = false;

	uint64_t total_est_bytes = 0;
	for (size_t i = 0; i < num_genomes; ++i)
		total_est_bytes += genomes[i].est_size + 1024;

	int out_fd = -1;
	bool close_out = false;
	if (ok) {
		if (strcmp(out_path, "-") == 0) {
			out_fd = STDOUT_FILENO;
		} else {
			out_fd = open(out_path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
			if (out_fd < 0) {
				fprintf(stderr, "bxz: cannot open output '%s': %s\n",
						out_path, strerror(errno));
				ok = false;
			} else {
				close_out = true;
			}
		}
	}

	if (ok) {
		lzma_options_lzma lopt;
		uint32_t lz_preset = preset;
		if (dna_preset_mode == 1)
			lz_preset |= LZMA_PRESET_EXTREME;
		if (lzma_lzma_preset(&lopt, lz_preset)) {
			fprintf(stderr, "bxz: unsupported preset %u\n", preset);
			ok = false;
		} else {
			if (dna_preset_mode == 1)
				lopt.nice_len = 273;
			else if (dna_preset_mode == 2)
				lopt.depth = 2;
			if (threads <= 1) {
				ok = encode_single_thread(genomes, num_genomes, out_fd,
						&lopt, LZMA_CHECK_CRC64);
			} else if (mt_mode == GXZ_MT_BLOCK) {
				ok = encode_mode_b_block(genomes, num_genomes, out_fd,
						&lopt, LZMA_CHECK_CRC64, threads);
			} else {
				ok = encode_mode_a_stream(genomes, num_genomes,
						total_est_bytes, out_fd, &lopt,
						LZMA_CHECK_CRC64, threads);
			}
		}
	}

	if (close_out && close(out_fd) != 0) {
		fprintf(stderr, "bxz: error closing output '%s': %s\n",
				out_path, strerror(errno));
		ok = false;
	}

	for (size_t i = 0; i < num_genomes; ++i) {
		free(genomes[i].path);
		free(genomes[i].member_name);
	}
	free(genomes);
	free(direct_inputs);
	free(dir_prefix);
	return ok ? 0 : 1;
}
