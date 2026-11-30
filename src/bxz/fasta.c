// SPDX-License-Identifier: 0BSD
#include "fasta.h"

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif

void
bxz_fasta_buf_init(bxz_fasta_buf *fb)
{
	fb->data = NULL;
	fb->len = 0;
	fb->cap = 0;
	fb->raw = NULL;
	fb->raw_cap = 0;
}

void
bxz_fasta_buf_free(bxz_fasta_buf *fb)
{
	free(fb->data);
	free(fb->raw);
	fb->data = NULL;
	fb->raw = NULL;
	fb->len = 0;
	fb->cap = 0;
	fb->raw_cap = 0;
}

static bool
ensure_raw_cap(bxz_fasta_buf *fb, size_t need)
{
	if (need <= fb->raw_cap)
		return false;
	size_t new_cap = fb->raw_cap ? fb->raw_cap : (1u << 20);
	while (new_cap < need) {
		if (new_cap > SIZE_MAX / 2) {
			new_cap = need;
			break;
		}
		new_cap *= 2;
	}
	uint8_t *p = realloc(fb->raw, new_cap);
	if (p == NULL)
		return true;
	fb->raw = p;
	fb->raw_cap = new_cap;
	return false;
}

static bool
ensure_data_cap(bxz_fasta_buf *fb, size_t need)
{
	if (need <= fb->cap)
		return false;
	size_t new_cap = fb->cap ? fb->cap : (1u << 20);
	while (new_cap < need) {
		if (new_cap > SIZE_MAX / 2) {
			new_cap = need;
			break;
		}
		new_cap *= 2;
	}
	uint8_t *p = realloc(fb->data, new_cap);
	if (p == NULL)
		return true;
	fb->data = p;
	fb->cap = new_cap;
	return false;
}

static bool
has_gz_suffix(const char *path)
{
	const size_t n = strlen(path);
	return n >= 3 && strcmp(path + n - 3, ".gz") == 0;
}

static bool
read_raw_file(bxz_fasta_buf *fb, const char *path, size_t *out_len)
{
	int fd = open(path, O_RDONLY);
	if (fd < 0) {
		fprintf(stderr, "bxz: failed to open '%s': %s\n",
				path, strerror(errno));
		return true;
	}

	struct stat st;
	if (fstat(fd, &st) != 0) {
		fprintf(stderr, "bxz: fstat failed on '%s': %s\n",
				path, strerror(errno));
		close(fd);
		return true;
	}

	size_t fsize = st.st_size > 0 ? (size_t)st.st_size : 0;
	if (ensure_raw_cap(fb, fsize + 64)) {
		fprintf(stderr, "bxz: out of memory reading '%s'\n", path);
		close(fd);
		return true;
	}

	size_t total = 0;
	while (true) {
		if (total + 65536 > fb->raw_cap) {
			if (ensure_raw_cap(fb, total + 65536)) {
				fprintf(stderr, "bxz: out of memory reading '%s'\n", path);
				close(fd);
				return true;
			}
		}
		ssize_t r = read(fd, fb->raw + total, fb->raw_cap - total);
		if (r < 0) {
			if (errno == EINTR)
				continue;
			fprintf(stderr, "bxz: read error on '%s': %s\n",
					path, strerror(errno));
			close(fd);
			return true;
		}
		if (r == 0)
			break;
		total += (size_t)r;
	}
	close(fd);
	*out_len = total;
	return false;
}

static bool
read_gz_file(bxz_fasta_buf *fb, const char *path, size_t *out_len)
{
	gzFile gz = gzopen(path, "rb");
	if (gz == NULL) {
		fprintf(stderr, "bxz: failed to gzopen '%s': %s\n",
				path, strerror(errno));
		return true;
	}
	gzbuffer(gz, 256 * 1024);

	size_t total = 0;
	while (true) {
		if (ensure_raw_cap(fb, total + 262144)) {
			fprintf(stderr, "bxz: out of memory decompressing '%s'\n", path);
			gzclose(gz);
			return true;
		}
		int n = gzread(gz, fb->raw + total, 262144);
		if (n < 0) {
			int errnum = 0;
			const char *msg = gzerror(gz, &errnum);
			fprintf(stderr, "bxz: gzread error on '%s': %s\n",
					path, msg ? msg : "unknown error");
			gzclose(gz);
			return true;
		}
		if (n == 0)
			break;
		total += (size_t)n;
	}
	if (gzclose(gz) != Z_OK) {
		fprintf(stderr, "bxz: gzclose error on '%s'\n", path);
		return true;
	}
	*out_len = total;
	return false;
}

static inline size_t
scan_upper_alpha(const uint8_t *p, size_t n)
{
	size_t i = 0;
#if defined(__ARM_NEON)
	const uint8x16_t lo = vdupq_n_u8('A');
	const uint8x16_t hi = vdupq_n_u8('Z');
	while (i + 16 <= n) {
		uint8x16_t v = vld1q_u8(p + i);
		uint8x16_t ok = vandq_u8(vcgeq_u8(v, lo), vcleq_u8(v, hi));
		if (vminvq_u8(ok) == 0)
			break;
		i += 16;
	}
#endif
	while (i < n && p[i] >= 'A' && p[i] <= 'Z')
		++i;
	return i;
}

bool
bxz_fasta_read_normalize(bxz_fasta_buf *fb, const char *path)
{
	size_t raw_len = 0;
	if (has_gz_suffix(path)) {
		if (read_gz_file(fb, path, &raw_len))
			return true;
	} else {
		if (read_raw_file(fb, path, &raw_len))
			return true;
		if (raw_len >= 2 && fb->raw[0] == 0x1f && fb->raw[1] == 0x8b) {
			if (read_gz_file(fb, path, &raw_len))
				return true;
		}
	}

	// Normalized output is at most raw_len + 2 bytes (possible trailing \n).
	if (ensure_data_cap(fb, raw_len + 2)) {
		fprintf(stderr, "bxz: out of memory normalizing '%s'\n", path);
		return true;
	}

	const uint8_t *src = fb->raw;
	uint8_t *dst = fb->data;
	size_t out = 0;
	size_t i = 0;

	enum {
		AT_LINE_START,
		IN_HEADER,
		IN_SEQ
	} state = AT_LINE_START;

	bool in_seq_has_chars = false;

	while (i < raw_len) {
		uint8_t c = src[i];
		if (state == IN_SEQ) {
			// Fast path for contiguous uppercase letters (ACGTN and IUPAC).
			if (c >= 'A' && c <= 'Z') {
				size_t run = scan_upper_alpha(src + i, raw_len - i);
				memcpy(dst + out, src + i, run);
				out += run;
				i += run;
				in_seq_has_chars = true;
				continue;
			}
			++i;
			if (c == '\n') {
				state = AT_LINE_START;
			} else if (c == '\r' || c == ' ' || c == '\t') {
				// Skip whitespace and CR inside sequence lines.
			} else {
				if (c >= 'a' && c <= 'z')
					c = (uint8_t)(c - 32);
				dst[out++] = c;
				in_seq_has_chars = true;
			}
		} else if (state == IN_HEADER) {
			// Scan ahead to '\n' for bulk header copy; strip trailing '\r'.
			const uint8_t *nl = memchr(src + i, '\n', raw_len - i);
			const size_t span = nl ? (size_t)(nl - (src + i)) : (raw_len - i);
			if (span > 0) {
				size_t copy_len = span;
				if (src[i + copy_len - 1] == '\r')
					--copy_len;
				if (copy_len > 0) {
					memcpy(dst + out, src + i, copy_len);
					out += copy_len;
				}
			}
			if (nl != NULL) {
				dst[out++] = '\n';
				i += span + 1;
				state = AT_LINE_START;
				in_seq_has_chars = false;
			} else {
				i = raw_len;
			}
		} else { // AT_LINE_START
			++i;
			if (c == '\r' || c == '\n' || c == ' ' || c == '\t') {
				continue;
			} else if (c == '>') {
				if (in_seq_has_chars) {
					dst[out++] = '\n';
					in_seq_has_chars = false;
				}
				dst[out++] = '>';
				state = IN_HEADER;
			} else {
				if (c >= 'a' && c <= 'z')
					c = (uint8_t)(c - 32);
				dst[out++] = c;
				in_seq_has_chars = true;
				state = IN_SEQ;
			}
		}
	}

	if (state == IN_HEADER) {
		dst[out++] = '\n';
	} else if (in_seq_has_chars) {
		dst[out++] = '\n';
	}

	fb->len = out;
	return false;
}
