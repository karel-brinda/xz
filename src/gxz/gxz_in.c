// SPDX-License-Identifier: 0BSD
//
// gxz input layer: FASTA (raw / gzip) loading, MiniPhy normalization
// (single-line uppercase records) and deterministic POSIX ustar headers.

#include "gxz.h"

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>


static void
buf_reserve(gxz_buf *g, size_t cap)
{
	if (g->cap >= cap)
		return;
	size_t ncap = g->cap ? g->cap : (1U << 20);
	while (ncap < cap)
		ncap += ncap / 2 + 4096;
	uint8_t *nb = realloc(g->buf, ncap);
	if (nb == NULL)
		gxz_die("out of memory (%zu bytes)", ncap);
	g->buf = nb;
	g->cap = ncap;
}


// Uppercase copy; dst <= src or disjoint. The loop auto-vectorizes.
GXZ_INLINE uint8_t
upper(uint8_t c)
{
	return (uint8_t)(c - (((uint8_t)(c - 'a') < 26) << 5));
}


/// Shared by FASTA sequence lines and the separate BMS superstring.
void
gxz_copy_upper(uint8_t *dst, const uint8_t *src, size_t n)
{
	if (dst == src) {
		// In place. Sequence lines are normally uppercase already:
		// look first (a read-only pass that the compiler vectorizes)
		// and rewrite only blocks that contain lowercase letters.
		size_t i = 0;
		while (i < n) {
			const size_t m = n - i < 4096 ? n - i : 4096;
			unsigned any = 0;
			for (size_t j = 0; j < m; ++j)
				any |= (uint8_t)(dst[i + j] - 'a') < 26;
			if (any != 0)
				for (size_t j = 0; j < m; ++j)
					dst[i + j] = upper(dst[i + j]);
			i += m;
		}
	} else {
		// Overlapping forward copy (dst < src): process in blocks so
		// that the compiler may still vectorize each block.
		size_t i = 0;
		while (i < n) {
			uint8_t tmp[256];
			size_t m = n - i < sizeof(tmp) ? n - i : sizeof(tmp);
			for (size_t j = 0; j < m; ++j)
				tmp[j] = upper(src[i + j]);
			memcpy(dst + i, tmp, m);
			i += m;
		}
	}
}


size_t
gxz_normalize(uint8_t *dst, const uint8_t *src, size_t n)
{
	const bool inplace = (dst == src);
	const uint8_t *p = src;
	const uint8_t *const end = src + n;
	uint8_t *o = dst;
	// 0 = nothing pending, 1 = header emitted (sequence line pending),
	// 2 = inside a sequence line (terminating LF pending)
	int st = 0;

	while (p < end) {
		const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
		const uint8_t *next = nl ? nl + 1 : end;
		size_t len = (size_t)((nl ? nl : end) - p);
		if (len > 0 && p[len - 1] == '\r')
			--len;

		if (len == 0) {
			// blank line: skipped
		} else if (p[0] == '>') {
			if (st != 0) {
				// Close the open sequence line, or emit the empty
				// sequence line of a record without sequence.
				if (inplace && o + 1 > p)
					return SIZE_MAX;
				*o++ = '\n';
			}
			if (o != p)
				memmove(o, p, len);
			o += len;
			// Safe in place: the line's own LF (or CR) was consumed,
			// except for a final header without LF, covered by the
			// n + 1 capacity requirement.
			*o++ = '\n';
			st = 1;
		} else {
			gxz_copy_upper(o, p, len);
			o += len;
			st = 2;
		}
		p = next;
	}

	if (st != 0)
		*o++ = '\n';

	return (size_t)(o - dst);
}


static bool
has_gz_magic(const uint8_t *b, size_t n)
{
	return n >= 2 && b[0] == 0x1F && b[1] == 0x8B;
}


static void
normalize_buf(gxz_buf *g, size_t rawlen)
{
	size_t n = gxz_normalize(g->buf, g->buf, rawlen);
	if (n == SIZE_MAX) {
		// Rare: records with empty sequences grow by one LF each.
		uint8_t *tmp = malloc(2 * rawlen + 2);
		if (tmp == NULL)
			gxz_die("out of memory");
		n = gxz_normalize(tmp, g->buf, rawlen);
		buf_reserve(g, n + 1);
		memcpy(g->buf, tmp, n);
		free(tmp);
	}
	g->len = n;
}


void
gxz_advise_file(const char *path)
{
	const int fd = open(path, O_RDONLY);
	if (fd < 0)
		return;
#if defined(F_RDADVISE)
	// macOS: asynchronous read-ahead of a byte range.
	struct stat sb;
	if (fstat(fd, &sb) == 0 && S_ISREG(sb.st_mode) && sb.st_size > 0) {
		struct radvisory ra;
		ra.ra_offset = 0;
		ra.ra_count = sb.st_size > (off_t)(1 << 30) ? 1 << 30
				: (int)sb.st_size;
		(void)fcntl(fd, F_RDADVISE, &ra);
	}
#elif defined(POSIX_FADV_WILLNEED)
	(void)posix_fadvise(fd, 0, 0, POSIX_FADV_WILLNEED);
#endif
	close(fd);
}


int
gxz_load_genome(const char *path, gxz_buf *g)
{
	const int fd = open(path, O_RDONLY);
	if (fd < 0) {
		fprintf(stderr, "gxz: %s: %s\n", path, strerror(errno));
		return -1;
	}

	struct stat sb;
	if (fstat(fd, &sb) != 0) {
		fprintf(stderr, "gxz: %s: %s\n", path, strerror(errno));
		close(fd);
		return -1;
	}

	const size_t fsize = S_ISREG(sb.st_mode) ? (size_t)sb.st_size : 0;
	buf_reserve(g, fsize + 4096);

	size_t n = 0;
	for (;;) {
		if (g->cap - n < 2)
			buf_reserve(g, g->cap + g->cap / 2);
		const ssize_t r = read(fd, g->buf + n, g->cap - n - 1);
		if (r < 0) {
			if (errno == EINTR)
				continue;
			fprintf(stderr, "gxz: %s: %s\n", path, strerror(errno));
			close(fd);
			return -1;
		}
		if (r == 0)
			break;
		n += (size_t)r;
	}
	close(fd);

	if (has_gz_magic(g->buf, n)) {
		// Decompress (possibly multi-member) gzip into a new buffer.
		gxz_buf z = { NULL, 0, 0 };
		buf_reserve(&z, n * 4 + 4096);
		z_stream zs;
		memset(&zs, 0, sizeof(zs));
		if (inflateInit2(&zs, 15 + 16) != Z_OK)
			gxz_die("zlib initialization failed");
		zs.next_in = g->buf;
		size_t in_left = n;
		size_t out = 0;
		for (;;) {
			if (z.cap - out < 65536)
				buf_reserve(&z, z.cap + z.cap / 2);
			const size_t in_chunk = in_left > (1U << 30)
					? (1U << 30) : in_left;
			const size_t out_room = z.cap - out - 1;
			const size_t out_chunk = out_room > (1U << 30)
					? (1U << 30) : out_room;
			zs.avail_in = (uInt)in_chunk;
			zs.next_out = z.buf + out;
			zs.avail_out = (uInt)out_chunk;
			const int ret = inflate(&zs, Z_NO_FLUSH);
			in_left -= in_chunk - zs.avail_in;
			out += out_chunk - zs.avail_out;
			if (ret == Z_STREAM_END) {
				// Concatenated members: continue if input remains.
				if (in_left >= 2 && has_gz_magic(zs.next_in, in_left)) {
					inflateReset(&zs);
					continue;
				}
				// After the last member only zero padding may
				// follow (as gzip accepts it); anything else,
				// such as a cut next member, is an error.
				for (size_t i = 0; i < in_left; ++i)
					if (zs.next_in[i] != 0) {
						fprintf(stderr, "gxz: %s: trailing data "
							"after the gzip stream\n", path);
						inflateEnd(&zs);
						free(z.buf);
						return -1;
					}
				break;
			}
			if (ret != Z_OK && !(ret == Z_BUF_ERROR && in_left > 0)) {
				fprintf(stderr, "gxz: %s: corrupt gzip data (%s)\n",
						path, zs.msg ? zs.msg : "zlib error");
				inflateEnd(&zs);
				free(z.buf);
				return -1;
			}
			if (ret == Z_BUF_ERROR && in_left == 0) {
				fprintf(stderr, "gxz: %s: truncated gzip data\n",
						path);
				inflateEnd(&zs);
				free(z.buf);
				return -1;
			}
		}
		inflateEnd(&zs);
		free(g->buf);
		*g = z;
		n = out;
	}

	normalize_buf(g, n);
	return 0;
}


char *
gxz_member_name(const char *path, const char *dir)
{
	const char *base = strrchr(path, '/');
	base = base ? base + 1 : path;
	size_t blen = strlen(base);
	if (blen > 3 && memcmp(base + blen - 3, ".gz", 3) == 0)
		blen -= 3;

	size_t dlen = dir ? strlen(dir) : 0;
	while (dlen > 0 && dir[dlen - 1] == '/')
		--dlen;

	char *name = malloc(dlen + 1 + blen + 1);
	if (name == NULL)
		gxz_die("out of memory");
	size_t k = 0;
	if (dlen > 0) {
		memcpy(name, dir, dlen);
		k = dlen;
		name[k++] = '/';
	}
	memcpy(name + k, base, blen);
	name[k + blen] = '\0';
	return name;
}


static void
tar_octal(uint8_t *field, size_t width, uint64_t v)
{
	// width - 1 octal digits, NUL terminated (as Python tarfile / GNU tar)
	field[width - 1] = '\0';
	for (size_t i = width - 1; i-- > 0; ) {
		field[i] = (uint8_t)('0' + (v & 7));
		v >>= 3;
	}
}


static void
tar_fill(uint8_t *h, const char *name, size_t nlen,
		const char *prefix, size_t plen, uint64_t size, char type)
{
	memset(h, 0, 512);
	memcpy(h, name, nlen);
	tar_octal(h + 100, 8, 0644);
	tar_octal(h + 108, 8, 0);
	tar_octal(h + 116, 8, 0);
	tar_octal(h + 124, 12, size);
	tar_octal(h + 136, 12, 0);
	memset(h + 148, ' ', 8);
	h[156] = (uint8_t)type;
	memcpy(h + 257, "ustar\0" "00", 8);
	if (plen > 0)
		memcpy(h + 345, prefix, plen);

	unsigned sum = 0;
	for (size_t i = 0; i < 512; ++i)
		sum += h[i];
	// 6 octal digits, NUL, space
	for (int i = 5; i >= 0; --i) {
		h[148 + i] = (uint8_t)('0' + (sum & 7));
		sum >>= 3;
	}
	h[154] = '\0';
	h[155] = ' ';
}


size_t
gxz_tar_header(uint8_t *out, const char *name, uint64_t size)
{
	if (size >= (UINT64_C(1) << 33))
		gxz_die("%s: member larger than the 8 GiB ustar limit", name);

	const size_t nlen = strlen(name);
	if (nlen <= 100) {
		tar_fill(out, name, nlen, NULL, 0, size, '0');
		return 512;
	}

	// ustar prefix/name split at the first '/' that fits (as Python's
	// tarfile in USTAR_FORMAT).
	for (size_t i = 1; i < nlen; ++i) {
		if (name[i] != '/')
			continue;
		if (i <= 155 && nlen - i - 1 <= 100 && nlen - i - 1 > 0) {
			tar_fill(out, name + i + 1, nlen - i - 1, name, i,
					size, '0');
			return 512;
		}
	}

	// PAX extended header carrying the full path.
	char rec[32];
	size_t reclen = nlen + 7; // " path=" + LF
	size_t digits = 1;
	for (;;) {
		snprintf(rec, sizeof(rec), "%zu", reclen + digits);
		const size_t d = strlen(rec);
		if (d == digits)
			break;
		digits = d;
	}
	reclen += digits;
	const size_t padded = (reclen + 511) & ~(size_t)511;

	tar_fill(out, "PaxHeaders/member", 17, NULL, 0, reclen, 'x');
	uint8_t *p = out + 512;
	memset(p, 0, padded);
	const int w = snprintf((char *)p, padded, "%zu path=", reclen);
	memcpy(p + w, name, nlen);
	p[(size_t)w + nlen] = '\n';
	p += padded;

	tar_fill(p, name, 100, NULL, 0, size, '0');
	return 512 + padded + 512;
}
