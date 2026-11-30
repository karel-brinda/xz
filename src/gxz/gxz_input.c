// SPDX-License-Identifier: 0BSD
// gxz input: genome file reading (.fa / .fa.gz), MiniPhy FASTA normalization,
// deterministic POSIX ustar headers.

#include "gxz.h"

#include <errno.h>
#include <fcntl.h>
#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>
#include <zlib.h>

int gxz_verbose = 0;

void
gxz_die(const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	fputs("bxz: ", stderr);
	vfprintf(stderr, fmt, ap);
	fputc('\n', stderr);
	va_end(ap);
	exit(1);
}

void *
gxz_malloc(size_t n)
{
	void *p = malloc(n ? n : 1);
	if (p == NULL)
		gxz_die("out of memory (%zu bytes)", n);
	return p;
}

void *
gxz_realloc(void *p, size_t n)
{
	p = realloc(p, n ? n : 1);
	if (p == NULL)
		gxz_die("out of memory (%zu bytes)", n);
	return p;
}

double
gxz_now(void)
{
	struct timeval tv;
	gettimeofday(&tv, NULL);
	return (double)tv.tv_sec + 1e-6 * (double)tv.tv_usec;
}

// ---------------------------------------------------------------------------
// File reading
// ---------------------------------------------------------------------------

static void
rb_reserve(gxz_rawbuf *rb, size_t need)
{
	if (need <= rb->raw_cap)
		return;
	size_t cap = rb->raw_cap ? rb->raw_cap : (1u << 20);
	while (cap < need)
		cap *= 2;
	rb->raw = gxz_realloc(rb->raw, cap);
	rb->raw_cap = cap;
}

static void
read_gz(const char *path, int fd, gxz_rawbuf *rb, size_t file_size)
{
	gzFile gz = gzdopen(fd, "rb");
	if (gz == NULL)
		gxz_die("%s: cannot open gzip stream", path);
	gzbuffer(gz, 1u << 18);
	rb->raw_len = 0;
	rb_reserve(rb, file_size * 4 + (1u << 20));
	for (;;) {
		if (rb->raw_cap - rb->raw_len < (1u << 20))
			rb_reserve(rb, rb->raw_cap * 2);
		size_t want = rb->raw_cap - rb->raw_len;
		if (want > (1u << 30))
			want = 1u << 30;
		int n = gzread(gz, rb->raw + rb->raw_len, (unsigned)want);
		if (n < 0) {
			int err;
			const char *msg = gzerror(gz, &err);
			gxz_die("%s: gzip read error: %s", path, msg);
		}
		if (n == 0)
			break;
		rb->raw_len += (size_t)n;
	}
	gzclose(gz);
}

void
gxz_read_file(const char *path, gxz_rawbuf *rb)
{
	int fd = open(path, O_RDONLY);
	if (fd < 0)
		gxz_die("%s: %s", path, strerror(errno));
	struct stat st;
	if (fstat(fd, &st) != 0)
		gxz_die("%s: %s", path, strerror(errno));
	size_t fsize = (size_t)st.st_size;

	// Detect gzip by magic bytes (independent of the file name).
	uint8_t magic[2] = { 0, 0 };
	ssize_t m = pread(fd, magic, 2, 0);
	if (m == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
		read_gz(path, fd, rb, fsize);
		return;
	}

	rb_reserve(rb, fsize + 1);
	size_t got = 0;
	while (got < fsize) {
		size_t want = fsize - got;
		if (want > (1u << 30))
			want = 1u << 30;
		ssize_t n = read(fd, rb->raw + got, want);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			gxz_die("%s: %s", path, strerror(errno));
		}
		if (n == 0)
			break;
		got += (size_t)n;
	}
	// Files may grow/shrink while being read; read any remainder.
	for (;;) {
		rb_reserve(rb, got + (1u << 16));
		ssize_t n = read(fd, rb->raw + got, rb->raw_cap - got);
		if (n <= 0)
			break;
		got += (size_t)n;
	}
	rb->raw_len = got;
	close(fd);
}

void
gxz_prefetch_file(const char *path)
{
	// Asynchronous kernel read-ahead (no user threads): lets the page cache
	// fill the next genome while the current one is being compressed.
	int fd = open(path, O_RDONLY);
	if (fd < 0)
		return;
#if defined(__APPLE__)
	struct stat st;
	if (fstat(fd, &st) == 0 && st.st_size > 0) {
		struct radvisory ra;
		ra.ra_offset = 0;
		ra.ra_count = st.st_size > INT32_MAX ? INT32_MAX : (int)st.st_size;
		(void)fcntl(fd, F_RDADVISE, &ra);
	}
#elif defined(POSIX_FADV_WILLNEED)
	(void)posix_fadvise(fd, 0, 0, POSIX_FADV_WILLNEED);
#endif
	close(fd);
}

int
gxz_probe_file(const char *path, uint64_t *size)
{
	int fd = open(path, O_RDONLY);
	if (fd < 0)
		gxz_die("%s: %s", path, strerror(errno));
	struct stat st;
	if (fstat(fd, &st) != 0)
		gxz_die("%s: %s", path, strerror(errno));
	*size = (uint64_t)st.st_size;
	uint8_t magic[2] = { 0, 0 };
	const ssize_t m = pread(fd, magic, 2, 0);
	close(fd);
	return m == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
}

void
gxz_read_plain(const char *path, uint8_t *dst, uint64_t size)
{
	int fd = open(path, O_RDONLY);
	if (fd < 0)
		gxz_die("%s: %s", path, strerror(errno));
	uint64_t got = 0;
	while (got < size) {
		uint64_t want = size - got;
		if (want > (1u << 30))
			want = 1u << 30;
		const ssize_t n = read(fd, dst + got, (size_t)want);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			gxz_die("%s: %s", path, strerror(errno));
		}
		if (n == 0)
			gxz_die("%s: file shrank while reading", path);
		got += (uint64_t)n;
	}
	close(fd);
}

// ---------------------------------------------------------------------------
// FASTA normalization
//
//   * header lines ('>'...) are copied verbatim (one trailing '\r' removed)
//   * sequence lines are concatenated per record, all ASCII whitespace
//     (space, \t, \r, \v, \f) is removed, ASCII lowercase is uppercased,
//     every other byte is preserved
//   * every record is emitted as ">header\nSEQUENCE\n"; a header without
//     sequence yields ">header\n\n"; sequence data before the first header
//     is emitted as a headerless "SEQUENCE\n" record
// ---------------------------------------------------------------------------

size_t
gxz_norm_bound(size_t n)
{
	// Worst case: every line is an empty header ">\n" -> ">\n\n"
	// (factor 1.5), plus a missing final newline.
	return n + n / 2 + 4;
}

// Character classes for sequence bytes.
// 0 = keep, 1 = lowercase (uppercase it), 2 = whitespace (drop)
static uint8_t seq_class[256];
static bool seq_class_init_done = false;

static void
seq_class_init(void)
{
	if (seq_class_init_done)
		return;
	for (int c = 'a'; c <= 'z'; ++c)
		seq_class[c] = 1;
	seq_class[' '] = 2;
	seq_class['\t'] = 2;
	seq_class['\r'] = 2;
	seq_class['\v'] = 2;
	seq_class['\f'] = 2;
	seq_class['\n'] = 2;
	seq_class_init_done = true;
}

// Copy a sequence line, returns number of bytes written.
static size_t
copy_seq_line(const uint8_t *s, size_t n, uint8_t *o)
{
	// Fast path: scan 8 bytes at a time for any byte outside 'A'..'Z'
	// (0x41..0x5A). Typical bacterial assemblies are pure uppercase.
	size_t i = 0;
	while (i + 8 <= n) {
		uint64_t w;
		memcpy(&w, s + i, 8);
		// bytes < 0x41 or > 0x5A -> flag
		const uint64_t ones = 0x0101010101010101ULL;
		const uint64_t high = 0x8080808080808080ULL;
		// hasless(w, 0x41) | hasmore(w, 0x5A) (Anderson's bit hacks)
		uint64_t lo = (w - ones * 0x41) & ~w;
		uint64_t hi = (w + ones * (127 - 0x5A)) | w;
		if ((lo | hi) & high)
			break;
		i += 8;
	}
	memmove(o, s, i);
	size_t j = i;
	for (; i < n; ++i) {
		uint8_t c = s[i];
		uint8_t k = seq_class[c];
		if (k == 0)
			o[j++] = c;
		else if (k == 1)
			o[j++] = (uint8_t)(c - 32);
		// k == 2: drop whitespace
	}
	return j;
}

size_t
gxz_normalize(const uint8_t *in, size_t in_len, uint8_t *out,
		gxz_hdr_cb hdr_cb, void *ctx)
{
	seq_class_init();
	size_t o = 0;
	bool in_record = false;   // a header was emitted, sequence pending
	bool have_seq = false;    // sequence bytes emitted for current record
	size_t p = 0;
	while (p < in_len) {
		const uint8_t *nl = memchr(in + p, '\n', in_len - p);
		size_t e = nl ? (size_t)(nl - in) : in_len;
		size_t next = nl ? e + 1 : in_len;
		if (in[p] == '>') {
			// Close the previous record.
			if (have_seq || in_record)
				out[o++] = '\n';
			size_t he = e;
			if (he > p && in[he - 1] == '\r')
				--he;
			size_t hs = o;
			memcpy(out + o, in + p, he - p);
			o += he - p;
			if (hdr_cb)
				hdr_cb(ctx, hs, o);
			out[o++] = '\n';
			in_record = true;
			have_seq = false;
		} else {
			size_t w = copy_seq_line(in + p, e - p, out + o);
			if (w) {
				o += w;
				have_seq = true;
			}
		}
		p = next;
	}
	if (have_seq || in_record)
		out[o++] = '\n';
	return o;
}

/// True iff `p` is already in normalized MiniPhy form, i.e.
/// gxz_normalize(p) == p: records ">header\nSEQ\n" with a header line
/// without trailing '\r', exactly one non-empty sequence line of bytes in
/// 'A'..'Z', and a final '\n'. Calls hdr_cb for each header line (output
/// coordinates equal input coordinates); on a false return the caller must
/// discard the spans reported so far.
bool
gxz_is_normalized(const uint8_t *p, size_t n, gxz_hdr_cb hdr_cb, void *ctx)
{
	if (n == 0)
		return true;
	if (p[0] != '>' || p[n - 1] != '\n')
		return false;
	size_t x = 0;
	while (x < n) {
		// Header line.
		if (p[x] != '>')
			return false;
		const uint8_t *nl = memchr(p + x, '\n', n - x);
		if (nl == NULL)
			return false;
		const size_t he = (size_t)(nl - p);
		if (he > x && p[he - 1] == '\r')
			return false;
		hdr_cb(ctx, x, he);
		// Sequence line: non-empty, only 'A'..'Z', ends with '\n'.
		size_t y = he + 1;
		if (y >= n || p[y] == '\n' || p[y] == '>')
			return false;
		const uint64_t ones = 0x0101010101010101ULL;
		const uint64_t high = 0x8080808080808080ULL;
#if defined(__aarch64__) && defined(__ARM_NEON)
		{
			// 32 bytes per step: all in 'A'..'Z' (unsigned range test).
			const uint8x16_t a = vdupq_n_u8('A');
			while (y + 32 <= n) {
				const uint8x16_t v0 = vsubq_u8(vld1q_u8(p + y), a);
				const uint8x16_t v1 = vsubq_u8(vld1q_u8(p + y + 16), a);
				if (vmaxvq_u8(vmaxq_u8(v0, v1)) > 'Z' - 'A')
					break;
				y += 32;
			}
		}
#elif defined(__SSE2__)
		{
			// Signed byte compares: 'A' - 1 < v < 'Z' + 1 (bytes >= 0x80
			// are negative and fail).
			const __m128i lo = _mm_set1_epi8('A' - 1), hi = _mm_set1_epi8('Z' + 1);
			while (y + 32 <= n) {
				const __m128i v0 = _mm_loadu_si128((const __m128i *)(p + y));
				const __m128i v1 = _mm_loadu_si128((const __m128i *)(p + y + 16));
				const __m128i ok = _mm_and_si128(
						_mm_and_si128(_mm_cmpgt_epi8(v0, lo), _mm_cmplt_epi8(v0, hi)),
						_mm_and_si128(_mm_cmpgt_epi8(v1, lo), _mm_cmplt_epi8(v1, hi)));
				if (_mm_movemask_epi8(ok) != 0xFFFF)
					break;
				y += 32;
			}
		}
#endif
		for (;;) {
			if (y + 8 <= n) {
				uint64_t w;
				memcpy(&w, p + y, 8);
				const uint64_t lo = (w - ones * 0x41) & ~w;
				const uint64_t hi = (w + ones * (127 - 0x5A)) | w;
				if (((lo | hi) & high) == 0) {
					y += 8;
					continue;
				}
			}
			while (y < n && p[y] >= 'A' && p[y] <= 'Z')
				++y;
			break;
		}
		if (y >= n || p[y] != '\n')
			return false;
		x = y + 1;
	}
	return true;
}

// ---------------------------------------------------------------------------
// ustar
// ---------------------------------------------------------------------------

char *
gxz_member_name(const char *path, const char *dir)
{
	const char *base = strrchr(path, '/');
	base = base ? base + 1 : path;
	size_t bl = strlen(base);
	if (bl > 3 && strcmp(base + bl - 3, ".gz") == 0)
		bl -= 3;
	size_t dl = dir ? strlen(dir) : 0;
	char *name = gxz_malloc(dl + 1 + bl + 1);
	size_t k = 0;
	if (dl) {
		memcpy(name, dir, dl);
		k = dl;
		name[k++] = '/';
	}
	memcpy(name + k, base, bl);
	name[k + bl] = '\0';
	return name;
}

static void
put_octal(uint8_t *f, size_t width, uint64_t v)
{
	// width-1 zero-padded octal digits followed by NUL (Python tarfile itn)
	f[width - 1] = '\0';
	for (size_t i = width - 1; i-- > 0;) {
		f[i] = (uint8_t)('0' + (v & 7));
		v >>= 3;
	}
}

static void
fill_header(uint8_t *h, const char *name, size_t name_len,
		const char *prefix, size_t prefix_len, uint64_t size, char type)
{
	memset(h, 0, GXZ_TAR_BLOCK);
	memcpy(h + 0, name, name_len);
	put_octal(h + 100, 8, 0644);
	put_octal(h + 108, 8, 0);
	put_octal(h + 116, 8, 0);
	put_octal(h + 124, 12, size);
	put_octal(h + 136, 12, 0);
	memset(h + 148, ' ', 8);
	h[156] = (uint8_t)type;
	memcpy(h + 257, "ustar\0" "00", 8);
	// devmajor/devminor stay NUL for regular files (Python tarfile).
	if (prefix_len)
		memcpy(h + 345, prefix, prefix_len);
	uint32_t sum = 0;
	for (size_t i = 0; i < GXZ_TAR_BLOCK; ++i)
		sum += h[i];
	// Python tarfile: "%06o\0" followed by the remaining ' '
	put_octal(h + 148, 7, sum);
}

size_t
gxz_tar_header(uint8_t *hdr, size_t hdr_cap, const char *name, uint64_t size)
{
	if (size >= (UINT64_C(1) << 33))
		gxz_die("%s: member too large for ustar (%llu bytes)", name,
				(unsigned long long)size);
	size_t nl = strlen(name);
	if (nl <= 100) {
		fill_header(hdr, name, nl, NULL, 0, size, '0');
		return GXZ_TAR_BLOCK;
	}
	// POSIX split into prefix (<= 155) + name (<= 100) at the first
	// '/' that makes both fit (as Python tarfile._posix_split_name).
	for (size_t i = 0; i < nl; ++i) {
		if (name[i] != '/')
			continue;
		if (i <= 155 && nl - i - 1 <= 100 && nl - i - 1 > 0) {
			fill_header(hdr, name + i + 1, nl - i - 1, name, i,
					size, '0');
			return GXZ_TAR_BLOCK;
		}
	}
	// PAX extended header with a "path" record.
	char rec[8192];
	size_t body = nl + strlen(" path=\n");
	size_t digits = 1, total;
	for (;;) {
		total = body + digits;
		size_t d = 1;
		for (size_t t = total; t >= 10; t /= 10)
			++d;
		if (d == digits)
			break;
		digits = d;
	}
	if (total + 2 * GXZ_TAR_BLOCK + GXZ_TAR_BLOCK > hdr_cap
			|| total >= sizeof(rec))
		gxz_die("%s: path too long", name);
	snprintf(rec, sizeof(rec), "%zu path=%s\n", total, name);
	static const char pax_name[] = "././@PaxHeader";
	fill_header(hdr, pax_name, strlen(pax_name), NULL, 0, total, 'x');
	size_t pos = GXZ_TAR_BLOCK;
	memset(hdr + pos, 0, (total + GXZ_TAR_BLOCK - 1) / GXZ_TAR_BLOCK
			* GXZ_TAR_BLOCK);
	memcpy(hdr + pos, rec, total);
	pos += (total + GXZ_TAR_BLOCK - 1) / GXZ_TAR_BLOCK * GXZ_TAR_BLOCK;
	// Truncated name in the real header (basename, up to 100 bytes).
	const char *b = strrchr(name, '/');
	b = b ? b + 1 : name;
	size_t bl = strlen(b);
	if (bl > 100)
		bl = 100;
	fill_header(hdr + pos, b, bl, NULL, 0, size, '0');
	return pos + GXZ_TAR_BLOCK;
}
