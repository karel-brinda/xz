// SPDX-License-Identifier: 0BSD
//
// bxz — Bacterial genome FASTA-to-.tar.xz archiver built on liblzma.
// Supports:
//   - Single-threaded (-T1) streaming ustar + LZMA2 (.tar.xz) encoding
//   - Continuous-dictionary parallel (-T<N>): single-block (Blocks: 1)
//     ratio-preserving parallel LZMA2 encoding using state-reset-only
//     keep-dictionary chunks (0xA0-0xBF)
//   - Soft compressed-size batching (--batch-size / --max-size) across
//     both -T1 and continuous-dictionary -T<N> modes

#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <lzma.h>
#include <zlib.h>

#if defined(__x86_64__) || defined(_M_X64)
#	include <immintrin.h>
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
#	include <arm_neon.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
#	define GXZ_UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
#	define GXZ_UNLIKELY(x) (x)
#endif

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
static bool g_has_avx2 = false;
#endif

static void
gxz_init_simd(void)
{
#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
	uint32_t eax = 0, ebx = 0, ecx = 0, edx = 0;
	__asm__ volatile("cpuid"
			: "=a"(eax), "=b"(ebx), "=c"(ecx), "=d"(edx)
			: "a"(0), "c"(0));
	if (eax < 7)
		return;

	uint32_t eax1 = 0, ebx1 = 0, ecx1 = 0, edx1 = 0;
	__asm__ volatile("cpuid"
			: "=a"(eax1), "=b"(ebx1), "=c"(ecx1), "=d"(edx1)
			: "a"(1), "c"(0));
	// Check OSXSAVE (bit 27) and AVX (bit 28)
	if ((ecx1 & ((1u << 27) | (1u << 28))) != ((1u << 27) | (1u << 28)))
		return;

	uint32_t xcr0_lo = 0, xcr0_hi = 0;
	__asm__ volatile("xgetbv"
			: "=a"(xcr0_lo), "=d"(xcr0_hi)
			: "c"(0));
	if ((xcr0_lo & 0x6u) != 0x6u)
		return;

	uint32_t eax7 = 0, ebx7 = 0, ecx7 = 0, edx7 = 0;
	__asm__ volatile("cpuid"
			: "=a"(eax7), "=b"(ebx7), "=c"(ecx7), "=d"(edx7)
			: "a"(7), "c"(0));
	if (ebx7 & (1u << 5))
		g_has_avx2 = true;
#endif
}

typedef enum {
	DOMAIN_PRESET_DEFAULT = 0,
	DOMAIN_PRESET_SMALL   = 1,
	DOMAIN_PRESET_FAST    = 2,
} gxz_domain_preset;

typedef struct {
	char **files;
	size_t count;
	size_t cap;
} file_list_t;

typedef struct {
	const char *dir_prefix;
	const char *out_path;
	uint32_t threads;
	uint32_t preset;
	gxz_domain_preset domain_preset;
	uint64_t batch_size_bytes;
} gxz_config_t;

typedef struct {
	uint8_t *data;
	size_t len;
	size_t cap;
} byte_buf_t;

static void
die_msg(const char *msg)
{
	fprintf(stderr, "bxz: error: %s\n", msg);
	exit(EXIT_FAILURE);
}

static void
die_errno(const char *ctx, const char *path)
{
	fprintf(stderr, "bxz: error: %s '%s': %s\n",
			ctx, path ? path : "", strerror(errno));
	exit(EXIT_FAILURE);
}

static void
buf_init(byte_buf_t *b)
{
	b->data = NULL;
	b->len = 0;
	b->cap = 0;
}

static void
buf_free(byte_buf_t *b)
{
	free(b->data);
	b->data = NULL;
	b->len = 0;
	b->cap = 0;
}

static void
buf_reserve(byte_buf_t *b, size_t need)
{
	if (need <= b->cap)
		return;
	size_t new_cap = b->cap ? b->cap : (size_t)1024 * 1024;
	while (new_cap < need) {
		if (new_cap > SIZE_MAX / 2) {
			new_cap = need;
			break;
		}
		new_cap *= 2;
	}
	uint8_t *p = realloc(b->data, new_cap);
	if (!p)
		die_msg("out of memory");
	b->data = p;
	b->cap = new_cap;
}

static inline void
buf_append(byte_buf_t *b, const void *src, size_t n)
{
	if (n == 0)
		return;
	buf_reserve(b, b->len + n);
	memcpy(b->data + b->len, src, n);
	b->len += n;
}

static void
file_list_push(file_list_t *fl, const char *path)
{
	if (fl->count == fl->cap) {
		size_t ncap = fl->cap ? fl->cap * 2 : 256;
		char **nf = realloc(fl->files, ncap * sizeof(char *));
		if (!nf)
			die_msg("out of memory");
		fl->files = nf;
		fl->cap = ncap;
	}
	char *dup = strdup(path);
	if (!dup)
		die_msg("out of memory");
	fl->files[fl->count++] = dup;
}

static void
file_list_free(file_list_t *fl)
{
	for (size_t i = 0; i < fl->count; ++i)
		free(fl->files[i]);
	free(fl->files);
	fl->files = NULL;
	fl->count = 0;
	fl->cap = 0;
}

static void
read_fofn_list(file_list_t *fl, const char *list_path)
{
	FILE *fp = fopen(list_path, "rb");
	if (!fp)
		die_errno("cannot open list file", list_path);

	char *line = NULL;
	size_t cap = 0;
	ssize_t nread;
	while ((nread = getline(&line, &cap, fp)) != -1) {
		while (nread > 0 && (line[nread - 1] == '\n'
				|| line[nread - 1] == '\r'))
			line[--nread] = '\0';
		// Skip empty lines (and pure whitespace lines if empty after trim)
		size_t start = 0;
		while (start < (size_t)nread && (line[start] == ' '
				|| line[start] == '\t'))
			++start;
		if (start == (size_t)nread)
			continue;
		file_list_push(fl, line);
	}
	free(line);
	if (ferror(fp))
		die_errno("error reading list file", list_path);
	fclose(fp);
}

static bool
has_gz_suffix(const char *path)
{
	size_t len = strlen(path);
	if (len < 3)
		return false;
	const char *ext = path + len - 3;
	return ext[0] == '.'
		&& (ext[1] == 'g' || ext[1] == 'G')
		&& (ext[2] == 'z' || ext[2] == 'Z');
}

static void
build_member_name(const char *input_path, const char *dir_prefix,
		bool strip_gz, char *out_name, size_t out_cap)
{
	const char *slash = strrchr(input_path, '/');
#ifdef _WIN32
	const char *bslash = strrchr(input_path, '\\');
	if (bslash && (!slash || bslash > slash))
		slash = bslash;
#endif
	const char *base = slash ? slash + 1 : input_path;
	size_t base_len = strlen(base);
	if (strip_gz && has_gz_suffix(base))
		base_len -= 3;

	if (dir_prefix && dir_prefix[0] != '\0') {
		size_t dlen = strlen(dir_prefix);
		if (dlen + 1 + base_len + 1 > out_cap)
			die_msg("tar member path too long");
		memcpy(out_name, dir_prefix, dlen);
		out_name[dlen] = '/';
		memcpy(out_name + dlen + 1, base, base_len);
		out_name[dlen + 1 + base_len] = '\0';
	} else {
		if (base_len + 1 > out_cap)
			die_msg("tar member path too long");
		memcpy(out_name, base, base_len);
		out_name[base_len] = '\0';
	}
}

static void
format_octal(char *dst, size_t width, uint64_t val)
{
	// Writes (width - 1) octal digits + NUL terminator.
	char tmp[32];
	snprintf(tmp, sizeof(tmp), "%0*llo", (int)(width - 1),
			(unsigned long long)val);
	memcpy(dst, tmp, width);
}

static void
write_ustar_header_raw(uint8_t hdr[512], const char *name,
		const char *prefix, size_t prefix_len,
		uint64_t size, char typeflag)
{
	memset(hdr, 0, 512);

	size_t name_len = strlen(name);
	if (name_len > 100 || prefix_len > 155)
		die_msg("internal ustar name overflow");

	memcpy(hdr + 0, name, name_len);
	format_octal((char *)(hdr + 100), 8, 0644);
	format_octal((char *)(hdr + 108), 8, 0);
	format_octal((char *)(hdr + 116), 8, 0);
	format_octal((char *)(hdr + 124), 12, size);
	format_octal((char *)(hdr + 136), 12, 0);
	memset(hdr + 148, ' ', 8);
	hdr[156] = (uint8_t)typeflag;
	memcpy(hdr + 257, "ustar\0", 6);
	memcpy(hdr + 263, "00", 2);
	if (prefix_len > 0)
		memcpy(hdr + 345, prefix, prefix_len);

	uint32_t chksum = 0;
	for (size_t i = 0; i < 512; ++i)
		chksum += hdr[i];

	char chk_str[8];
	snprintf(chk_str, sizeof(chk_str), "%06o", chksum);
	memcpy(hdr + 148, chk_str, 6);
	hdr[154] = '\0';
	hdr[155] = ' ';
}

static void
prepare_ustar_header_slot(byte_buf_t *tar_buf, const char *member_path,
		size_t *main_hdr_off_out, size_t *split_slash_out,
		bool *use_pax_out)
{
	size_t len = strlen(member_path);
	*split_slash_out = 0;
	*use_pax_out = false;

	if (len <= 100) {
		*main_hdr_off_out = tar_buf->len;
		buf_reserve(tar_buf, tar_buf->len + 512);
		tar_buf->len += 512;
		return;
	}

	// Standard POSIX ustar prefix/name split at '/' (prefix <= 155, name <= 100)
	if (len <= 256) {
		for (size_t i = len > 155 ? 155 : len - 1; i > 0; --i) {
			if (member_path[i] == '/') {
				size_t name_len = len - i - 1;
				if (name_len >= 1 && name_len <= 100) {
					*split_slash_out = i;
					*main_hdr_off_out = tar_buf->len;
					buf_reserve(tar_buf, tar_buf->len + 512);
					tar_buf->len += 512;
					return;
				}
			}
		}
	}

	// Fallback to PAX extended header only if path exceeds standard ustar limits
	*use_pax_out = true;
	uint8_t hdr[512];
	char pax_rec[4096];
	size_t body_len = strlen(" path=\n") + len;
	size_t total_len = body_len + 1;
	for (int iter = 0; iter < 4; ++iter) {
		char num_buf[32];
		int nd = snprintf(num_buf, sizeof(num_buf), "%zu", total_len);
		total_len = (size_t)nd + body_len;
	}
	int pax_bytes = snprintf(pax_rec, sizeof(pax_rec),
			"%zu path=%s\n", total_len, member_path);
	if (pax_bytes <= 0 || (size_t)pax_bytes >= sizeof(pax_rec))
		die_msg("PAX path header overflow");

	write_ustar_header_raw(hdr, "PaxHeader/entry", NULL, 0,
			(uint64_t)pax_bytes, 'x');
	buf_append(tar_buf, hdr, 512);
	buf_append(tar_buf, pax_rec, (size_t)pax_bytes);
	size_t rem = (size_t)pax_bytes & 511u;
	if (rem) {
		uint8_t pad[512] = {0};
		buf_append(tar_buf, pad, 512 - rem);
	}

	*main_hdr_off_out = tar_buf->len;
	buf_reserve(tar_buf, tar_buf->len + 512);
	tar_buf->len += 512;
}

static void
finalize_ustar_header_slot(uint8_t *hdr_dst, const char *member_path,
		size_t split_slash, bool use_pax, uint64_t size)
{
	if (use_pax) {
		size_t len = strlen(member_path);
		const char *trunc_name = member_path + (len - 100);
		write_ustar_header_raw(hdr_dst, trunc_name, NULL, 0, size, '0');
	} else if (split_slash > 0) {
		write_ustar_header_raw(hdr_dst, member_path + split_slash + 1,
				member_path, split_slash, size, '0');
	} else {
		write_ustar_header_raw(hdr_dst, member_path, NULL, 0, size, '0');
	}
}

// Read raw file (plain or .gz) into raw_buf using a single sequential pass
// and in-memory zlib inflate (supporting multi-member .gz / bgzip streams).
static bool
read_raw_genome_file(const char *path, byte_buf_t *io_scratch, byte_buf_t *raw_buf)
{
	raw_buf->len = 0;
	bool is_gz_name = has_gz_suffix(path);

	int fd = open(path, O_RDONLY);
	if (fd < 0)
		die_errno("cannot open genome file", path);

	struct stat st;
	if (fstat(fd, &st) != 0) {
		close(fd);
		die_errno("cannot stat genome file", path);
	}

	size_t fsize = st.st_size > 0 ? (size_t)st.st_size : 0;
	byte_buf_t *read_dst = is_gz_name ? io_scratch : raw_buf;
	read_dst->len = 0;
	buf_reserve(read_dst, fsize + 64);

	size_t total = 0;
	while (true) {
		if (total == read_dst->cap)
			buf_reserve(read_dst, read_dst->cap + (1u << 20));
		ssize_t n = read(fd, read_dst->data + total,
				read_dst->cap - total);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			close(fd);
			die_errno("read failed", path);
		}
		if (n == 0)
			break;
		total += (size_t)n;
	}
	close(fd);
	read_dst->len = total;

	bool has_gz_magic = (total >= 2
			&& read_dst->data[0] == 0x1F
			&& read_dst->data[1] == 0x8B);

	if (!has_gz_magic) {
		if (read_dst != raw_buf && total > 0)
			buf_append(raw_buf, read_dst->data, total);
		return is_gz_name;
	}

	// If input did not have a .gz extension yet starts with gzip magic,
	// swap or copy compressed bytes into io_scratch before inflating.
	if (read_dst == raw_buf) {
		io_scratch->len = 0;
		buf_append(io_scratch, raw_buf->data, total);
		raw_buf->len = 0;
	}

	size_t est = total * 4 + 65536;
	if (est < (256u << 10))
		est = 256u << 10;
	buf_reserve(raw_buf, est);

	z_stream zs;
	memset(&zs, 0, sizeof(zs));
	zs.next_in = io_scratch->data;
	zs.avail_in = 0;
	if (inflateInit2(&zs, 15 + 32) != Z_OK)
		die_msg("zlib inflateInit2 failed");

	size_t in_pos = 0;
	while (true) {
		if (zs.avail_in == 0 && in_pos < total) {
			size_t rem_in = total - in_pos;
			unsigned int chunk_in = rem_in > (1u << 28)
					? (1u << 28) : (unsigned int)rem_in;
			zs.next_in = io_scratch->data + in_pos;
			zs.avail_in = chunk_in;
			in_pos += chunk_in;
		}
		if (raw_buf->cap - raw_buf->len < 65536)
			buf_reserve(raw_buf, raw_buf->cap + (2u << 20));

		size_t space = raw_buf->cap - raw_buf->len;
		unsigned int chunk_out = space > (1u << 28)
				? (1u << 28) : (unsigned int)space;
		zs.next_out = raw_buf->data + raw_buf->len;
		zs.avail_out = chunk_out;

		int zret = inflate(&zs, Z_NO_FLUSH);
		raw_buf->len += (size_t)(chunk_out - zs.avail_out);

		if (zret == Z_STREAM_END) {
			if (zs.avail_in == 0 && in_pos == total)
				break;
			if (inflateReset(&zs) != Z_OK) {
				inflateEnd(&zs);
				die_msg("zlib inflateReset failed on multi-member .gz");
			}
			continue;
		}
		if (zret != Z_OK) {
			inflateEnd(&zs);
			fprintf(stderr, "bxz: error: corrupt gzip stream in '%s' (zlib %d)\n",
					path, zret);
			exit(EXIT_FAILURE);
		}
	}

	inflateEnd(&zs);
	return is_gz_name;
}

static inline size_t
copy_upper_seq_scalar(uint8_t *dst, const uint8_t *src, size_t len)
{
	size_t out = 0;
	for (size_t k = 0; k < len; ++k) {
		uint8_t c = src[k];
		if (GXZ_UNLIKELY(c == '\r' || c == ' ' || c == '\t'))
			continue;
		if ((unsigned)(c - 'a') <= 25u)
			c = (uint8_t)(c - 32u);
		dst[out++] = c;
	}
	return out;
}

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2")))
static size_t
copy_upper_seq_avx2(uint8_t *dst, const uint8_t *src, size_t len)
{
	const __m256i v_shift = _mm256_set1_epi8(31);    // 'a'(97) + 31 = 128 (-128 signed)
	const __m256i v_bound = _mm256_set1_epi8(-102);  // 'z'(122) + 31 = 153 (-103 signed < -102)
	const __m256i v_case  = _mm256_set1_epi8(0x20);
	const __m256i v_cr    = _mm256_set1_epi8('\r');
	const __m256i v_sp    = _mm256_set1_epi8(' ');
	const __m256i v_tab   = _mm256_set1_epi8('\t');

	size_t out = 0;
	size_t k = 0;
	while (k + 32 <= len) {
		__m256i v = _mm256_loadu_si256((const __m256i *)(src + k));
		__m256i ws = _mm256_or_si256(
				_mm256_cmpeq_epi8(v, v_cr),
				_mm256_or_si256(_mm256_cmpeq_epi8(v, v_sp),
						_mm256_cmpeq_epi8(v, v_tab)));
		if (GXZ_UNLIKELY(!_mm256_testz_si256(ws, ws))) {
			out += copy_upper_seq_scalar(dst + out, src + k, 32);
			k += 32;
			continue;
		}
		__m256i is_lower = _mm256_cmpgt_epi8(v_bound, _mm256_add_epi8(v, v_shift));
		__m256i v_up = _mm256_sub_epi8(v, _mm256_and_si256(is_lower, v_case));
		_mm256_storeu_si256((__m256i *)(dst + out), v_up);
		out += 32;
		k += 32;
	}
	if (k < len)
		out += copy_upper_seq_scalar(dst + out, src + k, len - k);
	return out;
}
#endif

#if defined(__SSE2__)
static size_t
copy_upper_seq_sse2(uint8_t *dst, const uint8_t *src, size_t len)
{
	const __m128i v_shift = _mm_set1_epi8(31);
	const __m128i v_bound = _mm_set1_epi8(-102);
	const __m128i v_case  = _mm_set1_epi8(0x20);
	const __m128i v_cr    = _mm_set1_epi8('\r');
	const __m128i v_sp    = _mm_set1_epi8(' ');
	const __m128i v_tab   = _mm_set1_epi8('\t');

	size_t out = 0;
	size_t k = 0;
	while (k + 16 <= len) {
		__m128i v = _mm_loadu_si128((const __m128i *)(src + k));
		__m128i ws = _mm_or_si128(
				_mm_cmpeq_epi8(v, v_cr),
				_mm_or_si128(_mm_cmpeq_epi8(v, v_sp),
						_mm_cmpeq_epi8(v, v_tab)));
		if (GXZ_UNLIKELY(_mm_movemask_epi8(ws) != 0)) {
			out += copy_upper_seq_scalar(dst + out, src + k, 16);
			k += 16;
			continue;
		}
		__m128i is_lower = _mm_cmpgt_epi8(v_bound, _mm_add_epi8(v, v_shift));
		__m128i v_up = _mm_sub_epi8(v, _mm_and_si128(is_lower, v_case));
		_mm_storeu_si128((__m128i *)(dst + out), v_up);
		out += 16;
		k += 16;
	}
	if (k < len)
		out += copy_upper_seq_scalar(dst + out, src + k, len - k);
	return out;
}
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
static size_t
copy_upper_seq_neon(uint8_t *dst, const uint8_t *src, size_t len)
{
	const uint8x16_t v_a    = vdupq_n_u8('a');
	const uint8x16_t v_span = vdupq_n_u8(25);
	const uint8x16_t v_case = vdupq_n_u8(0x20);
	const uint8x16_t v_cr   = vdupq_n_u8('\r');
	const uint8x16_t v_sp   = vdupq_n_u8(' ');
	const uint8x16_t v_tab  = vdupq_n_u8('\t');

	size_t out = 0;
	size_t k = 0;
	while (k + 64 <= len) {
		const uint8x16_t v0 = vld1q_u8(src + k);
		const uint8x16_t v1 = vld1q_u8(src + k + 16);
		const uint8x16_t v2 = vld1q_u8(src + k + 32);
		const uint8x16_t v3 = vld1q_u8(src + k + 48);

		const uint8x16_t ws0 = vorrq_u8(vceqq_u8(v0, v_cr),
				vorrq_u8(vceqq_u8(v0, v_sp), vceqq_u8(v0, v_tab)));
		const uint8x16_t ws1 = vorrq_u8(vceqq_u8(v1, v_cr),
				vorrq_u8(vceqq_u8(v1, v_sp), vceqq_u8(v1, v_tab)));
		const uint8x16_t ws2 = vorrq_u8(vceqq_u8(v2, v_cr),
				vorrq_u8(vceqq_u8(v2, v_sp), vceqq_u8(v2, v_tab)));
		const uint8x16_t ws3 = vorrq_u8(vceqq_u8(v3, v_cr),
				vorrq_u8(vceqq_u8(v3, v_sp), vceqq_u8(v3, v_tab)));
		const uint8x16_t ws = vorrq_u8(vorrq_u8(ws0, ws1), vorrq_u8(ws2, ws3));

		if (GXZ_UNLIKELY(vmaxvq_u32(vreinterpretq_u32_u8(ws)) != 0)) {
			out += copy_upper_seq_scalar(dst + out, src + k, 64);
			k += 64;
			continue;
		}

		vst1q_u8(dst + out,      vsubq_u8(v0, vandq_u8(vcleq_u8(vsubq_u8(v0, v_a), v_span), v_case)));
		vst1q_u8(dst + out + 16, vsubq_u8(v1, vandq_u8(vcleq_u8(vsubq_u8(v1, v_a), v_span), v_case)));
		vst1q_u8(dst + out + 32, vsubq_u8(v2, vandq_u8(vcleq_u8(vsubq_u8(v2, v_a), v_span), v_case)));
		vst1q_u8(dst + out + 48, vsubq_u8(v3, vandq_u8(vcleq_u8(vsubq_u8(v3, v_a), v_span), v_case)));
		out += 64;
		k += 64;
	}
	while (k + 16 <= len) {
		const uint8x16_t v = vld1q_u8(src + k);
		const uint8x16_t ws = vorrq_u8(vceqq_u8(v, v_cr),
				vorrq_u8(vceqq_u8(v, v_sp), vceqq_u8(v, v_tab)));
		if (GXZ_UNLIKELY(vmaxvq_u32(vreinterpretq_u32_u8(ws)) != 0)) {
			out += copy_upper_seq_scalar(dst + out, src + k, 16);
			k += 16;
			continue;
		}
		const uint8x16_t is_lower = vcleq_u8(vsubq_u8(v, v_a), v_span);
		vst1q_u8(dst + out, vsubq_u8(v, vandq_u8(is_lower, v_case)));
		out += 16;
		k += 16;
	}
	if (k < len)
		out += copy_upper_seq_scalar(dst + out, src + k, len - k);
	return out;
}
#endif

static inline size_t
copy_upper_seq_simd(uint8_t *dst, const uint8_t *src, size_t len)
{
#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
	if (g_has_avx2)
		return copy_upper_seq_avx2(dst, src, len);
#endif
#if defined(__SSE2__)
	return copy_upper_seq_sse2(dst, src, len);
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
	return copy_upper_seq_neon(dst, src, len);
#else
	return copy_upper_seq_scalar(dst, src, len);
#endif
}

// Normalize raw FASTA bytes directly into out_buf starting at out_buf->len:
//   - Verbatim '>' header lines (exact case preserved, strip trailing '\r')
//   - Single-line uppercased sequence lines (strip '\r', '\n', ' ', '\t';
//     uppercase 'a'..'z' -> 'A'..'Z'; preserve all non-whitespace IUPAC/ASCII)
// Returns the exact number of normalized payload bytes appended.
static size_t
normalize_fasta_append(const uint8_t *src, size_t src_len, byte_buf_t *out_buf)
{
	const size_t start_off = out_buf->len;
	if (src_len == 0)
		return 0;

	buf_reserve(out_buf, start_off + src_len + 512 + 64);
	uint8_t *dst = out_buf->data;
	size_t out = start_off;
	size_t i = 0;

	// Skip any leading blank lines before the first FASTA record
	while (i < src_len && (src[i] == '\n' || src[i] == '\r'
			|| src[i] == ' ' || src[i] == '\t'))
		++i;

	bool in_record = false;
	bool at_line_start = true;

	while (i < src_len) {
		if (at_line_start) {
			// Skip blank lines
			while (i < src_len && (src[i] == '\r' || src[i] == '\n'))
				++i;
			if (i >= src_len)
				break;

			if (src[i] == '>') {
				const uint8_t *nl = memchr(src + i, '\n', src_len - i);
				size_t line_end = nl ? (size_t)(nl - src) : src_len;
				size_t hdr_end = line_end;
				if (hdr_end > i && src[hdr_end - 1] == '\r')
					--hdr_end;
				size_t hdr_len = hdr_end - i;

				if (GXZ_UNLIKELY(out + hdr_len + 4 > out_buf->cap)) {
					out_buf->len = out;
					buf_reserve(out_buf, out + hdr_len + 4096);
					dst = out_buf->data;
				}
				if (in_record)
					dst[out++] = '\n';

				memcpy(dst + out, src + i, hdr_len);
				out += hdr_len;
				dst[out++] = '\n';

				in_record = true;
				i = nl ? line_end + 1 : src_len;
				at_line_start = true;
				continue;
			}

			// Sequence line without a preceding '>' (degenerate headerless input)
			if (!in_record)
				in_record = true;
			at_line_start = false;
		}

		// Process sequence line up to '\n' or EOF via SIMD uppercasing
		const uint8_t *nl = memchr(src + i, '\n', src_len - i);
		size_t line_end = nl ? (size_t)(nl - src) : src_len;
		size_t seg_len = line_end - i;

		if (GXZ_UNLIKELY(out + seg_len + 4 > out_buf->cap)) {
			out_buf->len = out;
			buf_reserve(out_buf, out + seg_len + 4096);
			dst = out_buf->data;
		}

		// Strip common trailing '\r' on CRLF lines before invoking SIMD fast path
		size_t clean_len = seg_len;
		if (clean_len > 0 && src[i + clean_len - 1] == '\r')
			--clean_len;

		out += copy_upper_seq_simd(dst + out, src + i, clean_len);

		if (nl) {
			i = line_end + 1;
			at_line_start = true;
		} else {
			i = src_len;
		}
	}

	if (in_record) {
		if (GXZ_UNLIKELY(out + 1 > out_buf->cap)) {
			out_buf->len = out;
			buf_reserve(out_buf, out + 16);
			dst = out_buf->data;
		}
		dst[out++] = '\n';
	}

	out_buf->len = out;
	return out - start_off;
}

static void
append_genome_ustar_member(const char *path, const char *dir_prefix,
		byte_buf_t *io_scratch, byte_buf_t *raw_scratch,
		byte_buf_t *tar_out)
{
	bool strip_gz = read_raw_genome_file(path, io_scratch, raw_scratch);

	char member_name[2048];
	build_member_name(path, dir_prefix, strip_gz || has_gz_suffix(path),
			member_name, sizeof(member_name));

	size_t main_hdr_off = 0;
	size_t split_slash = 0;
	bool use_pax = false;
	prepare_ustar_header_slot(tar_out, member_name,
			&main_hdr_off, &split_slash, &use_pax);

	size_t payload_len = normalize_fasta_append(
			raw_scratch->data, raw_scratch->len, tar_out);

	finalize_ustar_header_slot(tar_out->data + main_hdr_off, member_name,
			split_slash, use_pax, (uint64_t)payload_len);

	size_t rem = payload_len & 511u;
	if (rem) {
		size_t pad_bytes = 512 - rem;
		buf_reserve(tar_out, tar_out->len + pad_bytes);
		memset(tar_out->data + tar_out->len, 0, pad_bytes);
		tar_out->len += pad_bytes;
	}
}

static void
write_all_fd(int fd, const uint8_t *buf, size_t len)
{
	size_t off = 0;
	while (off < len) {
		ssize_t n = write(fd, buf + off, len - off);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			die_errno("write failed", "output");
		}
		off += (size_t)n;
	}
}

static void
init_lzma_options(lzma_options_lzma *opt, uint32_t preset,
		gxz_domain_preset domain_preset)
{
	if (lzma_lzma_preset(opt, preset))
		die_msg("unsupported LZMA2 preset");

	const uint32_t level = preset & LZMA_PRESET_LEVEL_MASK;
	if (domain_preset == DOMAIN_PRESET_FAST) {
		opt->dict_size = UINT32_C(64) << 20;
		opt->mf = LZMA_MF_GXZ_FAST;
		opt->mode = LZMA_MODE_NORMAL;
		opt->nice_len = 32;
		opt->reserved_int4 = LZMA_GXZ_MAGIC_TAG | LZMA_GXZ_MODE_FAST;
	} else if (domain_preset == DOMAIN_PRESET_SMALL) {
		opt->dict_size = UINT32_C(64) << 20;
		opt->mf = LZMA_MF_GXZ_SMALL;
		opt->mode = LZMA_MODE_NORMAL;
		opt->nice_len = 96;
		opt->reserved_int4 = LZMA_GXZ_MAGIC_TAG | LZMA_GXZ_MODE_SMALL;
	} else if (level >= 4) {
		opt->mf = LZMA_MF_GXZ_SMALL;
		opt->nice_len = 96;
		opt->reserved_int4 = LZMA_GXZ_MAGIC_TAG | LZMA_GXZ_MODE_DEFAULT;
	}
}

// ============================================================================
// Single-threaded (-T1) streaming encoder: zero threading or locking overhead
// ============================================================================
static void
run_single_threaded(const file_list_t *fl, const gxz_config_t *cfg, int out_fd)
{
	lzma_options_lzma opt_lzma;
	init_lzma_options(&opt_lzma, cfg->preset, cfg->domain_preset);

	const lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_lzma },
		{ .id = LZMA_VLI_UNKNOWN,  .options = NULL },
	};

	lzma_stream strm = LZMA_STREAM_INIT;
	if (lzma_stream_encoder(&strm, filters, LZMA_CHECK_CRC64) != LZMA_OK)
		die_msg("lzma_stream_encoder initialization failed");

	const size_t out_chunk_size = 1u << 20;
	uint8_t *out_chunk = malloc(out_chunk_size);
	if (!out_chunk)
		die_msg("out of memory");

	byte_buf_t raw_buf, norm_buf, member_buf;
	buf_init(&raw_buf);
	buf_init(&norm_buf);
	buf_init(&member_buf);

	for (size_t g = 0; g < fl->count; ++g) {
		member_buf.len = 0;
		append_genome_ustar_member(fl->files[g], cfg->dir_prefix,
				&raw_buf, &norm_buf, &member_buf);

		strm.next_in = member_buf.data;
		strm.avail_in = member_buf.len;
		while (strm.avail_in > 0) {
			strm.next_out = out_chunk;
			strm.avail_out = out_chunk_size;
			lzma_ret ret = lzma_code(&strm, LZMA_RUN);
			if (ret != LZMA_OK)
				die_msg("lzma_code(LZMA_RUN) failed");
			size_t have = out_chunk_size - strm.avail_out;
			if (have > 0)
				write_all_fd(out_fd, out_chunk, have);
		}
	}

	// Standard 1024-byte tar end-of-archive trailer + LZMA_FINISH
	uint8_t trailer[1024] = {0};
	strm.next_in = trailer;
	strm.avail_in = sizeof(trailer);
	while (true) {
		strm.next_out = out_chunk;
		strm.avail_out = out_chunk_size;
		lzma_ret ret = lzma_code(&strm, LZMA_FINISH);
		size_t have = out_chunk_size - strm.avail_out;
		if (have > 0)
			write_all_fd(out_fd, out_chunk, have);
		if (ret == LZMA_STREAM_END)
			break;
		if (ret != LZMA_OK)
			die_msg("lzma_code(LZMA_FINISH) failed");
	}

	lzma_end(&strm);
	buf_free(&member_buf);
	buf_free(&norm_buf);
	buf_free(&raw_buf);
	free(out_chunk);
}

// ============================================================================
// Mode A (-T<N>, --mt-mode=stream): Single-block (Blocks: 1) continuous
// 64 MiB sliding-dictionary parallel LZMA2 encoder using 0xA0-0xBF chunks.
// ============================================================================
typedef struct {
	const uint8_t *batch_data;
	size_t dict_offset;
	size_t slice_offset;
	size_t slice_len;
	uint32_t preset;
	gxz_domain_preset domain_preset;
	bool is_first_global_slice;
	uint8_t *comp_data;
	size_t comp_len;
} stream_slice_task_t;

static void *
encode_stream_slice_worker(void *arg)
{
	stream_slice_task_t *task = (stream_slice_task_t *)arg;

	lzma_options_lzma opt_lzma;
	init_lzma_options(&opt_lzma, task->preset, task->domain_preset);

	if (!task->is_first_global_slice && task->slice_offset > task->dict_offset) {
		opt_lzma.preset_dict = task->batch_data + task->dict_offset;
		opt_lzma.preset_dict_size = (uint32_t)(task->slice_offset - task->dict_offset);
	} else {
		opt_lzma.preset_dict = NULL;
		opt_lzma.preset_dict_size = 0;
	}

	const lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_lzma },
		{ .id = LZMA_VLI_UNKNOWN,  .options = NULL },
	};

	size_t out_cap = lzma_block_buffer_bound(task->slice_len) + 64;
	uint8_t *out_buf = malloc(out_cap);
	if (!out_buf)
		die_msg("out of memory in slice worker");

	lzma_stream strm = LZMA_STREAM_INIT;
	if (lzma_raw_encoder(&strm, filters) != LZMA_OK)
		die_msg("lzma_raw_encoder failed in slice worker");

	strm.next_in = task->batch_data + task->slice_offset;
	strm.avail_in = task->slice_len;
	strm.next_out = out_buf;
	strm.avail_out = out_cap;

	while (true) {
		lzma_ret ret = lzma_code(&strm, LZMA_FINISH);
		if (ret == LZMA_STREAM_END)
			break;
		if (ret != LZMA_OK)
			die_msg("lzma_code failed in slice worker");
		if (strm.avail_out == 0)
			die_msg("unexpected output overflow in slice worker");
	}

	task->comp_len = out_cap - strm.avail_out;
	task->comp_data = out_buf;
	lzma_end(&strm);
	return NULL;
}

static bool
slice_has_compressed_lzma_chunk(const uint8_t *buf, size_t len_no_eopm)
{
	size_t pos = 0;
	while (pos < len_no_eopm) {
		uint8_t ctrl = buf[pos];
		if (ctrl == 0x00)
			break;
		if (ctrl >= 0x80)
			return true;
		if (ctrl == 0x01 || ctrl == 0x02) {
			if (pos + 3 > len_no_eopm)
				break;
			size_t ulen = (((size_t)buf[pos + 1] << 8) | buf[pos + 2]) + 1u;
			pos += 3 + ulen;
		} else {
			break;
		}
	}
	return false;
}

static uint64_t
estimate_total_input_bytes(const file_list_t *fl)
{
	uint64_t total = 1024;
	for (size_t i = 0; i < fl->count; ++i) {
		struct stat st;
		if (stat(fl->files[i], &st) == 0 && st.st_size > 0) {
			uint64_t sz = (uint64_t)st.st_size;
			if (has_gz_suffix(fl->files[i]))
				sz *= 4;
			total += 512 + ((sz + 511u) & ~UINT64_C(511));
		}
	}
	return total;
}

static void
run_mt_stream(const file_list_t *fl, const gxz_config_t *cfg, int out_fd)
{
	const uint32_t nthreads = cfg->threads;
	lzma_options_lzma opt_hdr;
	init_lzma_options(&opt_hdr, cfg->preset, cfg->domain_preset);
	const size_t dict_size = opt_hdr.dict_size;

	lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_hdr },
		{ .id = LZMA_VLI_UNKNOWN,  .options = NULL },
	};

	// 1. Write .xz Stream Header (12 bytes)
	lzma_stream_flags stream_flags = {
		.version = 0,
		.check = LZMA_CHECK_CRC64,
	};
	uint8_t stream_hdr[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_header_encode(&stream_flags, stream_hdr) != LZMA_OK)
		die_msg("lzma_stream_header_encode failed");
	write_all_fd(out_fd, stream_hdr, sizeof(stream_hdr));

	// 2. Write single .xz Block Header
	lzma_block block_opt;
	memset(&block_opt, 0, sizeof(block_opt));
	block_opt.version = 0;
	block_opt.check = LZMA_CHECK_CRC64;
	block_opt.compressed_size = LZMA_VLI_UNKNOWN;
	block_opt.uncompressed_size = LZMA_VLI_UNKNOWN;
	block_opt.filters = filters;
	if (lzma_block_header_size(&block_opt) != LZMA_OK)
		die_msg("lzma_block_header_size failed");

	uint8_t block_hdr[LZMA_BLOCK_HEADER_SIZE_MAX];
	if (lzma_block_header_encode(&block_opt, block_hdr) != LZMA_OK)
		die_msg("lzma_block_header_encode failed");
	write_all_fd(out_fd, block_hdr, block_opt.header_size);

	// Determine target slice size (aligned to 512B boundaries)
	uint64_t est_total = estimate_total_input_bytes(fl);
	size_t target_slice = 16u << 20; // 16 MiB default slice
	if (est_total / nthreads < target_slice) {
		size_t s = (size_t)(est_total / nthreads);
		s = (s + 511u) & ~(size_t)511u;
		if (s < (512u << 10))
			s = 512u << 10;
		target_slice = s;
	}

	byte_buf_t history_buf, batch_buf, raw_buf, norm_buf, pending_buf;
	buf_init(&history_buf);
	buf_init(&batch_buf);
	buf_init(&raw_buf);
	buf_init(&norm_buf);
	buf_init(&pending_buf);

	size_t next_genome = 0;
	bool trailer_appended = false;
	bool is_first_global_slice = true;
	bool have_props_emitted = false;

	uint64_t crc64_val = 0;
	uint64_t total_uncomp_bytes = 0;
	uint64_t total_lzma2_bytes = 0;

	stream_slice_task_t *tasks = calloc(nthreads, sizeof(*tasks));
	pthread_t *tids = calloc(nthreads, sizeof(*tids));
	if (!tasks || !tids)
		die_msg("out of memory");

	size_t pending_off = 0;

	while (!trailer_appended || pending_off < pending_buf.len) {
		batch_buf.len = 0;
		if (history_buf.len > 0)
			buf_append(&batch_buf, history_buf.data, history_buf.len);
		const size_t hist_len = batch_buf.len;

		uint32_t num_slices = 0;
		for (uint32_t s = 0; s < nthreads; ++s) {
			size_t slice_start = batch_buf.len;
			size_t slice_bytes = 0;

			// Drain any leftover bytes from a huge single genome first
			if (pending_off < pending_buf.len) {
				size_t rem_pending = pending_buf.len - pending_off;
				size_t take = rem_pending;
				if (fl->count < nthreads && take > target_slice)
					take = target_slice & ~(size_t)511u;
				buf_append(&batch_buf, pending_buf.data + pending_off, take);
				pending_off += take;
				slice_bytes += take;
				if (pending_off == pending_buf.len) {
					pending_off = 0;
					pending_buf.len = 0;
				}
			}

			while (slice_bytes < target_slice && next_genome < fl->count) {
				pending_buf.len = 0;
				pending_off = 0;
				append_genome_ustar_member(fl->files[next_genome++],
						cfg->dir_prefix, &raw_buf, &norm_buf,
						&pending_buf);

				if (fl->count < nthreads && pending_buf.len > target_slice * 2) {
					size_t need = target_slice - slice_bytes;
					need = (need + 511u) & ~(size_t)511u;
					if (need > pending_buf.len)
						need = pending_buf.len;
					buf_append(&batch_buf, pending_buf.data, need);
					pending_off = need;
					slice_bytes += need;
					break;
				} else {
					buf_append(&batch_buf, pending_buf.data, pending_buf.len);
					slice_bytes += pending_buf.len;
					pending_buf.len = 0;
				}
			}

			if (next_genome == fl->count && pending_off == pending_buf.len
					&& !trailer_appended) {
				uint8_t trailer[1024] = {0};
				buf_append(&batch_buf, trailer, sizeof(trailer));
				slice_bytes += sizeof(trailer);
				trailer_appended = true;
			}

			if (slice_bytes == 0)
				break;

			size_t d_off = slice_start > dict_size ? slice_start - dict_size : 0;
			tasks[num_slices].batch_data = NULL;
			tasks[num_slices].dict_offset = d_off;
			tasks[num_slices].slice_offset = slice_start;
			tasks[num_slices].slice_len = slice_bytes;
			tasks[num_slices].preset = cfg->preset;
			tasks[num_slices].domain_preset = cfg->domain_preset;
			tasks[num_slices].is_first_global_slice = is_first_global_slice;
			tasks[num_slices].comp_data = NULL;
			tasks[num_slices].comp_len = 0;

			is_first_global_slice = false;
			++num_slices;

			if (trailer_appended && pending_off == pending_buf.len)
				break;
		}

		if (num_slices == 0)
			break;

		for (uint32_t s = 0; s < num_slices; ++s)
			tasks[s].batch_data = batch_buf.data;

		// Update CRC64 over all new uncompressed bytes in this batch
		const size_t batch_new_bytes = batch_buf.len - hist_len;
		crc64_val = lzma_crc64(batch_buf.data + hist_len,
				batch_new_bytes, crc64_val);
		total_uncomp_bytes += batch_new_bytes;

		// Run (num_slices - 1) workers + current thread (strictly <= nthreads active)
		for (uint32_t s = 1; s < num_slices; ++s) {
			if (pthread_create(&tids[s], NULL,
					encode_stream_slice_worker, &tasks[s]) != 0)
				die_msg("pthread_create failed");
		}
		encode_stream_slice_worker(&tasks[0]);
		for (uint32_t s = 1; s < num_slices; ++s)
			pthread_join(tids[s], NULL);

		const bool is_final_batch = trailer_appended
				&& pending_off == pending_buf.len;

		// Emit concatenated LZMA2 chunks for this batch
		for (uint32_t s = 0; s < num_slices; ++s) {
			uint8_t *cbuf = tasks[s].comp_data;
			size_t clen = tasks[s].comp_len;
			if (clen == 0 || cbuf[clen - 1] != 0x00)
				die_msg("invalid LZMA2 slice termination");

			const bool is_last_global_slice = is_final_batch
					&& (s + 1 == num_slices);
			size_t body_len = clen - 1; // exclude trailing 0x00 EOPM

			if (!tasks[s].is_first_global_slice && have_props_emitted
					&& body_len >= 6
					&& cbuf[0] >= 0xC0 && cbuf[0] <= 0xDF) {
				// Rewrite 6-byte [0xC0|hi5, u1, u0, c1, c0, props]
				// into 5-byte state-reset-only [0xA0|hi5, u1, u0, c1, c0]
				uint8_t hdr5[5];
				hdr5[0] = (uint8_t)((cbuf[0] & 0x1Fu) | 0xA0u);
				memcpy(hdr5 + 1, cbuf + 1, 4);
				write_all_fd(out_fd, hdr5, 5);
				size_t rest = (is_last_global_slice ? clen : body_len) - 6;
				if (rest > 0)
					write_all_fd(out_fd, cbuf + 6, rest);
				total_lzma2_bytes += 5 + rest;
			} else {
				if (!have_props_emitted
						&& slice_has_compressed_lzma_chunk(cbuf, body_len))
					have_props_emitted = true;
				size_t out_n = is_last_global_slice ? clen : body_len;
				write_all_fd(out_fd, cbuf, out_n);
				total_lzma2_bytes += out_n;
			}

			free(cbuf);
			tasks[s].comp_data = NULL;
		}

		// Save trailing 64 MiB history for next batch
		if (!is_final_batch) {
			size_t keep = batch_buf.len > dict_size ? dict_size : batch_buf.len;
			history_buf.len = 0;
			buf_append(&history_buf, batch_buf.data + (batch_buf.len - keep), keep);
		}
	}

	// 3. Write Block Padding (0..3 NUL bytes) + 8-byte little-endian CRC64
	size_t pad_len = (4u - (size_t)(total_lzma2_bytes & 3u)) & 3u;
	if (pad_len > 0) {
		uint8_t zpad[4] = {0};
		write_all_fd(out_fd, zpad, pad_len);
	}
	uint8_t crc_le[8];
	for (int b = 0; b < 8; ++b)
		crc_le[b] = (uint8_t)(crc64_val >> (8 * b));
	write_all_fd(out_fd, crc_le, 8);

	// 4. Write .xz Index (1 Block record -> Blocks: 1) + Stream Footer
	block_opt.compressed_size = total_lzma2_bytes;
	block_opt.uncompressed_size = total_uncomp_bytes;
	lzma_vli unpadded_size = lzma_block_unpadded_size(&block_opt);
	if (unpadded_size == 0)
		die_msg("lzma_block_unpadded_size failed");

	lzma_index *idx = lzma_index_init(NULL);
	if (!idx)
		die_msg("lzma_index_init failed");
	if (lzma_index_append(idx, NULL, unpadded_size, total_uncomp_bytes) != LZMA_OK)
		die_msg("lzma_index_append failed");

	size_t idx_size = (size_t)lzma_index_size(idx);
	uint8_t *idx_buf = malloc(idx_size + LZMA_STREAM_HEADER_SIZE);
	if (!idx_buf)
		die_msg("out of memory");
	size_t idx_pos = 0;
	if (lzma_index_buffer_encode(idx, idx_buf, &idx_pos, idx_size) != LZMA_OK
			|| idx_pos != idx_size)
		die_msg("lzma_index_buffer_encode failed");

	stream_flags.backward_size = idx_size;
	if (lzma_stream_footer_encode(&stream_flags, idx_buf + idx_size) != LZMA_OK)
		die_msg("lzma_stream_footer_encode failed");
	write_all_fd(out_fd, idx_buf, idx_size + LZMA_STREAM_HEADER_SIZE);

	free(idx_buf);
	lzma_index_end(idx, NULL);
	free(tids);
	free(tasks);
	buf_free(&pending_buf);
	buf_free(&norm_buf);
	buf_free(&raw_buf);
	buf_free(&batch_buf);
	buf_free(&history_buf);
}

typedef struct {
	char *member;
	size_t idx;
} member_entry_t;

static int
cmp_member_entries(const void *pa, const void *pb)
{
	const member_entry_t *a = (const member_entry_t *)pa;
	const member_entry_t *b = (const member_entry_t *)pb;
	int c = strcmp(a->member, b->member);
	if (c != 0)
		return c;
	return a->idx < b->idx ? -1 : (a->idx > b->idx ? 1 : 0);
}

static void
check_duplicate_member_paths(const file_list_t *fl, const char *dir_prefix)
{
	if (fl->count < 2)
		return;

	member_entry_t *arr = calloc(fl->count, sizeof(*arr));
	if (!arr)
		die_msg("out of memory");

	char buf[2048];
	for (size_t i = 0; i < fl->count; ++i) {
		build_member_name(fl->files[i], dir_prefix,
				has_gz_suffix(fl->files[i]), buf, sizeof(buf));
		arr[i].member = strdup(buf);
		if (!arr[i].member)
			die_msg("out of memory");
		arr[i].idx = i;
	}

	qsort(arr, fl->count, sizeof(*arr), cmp_member_entries);

	for (size_t i = 1; i < fl->count; ++i) {
		if (strcmp(arr[i - 1].member, arr[i].member) == 0) {
			fprintf(stderr,
				"bxz: error: duplicate archive member path '%s' from inputs '%s' and '%s'\n",
				arr[i - 1].member,
				fl->files[arr[i - 1].idx],
				fl->files[arr[i].idx]);
			exit(EXIT_FAILURE);
		}
	}

	for (size_t i = 0; i < fl->count; ++i)
		free(arr[i].member);
	free(arr);
}

static char *
strip_tar_xz_suffix(const char *out_path)
{
	size_t len = strlen(out_path);
	if (len >= 7) {
		const char *suf = out_path + len - 7;
		if (suf[0] == '.'
				&& (suf[1] == 't' || suf[1] == 'T')
				&& (suf[2] == 'a' || suf[2] == 'A')
				&& (suf[3] == 'r' || suf[3] == 'R')
				&& suf[4] == '.'
				&& (suf[5] == 'x' || suf[5] == 'X')
				&& (suf[6] == 'z' || suf[6] == 'Z')) {
			len -= 7;
		}
	}
	char *prefix = malloc(len + 1);
	if (!prefix)
		die_msg("out of memory");
	memcpy(prefix, out_path, len);
	prefix[len] = '\0';
	return prefix;
}

static void
format_batch_names(const char *out_prefix, const char *base_dir,
		size_t batch_idx, char *out_path_buf, size_t out_path_cap,
		char *dir_buf, size_t dir_cap)
{
	int nw = snprintf(out_path_buf, out_path_cap, "%s__%04zu.tar.xz",
			out_prefix, batch_idx);
	if (nw <= 0 || (size_t)nw >= out_path_cap)
		die_msg("batch output archive path too long");

	if (base_dir && base_dir[0] != '\0') {
		int nd = snprintf(dir_buf, dir_cap, "%s__%04zu",
				base_dir, batch_idx);
		if (nd <= 0 || (size_t)nd >= dir_cap)
			die_msg("batch directory prefix too long");
	} else {
		dir_buf[0] = '\0';
	}
}

static void
run_single_threaded_batched(const file_list_t *fl, const gxz_config_t *cfg)
{
	char *out_prefix = strip_tar_xz_suffix(cfg->out_path);

	lzma_options_lzma opt_lzma;
	init_lzma_options(&opt_lzma, cfg->preset, cfg->domain_preset);

	const lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_lzma },
		{ .id = LZMA_VLI_UNKNOWN,  .options = NULL },
	};

	const size_t out_chunk_size = 1u << 20;
	uint8_t *out_chunk = malloc(out_chunk_size);
	if (!out_chunk)
		die_msg("out of memory");

	byte_buf_t raw_buf, norm_buf, member_buf;
	buf_init(&raw_buf);
	buf_init(&norm_buf);
	buf_init(&member_buf);

	size_t next_genome = 0;
	size_t batch_idx = 0;

	do {
		++batch_idx;
		char batch_out[4096];
		char batch_dir[2048];
		format_batch_names(out_prefix, cfg->dir_prefix, batch_idx,
				batch_out, sizeof(batch_out),
				batch_dir, sizeof(batch_dir));

		int out_fd = open(batch_out, O_WRONLY | O_CREAT | O_TRUNC, 0666);
		if (out_fd < 0)
			die_errno("cannot open batch output archive", batch_out);

		lzma_stream strm = LZMA_STREAM_INIT;
		if (lzma_stream_encoder(&strm, filters, LZMA_CHECK_CRC64) != LZMA_OK)
			die_msg("lzma_stream_encoder initialization failed");

		while (next_genome < fl->count) {
			member_buf.len = 0;
			append_genome_ustar_member(fl->files[next_genome++],
					batch_dir, &raw_buf, &norm_buf,
					&member_buf);

			strm.next_in = member_buf.data;
			strm.avail_in = member_buf.len;
			while (strm.avail_in > 0) {
				strm.next_out = out_chunk;
				strm.avail_out = out_chunk_size;
				lzma_ret ret = lzma_code(&strm, LZMA_RUN);
				if (ret != LZMA_OK)
					die_msg("lzma_code(LZMA_RUN) failed");
				size_t have = out_chunk_size - strm.avail_out;
				if (have > 0)
					write_all_fd(out_fd, out_chunk, have);
			}

			if (strm.total_out >= cfg->batch_size_bytes
					&& next_genome < fl->count)
				break;
		}

		uint8_t trailer[1024] = {0};
		strm.next_in = trailer;
		strm.avail_in = sizeof(trailer);
		while (true) {
			strm.next_out = out_chunk;
			strm.avail_out = out_chunk_size;
			lzma_ret ret = lzma_code(&strm, LZMA_FINISH);
			size_t have = out_chunk_size - strm.avail_out;
			if (have > 0)
				write_all_fd(out_fd, out_chunk, have);
			if (ret == LZMA_STREAM_END)
				break;
			if (ret != LZMA_OK)
				die_msg("lzma_code(LZMA_FINISH) failed");
		}

		lzma_end(&strm);
		if (close(out_fd) != 0)
			die_errno("close failed", batch_out);
	} while (next_genome < fl->count);

	buf_free(&member_buf);
	buf_free(&norm_buf);
	buf_free(&raw_buf);
	free(out_chunk);
	free(out_prefix);
}

static void
run_mt_stream_batched(const file_list_t *fl, const gxz_config_t *cfg)
{
	char *out_prefix = strip_tar_xz_suffix(cfg->out_path);
	const uint32_t nthreads = cfg->threads;

	lzma_options_lzma opt_hdr;
	init_lzma_options(&opt_hdr, cfg->preset, cfg->domain_preset);
	const size_t dict_size = opt_hdr.dict_size;

	lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_hdr },
		{ .id = LZMA_VLI_UNKNOWN,  .options = NULL },
	};

	byte_buf_t history_buf, batch_buf, raw_buf, norm_buf, pending_buf;
	buf_init(&history_buf);
	buf_init(&batch_buf);
	buf_init(&raw_buf);
	buf_init(&norm_buf);
	buf_init(&pending_buf);

	stream_slice_task_t *tasks = calloc(nthreads, sizeof(*tasks));
	size_t *slice_end_genome = calloc(nthreads, sizeof(*slice_end_genome));
	pthread_t *tids = calloc(nthreads, sizeof(*tids));
	if (!tasks || !slice_end_genome || !tids)
		die_msg("out of memory");

	size_t target_slice = 16u << 20;
	uint64_t wave_hint = (cfg->batch_size_bytes * 6u) / nthreads;
	if (wave_hint < (512u << 10))
		wave_hint = 512u << 10;
	if (wave_hint < target_slice)
		target_slice = ((size_t)wave_hint + 511u) & ~(size_t)511u;

	size_t next_genome = 0;
	size_t batch_idx = 0;

	do {
		++batch_idx;
		char batch_out[4096];
		char batch_dir[2048];
		format_batch_names(out_prefix, cfg->dir_prefix, batch_idx,
				batch_out, sizeof(batch_out),
				batch_dir, sizeof(batch_dir));

		int out_fd = open(batch_out, O_WRONLY | O_CREAT | O_TRUNC, 0666);
		if (out_fd < 0)
			die_errno("cannot open batch output archive", batch_out);

		lzma_stream_flags stream_flags = {
			.version = 0,
			.check = LZMA_CHECK_CRC64,
		};
		uint8_t stream_hdr[LZMA_STREAM_HEADER_SIZE];
		if (lzma_stream_header_encode(&stream_flags, stream_hdr) != LZMA_OK)
			die_msg("lzma_stream_header_encode failed");
		write_all_fd(out_fd, stream_hdr, sizeof(stream_hdr));

		lzma_block block_opt;
		memset(&block_opt, 0, sizeof(block_opt));
		block_opt.version = 0;
		block_opt.check = LZMA_CHECK_CRC64;
		block_opt.compressed_size = LZMA_VLI_UNKNOWN;
		block_opt.uncompressed_size = LZMA_VLI_UNKNOWN;
		block_opt.filters = filters;
		if (lzma_block_header_size(&block_opt) != LZMA_OK)
			die_msg("lzma_block_header_size failed");

		uint8_t block_hdr[LZMA_BLOCK_HEADER_SIZE_MAX];
		if (lzma_block_header_encode(&block_opt, block_hdr) != LZMA_OK)
			die_msg("lzma_block_header_encode failed");
		write_all_fd(out_fd, block_hdr, block_opt.header_size);

		history_buf.len = 0;
		bool is_first_global_slice = true;
		bool have_props_emitted = false;
		bool batch_limit_hit = false;
		uint64_t crc64_val = 0;
		uint64_t total_uncomp_bytes = 0;
		uint64_t total_lzma2_bytes = 0;

		while (next_genome < fl->count && !batch_limit_hit) {
			batch_buf.len = 0;
			if (history_buf.len > 0)
				buf_append(&batch_buf, history_buf.data, history_buf.len);

			uint32_t num_slices = 0;
			for (uint32_t s = 0; s < nthreads && next_genome < fl->count; ++s) {
				size_t slice_start = batch_buf.len;
				size_t slice_bytes = 0;

				while (slice_bytes < target_slice && next_genome < fl->count) {
					pending_buf.len = 0;
					append_genome_ustar_member(fl->files[next_genome++],
							batch_dir, &raw_buf, &norm_buf,
							&pending_buf);
					buf_append(&batch_buf, pending_buf.data, pending_buf.len);
					slice_bytes += pending_buf.len;
				}

				if (slice_bytes == 0)
					break;

				size_t d_off = slice_start > dict_size ? slice_start - dict_size : 0;
				tasks[num_slices].batch_data = NULL;
				tasks[num_slices].dict_offset = d_off;
				tasks[num_slices].slice_offset = slice_start;
				tasks[num_slices].slice_len = slice_bytes;
				tasks[num_slices].preset = cfg->preset;
				tasks[num_slices].domain_preset = cfg->domain_preset;
				tasks[num_slices].is_first_global_slice = is_first_global_slice;
				tasks[num_slices].comp_data = NULL;
				tasks[num_slices].comp_len = 0;
				slice_end_genome[num_slices] = next_genome;

				is_first_global_slice = false;
				++num_slices;
			}

			if (num_slices == 0)
				break;

			for (uint32_t s = 0; s < num_slices; ++s)
				tasks[s].batch_data = batch_buf.data;

			for (uint32_t s = 1; s < num_slices; ++s) {
				if (pthread_create(&tids[s], NULL,
						encode_stream_slice_worker, &tasks[s]) != 0)
					die_msg("pthread_create failed");
			}
			encode_stream_slice_worker(&tasks[0]);
			for (uint32_t s = 1; s < num_slices; ++s)
				pthread_join(tids[s], NULL);

			size_t emitted_end_off = history_buf.len;
			for (uint32_t s = 0; s < num_slices; ++s) {
				uint8_t *cbuf = tasks[s].comp_data;
				size_t clen = tasks[s].comp_len;
				if (clen == 0 || cbuf[clen - 1] != 0x00)
					die_msg("invalid LZMA2 slice termination");

				crc64_val = lzma_crc64(
						batch_buf.data + tasks[s].slice_offset,
						tasks[s].slice_len, crc64_val);
				total_uncomp_bytes += tasks[s].slice_len;
				emitted_end_off = tasks[s].slice_offset + tasks[s].slice_len;

				size_t body_len = clen - 1;
				if (!tasks[s].is_first_global_slice && have_props_emitted
						&& body_len >= 6
						&& cbuf[0] >= 0xC0 && cbuf[0] <= 0xDF) {
					uint8_t hdr5[5];
					hdr5[0] = (uint8_t)((cbuf[0] & 0x1Fu) | 0xA0u);
					memcpy(hdr5 + 1, cbuf + 1, 4);
					write_all_fd(out_fd, hdr5, 5);
					size_t rest = body_len - 6;
					if (rest > 0)
						write_all_fd(out_fd, cbuf + 6, rest);
					total_lzma2_bytes += 5 + rest;
				} else {
					if (!have_props_emitted
							&& slice_has_compressed_lzma_chunk(cbuf, body_len))
						have_props_emitted = true;
					if (body_len > 0)
						write_all_fd(out_fd, cbuf, body_len);
					total_lzma2_bytes += body_len;
				}

				free(cbuf);
				tasks[s].comp_data = NULL;

				uint64_t est_archive_bytes = LZMA_STREAM_HEADER_SIZE
						+ block_opt.header_size
						+ total_lzma2_bytes + 48u;
				if (est_archive_bytes >= cfg->batch_size_bytes
						&& slice_end_genome[s] < fl->count) {
					next_genome = slice_end_genome[s];
					batch_limit_hit = true;
					for (uint32_t k = s + 1; k < num_slices; ++k) {
						free(tasks[k].comp_data);
						tasks[k].comp_data = NULL;
					}
					break;
				}
			}

			size_t keep = emitted_end_off > dict_size ? dict_size : emitted_end_off;
			history_buf.len = 0;
			if (keep > 0)
				buf_append(&history_buf,
						batch_buf.data + (emitted_end_off - keep), keep);
		}

		// Encode 1024-byte ustar end-of-archive trailer as the concluding slice
		batch_buf.len = 0;
		if (history_buf.len > 0)
			buf_append(&batch_buf, history_buf.data, history_buf.len);
		size_t trailer_off = batch_buf.len;
		uint8_t trailer[1024] = {0};
		buf_append(&batch_buf, trailer, sizeof(trailer));

		crc64_val = lzma_crc64(trailer, sizeof(trailer), crc64_val);
		total_uncomp_bytes += sizeof(trailer);

		stream_slice_task_t tr_task = {
			.batch_data = batch_buf.data,
			.dict_offset = trailer_off > dict_size ? trailer_off - dict_size : 0,
			.slice_offset = trailer_off,
			.slice_len = sizeof(trailer),
			.preset = cfg->preset,
			.domain_preset = cfg->domain_preset,
			.is_first_global_slice = is_first_global_slice,
			.comp_data = NULL,
			.comp_len = 0,
		};
		encode_stream_slice_worker(&tr_task);

		uint8_t *cbuf = tr_task.comp_data;
		size_t clen = tr_task.comp_len;
		if (clen == 0 || cbuf[clen - 1] != 0x00)
			die_msg("invalid LZMA2 trailer slice termination");
		size_t body_len = clen - 1;
		if (!tr_task.is_first_global_slice && have_props_emitted
				&& body_len >= 6
				&& cbuf[0] >= 0xC0 && cbuf[0] <= 0xDF) {
			uint8_t hdr5[5];
			hdr5[0] = (uint8_t)((cbuf[0] & 0x1Fu) | 0xA0u);
			memcpy(hdr5 + 1, cbuf + 1, 4);
			write_all_fd(out_fd, hdr5, 5);
			size_t rest = clen - 6;
			if (rest > 0)
				write_all_fd(out_fd, cbuf + 6, rest);
			total_lzma2_bytes += 5 + rest;
		} else {
			write_all_fd(out_fd, cbuf, clen);
			total_lzma2_bytes += clen;
		}
		free(cbuf);

		size_t pad_len = (4u - (size_t)(total_lzma2_bytes & 3u)) & 3u;
		if (pad_len > 0) {
			uint8_t zpad[4] = {0};
			write_all_fd(out_fd, zpad, pad_len);
		}
		uint8_t crc_le[8];
		for (int b = 0; b < 8; ++b)
			crc_le[b] = (uint8_t)(crc64_val >> (8 * b));
		write_all_fd(out_fd, crc_le, 8);

		block_opt.compressed_size = total_lzma2_bytes;
		block_opt.uncompressed_size = total_uncomp_bytes;
		lzma_vli unpadded_size = lzma_block_unpadded_size(&block_opt);
		if (unpadded_size == 0)
			die_msg("lzma_block_unpadded_size failed");

		lzma_index *idx = lzma_index_init(NULL);
		if (!idx)
			die_msg("lzma_index_init failed");
		if (lzma_index_append(idx, NULL, unpadded_size, total_uncomp_bytes) != LZMA_OK)
			die_msg("lzma_index_append failed");

		size_t idx_size = (size_t)lzma_index_size(idx);
		uint8_t *idx_buf = malloc(idx_size + LZMA_STREAM_HEADER_SIZE);
		if (!idx_buf)
			die_msg("out of memory");
		size_t idx_pos = 0;
		if (lzma_index_buffer_encode(idx, idx_buf, &idx_pos, idx_size) != LZMA_OK
				|| idx_pos != idx_size)
			die_msg("lzma_index_buffer_encode failed");

		stream_flags.backward_size = idx_size;
		if (lzma_stream_footer_encode(&stream_flags, idx_buf + idx_size) != LZMA_OK)
			die_msg("lzma_stream_footer_encode failed");
		write_all_fd(out_fd, idx_buf, idx_size + LZMA_STREAM_HEADER_SIZE);

		free(idx_buf);
		lzma_index_end(idx, NULL);
		if (close(out_fd) != 0)
			die_errno("close failed", batch_out);
	} while (next_genome < fl->count);

	free(tids);
	free(slice_end_genome);
	free(tasks);
	buf_free(&pending_buf);
	buf_free(&norm_buf);
	buf_free(&raw_buf);
	buf_free(&batch_buf);
	buf_free(&history_buf);
	free(out_prefix);
}

static void
print_usage(FILE *out)
{
	fprintf(out,
		"Usage:\n"
		"  bxz [options] <genome_list.txt> <output.tar.xz>\n"
		"  bxz [options] -i <genome.fa> <output.tar.xz>\n"
		"  bxz [options] -o <output.tar.xz> <g1.fa> [g2.fa ...]\n"
		"\n"
		"Options:\n"
		"  -T, --threads=<N>     Number of threads (default: 1; 0 = half logical cores)\n"
		"  -d, --dir=<DIR>       Directory prefix inside .tar archive (alias: --prefix)\n"
		"      --small           Domain Pareto preset prioritizing tightest size (64 MiB dict)\n"
		"      --fast            Domain Pareto preset prioritizing maximum speed (64 MiB dict)\n"
		"      --batch-size=<SZ> Soft compressed archive size limit in decimal MB (alias: --max-size)\n"
		"  -i, --input=<FILE>    Direct input genome FASTA (.fa/.fa.gz, repeatable)\n"
		"  -l, --list=<LIST>     Input file-of-filenames list\n"
		"  -o, --output=<FILE>   Output .tar.xz path ('-' for stdout)\n"
		"  -0 .. -9              Compression preset (default: -9)\n"
		"  -e, --extreme         Enable extreme preset flag\n"
		"  -h, --help            Show this help message\n"
		"  -V, --version         Show version\n");
}

static char *
normalize_dir_prefix(const char *raw)
{
	if (!raw)
		return strdup("");
	while (*raw == '/')
		++raw;
	size_t len = strlen(raw);
	while (len > 0 && raw[len - 1] == '/')
		--len;
	char *res = malloc(len + 1);
	if (!res)
		die_msg("out of memory");
	memcpy(res, raw, len);
	res[len] = '\0';
	return res;
}

static uint32_t
detect_half_logical_cores(void)
{
	long n = -1;
#ifdef _SC_NPROCESSORS_ONLN
	n = sysconf(_SC_NPROCESSORS_ONLN);
#endif
	if (n <= 0) {
		uint32_t hw = lzma_cputhreads();
		n = hw > 0 ? (long)hw : 1;
	}
	long j = n / 2;
	return j >= 1 ? (uint32_t)j : 1u;
}

static uint32_t
parse_threads_arg(const char *s)
{
	char *end = NULL;
	unsigned long v = strtoul(s, &end, 10);
	if (!s[0] || (end && *end != '\0') || v > 4096)
		die_msg("invalid thread count for -T/--threads");
	if (v == 0)
		return detect_half_logical_cores();
	return (uint32_t)v;
}

static uint64_t
parse_batch_size_arg(const char *s)
{
	if (!s || !s[0])
		die_msg("invalid size for --batch-size/--max-size");
	char *end = NULL;
	double val = strtod(s, &end);
	if (end == s || !(val > 0.0))
		die_msg("invalid size for --batch-size/--max-size");

	double mult = 1e6; // Default unit: decimal MB (10^6 bytes)
	if (end && *end != '\0') {
		if ((end[0] == 'M' || end[0] == 'm')
				&& (end[1] == '\0' || ((end[1] == 'B' || end[1] == 'b') && end[2] == '\0'))) {
			mult = 1e6;
		} else if ((end[0] == 'G' || end[0] == 'g')
				&& (end[1] == '\0' || ((end[1] == 'B' || end[1] == 'b') && end[2] == '\0'))) {
			mult = 1e9;
		} else if ((end[0] == 'K' || end[0] == 'k')
				&& (end[1] == '\0' || ((end[1] == 'B' || end[1] == 'b') && end[2] == '\0'))) {
			mult = 1e3;
		} else if ((end[0] == 'B' || end[0] == 'b') && end[1] == '\0') {
			mult = 1.0;
		} else {
			die_msg("invalid unit suffix for --batch-size/--max-size (expected K, M, G, or B)");
		}
	}

	double bytes = val * mult;
	if (bytes < 1.0)
		return 1;
	if (bytes > (double)(UINT64_MAX / 2))
		die_msg("--batch-size value overflow");
	return (uint64_t)(bytes + 0.5);
}

int
main(int argc, char **argv)
{
	gxz_init_simd();

	gxz_config_t cfg = {
		.dir_prefix = "",
		.out_path = NULL,
		.threads = 1,
		.preset = 9,
		.domain_preset = DOMAIN_PRESET_DEFAULT,
		.batch_size_bytes = 0,
	};
	bool extreme = false;
	char *dir_owned = NULL;
	const char *explicit_list = NULL;
	file_list_t direct_files = {0};
	file_list_t pos_args = {0};

	bool stop_opts = false;
	for (int i = 1; i < argc; ++i) {
		const char *a = argv[i];
		if (!stop_opts && strcmp(a, "--") == 0) {
			stop_opts = true;
			continue;
		}
		if (stop_opts || a[0] != '-' || strcmp(a, "-") == 0) {
			file_list_push(&pos_args, a);
			continue;
		}

		if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
			print_usage(stdout);
			return EXIT_SUCCESS;
		}
		if (strcmp(a, "-V") == 0 || strcmp(a, "--version") == 0) {
			printf("bxz (XZ Utils %s)\n", lzma_version_string());
			return EXIT_SUCCESS;
		}
		if (strcmp(a, "--small") == 0) {
			cfg.domain_preset = DOMAIN_PRESET_SMALL;
			continue;
		}
		if (strcmp(a, "--fast") == 0) {
			cfg.domain_preset = DOMAIN_PRESET_FAST;
			continue;
		}
		if (strcmp(a, "--batch-size") == 0 || strcmp(a, "--max-size") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --batch-size/--max-size");
			cfg.batch_size_bytes = parse_batch_size_arg(argv[i]);
			continue;
		}
		if (strncmp(a, "--batch-size=", 13) == 0) {
			cfg.batch_size_bytes = parse_batch_size_arg(a + 13);
			continue;
		}
		if (strncmp(a, "--max-size=", 11) == 0) {
			cfg.batch_size_bytes = parse_batch_size_arg(a + 11);
			continue;
		}
		if (strcmp(a, "-e") == 0 || strcmp(a, "--extreme") == 0) {
			extreme = true;
			continue;
		}
		if (a[1] >= '0' && a[1] <= '9' && a[2] == '\0') {
			cfg.preset = (uint32_t)(a[1] - '0');
			continue;
		}
		if (strncmp(a, "-T", 2) == 0) {
			const char *val = a[2] ? a + 2 : (++i < argc ? argv[i] : NULL);
			if (!val)
				die_msg("missing argument for -T");
			cfg.threads = parse_threads_arg(val);
			continue;
		}
		if (strncmp(a, "--threads=", 10) == 0) {
			cfg.threads = parse_threads_arg(a + 10);
			continue;
		}
		if (strcmp(a, "--threads") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --threads");
			cfg.threads = parse_threads_arg(argv[i]);
			continue;
		}
		if (strncmp(a, "-d", 2) == 0 && strcmp(a, "--dir") != 0) {
			const char *val = a[2] ? a + 2 : (++i < argc ? argv[i] : NULL);
			if (!val)
				die_msg("missing argument for -d");
			free(dir_owned);
			dir_owned = normalize_dir_prefix(val);
			continue;
		}
		if (strncmp(a, "--dir=", 6) == 0) {
			free(dir_owned);
			dir_owned = normalize_dir_prefix(a + 6);
			continue;
		}
		if (strcmp(a, "--dir") == 0 || strcmp(a, "--prefix") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --dir/--prefix");
			free(dir_owned);
			dir_owned = normalize_dir_prefix(argv[i]);
			continue;
		}
		if (strncmp(a, "--prefix=", 9) == 0) {
			free(dir_owned);
			dir_owned = normalize_dir_prefix(a + 9);
			continue;
		}
		if (strncmp(a, "-i", 2) == 0 && strcmp(a, "--input") != 0) {
			const char *val = a[2] ? a + 2 : (++i < argc ? argv[i] : NULL);
			if (!val)
				die_msg("missing argument for -i");
			file_list_push(&direct_files, val);
			continue;
		}
		if (strncmp(a, "--input=", 8) == 0) {
			file_list_push(&direct_files, a + 8);
			continue;
		}
		if (strcmp(a, "--input") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --input");
			file_list_push(&direct_files, argv[i]);
			continue;
		}
		if (strncmp(a, "-l", 2) == 0 && strcmp(a, "--list") != 0) {
			const char *val = a[2] ? a + 2 : (++i < argc ? argv[i] : NULL);
			if (!val)
				die_msg("missing argument for -l");
			explicit_list = val;
			continue;
		}
		if (strncmp(a, "--list=", 7) == 0) {
			explicit_list = a + 7;
			continue;
		}
		if (strcmp(a, "--list") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --list");
			explicit_list = argv[i];
			continue;
		}
		if (strncmp(a, "-o", 2) == 0 && strcmp(a, "--output") != 0) {
			const char *val = a[2] ? a + 2 : (++i < argc ? argv[i] : NULL);
			if (!val)
				die_msg("missing argument for -o");
			cfg.out_path = val;
			continue;
		}
		if (strncmp(a, "--output=", 9) == 0) {
			cfg.out_path = a + 9;
			continue;
		}
		if (strcmp(a, "--output") == 0) {
			if (++i >= argc)
				die_msg("missing argument for --output");
			cfg.out_path = argv[i];
			continue;
		}

		fprintf(stderr, "bxz: unknown option '%s'\n", a);
		print_usage(stderr);
		return EXIT_FAILURE;
	}

	if (extreme)
		cfg.preset |= LZMA_PRESET_EXTREME;
	if (dir_owned)
		cfg.dir_prefix = dir_owned;

	file_list_t genomes = {0};
	if (explicit_list)
		read_fofn_list(&genomes, explicit_list);
	for (size_t i = 0; i < direct_files.count; ++i)
		file_list_push(&genomes, direct_files.files[i]);

	if (cfg.out_path != NULL) {
		// -o <output.tar.xz> was given: positional args are direct genome files
		for (size_t i = 0; i < pos_args.count; ++i)
			file_list_push(&genomes, pos_args.files[i]);
	} else {
		if (direct_files.count > 0 || explicit_list != NULL) {
			if (pos_args.count != 1) {
				print_usage(stderr);
				die_msg("expected <output.tar.xz> positional argument");
			}
			cfg.out_path = pos_args.files[0];
		} else {
			if (pos_args.count != 2) {
				print_usage(stderr);
				die_msg("expected <genome_list.txt> <output.tar.xz>");
			}
			read_fofn_list(&genomes, pos_args.files[0]);
			cfg.out_path = pos_args.files[1];
		}
	}

	// Mandatory duplicate member path check before opening/writing any output
	check_duplicate_member_paths(&genomes, cfg.dir_prefix);

	if (cfg.batch_size_bytes > 0) {
		if (strcmp(cfg.out_path, "-") == 0)
			die_msg("--batch-size cannot be used with stdout ('-')");
		if (cfg.threads <= 1)
			run_single_threaded_batched(&genomes, &cfg);
		else
			run_mt_stream_batched(&genomes, &cfg);
	} else {
		int out_fd = STDOUT_FILENO;
		bool close_out = false;
		if (strcmp(cfg.out_path, "-") != 0) {
			out_fd = open(cfg.out_path, O_WRONLY | O_CREAT | O_TRUNC, 0666);
			if (out_fd < 0)
				die_errno("cannot open output archive", cfg.out_path);
			close_out = true;
		}

		if (cfg.threads <= 1) {
			run_single_threaded(&genomes, &cfg, out_fd);
		} else {
			run_mt_stream(&genomes, &cfg, out_fd);
		}

		if (close_out && close(out_fd) != 0)
			die_errno("close failed", cfg.out_path);
	}

	file_list_free(&genomes);
	file_list_free(&direct_files);
	file_list_free(&pos_args);
	free(dir_owned);
	return EXIT_SUCCESS;
}
