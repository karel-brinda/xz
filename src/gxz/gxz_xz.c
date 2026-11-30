// SPDX-License-Identifier: 0BSD
// gxz: single-block .xz container writer around externally produced LZMA2
// chunk data (stream/block headers, index and footer via liblzma API).

#include "gxz_xz.h"

#include <errno.h>
#include <lzma.h>
#include <stdlib.h>
#include <string.h>

static void
xw_raw(gxz_xzw *w, const void *p, size_t n)
{
	if (n == 0)
		return;
	if (fwrite(p, 1, n, w->f) != n)
		gxz_die("%s: write error: %s", w->path, strerror(errno));
	w->file_bytes += n;
}

void
gxz_xzw_open(gxz_xzw *w, const char *path, uint32_t dict_size,
		uint32_t lc, uint32_t lp, uint32_t pb)
{
	memset(w, 0, sizeof(*w));
	w->path = path;
	if (strcmp(path, "-") == 0) {
		w->f = stdout;
	} else {
		w->f = fopen(path, "wb");
		if (w->f == NULL)
			gxz_die("%s: %s", path, strerror(errno));
	}
	setvbuf(w->f, NULL, _IOFBF, 1u << 20);

	lzma_stream_flags sf;
	memset(&sf, 0, sizeof(sf));
	sf.version = 0;
	sf.check = LZMA_CHECK_CRC64;
	uint8_t sh[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_header_encode(&sf, sh) != LZMA_OK)
		gxz_die("cannot encode stream header");
	xw_raw(w, sh, sizeof(sh));

	lzma_options_lzma lo;
	memset(&lo, 0, sizeof(lo));
	lo.dict_size = dict_size;
	lo.lc = lc;
	lo.lp = lp;
	lo.pb = pb;
	lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &lo },
		{ .id = LZMA_VLI_UNKNOWN, .options = NULL },
	};
	lzma_block block;
	memset(&block, 0, sizeof(block));
	block.version = 0;
	block.check = LZMA_CHECK_CRC64;
	block.compressed_size = LZMA_VLI_UNKNOWN;
	block.uncompressed_size = LZMA_VLI_UNKNOWN;
	block.filters = filters;
	if (lzma_block_header_size(&block) != LZMA_OK)
		gxz_die("cannot size block header");
	uint8_t bh[LZMA_BLOCK_HEADER_SIZE_MAX];
	if (lzma_block_header_encode(&block, bh) != LZMA_OK)
		gxz_die("cannot encode block header");
	w->block_header_size = block.header_size;
	xw_raw(w, bh, block.header_size);
	w->crc = 0;
}

void
gxz_xzw_lzma2(gxz_xzw *w, const uint8_t *p, size_t n)
{
	xw_raw(w, p, n);
	w->comp_bytes += n;
}

// ---------------------------------------------------------------------------
// CRC-64/XZ. liblzma folds with CLMUL on x86-64 but uses slice-by-4 tables
// on arm64 (~1 GB/s on the M1, a quarter of `-T1` time on clonal data).
// On AArch64 with PMULL (crypto extension) the bulk of the buffer is folded
// 4 x 128 bits at a time with the constants and the Barrett reduction of
// liblzma's crc_x86_clmul.h (see crc_clmul_consts_gen.c); the reduced CRC of
// the 16-byte-multiple prefix then continues over the < 16-byte tail with
// lzma_crc64().
// ---------------------------------------------------------------------------

#if defined(__aarch64__) && (defined(__ARM_FEATURE_AES) \
		|| defined(__ARM_FEATURE_CRYPTO))
#include <arm_neon.h>
#define GXZ_CRC64_PMULL 1

static inline uint64x2_t
clmul_ll(uint64x2_t a, uint64x2_t b)   // a.lo * b.lo (x86 imm 0x00)
{
	return vreinterpretq_u64_p128(vmull_p64(
			(poly64_t)vgetq_lane_u64(a, 0),
			(poly64_t)vgetq_lane_u64(b, 0)));
}

static inline uint64x2_t
clmul_lh(uint64x2_t a, uint64x2_t b)   // a.lo * b.hi (x86 imm 0x10)
{
	return vreinterpretq_u64_p128(vmull_p64(
			(poly64_t)vgetq_lane_u64(a, 0),
			(poly64_t)vgetq_lane_u64(b, 1)));
}

static inline uint64x2_t
clmul_hh(uint64x2_t a, uint64x2_t b)   // a.hi * b.hi (x86 imm 0x11)
{
	return vreinterpretq_u64_p128(vmull_high_p64(
			vreinterpretq_p64_u64(a), vreinterpretq_p64_u64(b)));
}

static inline uint64x2_t
fold_xor(uint64x2_t v, uint64x2_t k, const uint8_t *p)
{
	return veorq_u64(veorq_u64(clmul_ll(v, k), clmul_hh(v, k)),
			vreinterpretq_u64_u8(vld1q_u8(p)));
}

static inline uint64x2_t
fold(uint64x2_t v, uint64x2_t k)
{
	return veorq_u64(clmul_ll(v, k), clmul_hh(v, k));
}

/// CRC-64/XZ of p[0..n) continuing from crc (liblzma convention); n >= 16.
static uint64_t
crc64_pmull(const uint8_t *p, size_t n, uint64_t crc)
{
	// {lo, hi} as in _mm_set_epi64x(hi, lo) of crc_x86_clmul.h.
	const uint64x2_t fold512 = vcombine_u64(
			vcreate_u64(UINT64_C(0x6ae3efbb9dd441f3)),
			vcreate_u64(UINT64_C(0x081f6054a7842df4)));
	const uint64x2_t fold128 = vcombine_u64(
			vcreate_u64(UINT64_C(0xe05dd497ca393ae4)),
			vcreate_u64(UINT64_C(0xdabe95afc7875f40)));
	const uint64x2_t mu_p = vcombine_u64(
			vcreate_u64(UINT64_C(0x92d8af2baf0e1e84)),
			vcreate_u64(UINT64_C(0x9c3e466c172963d5)));
	const uint64x2_t zero = vdupq_n_u64(0);
	const size_t tail = n & 15;
	n -= tail;
	uint64x2_t v0 = vcombine_u64(vcreate_u64(~crc), vcreate_u64(0));
	v0 = veorq_u64(v0, vreinterpretq_u64_u8(vld1q_u8(p)));
	p += 16;
	n -= 16;
	if (n >= 48) {
		uint64x2_t v1 = vreinterpretq_u64_u8(vld1q_u8(p));
		uint64x2_t v2 = vreinterpretq_u64_u8(vld1q_u8(p + 16));
		uint64x2_t v3 = vreinterpretq_u64_u8(vld1q_u8(p + 32));
		p += 48;
		n -= 48;
		while (n >= 64) {
			v0 = fold_xor(v0, fold512, p);
			v1 = fold_xor(v1, fold512, p + 16);
			v2 = fold_xor(v2, fold512, p + 32);
			v3 = fold_xor(v3, fold512, p + 48);
			p += 64;
			n -= 64;
		}
		v0 = veorq_u64(v1, fold(v0, fold128));
		v0 = veorq_u64(v2, fold(v0, fold128));
		v0 = veorq_u64(v3, fold(v0, fold128));
	}
	while (n >= 16) {
		v0 = fold_xor(v0, fold128, p);
		p += 16;
		n -= 16;
	}
	// 128 -> 64 bits, then Barrett reduction (p is 65 bits: the second
	// product's missing bit is added by the 64-bit left shift of v1).
	uint64x2_t v1 = vextq_u64(v0, zero, 1);           // srli 8 bytes
	v0 = veorq_u64(clmul_lh(v0, fold128), v1);
	v1 = clmul_lh(v0, mu_p);
	const uint64x2_t v2 = vextq_u64(zero, v1, 1);     // slli 8 bytes
	v1 = clmul_ll(v1, mu_p);
	v0 = veorq_u64(veorq_u64(v0, v2), v1);
	crc = ~vgetq_lane_u64(v0, 1);
	return tail ? lzma_crc64(p, tail, crc) : crc;
}
#endif

static uint64_t
crc64_update(const uint8_t *p, size_t n, uint64_t crc)
{
#ifdef GXZ_CRC64_PMULL
	if (n >= 64)
		return crc64_pmull(p, n, crc);
#endif
	return lzma_crc64(p, n, crc);
}

void
gxz_xzw_data(gxz_xzw *w, const uint8_t *p, size_t n)
{
	w->crc = crc64_update(p, n, w->crc);
	w->unc_bytes += n;
}

// CRC-64/XZ combination (GF(2) operator squaring, after zlib's
// crc32_combine; reflected ECMA-182 polynomial).
static uint64_t
gf2_times(const uint64_t *mat, uint64_t vec)
{
	uint64_t sum = 0;
	while (vec) {
		if (vec & 1)
			sum ^= *mat;
		vec >>= 1;
		++mat;
	}
	return sum;
}

static void
gf2_square(uint64_t *sq, const uint64_t *mat)
{
	for (int n = 0; n < 64; ++n)
		sq[n] = gf2_times(mat, mat[n]);
}

uint64_t
gxz_crc64_combine(uint64_t crc1, uint64_t crc2, uint64_t len2)
{
	if (len2 == 0)
		return crc1;
	uint64_t even[64], odd[64];
	odd[0] = UINT64_C(0xC96C5795D7870F42);
	uint64_t row = 1;
	for (int n = 1; n < 64; ++n) {
		odd[n] = row;
		row <<= 1;
	}
	gf2_square(even, odd);
	gf2_square(odd, even);
	do {
		gf2_square(even, odd);
		if (len2 & 1)
			crc1 = gf2_times(even, crc1);
		len2 >>= 1;
		if (len2 == 0)
			break;
		gf2_square(odd, even);
		if (len2 & 1)
			crc1 = gf2_times(odd, crc1);
		len2 >>= 1;
	} while (len2);
	return crc1 ^ crc2;
}

void
gxz_xzw_data_crc(gxz_xzw *w, uint64_t crc, uint64_t n)
{
	w->crc = gxz_crc64_combine(w->crc, crc, n);
	w->unc_bytes += n;
}

uint64_t
gxz_crc64(const uint8_t *p, size_t n)
{
	return crc64_update(p, n, 0);
}

int
gxz_crc64_selftest(void)
{
	// PMULL path vs. liblzma on all lengths 0..1100 at 16 alignments and
	// chained calls (nonzero incoming CRC).
	enum { N = 1100 + 16 };
	uint8_t *b = gxz_malloc(N);
	uint32_t s = 12345;
	for (size_t i = 0; i < N; ++i) {
		s = s * 1103515245u + 12345u;
		b[i] = (uint8_t)(s >> 16);
	}
	int bad = 0;
	for (size_t al = 0; al < 16; ++al)
		for (size_t n = 0; n + al < N; ++n) {
			const uint64_t c0 = lzma_crc64(b + al, n, 0);
			if (crc64_update(b + al, n, 0) != c0)
				++bad;
			const uint64_t c1 = lzma_crc64(b + al, n, c0 ^ 0x5a5a);
			if (crc64_update(b + al, n, c0 ^ 0x5a5a) != c1)
				++bad;
		}
	free(b);
	return bad;
}

void
gxz_xzw_close(gxz_xzw *w)
{
	// Block padding (compressed data incl. the LZMA2 end marker, which the
	// caller has already written via gxz_xzw_lzma2()).
	static const uint8_t zero[4] = { 0, 0, 0, 0 };
	xw_raw(w, zero, (4 - (w->comp_bytes & 3)) & 3);
	uint8_t chk[8];
	for (int i = 0; i < 8; ++i)
		chk[i] = (uint8_t)(w->crc >> (8 * i));
	xw_raw(w, chk, 8);

	lzma_index *idx = lzma_index_init(NULL);
	if (idx == NULL)
		gxz_die("out of memory (index)");
	const lzma_vli unpadded = w->block_header_size + w->comp_bytes + 8;
	if (lzma_index_append(idx, NULL, unpadded, w->unc_bytes) != LZMA_OK)
		gxz_die("cannot append index record");
	const lzma_vli isize = lzma_index_size(idx);
	uint8_t *ib = gxz_malloc((size_t)isize);
	size_t ipos = 0;
	if (lzma_index_buffer_encode(idx, ib, &ipos, (size_t)isize) != LZMA_OK)
		gxz_die("cannot encode index");
	xw_raw(w, ib, ipos);
	free(ib);

	lzma_stream_flags sf;
	memset(&sf, 0, sizeof(sf));
	sf.version = 0;
	sf.check = LZMA_CHECK_CRC64;
	sf.backward_size = isize;
	uint8_t ft[LZMA_STREAM_HEADER_SIZE];
	if (lzma_stream_footer_encode(&sf, ft) != LZMA_OK)
		gxz_die("cannot encode stream footer");
	xw_raw(w, ft, sizeof(ft));
	lzma_index_end(idx, NULL);

	if (w->f == stdout) {
		if (fflush(stdout) != 0)
			gxz_die("stdout: write error");
	} else if (fclose(w->f) != 0) {
		gxz_die("%s: write error: %s", w->path, strerror(errno));
	}
	w->f = NULL;
}
