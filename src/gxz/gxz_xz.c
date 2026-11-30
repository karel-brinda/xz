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

void
gxz_xzw_data(gxz_xzw *w, const uint8_t *p, size_t n)
{
	w->crc = lzma_crc64(p, n, w->crc);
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
	return lzma_crc64(p, n, 0);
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
