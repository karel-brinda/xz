// SPDX-License-Identifier: 0BSD
//
// gxz reference engine: tar stream fed to the unmodified liblzma preset
// encoder (single-threaded). Kept as a correctness and ratio reference
// for the domain-specific engine.

#include "gxz.h"

#include <stdlib.h>
#include <string.h>
#include <lzma.h>


typedef struct {
	gxz_archive base;
	FILE *out;
	lzma_stream strm;
	uint8_t *obuf;
	size_t obuf_size;
	uint64_t emitted;
	bool raw;
} stock_archive;


static int
stock_code(stock_archive *s, const uint8_t *in, size_t n, lzma_action act)
{
	s->strm.next_in = in;
	s->strm.avail_in = n;
	for (;;) {
		s->strm.next_out = s->obuf;
		s->strm.avail_out = s->obuf_size;
		const lzma_ret r = lzma_code(&s->strm, act);
		const size_t have = s->obuf_size - s->strm.avail_out;
		if (have > 0) {
			if (fwrite(s->obuf, 1, have, s->out) != have)
				return -1;
			s->emitted += have;
		}
		if (r == LZMA_STREAM_END)
			return 0;
		if (r != LZMA_OK)
			gxz_die("liblzma encoder error %d", (int)r);
		if (act == LZMA_RUN && s->strm.avail_in == 0)
			return 0;
	}
}


static int
stock_add(gxz_archive *a, const char *name, const uint8_t *data, size_t len)
{
	stock_archive *s = (stock_archive *)a;
	uint8_t *hdr = malloc(2048 + 2 * strlen(name));
	if (hdr == NULL)
		gxz_die("out of memory");
	const size_t hlen = gxz_tar_header(hdr, name, len);
	int ret = stock_code(s, hdr, hlen, LZMA_RUN);
	free(hdr);
	if (ret == 0)
		ret = stock_code(s, data, len, LZMA_RUN);
	if (ret == 0 && (len & 511) != 0) {
		static const uint8_t zeros[512];
		ret = stock_code(s, zeros, 512 - (len & 511), LZMA_RUN);
	}
	return ret;
}


static int
stock_add_raw(gxz_archive *a, const uint8_t *data, size_t len)
{
	return len > 0 ? stock_code((stock_archive *)a, data, len, LZMA_RUN)
			: 0;
}


static uint64_t
stock_emitted(gxz_archive *a, uint64_t limit)
{
	(void)limit;
	return ((stock_archive *)a)->emitted;
}


static int
stock_finish(gxz_archive *a)
{
	stock_archive *s = (stock_archive *)a;
	static const uint8_t zeros[1024];
	int ret = s->raw ? 0 : stock_code(s, zeros, sizeof(zeros), LZMA_RUN);
	if (ret == 0)
		ret = stock_code(s, NULL, 0, LZMA_FINISH);
	lzma_end(&s->strm);
	free(s->obuf);
	free(s);
	return ret;
}


gxz_archive *
gxz_stock_open(FILE *out, const gxz_opts *opts)
{
	stock_archive *s = calloc(1, sizeof(*s));
	if (s == NULL)
		return NULL;
	s->base.add = &stock_add;
	s->base.add_raw = &stock_add_raw;
	s->raw = opts->raw;
	s->base.emitted = &stock_emitted;
	s->base.finish = &stock_finish;
	s->out = out;
	s->obuf_size = 1 << 16;
	s->obuf = malloc(s->obuf_size);
	if (s->obuf == NULL) {
		free(s);
		return NULL;
	}
	const lzma_stream init = LZMA_STREAM_INIT;
	s->strm = init;
	if (lzma_easy_encoder(&s->strm, (uint32_t)opts->level,
			LZMA_CHECK_CRC64) != LZMA_OK) {
		free(s->obuf);
		free(s);
		return NULL;
	}
	return &s->base;
}
