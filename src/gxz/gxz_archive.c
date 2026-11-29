// SPDX-License-Identifier: 0BSD
// gxz archive driver (milestone 1: stock liblzma LZMA2 backend).

#include "gxz_enc.h"

#include <errno.h>
#include <lzma.h>
#include <stdlib.h>
#include <string.h>

const char *
gxz_liblzma_version(void)
{
	return lzma_version_string();
}

typedef struct {
	FILE *f;
	const char *path;
	lzma_stream strm;
	uint8_t obuf[1 << 16];
	uint64_t out_bytes;
	uint64_t in_bytes;
} xzsink;

static void
sink_flush_out(xzsink *s)
{
	size_t n = sizeof(s->obuf) - s->strm.avail_out;
	if (n) {
		if (fwrite(s->obuf, 1, n, s->f) != n)
			gxz_die("%s: write error: %s", s->path, strerror(errno));
		s->out_bytes += n;
	}
	s->strm.next_out = s->obuf;
	s->strm.avail_out = sizeof(s->obuf);
}

static void
sink_open(xzsink *s, const char *path, const gxz_options *opt)
{
	memset(s, 0, sizeof(*s));
	s->path = path;
	if (strcmp(path, "-") == 0) {
		s->f = stdout;
	} else {
		s->f = fopen(path, "wb");
		if (s->f == NULL)
			gxz_die("%s: %s", path, strerror(errno));
	}
	lzma_options_lzma lo;
	if (lzma_lzma_preset(&lo, 9))
		gxz_die("lzma preset error");
	(void)opt;
	lzma_filter filters[2] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &lo },
		{ .id = LZMA_VLI_UNKNOWN, .options = NULL },
	};
	s->strm = (lzma_stream)LZMA_STREAM_INIT;
	if (lzma_stream_encoder(&s->strm, filters, LZMA_CHECK_CRC64) != LZMA_OK)
		gxz_die("cannot initialize LZMA2 encoder");
	s->strm.next_out = s->obuf;
	s->strm.avail_out = sizeof(s->obuf);
}

static void
sink_write(xzsink *s, const uint8_t *p, size_t n)
{
	s->in_bytes += n;
	s->strm.next_in = p;
	s->strm.avail_in = n;
	while (s->strm.avail_in) {
		lzma_ret r = lzma_code(&s->strm, LZMA_RUN);
		if (r != LZMA_OK)
			gxz_die("LZMA encoder error %d", (int)r);
		if (s->strm.avail_out == 0)
			sink_flush_out(s);
	}
}

static uint64_t
sink_out_bytes(const xzsink *s)
{
	return s->out_bytes + (sizeof(s->obuf) - s->strm.avail_out);
}

static void
sink_close(xzsink *s)
{
	for (;;) {
		lzma_ret r = lzma_code(&s->strm, LZMA_FINISH);
		if (r != LZMA_OK && r != LZMA_STREAM_END)
			gxz_die("LZMA encoder error %d", (int)r);
		if (s->strm.avail_out == 0 || r == LZMA_STREAM_END)
			sink_flush_out(s);
		if (r == LZMA_STREAM_END)
			break;
	}
	lzma_end(&s->strm);
	if (s->f == stdout) {
		if (fflush(stdout) != 0)
			gxz_die("stdout: write error");
	} else if (fclose(s->f) != 0) {
		gxz_die("%s: write error: %s", s->path, strerror(errno));
	}
}

static char *
batch_path(const char *output, size_t k)
{
	size_t l = strlen(output);
	if (l >= 7 && strcmp(output + l - 7, ".tar.xz") == 0)
		l -= 7;
	char *p = gxz_malloc(l + 32);
	memcpy(p, output, l);
	snprintf(p + l, 32, "__%04zu.tar.xz", k);
	return p;
}

static char *
batch_dir(const char *dir, size_t k)
{
	if (dir == NULL)
		return NULL;
	size_t l = strlen(dir);
	char *p = gxz_malloc(l + 16);
	memcpy(p, dir, l);
	snprintf(p + l, 16, "__%04zu", k);
	return p;
}

void
gxz_run(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st)
{
	static const uint8_t zeros[1024] = { 0 };
	gxz_rawbuf rb = { 0 };
	uint8_t *norm = NULL;
	size_t norm_cap = 0;
	uint8_t hdr[4 * GXZ_TAR_BLOCK + 8192];

	const bool batching = opt->batch_size > 0;
	if (batching && strcmp(opt->output, "-") == 0)
		gxz_die("--batch-size cannot write to stdout");

	size_t batch = 1;
	char *path = batching ? batch_path(opt->output, batch)
			: (char *)opt->output;
	char *dir = batching ? batch_dir(opt->dir, batch) : (char *)opt->dir;
	xzsink *s = gxz_malloc(sizeof(xzsink));
	sink_open(s, path, opt);

	for (size_t i = 0; i < n; ++i) {
		gxz_read_file(genomes[i], &rb);
		st->fasta_bytes += rb.raw_len;
		size_t bound = gxz_norm_bound(rb.raw_len);
		if (bound > norm_cap) {
			norm_cap = bound;
			free(norm);
			norm = gxz_malloc(norm_cap);
		}
		size_t len = gxz_normalize(rb.raw, rb.raw_len, norm, NULL, NULL);
		char *name = gxz_member_name(genomes[i], dir);
		size_t hl = gxz_tar_header(hdr, sizeof(hdr), name, len);
		free(name);
		sink_write(s, hdr, hl);
		sink_write(s, norm, len);
		if (len % GXZ_TAR_BLOCK)
			sink_write(s, zeros, GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK);

		if (batching && i + 1 < n
				&& sink_out_bytes(s) >= opt->batch_size) {
			sink_write(s, zeros, 1024);
			sink_close(s);
			st->tar_bytes += s->in_bytes;
			st->xz_bytes += s->out_bytes;
			st->archives++;
			free(path);
			free(dir);
			++batch;
			path = batch_path(opt->output, batch);
			dir = batch_dir(opt->dir, batch);
			sink_open(s, path, opt);
		}
	}
	sink_write(s, zeros, 1024);
	sink_close(s);
	st->tar_bytes += s->in_bytes;
	st->xz_bytes += s->out_bytes;
	st->archives++;
	if (batching) {
		free(path);
		free(dir);
	}
	free(s);
	free(norm);
	free(rb.raw);
}
