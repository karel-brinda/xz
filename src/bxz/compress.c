// SPDX-License-Identifier: 0BSD
#include "compress.h"
#include "fasta.h"
#include "ustar.h"
#include "bxz_mf.h"

#include "lzma.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BXZ_OUT_BUF_SIZE (1u << 20)

typedef struct {
	lzma_stream strm;
	FILE *fp;
	bool close_fp;
	uint8_t *out_buf;
	const char *out_path;
} bxz_writer;

static bool
writer_flush(bxz_writer *w, const uint8_t *in, size_t in_len, lzma_action action)
{
	w->strm.next_in = in;
	w->strm.avail_in = in_len;

	while (true) {
		w->strm.next_out = w->out_buf;
		w->strm.avail_out = BXZ_OUT_BUF_SIZE;

		lzma_ret ret = lzma_code(&w->strm, action);
		const size_t have = BXZ_OUT_BUF_SIZE - w->strm.avail_out;
		if (have > 0) {
			if (fwrite(w->out_buf, 1, have, w->fp) != have) {
				fprintf(stderr, "bxz: write error on '%s': %s\n",
						w->out_path, strerror(errno));
				return true;
			}
		}

		if (ret == LZMA_STREAM_END)
			return false;
		if (ret != LZMA_OK) {
			fprintf(stderr, "bxz: lzma_code failed (code %d)\n", (int)ret);
			return true;
		}
		if (action == LZMA_RUN && w->strm.avail_in == 0 && w->strm.avail_out > 0)
			return false;
	}
}

static bool
writer_open(bxz_writer *w, const bxz_config *cfg, const char *path)
{
	memset(w, 0, sizeof(*w));
	w->strm = (lzma_stream)LZMA_STREAM_INIT;
	w->out_path = path;

	w->out_buf = malloc(BXZ_OUT_BUF_SIZE);
	if (w->out_buf == NULL) {
		fprintf(stderr, "bxz: out of memory allocating output buffer\n");
		return true;
	}

	if (strcmp(path, "-") == 0) {
		w->fp = stdout;
		w->close_fp = false;
	} else {
		w->fp = fopen(path, "wb");
		if (w->fp == NULL) {
			fprintf(stderr, "bxz: failed to open output '%s': %s\n",
					path, strerror(errno));
			free(w->out_buf);
			w->out_buf = NULL;
			return true;
		}
		w->close_fp = true;
	}

	lzma_options_lzma opt_lzma2;
	if (lzma_lzma_preset(&opt_lzma2, cfg->level)) {
		fprintf(stderr, "bxz: invalid compression preset %u\n", cfg->level);
		goto err;
	}
	// Preset --small / --fast / default all keep <= 64 MiB dictionary.
	if (cfg->preset == BXZ_PRESET_SMALL) {
		opt_lzma2.dict_size = UINT32_C(1) << 26; // 64 MiB
		opt_lzma2.mf = BXZ_MF_DNA_SMALL;
		opt_lzma2.mode = LZMA_MODE_NORMAL;
		opt_lzma2.nice_len = 64;
		opt_lzma2.depth = 24;
	} else {
		// --fast or default (aliases --fast)
		opt_lzma2.dict_size = UINT32_C(1) << 26; // 64 MiB
		opt_lzma2.mf = BXZ_MF_DNA_FAST;
		opt_lzma2.mode = LZMA_MODE_NORMAL;
		opt_lzma2.nice_len = 48;
		opt_lzma2.depth = 6;
	}

	lzma_filter filters[] = {
		{ .id = LZMA_FILTER_LZMA2, .options = &opt_lzma2 },
		{ .id = LZMA_VLI_UNKNOWN, .options = NULL }
	};

	lzma_ret ret = lzma_stream_encoder(&w->strm, filters, LZMA_CHECK_CRC64);
	if (ret != LZMA_OK) {
		fprintf(stderr, "bxz: lzma_stream_encoder failed (code %d)\n", (int)ret);
		goto err;
	}
	return false;

err:
	if (w->close_fp && w->fp != NULL)
		fclose(w->fp);
	free(w->out_buf);
	w->fp = NULL;
	w->out_buf = NULL;
	return true;
}

static bool
writer_close(bxz_writer *w)
{
	static const uint8_t tar_eof[1024] = { 0 };
	bool err = writer_flush(w, tar_eof, sizeof(tar_eof), LZMA_FINISH);
	lzma_end(&w->strm);

	if (fflush(w->fp) != 0) {
		fprintf(stderr, "bxz: flush error on '%s': %s\n",
				w->out_path, strerror(errno));
		err = true;
	}
	if (w->close_fp) {
		if (fclose(w->fp) != 0) {
			fprintf(stderr, "bxz: close error on '%s': %s\n",
					w->out_path, strerror(errno));
			err = true;
		}
	}
	free(w->out_buf);
	w->out_buf = NULL;
	w->fp = NULL;
	return err;
}

static void
writer_abort(bxz_writer *w)
{
	lzma_end(&w->strm);
	if (w->close_fp && w->fp != NULL)
		fclose(w->fp);
	free(w->out_buf);
	w->out_buf = NULL;
	w->fp = NULL;
}

static char *
format_batch_output_path(const char *output_path, size_t batch_idx)
{
	size_t len = strlen(output_path);
	const char *suffix = ".tar.xz";
	const size_t slen = strlen(suffix);
	if (len >= slen && strcmp(output_path + len - slen, suffix) == 0)
		len -= slen;

	const size_t cap = len + 32;
	char *buf = malloc(cap);
	if (buf == NULL)
		return NULL;
	snprintf(buf, cap, "%.*s__%04zu.tar.xz", (int)len, output_path, batch_idx);
	return buf;
}

static char *
format_member_path(const char *dir_prefix, const char *base_name,
		bool batched, size_t batch_idx)
{
	const size_t base_len = strlen(base_name);
	if (dir_prefix == NULL || dir_prefix[0] == '\0') {
		char *res = malloc(base_len + 1);
		if (res)
			memcpy(res, base_name, base_len + 1);
		return res;
	}

	const size_t dir_len = strlen(dir_prefix);
	const size_t cap = dir_len + 16 + base_len + 2;
	char *res = malloc(cap);
	if (res == NULL)
		return NULL;
	if (batched)
		snprintf(res, cap, "%s__%04zu/%s", dir_prefix, batch_idx, base_name);
	else
		snprintf(res, cap, "%s/%s", dir_prefix, base_name);
	return res;
}

static char *
xstrdup_local(const char *s)
{
	const size_t n = strlen(s) + 1;
	char *p = malloc(n);
	if (p != NULL)
		memcpy(p, s, n);
	return p;
}

int
bxz_compress_archive(const bxz_config *cfg)
{
	const bool batched = (cfg->batch_size_bytes > 0);
	size_t batch_idx = 1;

	char *cur_out_path = batched
			? format_batch_output_path(cfg->output_path, batch_idx)
			: xstrdup_local(cfg->output_path);
	if (cur_out_path == NULL) {
		fprintf(stderr, "bxz: out of memory\n");
		return 1;
	}

	bxz_writer writer;
	if (writer_open(&writer, cfg, cur_out_path)) {
		free(cur_out_path);
		return 1;
	}

	bxz_fasta_buf fb;
	bxz_fasta_buf_init(&fb);

	static const uint8_t zero_pad[512] = { 0 };
	int rc = 0;

	for (size_t i = 0; i < cfg->num_inputs; ++i) {
		if (bxz_fasta_read_normalize(&fb, cfg->input_paths[i])) {
			rc = 1;
			goto fail;
		}

		char *member = format_member_path(cfg->dir_prefix,
				cfg->member_names[i], batched, batch_idx);
		if (member == NULL) {
			fprintf(stderr, "bxz: out of memory\n");
			rc = 1;
			goto fail;
		}

		uint8_t hdr[512];
		if (bxz_ustar_make_header(hdr, member, (uint64_t)fb.len)) {
			fprintf(stderr, "bxz: member path exceeds ustar limits: '%s'\n",
					member);
			free(member);
			rc = 1;
			goto fail;
		}
		free(member);

		if (writer_flush(&writer, hdr, sizeof(hdr), LZMA_RUN)) {
			rc = 1;
			goto fail;
		}
		if (fb.len > 0 && writer_flush(&writer, fb.data, fb.len, LZMA_RUN)) {
			rc = 1;
			goto fail;
		}
		const size_t pad = bxz_ustar_pad_len((uint64_t)fb.len);
		if (pad > 0 && writer_flush(&writer, zero_pad, pad, LZMA_RUN)) {
			rc = 1;
			goto fail;
		}

		if (batched && i + 1 < cfg->num_inputs
				&& writer.strm.total_out >= cfg->batch_size_bytes) {
			if (writer_close(&writer)) {
				rc = 1;
				goto fail_closed;
			}
			free(cur_out_path);
			++batch_idx;
			cur_out_path = format_batch_output_path(
					cfg->output_path, batch_idx);
			if (cur_out_path == NULL) {
				fprintf(stderr, "bxz: out of memory\n");
				rc = 1;
				goto fail_closed;
			}
			if (writer_open(&writer, cfg, cur_out_path)) {
				rc = 1;
				goto fail_closed;
			}
		}
	}

	if (writer_close(&writer)) {
		rc = 1;
		goto fail_closed;
	}

	bxz_fasta_buf_free(&fb);
	free(cur_out_path);
	return rc;

fail:
	writer_abort(&writer);
fail_closed:
	bxz_fasta_buf_free(&fb);
	free(cur_out_path);
	return rc;
}
