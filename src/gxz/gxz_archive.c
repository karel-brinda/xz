// SPDX-License-Identifier: 0BSD
// gxz archive driver: genome list -> one or more .tar.xz archives.

#include "gxz_enc.h"
#include "gxz_comp.h"
#include "gxz_mt.h"

#include <errno.h>
#include <lzma.h>
#include <stdlib.h>
#include <string.h>

const char *
gxz_liblzma_version(void)
{
	return lzma_version_string();
}

// ---------------------------------------------------------------------------
// Reference backend: stock liblzma (-9), selected with GXZ_LIBLZMA=1.
// ---------------------------------------------------------------------------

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
sink_open(xzsink *s, const char *path)
{
	memset(s, 0, sizeof(*s));
	s->path = path;
	s->f = strcmp(path, "-") == 0 ? stdout : fopen(path, "wb");
	if (s->f == NULL)
		gxz_die("%s: %s", path, strerror(errno));
	lzma_options_lzma lo;
	if (lzma_lzma_preset(&lo, 9))
		gxz_die("lzma preset error");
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
	if (s->f == stdout)
		fflush(stdout);
	else if (fclose(s->f) != 0)
		gxz_die("%s: write error: %s", s->path, strerror(errno));
}

// ---------------------------------------------------------------------------
// Archive naming
// ---------------------------------------------------------------------------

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

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

#ifdef GXZ_DBG_STATS
// Region-attributed price statistics of the stock encoder (developer only).
extern uint64_t lzma_dbg_pos;
extern void (*lzma_dbg_account)(uint64_t, uint32_t, uint32_t, uint64_t);
static uint64_t *dbg_iv;
static size_t dbg_n, dbg_cap, dbg_cur;
static uint64_t dbg_payload, dbg_seq;
static uint64_t dbg_price[2], dbg_bytes[2], dbg_lit[2], dbg_match[2], dbg_rep[2];

static void
dbg_push(uint64_t a, uint64_t b)
{
	if (b <= a)
		return;
	if (dbg_n + 1 > dbg_cap) {
		dbg_cap = dbg_cap ? dbg_cap * 2 : 4096;
		dbg_iv = gxz_realloc(dbg_iv, dbg_cap * 2 * sizeof(uint64_t));
	}
	dbg_iv[2 * dbg_n] = a;
	dbg_iv[2 * dbg_n + 1] = b;
	++dbg_n;
}

static void
dbg_hdr(void *ctx, size_t hs, size_t he)
{
	(void)ctx;
	if (hs > 0 && dbg_payload + hs - 1 > dbg_seq)
		dbg_push(dbg_seq, dbg_payload + hs - 1);
	dbg_seq = dbg_payload + he + 1;
}

static uint64_t *dbg_mstart;
static double *dbg_mp;     // per member: text, dna price
static uint64_t *dbg_ml;   // per member DNA literal count
static size_t dbg_nm, dbg_mcap, dbg_mcur;
static void
dbg_account(uint64_t pos, uint32_t len, uint32_t back, uint64_t price)
{
	while (dbg_cur < dbg_n && dbg_iv[2 * dbg_cur + 1] <= pos)
		++dbg_cur;
	int cls = dbg_cur < dbg_n && dbg_iv[2 * dbg_cur] <= pos;
	dbg_price[cls] += price;
	dbg_bytes[cls] += len;
	while (dbg_mcur + 1 < dbg_nm && dbg_mstart[dbg_mcur + 1] <= pos)
		++dbg_mcur;
	if (dbg_nm) {
		dbg_mp[2 * dbg_mcur + cls] += price / 128.0;
		if (cls && back == UINT32_MAX)
			dbg_ml[dbg_mcur]++;
	}
	if (cls && getenv("GXZ_DUMP"))
		fprintf(stderr, "SYM %llu %u %u %llu\n", (unsigned long long)pos,
				len, back, (unsigned long long)price);
	if (back == UINT32_MAX)
		dbg_lit[cls]++;
	else if (back < 4)
		dbg_rep[cls]++;
	else
		dbg_match[cls]++;
}
#endif

static void
run_liblzma(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st)
{
	static const uint8_t zeros[1024] = { 0 };
	gxz_rawbuf rb = { 0 };
	uint8_t *norm = NULL;
	size_t norm_cap = 0;
	uint8_t hdr[4 * GXZ_TAR_BLOCK + 8192];
	const bool batching = opt->batch_size > 0;
	size_t batch = 1;
	char *path = batching ? batch_path(opt->output, batch) : (char *)opt->output;
	char *dir = batching ? batch_dir(opt->dir, batch) : (char *)opt->dir;
	xzsink *s = gxz_malloc(sizeof(xzsink));
	sink_open(s, path);
#ifdef GXZ_DBG_STATS
	lzma_dbg_pos = 1;   // encode_init() codes the first literal itself
	lzma_dbg_account = dbg_account;
#endif
	for (size_t i = 0; i < n; ++i) {
		gxz_read_file(genomes[i], &rb);
		st->fasta_bytes += rb.raw_len;
		size_t bound = gxz_norm_bound(rb.raw_len);
		if (bound > norm_cap) {
			norm_cap = bound;
			free(norm);
			norm = gxz_malloc(norm_cap);
		}
		char *name = gxz_member_name(genomes[i], dir);
#ifdef GXZ_DBG_STATS
		size_t hl0 = gxz_tar_header(hdr, sizeof(hdr), name, 0);
		dbg_payload = s->in_bytes + hl0;
		dbg_seq = dbg_payload;
		size_t len = gxz_normalize(rb.raw, rb.raw_len, norm, dbg_hdr, NULL);
		if (len > 0 && dbg_payload + len - 1 > dbg_seq)
			dbg_push(dbg_seq, dbg_payload + len - 1);
#else
		size_t len = gxz_normalize(rb.raw, rb.raw_len, norm, NULL, NULL);
#endif
		size_t hl = gxz_tar_header(hdr, sizeof(hdr), name, len);
		free(name);
#ifdef GXZ_DBG_STATS
		if (dbg_nm + 1 > dbg_mcap) {
			dbg_mcap = dbg_mcap ? 2 * dbg_mcap : 1024;
			dbg_mstart = gxz_realloc(dbg_mstart, dbg_mcap * sizeof(uint64_t));
			dbg_mp = gxz_realloc(dbg_mp, 2 * dbg_mcap * sizeof(double));
			dbg_ml = gxz_realloc(dbg_ml, dbg_mcap * sizeof(uint64_t));
		}
		dbg_mstart[dbg_nm] = s->in_bytes;
		dbg_mp[2 * dbg_nm] = dbg_mp[2 * dbg_nm + 1] = 0;
		dbg_ml[dbg_nm] = 0;
		++dbg_nm;
#endif
		sink_write(s, hdr, hl);
		sink_write(s, norm, len);
		if (len % GXZ_TAR_BLOCK)
			sink_write(s, zeros, GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK);

		if (batching && i + 1 < n && s->out_bytes >= opt->batch_size) {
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
			sink_open(s, path);
		}
	}
	sink_write(s, zeros, 1024);
	sink_close(s);
	st->tar_bytes += s->in_bytes;
	st->xz_bytes += s->out_bytes;
	st->archives++;
#ifdef GXZ_DBG_STATS
	if (getenv("GXZ_TRACE"))
		for (size_t k = 0; k < dbg_nm; ++k)
			fprintf(stderr, "member %zu text %.0f dna %.0f lit %llu\n", k,
					dbg_mp[2 * k], dbg_mp[2 * k + 1],
					(unsigned long long)dbg_ml[k]);
	for (int k = 0; k < 2; ++k)
		fprintf(stderr, "liblzma-stats %s: raw %llu B -> %.0f B (price), "
				"lit %llu match %llu rep %llu\n", k ? "dna" : "text",
				(unsigned long long)dbg_bytes[k], dbg_price[k] / 128.0,
				(unsigned long long)dbg_lit[k],
				(unsigned long long)dbg_match[k],
				(unsigned long long)dbg_rep[k]);
#endif
	if (batching) {
		free(path);
		free(dir);
	}
	free(s);
	free(norm);
	free(rb.raw);
}

void
gxz_run(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st)
{
	const bool batching = opt->batch_size > 0;
	if (batching && strcmp(opt->output, "-") == 0)
		gxz_die("--batch-size cannot write to stdout");
	const char *ev = getenv("GXZ_LIBLZMA");
	if (ev && *ev && *ev != '0') {
		run_liblzma(opt, genomes, n, st);
		return;
	}

	if (opt->threads > 1) {
		gxz_run_mt(opt, genomes, n, st);
		return;
	}
	gc_params par;
	gc_params_default(&par, (int)opt->preset);
	gxz_rawbuf rb = { 0 };
	size_t batch = 1;
	char *path = batching ? batch_path(opt->output, batch) : (char *)opt->output;
	char *dir = batching ? batch_dir(opt->dir, batch) : (char *)opt->dir;
	gc_comp *c = gxz_malloc(sizeof(gc_comp));
	gc_open(c, &par, path);
	uint64_t tar0 = 0;
	for (size_t i = 0; i < n; ++i) {
		if (i == 0 && n > 1)
			gxz_prefetch_file(genomes[1]);
		if (i + 2 < n)
			gxz_prefetch_file(genomes[i + 2]);
		char *name = gxz_member_name(genomes[i], dir);
		st->fasta_bytes += gc_add_member_file(c, name, genomes[i], &rb);
		free(name);
		if (batching && i + 1 < n && gc_out_bytes(c) >= opt->batch_size) {
			const uint64_t tb = c->end + 1024 - tar0;
			st->xz_bytes += gc_close(c);
			st->tar_bytes += tb;
			st->archives++;
			free(path);
			free(dir);
			++batch;
			path = batch_path(opt->output, batch);
			dir = batch_dir(opt->dir, batch);
			gc_open(c, &par, path);
		}
	}
	st->tar_bytes += c->end + 1024;
	st->xz_bytes += gc_close(c);
	st->archives++;
	if (batching) {
		free(path);
		free(dir);
	}
	free(c);
	free(rb.raw);
	(void)tar0;
}
