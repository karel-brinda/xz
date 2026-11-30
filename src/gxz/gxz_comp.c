// SPDX-License-Identifier: 0BSD
// gxz: single-threaded structure-aware compressor for MiniPhy ustar streams.
//
// gxz synthesizes the tar stream itself, so every byte is known to be text
// (ustar headers, '>' lines, newline/NUL padding) or DNA (sequence lines).
// Each member is normalized straight into a sliding stream buffer, indexed
// (DNA samples and text bytes, pre-linked hash chains), then parsed by the
// text/DNA engines of gxz_parse.c, which drive one LZMA model directly.

#include "gxz_comp.h"

#include <stdlib.h>
#include <string.h>

void
gx_segs_push(gx_segs *s, uint64_t a, uint64_t b, int dna)
{
	if (b <= a)
		return;
	if (s->n == s->cap) {
		s->cap = s->cap ? 2 * s->cap : 256;
		s->v = gxz_realloc(s->v, s->cap * sizeof(gx_seg));
	}
	gx_seg *g = &s->v[s->n++];
	g->a = a;
	g->b = b;
	g->id0 = g->id1 = 0;
	g->dna = dna;
}

static void
hdr_cb(void *ctx, size_t hs, size_t he)
{
	gx_segs *s = ctx;
	// The previous record's sequence ends at hs - 1 ('\n').
	if (hs > 0 && s->payload_at + hs - 1 > s->seq_start)
		gx_segs_push(s, s->seq_start, s->payload_at + hs - 1, 1);
	s->seq_start = s->payload_at + he + 1;
}

size_t
gx_normalize_member(const uint8_t *raw, size_t raw_len, uint8_t *dst,
		uint64_t payload_at, gx_segs *dna)
{
	dna->payload_at = payload_at;
	dna->seq_start = payload_at;
	const size_t len = gxz_normalize(raw, raw_len, dst, hdr_cb, dna);
	if (len > 0 && payload_at + len - 1 > dna->seq_start)
		gx_segs_push(dna, dna->seq_start, payload_at + len - 1, 1);
	return len;
}

void
gc_open(gc_comp *c, const gc_params *par, const char *path)
{
	memset(c, 0, sizeof(*c));
	c->par = *par;
	// Window + 128 MiB of lookahead/scratch: within the 1 GB -T1 memory cap
	// together with the sample ring (a shift copies 64 MiB per 128 MiB).
	c->cap = (size_t)par->dict + (128u << 20);
	c->sb = gxz_malloc(c->cap + 64);
	lz_init(&c->e, par->lc, par->lp, par->pb, 0xE0);
	c->e.buf = c->sb;
	c->e.base = 0;
	// Sample ring: the 64 MiB window at the sampling density, doubled for
	// variance and one member of lookahead.
	uint32_t ring_bits = 26 - par->samp_bits + 1;
	if (ring_bits < 16)
		ring_bits = 16;
	gx_index_init(&c->ix, par->samp_bits, ring_bits, par->head_bits, 22, 18,
			par->lazy_index != 0);
	gx_parse_init(&c->ps, &c->par, &c->ix, &c->e);
	c->ps.sb = c->sb;
	c->ps.base = 0;
	c->ps.timing = gxz_verbose > 0;
	gxz_xzw_open(&c->w, path, par->dict, par->lc, par->lp, par->pb);
}

static void
ensure_space(gc_comp *c, size_t need)
{
	if ((size_t)(c->end - c->base) + need <= c->cap)
		return;
	// Keep the last dictionary window before the encoder position.
	uint64_t keep = c->e.pos > c->par.dict ? c->e.pos - c->par.dict : 0;
	keep &= ~(uint64_t)63;
	if (keep < c->base)
		keep = c->base;
	const size_t live = (size_t)(c->end - keep);
	memmove(c->sb, c->sb + (keep - c->base), live);
	c->base = keep;
	if (live + need > c->cap) {
		c->cap = live + need + (64u << 20);
		c->sb = gxz_realloc(c->sb, c->cap + 64);
	}
	c->e.buf = c->sb;
	c->e.base = c->base;
	c->ps.sb = c->sb;
	c->ps.base = c->base;
}

/// Build the segment list of [start, end) from the DNA intervals, index
/// every segment (chains point backwards only), then parse.
static void
index_and_encode(gc_comp *c, uint64_t start, uint64_t end)
{
	gx_segs *sg = &c->segs;
	sg->n = 0;
	uint64_t x = start;
	for (size_t i = 0; i < c->dna.n; ++i) {
		gx_segs_push(sg, x, c->dna.v[i].a, 0);
		gx_segs_push(sg, c->dna.v[i].a, c->dna.v[i].b, 1);
		x = c->dna.v[i].b;
	}
	gx_segs_push(sg, x, end, 0);
	c->dna.n = 0;
	const bool lazy = c->par.lazy_index;
	for (size_t i = 0; i < sg->n; ++i) {
		gx_seg *g = &sg->v[i];
		if (!g->dna)
			g->id0 = gx_text_add(&c->ix, c->sb, c->base, g->a, g->b, end);
		else if (!lazy)
			g->id0 = gx_dna_add(&c->ix, c->sb, c->base, g->a, g->b, &g->id1);
	}
	for (size_t i = 0; i < sg->n; ++i) {
		const gx_seg *g = &sg->v[i];
		if (g->dna && lazy) {
			gx_lazy lz;
			gx_lazy_begin(&c->ix, &lz, g->a, g->b, c->members,
					c->par.head_refresh);
			if (c->e.pos < g->b)
				gx_parse_dna(&c->ps, g->b, lz.id0, 0, &lz);
			else
				gx_lazy_sample(&c->ix, &lz, c->sb, c->base, g->b);
			c->n_hashed += lz.n_hashed;
			c->n_inherited += lz.n_inherited;
			continue;
		}
		if (c->e.pos >= g->b)
			continue;
		if (g->dna)
			gx_parse_dna(&c->ps, g->b, g->id0, g->id1, NULL);
		else
			gx_parse_text(&c->ps, g->b, g->id0 + (c->e.pos - g->a));
	}
	++c->members;
	if (c->e.out_len) {
		gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
		lz_consume_out(&c->e);
	}
}

size_t
gc_add_member(gc_comp *c, const char *name, const uint8_t *raw, size_t raw_len)
{
	uint8_t hdrbuf[4 * GXZ_TAR_BLOCK + 8192];
	const size_t hl = gxz_tar_header(hdrbuf, sizeof(hdrbuf), name, 0);
	const size_t bound = gxz_norm_bound(raw_len);
	ensure_space(c, hl + bound + GXZ_TAR_BLOCK + 2048);
	const uint64_t start = c->end;
	const uint64_t payload_at = start + hl;
	uint8_t *dst = c->sb + (payload_at - c->base);
	const size_t len = gx_normalize_member(raw, raw_len, dst, payload_at, &c->dna);
	gxz_tar_header(c->sb + (start - c->base), hl, name, len);
	const size_t pad = (GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK) % GXZ_TAR_BLOCK;
	memset(dst + len, 0, pad + 64);
	c->end = payload_at + len + pad;
	gxz_xzw_data(&c->w, c->sb + (start - c->base), (size_t)(c->end - start));
	index_and_encode(c, start, c->end);
	return len;
}

uint64_t
gc_add_member_file(gc_comp *c, const char *name, const char *path,
		gxz_rawbuf *scratch)
{
	uint64_t fsize;
	if (gxz_probe_file(path, &fsize)) {
		gxz_read_file(path, scratch);
		gc_add_member(c, name, scratch->raw, scratch->raw_len);
		return scratch->raw_len;
	}
	uint8_t hdrbuf[4 * GXZ_TAR_BLOCK + 8192];
	const size_t hl = gxz_tar_header(hdrbuf, sizeof(hdrbuf), name, 0);
	const size_t bound = gxz_norm_bound((size_t)fsize);
	ensure_space(c, hl + bound + GXZ_TAR_BLOCK + 2048);
	const uint64_t start = c->end;
	const uint64_t payload_at = start + hl;
	uint8_t *dst = c->sb + (payload_at - c->base);
	gxz_read_plain(path, dst, fsize);
	size_t len = (size_t)fsize;
	gx_segs *dna = &c->dna;
	dna->payload_at = payload_at;
	dna->seq_start = payload_at;
	const size_t n0 = dna->n;
	if (gxz_is_normalized(dst, len, hdr_cb, dna)) {
		if (len > 0 && payload_at + len - 1 > dna->seq_start)
			gx_segs_push(dna, dna->seq_start, payload_at + len - 1, 1);
	} else {
		// Slow path: move the raw bytes aside and normalize back.
		dna->n = n0;
		if (scratch->raw_cap < len + 1) {
			free(scratch->raw);
			scratch->raw_cap = len + 1;
			scratch->raw = gxz_malloc(scratch->raw_cap);
		}
		memcpy(scratch->raw, dst, len);
		len = gx_normalize_member(scratch->raw, (size_t)fsize, dst,
				payload_at, dna);
	}
	gxz_tar_header(c->sb + (start - c->base), hl, name, len);
	const size_t pad = (GXZ_TAR_BLOCK - len % GXZ_TAR_BLOCK) % GXZ_TAR_BLOCK;
	memset(dst + len, 0, pad + 64);
	c->end = payload_at + len + pad;
	gxz_xzw_data(&c->w, c->sb + (start - c->base), (size_t)(c->end - start));
	index_and_encode(c, start, c->end);
	return fsize;
}

uint64_t
gc_out_bytes(const gc_comp *c)
{
	return c->w.file_bytes + c->e.out_len
			+ (c->e.chunk_open ? lz_chunk_bytes(&c->e) : 0);
}

uint64_t
gc_close(gc_comp *c)
{
	ensure_space(c, 2048);
	memset(c->sb + (c->end - c->base), 0, 1024 + 64);
	gxz_xzw_data(&c->w, c->sb + (c->end - c->base), 1024);
	const uint64_t start = c->end;
	c->end += 1024;
	index_and_encode(c, start, c->end);
	lz_finish(&c->e, true);
	gxz_xzw_lzma2(&c->w, c->e.out, c->e.out_len);
	lz_consume_out(&c->e);
	gxz_xzw_close(&c->w);
	const uint64_t bytes = c->w.file_bytes;
	if (gxz_verbose) {
		const lz_enc *e = &c->e;
		const gx_parse *ps = &c->ps;
		fprintf(stderr, "bxz: symbols lit=%llu match=%llu rep0=%llu rep1=%llu "
				"rep2=%llu rep3=%llu shortrep=%llu; anchors %llu/%llu; "
				"text %.2f s, dna %.2f s; text %llu->%llu B, dna %llu->%llu B\n",
				(unsigned long long)e->n_lit,
				(unsigned long long)e->n_match,
				(unsigned long long)e->n_rep[0],
				(unsigned long long)e->n_rep[1],
				(unsigned long long)e->n_rep[2],
				(unsigned long long)e->n_rep[3],
				(unsigned long long)e->n_shortrep,
				(unsigned long long)ps->n_anchor_hits,
				(unsigned long long)ps->n_anchor_lookups,
				ps->t_text, ps->t_dna,
				(unsigned long long)ps->raw_text,
				(unsigned long long)ps->bytes_text,
				(unsigned long long)ps->raw_dna,
				(unsigned long long)ps->bytes_dna);
		if (gxz_verbose > 1)
			fprintf(stderr, "bxz: text cycles %.3g (search %.3g = %.0f%%), %.1f cyc/byte\n",
					(double)ps->cyc_text, (double)ps->cyc_search,
					100.0 * (double)ps->cyc_search / (double)(ps->cyc_text + 1),
					(double)ps->cyc_text / (double)(ps->raw_text + 1));
#ifdef GXZ_PROFILE
		{
			extern uint64_t gxz_prof[8];
			// Shares of the text time (counter units differ by host).
			const double tb = (double)(c->ps.cyc_text + 1) / 100.0;
			fprintf(stderr, "bxz-prof text %%: replens %.1f lit %.1f "
					"relax-rep %.1f relax-match %.1f emit %.1f\n",
					gxz_prof[1] / tb, gxz_prof[2] / tb, gxz_prof[3] / tb,
					gxz_prof[4] / tb, gxz_prof[5] / tb);
		}
#endif
		if (gxz_verbose > 1)
			fprintf(stderr, "bxz: dna index sampling %.2f s, linking %.2f s; "
					"lazy: hashed %llu, inherited %llu positions\n",
					c->ix.t_pass1, c->ix.t_pass2,
					(unsigned long long)c->n_hashed,
					(unsigned long long)c->n_inherited);
	}
	gx_parse_free(&c->ps);
	gx_index_free(&c->ix);
	lz_free(&c->e);
	free(c->sb);
	free(c->dna.v);
	free(c->segs.v);
	memset(c, 0, sizeof(*c));
	return bytes;
}
