// SPDX-License-Identifier: 0BSD
//
// lzstat - development tool: decode a single-block .xz (LZMA2) file and
// report where the compressed bits go, by symbol type (literal, match,
// rep0, rep1-3, short rep) and by data class (FASTA sequence vs. text).
//
// Build: cc -O2 -o lzstat src/gxz/bench/lzstat.c -lm
// Usage: lzstat file.tar.xz

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Ring of decoded bytes: 2 GiB (the largest LZMA2 dictionary used here is
// 1536 MiB); only the part that a stream reaches is touched.
#define DICT (1u << 31)

static uint8_t *in;
static size_t in_len, ip;
static uint8_t *dict;
static uint64_t pos;

static uint32_t rc_range, rc_code;
static double cur_bits;
static double lg[2049];

static inline unsigned
bit(uint16_t *prob)
{
	uint32_t p = *prob;
	uint32_t bound = (rc_range >> 11) * p;
	unsigned b;
	if (rc_code < bound) {
		rc_range = bound;
		*prob = (uint16_t)(p + ((2048 - p) >> 5));
		cur_bits += lg[p];
		b = 0;
	} else {
		rc_range -= bound;
		rc_code -= bound;
		*prob = (uint16_t)(p - (p >> 5));
		cur_bits += lg[2048 - p];
		b = 1;
	}
	if (rc_range < (1u << 24)) {
		rc_range <<= 8;
		rc_code = (rc_code << 8) | in[ip++];
	}
	return b;
}

static inline unsigned
direct(unsigned n)
{
	unsigned v = 0;
	while (n--) {
		rc_range >>= 1;
		unsigned b = rc_code >= rc_range;
		if (b)
			rc_code -= rc_range;
		v = (v << 1) | b;
		cur_bits += 1.0;
		if (rc_range < (1u << 24)) {
			rc_range <<= 8;
			rc_code = (rc_code << 8) | in[ip++];
		}
	}
	return v;
}

static unsigned
tree(uint16_t *probs, unsigned n)
{
	unsigned m = 1;
	for (unsigned i = 0; i < n; ++i)
		m = (m << 1) | bit(&probs[m]);
	return m - (1u << n);
}

static unsigned
rtree(uint16_t *probs, unsigned n)
{
	unsigned m = 1, v = 0;
	for (unsigned i = 0; i < n; ++i) {
		unsigned b = bit(&probs[m]);
		m = (m << 1) | b;
		v |= b << i;
	}
	return v;
}

typedef struct {
	uint16_t choice, choice2, low[16][8], mid[16][8], high[256];
} lenm;

static struct {
	uint16_t is_match[12][16], is_rep[12], is_rep0[12], is_rep1[12],
		is_rep2[12], is_rep0_long[12][16], dist_slot[4][64],
		dist_special[128], dist_align[16];
	lenm ml, rl;
	uint16_t lit[0x300 << 4];
} m;

static unsigned
declen(lenm *l, unsigned ps)
{
	if (!bit(&l->choice))
		return 2 + tree(l->low[ps], 3);
	if (!bit(&l->choice2))
		return 10 + tree(l->mid[ps], 3);
	return 18 + tree(l->high, 8);
}

enum { T_LIT, T_MATCH, T_REP0, T_REPN, T_SREP, NT };
static const char *const tname[NT] = { "literal", "match", "rep0",
		"rep1-3", "shortrep" };
static struct { uint64_t n, bytes; double bits; } st[2][NT];
static struct { uint64_t n, bytes; double bits; } mh[2][10];
// New-distance matches in DNA: counts by length and by distance slot per
// length state (printed with LZSTAT_HIST=1), from which the price tables
// of the match regime in gxz_enc.c were derived.
static uint64_t hist_len[274];
static uint64_t hist_slot[4][64];

int
main(int argc, char **argv)
{
	if (argc != 2 && argc != 4) {
		fprintf(stderr, "usage: lzstat file.xz [dump_start dump_end]\n");
		return 2;
	}
	const uint64_t dump0 = argc == 4 ? strtoull(argv[2], NULL, 10) : 0;
	const uint64_t dump1 = argc == 4 ? strtoull(argv[3], NULL, 10) : 0;
	uint64_t lit_run = 0;
	double lit_bits = 0;
	FILE *f = fopen(argv[1], "rb");
	if (!f) {
		perror(argv[1]);
		return 1;
	}
	fseek(f, 0, SEEK_END);
	in_len = (size_t)ftell(f);
	fseek(f, 0, SEEK_SET);
	in = malloc(in_len + 16);
	if (fread(in, 1, in_len, f) != in_len)
		return 1;
	fclose(f);
	dict = calloc(DICT, 1);
	for (int i = 1; i <= 2048; ++i)
		lg[i] = -log2(i / 2048.0);

	ip = 12;
	ip += ((size_t)in[ip] + 1) * 4; // block header

	unsigned lc = 3, lp = 0, pb = 2;
	unsigned state = 0;
	uint32_t rep[4] = { 1, 1, 1, 1 };
	// class tracking: 1 = inside a sequence line
	int in_header = 0, at_bol = 1;
	uint64_t chunks = 0, resets = 0, dict_resets = 0, raw_chunks = 0;

	for (;;) {
		unsigned c = in[ip++];
		if (c == 0)
			break;
		if (c < 0x80) {
			// Uncompressed chunk: 0x01 resets the dictionary, 0x02
			// keeps it; anything else is not LZMA2.
			if (c == 1) {
				++dict_resets;
			} else if (c != 2) {
				fprintf(stderr, "%s: invalid LZMA2 control byte 0x%02X\n",
					argv[1], c);
				return 1;
			}
			unsigned n = ((unsigned)in[ip] << 8 | in[ip + 1]) + 1;
			ip += 2;
			for (unsigned i = 0; i < n; ++i)
				dict[pos++ & (DICT - 1)] = in[ip++];
			++chunks;
			++raw_chunks;
			continue;
		}
		++chunks;
		unsigned usize = ((c & 0x1F) << 16 | (unsigned)in[ip] << 8
				| in[ip + 1]) + 1;
		unsigned csize = ((unsigned)in[ip + 2] << 8 | in[ip + 3]) + 1;
		ip += 4;
		unsigned mode = (c >> 5) & 3;
		if (mode >= 2) {
			unsigned d = in[ip++];
			lc = d % 9;
			d /= 9;
			lp = d % 5;
			pb = d / 5;
		}
		if (mode >= 1) {
			uint16_t *p = (uint16_t *)&m;
			for (size_t i = 0; i < sizeof(m) / 2; ++i)
				p[i] = 1024;
			state = 0;
			rep[0] = rep[1] = rep[2] = rep[3] = 1;
			++resets;
		}
		if (mode == 3)
			++dict_resets;
		size_t cend = ip + csize;
		rc_range = 0xFFFFFFFFu;
		rc_code = (uint32_t)in[ip + 1] << 24 | (uint32_t)in[ip + 2] << 16
				| (uint32_t)in[ip + 3] << 8 | in[ip + 4];
		ip += 5;
		uint64_t uend = pos + usize;

		while (pos < uend) {
			unsigned ps = (unsigned)pos & ((1u << pb) - 1);
			cur_bits = 0;
			unsigned type, len = 1;
			uint32_t dist = 0;
			if (!bit(&m.is_match[state][ps])) {
				unsigned prev = pos ? dict[(pos - 1) & (DICT - 1)] : 0;
				uint16_t *pr = m.lit + 0x300 * ((((unsigned)pos
						& ((1u << lp) - 1)) << lc)
						| (prev >> (8 - lc)));
				unsigned sym = 1;
				if (state < 7) {
					while (sym < 0x100)
						sym = (sym << 1) | bit(&pr[sym]);
				} else {
					unsigned mb = dict[(pos - rep[0]) & (DICT - 1)];
					unsigned offs = 0x100;
					do {
						mb <<= 1;
						unsigned mbit = mb & offs;
						unsigned b = bit(&pr[offs + mbit + sym]);
						sym = (sym << 1) | b;
						offs &= b ? mbit : ~mbit;
					} while (sym < 0x100);
				}
				dict[pos & (DICT - 1)] = (uint8_t)sym;
				state = state <= 3 ? 0 : (state <= 9 ? state - 3
						: state - 6);
				type = T_LIT;
			} else if (!bit(&m.is_rep[state])) {
				len = declen(&m.ml, ps);
				state = state < 7 ? 7 : 10;
				unsigned slot = tree(m.dist_slot[len < 6 ? len - 2
						: 3], 6);
				uint32_t d0 = slot;
				if (slot >= 4) {
					unsigned nd = (slot >> 1) - 1;
					d0 = (2 | (slot & 1)) << nd;
					if (slot < 14)
						d0 += rtree(m.dist_special + d0 - slot - 1,
								nd);
					else {
						d0 += direct(nd - 4) << 4;
						d0 += rtree(m.dist_align, 4);
					}
				}
				rep[3] = rep[2];
				rep[2] = rep[1];
				rep[1] = rep[0];
				rep[0] = d0 + 1;
				dist = rep[0];
				type = T_MATCH;
			} else {
				type = T_REP0;
				int shortrep = 0;
				if (!bit(&m.is_rep0[state])) {
					if (!bit(&m.is_rep0_long[state][ps]))
						shortrep = 1;
				} else {
					uint32_t d;
					if (!bit(&m.is_rep1[state])) {
						d = rep[1];
					} else {
						if (!bit(&m.is_rep2[state])) {
							d = rep[2];
						} else {
							d = rep[3];
							rep[3] = rep[2];
						}
						rep[2] = rep[1];
					}
					rep[1] = rep[0];
					rep[0] = d;
					type = T_REPN;
				}
				dist = rep[0];
				if (shortrep) {
					state = state < 7 ? 9 : 11;
					type = T_SREP;
				} else {
					len = declen(&m.rl, ps);
					state = state < 7 ? 8 : 11;
				}
			}

			// class of the first produced byte
			if (type != T_LIT)
				for (unsigned i = 0; i < len; ++i)
					dict[(pos + i) & (DICT - 1)]
						= dict[(pos + i - dist) & (DICT - 1)];
			unsigned b0 = dict[pos & (DICT - 1)];
			int cls;
			if (in_header || at_bol)
				cls = (at_bol && !in_header && b0 != '>'
						&& ((b0 >= 'A' && b0 <= 'Z'))) ? 1 : 0;
			else
				cls = b0 == '\n' || b0 == 0 ? 0 : 1;
			for (unsigned i = 0; i < len; ++i) {
				unsigned b = dict[(pos + i) & (DICT - 1)];
				if (at_bol) {
					in_header = !(b >= 'A' && b <= 'Z');
					at_bol = 0;
				}
				if (b == '\n') {
					at_bol = 1;
					in_header = 0;
				} else if (b == 0) {
					at_bol = 1;
				}
			}
			if (pos >= dump0 && pos < dump1) {
				if (type == T_LIT) {
					++lit_run;
					lit_bits += cur_bits;
				} else {
					if (lit_run)
						printf("%12llu  lit x%llu  %.1f bits\n",
							(unsigned long long)(pos - lit_run),
							(unsigned long long)lit_run, lit_bits);
					lit_run = 0;
					lit_bits = 0;
					char prev[25];
					unsigned k = 0;
					for (; k < 24 && k < len; ++k) {
						unsigned ch = dict[(pos + k) & (DICT - 1)];
						prev[k] = (ch >= 32 && ch < 127) ? (char)ch : '.';
					}
					prev[k] = 0;
					printf("%12llu  %-8s len=%-4u dist=%-9u %.1f bits  %s\n",
						(unsigned long long)pos, tname[type], len,
						dist, cur_bits, prev);
				}
			}
			pos += len;

			st[cls][type].n++;
			st[cls][type].bytes += len;
			st[cls][type].bits += cur_bits;
			if (type == T_MATCH) {
				static const unsigned lim[10] = { 3, 8, 16, 24, 32, 64,
						128, 272, 273, 100000 };
				unsigned b = 0;
				while (len > lim[b])
					++b;
				if (cls == 1) {
					uint32_t d0 = dist - 1, slot;
					if (d0 < 4) {
						slot = d0;
					} else {
						unsigned hb = 31 - (unsigned)__builtin_clz(d0);
						slot = 2 * hb + ((d0 >> (hb - 1)) & 1);
					}
					++hist_len[len];
					++hist_slot[len < 6 ? len - 2 : 3][slot];
				}
				mh[cls][b].n++;
				mh[cls][b].bytes += len;
				mh[cls][b].bits += cur_bits;
			}
		}
		ip = cend;
	}

	printf("%s: %llu bytes, %llu chunks, %llu state resets, "
			"%llu dict resets, lc=%u lp=%u pb=%u, "
			"%llu uncompressed chunks\n", argv[1],
			(unsigned long long)pos, (unsigned long long)chunks,
			(unsigned long long)resets,
			(unsigned long long)dict_resets, lc, lp, pb,
			(unsigned long long)raw_chunks);
	double total = 0;
	for (int c = 0; c < 2; ++c)
		for (int t = 0; t < NT; ++t)
			total += st[c][t].bits;
	for (int c = 1; c >= 0; --c) {
		double cb = 0;
		for (int t = 0; t < NT; ++t)
			cb += st[c][t].bits;
		printf("%s: %.0f B (%.1f%%)\n", c ? "DNA " : "TEXT", cb / 8,
				100 * cb / total);
		for (int t = 0; t < NT; ++t)
			if (st[c][t].n)
				printf("  %-8s n=%-9llu bytes=%-11llu out=%-9.0f B "
					"bits/sym=%.2f\n", tname[t],
					(unsigned long long)st[c][t].n,
					(unsigned long long)st[c][t].bytes,
					st[c][t].bits / 8,
					st[c][t].bits / (double)st[c][t].n);
		static const char *const lab[10] = { "2-3", "4-8", "9-16",
				"17-24", "25-32", "33-64", "65-128", "129-272",
				"273", ">273" };
		for (int b = 0; b < 10; ++b)
			if (mh[c][b].n)
				printf("    match len %-8s n=%-8llu bytes=%-10llu "
					"bits/sym=%.2f\n", lab[b],
					(unsigned long long)mh[c][b].n,
					(unsigned long long)mh[c][b].bytes,
					mh[c][b].bits / (double)mh[c][b].n);
	}
	if (getenv("LZSTAT_HIST") != NULL) {
		uint64_t tl = 0;
		for (int l = 2; l <= 273; ++l)
			tl += hist_len[l];
		printf("DNA new-distance matches by length (n=%llu): len:permille\n",
				(unsigned long long)tl);
		for (int l = 2; l <= 40; ++l)
			printf(" %d:%.1f", l, 1000.0 * (double)hist_len[l] / (double)tl);
		printf("\n");
		for (int ls = 0; ls < 4; ++ls) {
			uint64_t ts = 0;
			for (int k = 0; k < 64; ++k)
				ts += hist_slot[ls][k];
			printf("slots, length state %d (n=%llu): slot:permille\n", ls,
					(unsigned long long)ts);
			for (int k = 0; k < 64; ++k)
				if (hist_slot[ls][k])
					printf(" %d:%.1f", k, 1000.0
						* (double)hist_slot[ls][k] / (double)ts);
			printf("\n");
		}
	}
	return 0;
}
