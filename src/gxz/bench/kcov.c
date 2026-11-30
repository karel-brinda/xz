// SPDX-License-Identifier: 0BSD
//
// kcov: where could the sequence of an ordered genome list be copied from?
//
// For every sampled k-mer of the stream (canonical sampling: a k-mer and
// its reverse complement are sampled together) the tool asks whether the
// same k-mer occurred earlier in the stream
//   A  on the same strand within the last W bytes (what an LZ77 coder with
//      a W-byte window and forward copies can reach, e.g. xz -9: 64 MiB),
//   B  on the same strand, but only further back than W,
//   C  only as its reverse complement, within the last W bytes,
//   D  only as its reverse complement, further back than W,
//   E  nowhere (novel sequence),
// and prints the share of each class. Classes are exclusive and tested in
// this order. B + D is what a reference without a window limit adds,
// C + D what reverse-complement matching adds.
//
// The stream offset of a base is its offset in the concatenation of the
// input files (FASTA headers and line feeds included), which differs from
// the tar stream by 512-byte headers and padding only.
//
// Build: cc -O2 -o kcov src/gxz/bench/kcov.c -lz
// Usage: kcov [-k K] [-m MOD] [-w WINDOW_MIB] genome_list.txt
//        (K <= 32, default 24; one k-mer in MOD is sampled, default 64;
//        window default 64 MiB; inputs raw or gzip FASTA)

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

static uint64_t
mix(uint64_t x)
{
	x ^= x >> 30;
	x *= UINT64_C(0xBF58476D1CE4E5B9);
	x ^= x >> 27;
	x *= UINT64_C(0x94D049BB133111EB);
	x ^= x >> 31;
	return x;
}

typedef struct {
	uint64_t key; // mixed forward k-mer, 0 = empty
	uint64_t pos; // stream offset of its last occurrence
} slot_t;

static slot_t *tab;
static uint64_t tab_mask, tab_n;

static slot_t *
tab_find(uint64_t key)
{
	uint64_t i = key & tab_mask;
	while (tab[i].key != 0 && tab[i].key != key)
		i = (i + 1) & tab_mask;
	return &tab[i];
}

static void
tab_grow(void)
{
	slot_t *old = tab;
	const uint64_t on = tab_mask + 1;
	tab = calloc((size_t)(on * 2), sizeof(slot_t));
	if (tab == NULL) {
		fprintf(stderr, "kcov: out of memory\n");
		exit(1);
	}
	tab_mask = on * 2 - 1;
	for (uint64_t i = 0; i < on; ++i)
		if (old[i].key != 0)
			*tab_find(old[i].key) = old[i];
	free(old);
}

int
main(int argc, char **argv)
{
	unsigned k = 24;
	uint64_t mod = 64;
	uint64_t window = (uint64_t)64 << 20;
	int a = 1;
	for (; a + 1 < argc && argv[a][0] == '-'; a += 2) {
		if (argv[a][1] == 'k')
			k = (unsigned)atoi(argv[a + 1]);
		else if (argv[a][1] == 'm')
			mod = (uint64_t)atoll(argv[a + 1]);
		else if (argv[a][1] == 'w')
			window = (uint64_t)atoll(argv[a + 1]) << 20;
	}
	if (a >= argc || k < 8 || k > 32 || mod == 0) {
		fprintf(stderr, "usage: kcov [-k K] [-m MOD] [-w WINDOW_MIB] "
				"genome_list.txt\n");
		return 2;
	}
	FILE *lf = fopen(argv[a], "r");
	if (lf == NULL) {
		perror(argv[a]);
		return 1;
	}

	tab_mask = ((uint64_t)1 << 22) - 1;
	tab = calloc((size_t)(tab_mask + 1), sizeof(slot_t));
	const uint64_t kmask = k == 32 ? ~UINT64_C(0)
			: (UINT64_C(1) << (2 * k)) - 1;
	int8_t code[256];
	memset(code, -1, sizeof(code));
	code['A'] = code['a'] = 0;
	code['C'] = code['c'] = 1;
	code['G'] = code['g'] = 2;
	code['T'] = code['t'] = 3;

	uint64_t cls[5] = { 0, 0, 0, 0, 0 };
	// The same classes for the genomes after the first 10% of the list
	// are not separated here: the first genome is novel by definition
	// and is reported on its own.
	uint64_t first[5] = { 0, 0, 0, 0, 0 };
	uint64_t off = 0, bases = 0, ngen = 0;
	size_t cap = 1 << 24;
	uint8_t *buf = malloc(cap);
	char path[8192];

	while (fgets(path, sizeof(path), lf) != NULL) {
		size_t pl = strcspn(path, "\r\n");
		path[pl] = '\0';
		if (pl == 0)
			continue;
		gzFile g = gzopen(path, "rb");
		if (g == NULL) {
			perror(path);
			return 1;
		}
		size_t n = 0;
		for (;;) {
			if (cap - n < (1 << 20)) {
				cap *= 2;
				buf = realloc(buf, cap);
			}
			const int r = gzread(g, buf + n, (unsigned)(cap - n));
			if (r <= 0)
				break;
			n += (size_t)r;
		}
		gzclose(g);
		uint64_t *const acc = ngen == 0 ? first : cls;
		++ngen;

		uint64_t fw = 0, rc = 0;
		unsigned have = 0;
		int in_header = 0;
		for (size_t i = 0; i < n; ++i) {
			const uint8_t c = buf[i];
			if (c == '>') {
				in_header = 1;
				have = 0;
				continue;
			}
			if (c == '\n') {
				in_header = 0;
				continue;
			}
			if (in_header || c == '\r')
				continue;
			const int v = code[c];
			if (v < 0) {
				have = 0;
				continue;
			}
			++bases;
			fw = ((fw << 2) | (uint64_t)v) & kmask;
			rc = (rc >> 2) | ((uint64_t)(3 - v) << (2 * (k - 1)));
			if (++have < k)
				continue;
			uint64_t hf = mix(fw), hr = mix(rc);
			if ((hf < hr ? hf : hr) % mod != 0)
				continue;
			if (hf == 0)
				hf = 1;
			if (hr == 0)
				hr = 1;
			const uint64_t pos = off + i;
			slot_t *sf = tab_find(hf);
			const slot_t *sr = tab_find(hr);
			if (sf->key != 0 && pos - sf->pos <= window)
				++acc[0];
			else if (sf->key != 0)
				++acc[1];
			else if (sr->key != 0 && pos - sr->pos <= window)
				++acc[2];
			else if (sr->key != 0)
				++acc[3];
			else
				++acc[4];
			if (sf->key == 0) {
				sf->key = hf;
				sf->pos = pos;
				if (++tab_n * 10 > (tab_mask + 1) * 6)
					tab_grow();
			} else {
				sf->pos = pos;
			}
		}
		off += n;
	}
	fclose(lf);

	static const char *const name[5] = {
		"A same strand, within window",
		"B same strand, beyond window",
		"C reverse complement only, within window",
		"D reverse complement only, beyond window",
		"E novel",
	};
	uint64_t tot = 0, tot1 = 0;
	for (int i = 0; i < 5; ++i) {
		tot += cls[i];
		tot1 += first[i];
	}
	printf("%s: %llu genomes, %llu bases, k=%u, 1/%llu sampled, window %llu MiB, "
			"%llu distinct sampled k-mers\n", argv[a],
			(unsigned long long)ngen, (unsigned long long)bases, k,
			(unsigned long long)mod, (unsigned long long)(window >> 20),
			(unsigned long long)tab_n);
	printf("first genome: %llu sampled k-mers, %.2f%% novel\n",
			(unsigned long long)tot1,
			tot1 ? 100.0 * (double)first[4] / (double)tot1 : 0.0);
	for (int i = 0; i < 5; ++i)
		printf("  %-42s %12llu  %7.3f%%\n", name[i],
				(unsigned long long)cls[i],
				tot ? 100.0 * (double)cls[i] / (double)tot : 0.0);
	const double x = tot ? (double)(tot - cls[0]) / (double)tot : 0.0;
	const double e = tot ? (double)cls[4] / (double)tot : 0.0;
	printf("  not reachable by forward copies in the window: %.3f%%; "
			"novel: %.3f%%; ratio %.2f\n", 100.0 * x, 100.0 * e,
			e > 0 ? x / e : 0.0);
	return 0;
}
