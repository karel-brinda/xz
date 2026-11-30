// SPDX-License-Identifier: 0BSD
// NEON sampling kernel vs. scalar kernel (see kernels.h). Usage:
//   python3 extract.py ../../src/gxz/gxz_index.c > kernels.h
//   cc -O1 -o neon_test test.c && ./neon_test [fasta ...]
// Exit status 0 iff all comparisons agree.
#include <stdio.h>
#include <stdlib.h>
#include "kernels.h"

static int
compare(const uint8_t *s, size_t n, uint32_t sb, const char *what)
{
	uint32_t *o1 = malloc((n + 64) * 4), *k1 = malloc((n + 64) * 4);
	uint32_t *o2 = malloc((n + 64) * 4), *k2 = malloc((n + 64) * 4);
	size_t q = 0;
	size_t n1 = sample_scalar(s, n, 0, sb, o1, k1, 0);
	size_t n2 = sample_neon(s, n, sb, o2, k2, &q);
	n2 = sample_scalar(s, n, q, sb, o2, k2, n2);
	int bad = n1 != n2;
	for (size_t i = 0; !bad && i < n1; ++i)
		bad = o1[i] != o2[i] || k1[i] != k2[i];
	if (bad)
		fprintf(stderr, "MISMATCH %s n=%zu sb=%u: scalar %zu, neon %zu\n",
				what, n, sb, n1, n2);
	free(o1); free(k1); free(o2); free(k2);
	return bad;
}

int
main(int argc, char **argv)
{
	int bad = 0, tests = 0;
	static const char al[] = "ACGTNacgtnRYKM";
	uint32_t x = 12345;
	for (int t = 0; t < 2000; ++t) {
		const size_t n = (size_t)(t % 300) + (t > 1000 ? 4096 : 0);
		uint8_t *s = malloc(n + 64);
		for (size_t i = 0; i < n; ++i) {
			x = x * 1664525u + 1013904223u;
			s[i] = (uint8_t)(t & 1 ? al[(x >> 24) % 4] : al[(x >> 24) % 14]);
		}
		for (uint32_t sb = 0; sb <= 5; ++sb) {
			bad |= compare(s, n, sb, "random");
			++tests;
		}
		free(s);
	}
	for (int a = 1; a < argc; ++a) {
		FILE *f = fopen(argv[a], "rb");
		if (!f) { perror(argv[a]); return 2; }
		fseek(f, 0, SEEK_END);
		const size_t n = (size_t)ftell(f);
		fseek(f, 0, SEEK_SET);
		uint8_t *s = malloc(n + 64);
		if (fread(s, 1, n, f) != n) { perror(argv[a]); return 2; }
		fclose(f);
		for (uint32_t sb = 2; sb <= 4; ++sb) {
			bad |= compare(s, n, sb, argv[a]);
			++tests;
		}
		free(s);
	}
	printf("%d comparisons, %s\n", tests, bad ? "MISMATCH" : "all identical");
	return bad;
}
