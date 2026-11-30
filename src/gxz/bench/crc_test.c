// SPDX-License-Identifier: 0BSD
//
// Checks gxz_crc64() against lzma_crc64() on random buffers: every length
// 0..2000 at eight alignments, chained calls with random split points,
// and reports the throughput of both on 256 MiB.
//
// cc -O2 -I src/liblzma/api -I src/gxz src/gxz/bench/crc_test.c \
//    src/gxz/gxz_crc.c build/liblzma.a -o crc_test

#include "gxz.h"

#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <lzma.h>

static uint64_t rs = UINT64_C(0x9E3779B97F4A7C15);

static uint64_t
rnd(void)
{
	rs ^= rs << 13;
	rs ^= rs >> 7;
	rs ^= rs << 17;
	return rs;
}

static double
now(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int
main(void)
{
	const size_t n = (size_t)256 << 20;
	uint8_t *b = malloc(n + 64);
	if (b == NULL)
		return 2;
	for (size_t i = 0; i < n + 64; i += 8) {
		const uint64_t r = rnd();
		memcpy(b + i, &r, 8);
	}
	unsigned long checks = 0;
	for (size_t al = 0; al < 8; ++al)
		for (size_t len = 0; len <= 2000; ++len) {
			const uint64_t seed = (len & 1) ? rnd() : 0;
			if (gxz_crc64(b + al, len, seed)
					!= lzma_crc64(b + al, len, seed)) {
				printf("MISMATCH al=%zu len=%zu\n", al, len);
				return 1;
			}
			++checks;
		}
	for (int it = 0; it < 2000; ++it) {
		const size_t off = rnd() % 4096;
		const size_t len = rnd() % (1 << 20);
		uint64_t a = 0;
		size_t done = 0;
		while (done < len) {
			size_t c = rnd() % 70000;
			if (c > len - done)
				c = len - done;
			a = gxz_crc64(b + off + done, c, a);
			done += c;
		}
		if (a != lzma_crc64(b + off, len, 0)) {
			printf("MISMATCH chained off=%zu len=%zu\n", off, len);
			return 1;
		}
		++checks;
	}
	double t0 = now();
	const uint64_t x = gxz_crc64(b, n, 0);
	double t1 = now();
	const uint64_t y = lzma_crc64(b, n, 0);
	double t2 = now();
	if (x != y) {
		printf("MISMATCH 256 MiB\n");
		return 1;
	}
	printf("OK %lu checks; gxz_crc64 %.0f MB/s, lzma_crc64 %.0f MB/s\n",
			checks + 1, (double)n / 1e6 / (t1 - t0),
			(double)n / 1e6 / (t2 - t1));
	free(b);
	return 0;
}
