// SPDX-License-Identifier: 0BSD
// gxz: .xz container writer (one Stream, one Block, CRC64).

#ifndef GXZ_XZ_H
#define GXZ_XZ_H

#include "gxz.h"

typedef struct {
	FILE *f;
	const char *path;
	uint64_t file_bytes;      // bytes written to the file so far
	uint64_t comp_bytes;      // LZMA2 bytes in the block
	uint64_t unc_bytes;       // uncompressed bytes
	uint64_t crc;
	uint32_t block_header_size;
} gxz_xzw;

void gxz_xzw_open(gxz_xzw *w, const char *path, uint32_t dict_size,
		uint32_t lc, uint32_t lp, uint32_t pb);
/// Append LZMA2 chunk bytes (including the final 0x00 end marker).
void gxz_xzw_lzma2(gxz_xzw *w, const uint8_t *p, size_t n);
/// Account uncompressed bytes for the integrity check (in stream order).
void gxz_xzw_data(gxz_xzw *w, const uint8_t *p, size_t n);
/// Account a chunk whose CRC64 was computed elsewhere (in stream order).
void gxz_xzw_data_crc(gxz_xzw *w, uint64_t crc, uint64_t n);
uint64_t gxz_crc64(const uint8_t *p, size_t n);
uint64_t gxz_crc64_combine(uint64_t crc1, uint64_t crc2, uint64_t len2);
/// Compare the accelerated CRC64 with liblzma's; returns the mismatch count.
int gxz_crc64_selftest(void);
void gxz_xzw_close(gxz_xzw *w);

#endif
