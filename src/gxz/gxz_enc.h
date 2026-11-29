// SPDX-License-Identifier: 0BSD
// gxz: archive driver and encoder interfaces.

#ifndef GXZ_ENC_H
#define GXZ_ENC_H

#include "gxz.h"

typedef enum {
	GXZ_PRESET_DEFAULT = 0,
	GXZ_PRESET_SMALL = 1,
	GXZ_PRESET_FAST = 2,
} gxz_preset;

typedef struct {
	int threads;
	gxz_preset preset;
	int level;
	uint64_t batch_size;    // 0 = single archive
	const char *dir;        // NULL = bare basenames
	const char *output;     // "-" = stdout
} gxz_options;

typedef struct {
	uint64_t fasta_bytes;   // raw input bytes (after gunzip)
	uint64_t tar_bytes;     // uncompressed tar stream bytes
	uint64_t xz_bytes;      // compressed output bytes (all archives)
	size_t archives;
} gxz_stats;

const char *gxz_liblzma_version(void);

void gxz_run(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st);

#endif
