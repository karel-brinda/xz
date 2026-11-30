// SPDX-License-Identifier: 0BSD
#ifndef BXZ_COMPRESS_H
#define BXZ_COMPRESS_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef enum {
	BXZ_PRESET_DEFAULT = 0,
	BXZ_PRESET_SMALL   = 1,
	BXZ_PRESET_FAST    = 2
} bxz_preset_mode;

typedef struct {
	const char *const *input_paths;
	const char *const *member_names;
	size_t num_inputs;
	const char *dir_prefix;
	const char *output_path;
	bxz_preset_mode preset;
	uint32_t level;
	uint32_t threads;
	uint64_t batch_size_bytes;
} bxz_config;

/// Compress all genomes into one or more MiniPhy-style .tar.xz archives.
/// Returns 0 on success, non-zero on error.
int bxz_compress_archive(const bxz_config *cfg);

#endif // BXZ_COMPRESS_H
