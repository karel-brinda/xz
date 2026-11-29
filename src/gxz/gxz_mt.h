// SPDX-License-Identifier: 0BSD
// gxz: continuous-dictionary multi-threaded compression.

#ifndef GXZ_MT_H
#define GXZ_MT_H

#include "gxz_enc.h"

void gxz_run_mt(const gxz_options *opt, const char *const *genomes, size_t n,
		gxz_stats *st);

#endif
