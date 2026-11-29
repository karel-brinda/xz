// SPDX-License-Identifier: 0BSD
// bxz ("bacterial xz", formerly gxz): genome .tar.xz archiver
// (xz-bact benchmark, stage1-claude-opus-5.5-extra)

#ifndef GXZ_H
#define GXZ_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>

#define GXZ_VERSION "0.4.0"

#define GXZ_TAR_BLOCK 512

// ---------------------------------------------------------------------------
// Utilities
// ---------------------------------------------------------------------------

void gxz_die(const char *fmt, ...) __attribute__((noreturn, format(printf, 1, 2)));
void *gxz_malloc(size_t n);
void *gxz_realloc(void *p, size_t n);
double gxz_now(void);

extern int gxz_verbose;

// ---------------------------------------------------------------------------
// Genome input: read raw or .gz FASTA and normalize to MiniPhy form
// (single-line uppercase sequences, verbatim headers).
// ---------------------------------------------------------------------------

typedef struct {
	uint8_t *raw;      // raw (decompressed) file bytes
	size_t raw_len;
	size_t raw_cap;
} gxz_rawbuf;

/// Read the entire file (transparently gunzipping .gz/gzip-magic input).
void gxz_read_file(const char *path, gxz_rawbuf *rb);

/// Upper bound of the normalized size of raw input of length n containing
/// `n_gt` '>' characters.
size_t gxz_norm_bound(size_t n);

/// Normalize FASTA `in` into `out` (capacity >= gxz_norm_bound(in_len)).
/// Returns the normalized length. If `hdr_cb` is non-NULL it is invoked
/// for every header line [start, end) (including '>' but excluding '\n')
/// in output coordinates.
typedef void (*gxz_hdr_cb)(void *ctx, size_t start, size_t end);
size_t gxz_normalize(const uint8_t *in, size_t in_len, uint8_t *out,
		gxz_hdr_cb hdr_cb, void *ctx);

/// True iff p[0..n) is already normalized (gxz_normalize would copy it
/// verbatim); reports header spans via hdr_cb as gxz_normalize does.
bool gxz_is_normalized(const uint8_t *p, size_t n, gxz_hdr_cb hdr_cb, void *ctx);

/// Open a genome file: returns 1 if gzip-compressed (caller decompresses with
/// gxz_read_file), 0 if plain; *size receives the file size.
int gxz_probe_file(const char *path, uint64_t *size);
/// Hint the kernel to read the file ahead asynchronously.
void gxz_prefetch_file(const char *path);
/// Read a plain file of known size into dst (exactly `size` bytes).
void gxz_read_plain(const char *path, uint8_t *dst, uint64_t size);

// ---------------------------------------------------------------------------
// ustar framing
// ---------------------------------------------------------------------------

/// Archive member name: "<dir>/<basename without .gz>" or "<basename>".
char *gxz_member_name(const char *path, const char *dir);

/// Write a POSIX ustar header for a regular file into `hdr`.
/// Returns the number of bytes written (512, or more when a PAX extended
/// header is required for an over-long path).
size_t gxz_tar_header(uint8_t *hdr, size_t hdr_cap, const char *name,
		uint64_t size);

#endif
