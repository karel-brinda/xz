// SPDX-License-Identifier: 0BSD
#ifndef BXZ_FASTA_H
#define BXZ_FASTA_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
	uint8_t *data;
	size_t len;
	size_t cap;
	uint8_t *raw;
	size_t raw_cap;
} bxz_fasta_buf;

void bxz_fasta_buf_init(bxz_fasta_buf *fb);
void bxz_fasta_buf_free(bxz_fasta_buf *fb);

/// Read (raw or .gz) and MiniPhy-normalize a genome FASTA file into fb->data[0..fb->len).
/// Returns false on success, true on I/O or allocation error (prints message to stderr).
bool bxz_fasta_read_normalize(bxz_fasta_buf *fb, const char *path);

#endif // BXZ_FASTA_H
