// SPDX-License-Identifier: 0BSD
#ifndef BXZ_USTAR_H
#define BXZ_USTAR_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/// Build a deterministic 512-byte POSIX ustar header for a regular file.
/// Returns false on success, true if member_name cannot fit in ustar (name+prefix).
bool bxz_ustar_make_header(uint8_t hdr[512], const char *member_name, uint64_t size);

/// Compute the NUL-padding length (0..511) required after `size` payload bytes.
static inline size_t
bxz_ustar_pad_len(uint64_t size)
{
	const size_t rem = (size_t)(size & 511u);
	return rem ? (512u - rem) : 0u;
}

#endif // BXZ_USTAR_H
