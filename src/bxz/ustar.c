// SPDX-License-Identifier: 0BSD
#include "ustar.h"

#include <stdio.h>
#include <string.h>

static bool
split_ustar_name(const char *path, const char **name_out, size_t *name_len_out,
		const char **prefix_out, size_t *prefix_len_out)
{
	const size_t len = strlen(path);
	if (len <= 100) {
		*name_out = path;
		*name_len_out = len;
		*prefix_out = NULL;
		*prefix_len_out = 0;
		return false;
	}

	// Find a '/' split point where prefix <= 155 and name <= 100.
	const char *best = NULL;
	for (size_t i = 0; i < len; ++i) {
		if (path[i] == '/') {
			const size_t p_len = i;
			const size_t n_len = len - i - 1;
			if (p_len > 0 && p_len <= 155 && n_len > 0 && n_len <= 100)
				best = path + i;
		}
	}
	if (best == NULL)
		return true;

	*prefix_out = path;
	*prefix_len_out = (size_t)(best - path);
	*name_out = best + 1;
	*name_len_out = len - *prefix_len_out - 1;
	return false;
}

bool
bxz_ustar_make_header(uint8_t hdr[512], const char *member_name, uint64_t size)
{
	if (size > UINT64_C(077777777777)) // 11 octal digits max
		return true;

	const char *name = NULL;
	const char *prefix = NULL;
	size_t name_len = 0;
	size_t prefix_len = 0;
	if (split_ustar_name(member_name, &name, &name_len, &prefix, &prefix_len))
		return true;

	memset(hdr, 0, 512);

	memcpy(hdr + 0, name, name_len);
	memcpy(hdr + 100, "0000644", 7);
	memcpy(hdr + 108, "0000000", 7);
	memcpy(hdr + 116, "0000000", 7);

	char size_buf[12];
	snprintf(size_buf, sizeof(size_buf), "%011llo",
			(unsigned long long)size);
	memcpy(hdr + 124, size_buf, 11);

	memcpy(hdr + 136, "00000000000", 11);
	memset(hdr + 148, ' ', 8); // Checksum placeholder
	hdr[156] = '0';            // Regular file
	memcpy(hdr + 257, "ustar", 6);
	memcpy(hdr + 263, "00", 2);
	if (prefix_len > 0)
		memcpy(hdr + 345, prefix, prefix_len);

	uint32_t sum = 0;
	for (size_t i = 0; i < 512; ++i)
		sum += hdr[i];

	char chk_buf[8];
	snprintf(chk_buf, sizeof(chk_buf), "%06o", (unsigned)sum);
	memcpy(hdr + 148, chk_buf, 6);
	hdr[154] = '\0';
	hdr[155] = ' ';

	return false;
}
