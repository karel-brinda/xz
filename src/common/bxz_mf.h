// SPDX-License-Identifier: 0BSD
#ifndef BXZ_MF_H
#define BXZ_MF_H

// Internal match finder IDs for bxz (kept outside public lzma_mf_is_supported).
// Low nibble == 4 so mf_get_hash_bytes() returns 4.
#define BXZ_MF_DNA_FAST  ((lzma_match_finder)0x24)
#define BXZ_MF_DNA_SMALL ((lzma_match_finder)0x34)

// Common short tables (L1 / L2 resident)
#define BXZ_DNA_H2_BITS 10
#define BXZ_DNA_H3_BITS 16
#define BXZ_DNA_H4_BITS 16

#define BXZ_DNA_H2_SIZE (UINT32_C(1) << BXZ_DNA_H2_BITS)
#define BXZ_DNA_H3_SIZE (UINT32_C(1) << BXZ_DNA_H3_BITS)
#define BXZ_DNA_H4_SIZE (UINT32_C(1) << BXZ_DNA_H4_BITS)

#define BXZ_DNA_H2_OFF UINT32_C(0)
#define BXZ_DNA_H3_OFF (BXZ_DNA_H2_OFF + BXZ_DNA_H2_SIZE)
#define BXZ_DNA_H4_OFF (BXZ_DNA_H3_OFF + BXZ_DNA_H3_SIZE)
#define BXZ_DNA_H8_OFF (BXZ_DNA_H4_OFF + BXZ_DNA_H4_SIZE)

// FAST mode: no son[] array; 4-way H8 in L2 (4 MiB) + 2-way H12 (32 MiB)
#define BXZ_DNA_FAST_H8_BUCKETS_BITS  18
#define BXZ_DNA_FAST_H8_SLOTS         (UINT32_C(1) << (BXZ_DNA_FAST_H8_BUCKETS_BITS + 2))
#define BXZ_DNA_FAST_H12_BUCKETS_BITS 22
#define BXZ_DNA_FAST_H12_SLOTS        (UINT32_C(1) << (BXZ_DNA_FAST_H12_BUCKETS_BITS + 1))
#define BXZ_DNA_FAST_H12_OFF          (BXZ_DNA_H8_OFF + BXZ_DNA_FAST_H8_SLOTS)
#define BXZ_DNA_FAST_HASH_COUNT       (BXZ_DNA_FAST_H12_OFF + BXZ_DNA_FAST_H12_SLOTS)

// SMALL mode: H8 chain (1 MiB heads + cyclic_size son[]) + 4-way H12 (32 MiB)
#define BXZ_DNA_SMALL_H8_BITS         20
#define BXZ_DNA_SMALL_H8_SIZE         (UINT32_C(1) << BXZ_DNA_SMALL_H8_BITS)
#define BXZ_DNA_SMALL_H12_BUCKETS_BITS 21
#define BXZ_DNA_SMALL_H12_SLOTS       (UINT32_C(1) << (BXZ_DNA_SMALL_H12_BUCKETS_BITS + 2))
#define BXZ_DNA_SMALL_H12_OFF         (BXZ_DNA_H8_OFF + BXZ_DNA_SMALL_H8_SIZE)
#define BXZ_DNA_SMALL_HASH_COUNT      (BXZ_DNA_SMALL_H12_OFF + BXZ_DNA_SMALL_H12_SLOTS)

#endif // BXZ_MF_H
