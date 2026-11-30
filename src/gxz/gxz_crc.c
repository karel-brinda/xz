// SPDX-License-Identifier: 0BSD
//
// bxz: CRC64 (ECMA-182, reflected; the .xz integrity check) of the tar
// stream.
//
// liblzma 5.8.4 computes CRC64 by carry-less multiplication on x86 only;
// on arm64 it falls back to the slice-by-four tables (~0.9 GB/s on an
// Apple M1), which made the checksum the largest single cost of bxz on
// clonal collections. This file folds the stream with the ARMv8 PMULL
// instruction instead: four 128-bit lanes are folded by 512 bits per
// 64 input bytes, merged, and reduced by Barrett reduction. The method
// and the constants for 128- and 512-bit folds are those of
// src/liblzma/check/crc_x86_clmul.h (Collin & Kurdyukov; after Gopal et
// al., "Fast CRC Computation for Generic Polynomials Using PCLMULQDQ
// Instruction", Intel 2009); each fold constant pair is
// { reflect(x^(d+63) mod P), reflect(x^(d-1) mod P) } for a fold
// distance of d bits.
//
// Without compile-time PMULL support the function is liblzma's.

#include "gxz.h"

#include <lzma.h>

#if defined(__aarch64__) && defined(__ARM_NEON) \
		&& (defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_CRYPTO)) \
		&& defined(__BYTE_ORDER__) \
		&& __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__ \
		&& (defined(__GNUC__) || defined(__clang__))

#include <arm_neon.h>

#define CRC_K128_LO UINT64_C(0xe05dd497ca393ae4)
#define CRC_K128_HI UINT64_C(0xdabe95afc7875f40)
#define CRC_K512_LO UINT64_C(0x6ae3efbb9dd441f3)
#define CRC_K512_HI UINT64_C(0x081f6054a7842df4)
#define CRC_MU UINT64_C(0x9c3e466c172963d5)
#define CRC_P UINT64_C(0x92d8af2baf0e1e84) // x^64 term handled by a shift


GXZ_INLINE uint64x2_t
crc_load(const uint8_t *p)
{
	return vreinterpretq_u64_u8(vld1q_u8(p));
}


/// v.lo * k.lo + v.hi * k.hi (carry-less)
GXZ_INLINE uint64x2_t
crc_fold(uint64x2_t v, poly64x2_t k)
{
	const poly64x2_t p = vreinterpretq_p64_u64(v);
	const uint64x2_t a = vreinterpretq_u64_p128(vmull_p64(
			vgetq_lane_p64(p, 0), vgetq_lane_p64(k, 0)));
	const uint64x2_t b = vreinterpretq_u64_p128(vmull_high_p64(p, k));
	return veorq_u64(a, b);
}


uint64_t
gxz_crc64(const uint8_t *buf, size_t size, uint64_t crc)
{
	if (size < 128)
		return lzma_crc64(buf, size, crc);

	const poly64x2_t k128 = vcombine_p64(vcreate_p64(CRC_K128_LO),
			vcreate_p64(CRC_K128_HI));
	const poly64x2_t k512 = vcombine_p64(vcreate_p64(CRC_K512_LO),
			vcreate_p64(CRC_K512_HI));

	uint64x2_t v0 = veorq_u64(crc_load(buf),
			vcombine_u64(vcreate_u64(~crc), vcreate_u64(0)));
	uint64x2_t v1 = crc_load(buf + 16);
	uint64x2_t v2 = crc_load(buf + 32);
	uint64x2_t v3 = crc_load(buf + 48);
	buf += 64;
	size -= 64;

	while (size >= 64) {
		v0 = veorq_u64(crc_fold(v0, k512), crc_load(buf));
		v1 = veorq_u64(crc_fold(v1, k512), crc_load(buf + 16));
		v2 = veorq_u64(crc_fold(v2, k512), crc_load(buf + 32));
		v3 = veorq_u64(crc_fold(v3, k512), crc_load(buf + 48));
		buf += 64;
		size -= 64;
	}

	// Merge the four lanes into one.
	v1 = veorq_u64(v1, crc_fold(v0, k128));
	v2 = veorq_u64(v2, crc_fold(v1, k128));
	uint64x2_t v = veorq_u64(v3, crc_fold(v2, k128));

	while (size >= 16) {
		v = veorq_u64(crc_fold(v, k128), crc_load(buf));
		buf += 16;
		size -= 16;
	}

	// 128 -> 64 bits: v.lo * x^(64+63) + v.hi
	const poly64x2_t vp = vreinterpretq_p64_u64(v);
	v = veorq_u64(vreinterpretq_u64_p128(vmull_p64(
				vgetq_lane_p64(vp, 0),
				vgetq_lane_p64(k128, 1))),
			vcombine_u64(vget_high_u64(v), vcreate_u64(0)));

	// Barrett reduction
	const uint64x2_t t1 = vreinterpretq_u64_p128(vmull_p64(
			vgetq_lane_p64(vreinterpretq_p64_u64(v), 0),
			vget_lane_p64(vcreate_p64(CRC_MU), 0)));
	const uint64x2_t t2 = vreinterpretq_u64_p128(vmull_p64(
			vgetq_lane_p64(vreinterpretq_p64_u64(t1), 0),
			vget_lane_p64(vcreate_p64(CRC_P), 0)));
	v = veorq_u64(v, vcombine_u64(vcreate_u64(0), vget_low_u64(t1)));
	v = veorq_u64(v, t2);
	crc = ~vgetq_lane_u64(v, 1);

	// The last < 16 bytes continue from the reduced value.
	return size == 0 ? crc : lzma_crc64(buf, size, crc);
}

#else

uint64_t
gxz_crc64(const uint8_t *buf, size_t size, uint64_t crc)
{
	return lzma_crc64(buf, size, crc);
}

#endif
