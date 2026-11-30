// SPDX-License-Identifier: 0BSD

///////////////////////////////////////////////////////////////////////////////
//
/// \file       crc64_arm64_clmul.h
/// \brief      CRC64 calculation on little-endian ARM64 using PMULL (CLMUL)
///
/// Uses the same 4-way 512-bit carryless folding and Barrett reduction
/// algorithm and ECMA-182 polynomial constants as crc_x86_clmul.h
/// (Intel white paper "Fast CRC Computation for Generic Polynomials Using
/// PCLMULQDQ Instruction", 2009; Lasse Collin & Ilya Kurdyukov).
//
///////////////////////////////////////////////////////////////////////////////

#ifndef LZMA_CRC64_ARM64_CLMUL_H
#define LZMA_CRC64_ARM64_CLMUL_H

#include <arm_neon.h>

#if defined(CRC64_GENERIC) && defined(CRC64_ARCH_OPTIMIZED)
#	if defined(__APPLE__) && defined(HAVE_SYSCTLBYNAME)
#		include <sys/sysctl.h>
#	elif defined(HAVE_GETAUXVAL) || defined(HAVE_ELF_AUX_INFO)
#		include <sys/auxv.h>
#		ifndef HWCAP_PMULL
#			define HWCAP_PMULL (1 << 4)
#		endif
#	endif
#endif

#if (defined(__GNUC__) || defined(__clang__)) && !defined(__EDG__)
#	define crc64_arm64_attr_target __attribute__((__target__("aes")))
#else
#	define crc64_arm64_attr_target
#endif

alignas(64)
static const uint8_t crc64_arm64_vmasks[64] = {
	0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
	0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
	0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
	0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
	0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07,
	0x08, 0x09, 0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,
	0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
	0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
};

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_set_u64x2(uint64_t hi, uint64_t lo)
{
	return vreinterpretq_u8_u64(
			vcombine_u64(vcreate_u64(lo), vcreate_u64(hi)));
}

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_keep_high_bytes(uint8x16_t v, size_t count)
{
	return vandq_u8(vld1q_u8(crc64_arm64_vmasks + count), v);
}

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_shift_left(uint8x16_t v, size_t amount)
{
	return vqtbl1q_u8(v, vld1q_u8(crc64_arm64_vmasks + 32 - amount));
}

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_shift_right(uint8x16_t v, size_t amount)
{
	return vqtbl1q_u8(v, vld1q_u8(crc64_arm64_vmasks + 32 + amount));
}

// Carryless multiply matching _mm_clmulepi64_si128(a, b, 0x00)
crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_clmul_00(uint8x16_t a, uint8x16_t b)
{
	const uint64x2_t au = vreinterpretq_u64_u8(a);
	const uint64x2_t bu = vreinterpretq_u64_u8(b);
	return vreinterpretq_u8_p128(vmull_p64(
			(poly64_t)vgetq_lane_u64(au, 0),
			(poly64_t)vgetq_lane_u64(bu, 0)));
}

// Carryless multiply matching _mm_clmulepi64_si128(a, b, 0x11)
crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_clmul_11(uint8x16_t a, uint8x16_t b)
{
	return vreinterpretq_u8_p128(vmull_high_p64(
			vreinterpretq_p64_u8(a),
			vreinterpretq_p64_u8(b)));
}

// Carryless multiply matching _mm_clmulepi64_si128(a, b, 0x10): a[0] * b[1]
crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_clmul_10(uint8x16_t a, uint8x16_t b)
{
	const uint64x2_t au = vreinterpretq_u64_u8(a);
	const uint64x2_t bu = vreinterpretq_u64_u8(b);
	return vreinterpretq_u8_p128(vmull_p64(
			(poly64_t)vgetq_lane_u64(au, 0),
			(poly64_t)vgetq_lane_u64(bu, 1)));
}

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_fold(uint8x16_t v, uint8x16_t k)
{
	return veorq_u8(crc64_arm64_clmul_00(v, k),
			crc64_arm64_clmul_11(v, k));
}

crc64_arm64_attr_target
static inline uint8x16_t
crc64_arm64_fold_xor(uint8x16_t v, uint8x16_t k, const uint8_t *buf)
{
	return veorq_u8(vld1q_u8(buf), crc64_arm64_fold(v, k));
}

crc64_arm64_attr_target
static uint64_t
crc64_arch_optimized(const uint8_t *buf, size_t size, uint64_t crc)
{
	if (size == 0)
		return crc;

	const uint8x16_t fold512 = crc64_arm64_set_u64x2(
			UINT64_C(0x081f6054a7842df4),
			UINT64_C(0x6ae3efbb9dd441f3));
	const uint8x16_t fold128 = crc64_arm64_set_u64x2(
			UINT64_C(0xdabe95afc7875f40),
			UINT64_C(0xe05dd497ca393ae4));
	const uint8x16_t mu_p = crc64_arm64_set_u64x2(
			UINT64_C(0x9c3e466c172963d5),
			UINT64_C(0x92d8af2baf0e1e84));
	const uint8x16_t zero = vdupq_n_u8(0);

	uint8x16_t v0, v1, v2, v3;

	crc = ~crc;

	if (size < 8) {
		uint64_t x = crc;
		size_t i = 0;

		if (size & 4) {
			x ^= read32le(buf);
			buf += 4;
			i = 32;
		}
		if (size & 2) {
			x ^= (uint64_t)read16le(buf) << i;
			buf += 2;
			i += 16;
		}
		if (size & 1)
			x ^= (uint64_t)*buf << i;

		v0 = crc64_arm64_set_u64x2(0, x);
		v0 = crc64_arm64_shift_left(v0, 8 - size);
	} else if (size < 16) {
		const uint64_t low = crc ^ read64le(buf);
		size -= 8;

		if (size > 0) {
			const size_t padding = 8 - size;
			const uint64_t high = read64le(buf + size) >> (padding * 8);
			v0 = crc64_arm64_set_u64x2(high, low);
			v0 = crc64_arm64_shift_left(v0, padding);

			v1 = vextq_u8(v0, zero, 8);
			v0 = crc64_arm64_clmul_10(v0, fold128);
			v0 = veorq_u8(v0, v1);
		} else {
			v0 = crc64_arm64_set_u64x2(0, low);
		}
	} else {
		v0 = crc64_arm64_set_u64x2(0, crc);
		v0 = veorq_u8(v0, vld1q_u8(buf));
		buf += 16;
		size -= 16;

		if (size >= 48) {
			v1 = vld1q_u8(buf);
			v2 = vld1q_u8(buf + 16);
			v3 = vld1q_u8(buf + 32);
			buf += 48;
			size -= 48;

			while (size >= 64) {
				v0 = crc64_arm64_fold_xor(v0, fold512, buf);
				v1 = crc64_arm64_fold_xor(v1, fold512, buf + 16);
				v2 = crc64_arm64_fold_xor(v2, fold512, buf + 32);
				v3 = crc64_arm64_fold_xor(v3, fold512, buf + 48);
				buf += 64;
				size -= 64;
			}

			v0 = veorq_u8(v1, crc64_arm64_fold(v0, fold128));
			v0 = veorq_u8(v2, crc64_arm64_fold(v0, fold128));
			v0 = veorq_u8(v3, crc64_arm64_fold(v0, fold128));
		}

		while (size >= 16) {
			v0 = crc64_arm64_fold_xor(v0, fold128, buf);
			buf += 16;
			size -= 16;
		}

		if (size > 0) {
			v1 = vld1q_u8(buf + size - 16);
			v1 = crc64_arm64_keep_high_bytes(v1, size);
			v1 = vorrq_u8(v1, crc64_arm64_shift_right(v0, size));
			v0 = crc64_arm64_shift_left(v0, 16 - size);
			v0 = veorq_u8(v1, crc64_arm64_fold(v0, fold128));
		}

		v1 = vextq_u8(v0, zero, 8);
		v0 = crc64_arm64_clmul_10(v0, fold128);
		v0 = veorq_u8(v0, v1);
	}

	// Barrett reduction for 65-bit ECMA-182 polynomial
	v1 = crc64_arm64_clmul_10(v0, mu_p);
	v2 = vextq_u8(zero, v1, 8);
	v1 = crc64_arm64_clmul_00(v1, mu_p);
	v0 = veorq_u8(v0, v2);
	v0 = veorq_u8(v0, v1);
	return ~vgetq_lane_u64(vreinterpretq_u64_u8(v0), 1);
}

#if defined(CRC64_GENERIC) && defined(CRC64_ARCH_OPTIMIZED)
static inline bool
is_arch_extension_supported(void)
{
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES)
	return true;
#elif defined(__APPLE__) && defined(HAVE_SYSCTLBYNAME)
	int has_pmull = 0;
	size_t sz = sizeof(has_pmull);
	if (sysctlbyname("hw.optional.arm.FEAT_PMULL", &has_pmull,
			&sz, NULL, 0) == 0 && has_pmull != 0)
		return true;
	sz = sizeof(has_pmull);
	if (sysctlbyname("hw.optional.arm.FEAT_AES", &has_pmull,
			&sz, NULL, 0) == 0 && has_pmull != 0)
		return true;
	return false;
#elif defined(HAVE_GETAUXVAL)
	return (getauxval(AT_HWCAP) & HWCAP_PMULL) != 0;
#elif defined(HAVE_ELF_AUX_INFO)
	unsigned long feature_flags = 0;
	if (elf_aux_info(AT_HWCAP, &feature_flags, sizeof(feature_flags)) != 0)
		return false;
	return (feature_flags & HWCAP_PMULL) != 0;
#else
	return false;
#endif
}
#endif

#endif
