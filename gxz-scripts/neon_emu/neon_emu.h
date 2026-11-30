// SPDX-License-Identifier: 0BSD
// Minimal portable emulation of the AArch64 NEON intrinsics used by
// sample_neon() (src/gxz/gxz_index.c), following the semantics in the Arm
// C Language Extensions (ACLE) reference. For testing on non-Arm hosts only.
#ifndef NEON_EMU_H
#define NEON_EMU_H

#include <stdint.h>
#include <string.h>

typedef struct { uint8_t v[16]; } uint8x16_t;
typedef struct { uint8_t v[8]; } uint8x8_t;
typedef struct { uint16_t v[8]; } uint16x8_t;
typedef struct { uint16_t v[4]; } uint16x4_t;
typedef struct { uint32_t v[4]; } uint32x4_t;
typedef struct { int32_t v[4]; } int32x4_t;

static inline uint8x16_t vdupq_n_u8(uint8_t x)
{ uint8x16_t r; for (int i = 0; i < 16; ++i) r.v[i] = x; return r; }
static inline uint32x4_t vdupq_n_u32(uint32_t x)
{ uint32x4_t r; for (int i = 0; i < 4; ++i) r.v[i] = x; return r; }
static inline int32x4_t vdupq_n_s32(int32_t x)
{ int32x4_t r; for (int i = 0; i < 4; ++i) r.v[i] = x; return r; }
static inline uint8x16_t vld1q_u8(const uint8_t *p)
{ uint8x16_t r; memcpy(r.v, p, 16); return r; }
static inline void vst1q_u8(uint8_t *p, uint8x16_t a) { memcpy(p, a.v, 16); }
static inline void vst1q_u32(uint32_t *p, uint32x4_t a) { memcpy(p, a.v, 16); }
static inline uint8x16_t vandq_u8(uint8x16_t a, uint8x16_t b)
{ for (int i = 0; i < 16; ++i) a.v[i] &= b.v[i]; return a; }
static inline uint8x16_t veorq_u8(uint8x16_t a, uint8x16_t b)
{ for (int i = 0; i < 16; ++i) a.v[i] ^= b.v[i]; return a; }
static inline uint8x16_t vorrq_u8(uint8x16_t a, uint8x16_t b)
{ for (int i = 0; i < 16; ++i) a.v[i] |= b.v[i]; return a; }
#define vshrq_n_u8(a, n) vshrq_n_u8_f((a), (n))
static inline uint8x16_t vshrq_n_u8_f(uint8x16_t a, int n)
{ for (int i = 0; i < 16; ++i) a.v[i] = (uint8_t)(a.v[i] >> n); return a; }
#define vshlq_n_u8(a, n) vshlq_n_u8_f((a), (n))
static inline uint8x16_t vshlq_n_u8_f(uint8x16_t a, int n)
{ for (int i = 0; i < 16; ++i) a.v[i] = (uint8_t)(a.v[i] << n); return a; }
// EXT: bytes n..15 of a followed by bytes 0..n-1 of b.
#define vextq_u8(a, b, n) vextq_u8_f((a), (b), (n))
static inline uint8x16_t vextq_u8_f(uint8x16_t a, uint8x16_t b, int n)
{
	uint8_t t[32];
	memcpy(t, a.v, 16);
	memcpy(t + 16, b.v, 16);
	uint8x16_t r;
	memcpy(r.v, t + n, 16);
	return r;
}
// TBL (one register): index >= 16 yields 0.
static inline uint8x16_t vqtbl1q_u8(uint8x16_t t, uint8x16_t idx)
{
	uint8x16_t r;
	for (int i = 0; i < 16; ++i)
		r.v[i] = idx.v[i] < 16 ? t.v[idx.v[i]] : 0;
	return r;
}
static inline uint32x4_t vreinterpretq_u32_u8(uint8x16_t a)
{ uint32x4_t r; memcpy(r.v, a.v, 16); return r; }   // little-endian lanes
static inline uint32x4_t vmulq_u32(uint32x4_t a, uint32x4_t b)
{ for (int i = 0; i < 4; ++i) a.v[i] *= b.v[i]; return a; }
// USHL by a signed per-lane count: negative = logical right shift; a shift
// of 32 or more in either direction yields 0.
static inline uint32x4_t vshlq_u32(uint32x4_t a, int32x4_t s)
{
	for (int i = 0; i < 4; ++i) {
		const int32_t c = s.v[i];
		if (c >= 32 || c <= -32)
			a.v[i] = 0;
		else if (c >= 0)
			a.v[i] <<= c;
		else
			a.v[i] >>= -c;
	}
	return a;
}
static inline uint32x4_t vceqq_u32(uint32x4_t a, uint32x4_t b)
{ for (int i = 0; i < 4; ++i) a.v[i] = a.v[i] == b.v[i] ? 0xFFFFFFFFu : 0; return a; }
static inline uint16x4_t vmovn_u32(uint32x4_t a)
{ uint16x4_t r; for (int i = 0; i < 4; ++i) r.v[i] = (uint16_t)a.v[i]; return r; }
static inline uint8x8_t vmovn_u16(uint16x8_t a)
{ uint8x8_t r; for (int i = 0; i < 8; ++i) r.v[i] = (uint8_t)a.v[i]; return r; }
static inline uint16x8_t vcombine_u16(uint16x4_t lo, uint16x4_t hi)
{ uint16x8_t r; memcpy(r.v, lo.v, 8); memcpy(r.v + 4, hi.v, 8); return r; }
static inline uint8x16_t vcombine_u8(uint8x8_t lo, uint8x8_t hi)
{ uint8x16_t r; memcpy(r.v, lo.v, 8); memcpy(r.v + 8, hi.v, 8); return r; }
static inline uint8_t vmaxvq_u8(uint8x16_t a)
{ uint8_t m = 0; for (int i = 0; i < 16; ++i) if (a.v[i] > m) m = a.v[i]; return m; }

#endif
