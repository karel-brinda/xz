// SPDX-License-Identifier: 0BSD
// gxz: position-ordered, pre-linked match indexes (see gxz_index.h).

#include "gxz_index.h"

#include <stdlib.h>
#include <string.h>

static void *
xcalloc(size_t n, size_t sz)
{
	void *p = calloc(n, sz);
	if (p == NULL)
		gxz_die("out of memory (index, %zu bytes)", n * sz);
	return p;
}

void
gx_index_init(gx_index *ix, uint32_t samp_bits, uint32_t sample_ring_bits,
		uint32_t sample_head_bits, uint32_t text_ring_bits,
		uint32_t text_head_bits, bool with_keys)
{
	memset(ix, 0, sizeof(*ix));
	ix->samp_bits = samp_bits;
	ix->s_mask = (1u << sample_ring_bits) - 1;
	(void)with_keys;
	ix->s_rec = gxz_malloc(((size_t)1 << sample_ring_bits) * sizeof(gx_srec));
	ix->s_head = xcalloc((size_t)1 << sample_head_bits, sizeof(uint32_t));
	ix->s_hshift = 32 - sample_head_bits;
	ix->t_mask = (1u << text_ring_bits) - 1;
	ix->t_rec = gxz_malloc(((size_t)1 << text_ring_bits) * sizeof(gx_trec));
	ix->t_head = xcalloc((size_t)1 << text_head_bits, sizeof(uint32_t));
	ix->t_hbits = text_head_bits;
}

void
gx_index_free(gx_index *ix)
{
	free(ix->s_rec);
	free(ix->s_head);
	free(ix->t_rec);
	free(ix->t_head);
	free(ix->tmp_k);
	free(ix->tmp_off);
	memset(ix, 0, sizeof(*ix));
}

// 2-bit nucleotide code without a table: A/a->0, C/c->1, G/g->2, T/t->3
// (N and IUPAC codes alias onto these; candidates are byte-verified).
#define NT2(ch) ((((uint32_t)(ch) >> 1) ^ ((uint32_t)(ch) >> 2)) & 3u)
#define KMIX(k) ((uint32_t)(k) * 0x9E3779B1u)
#define KSLOT(k, sh) (((uint32_t)(k) * 0xC2B2AE35u) >> (sh))

// ---------------------------------------------------------------------------
// Sampling kernels. Each scans positions q in [q0, n - 16] (k-mer s[q..q+15])
// and appends sampled offsets/k-mers; they return the new sample count and
// the first position not processed. All produce identical results.
// ---------------------------------------------------------------------------

static size_t
sample_scalar(const uint8_t *s, size_t n, size_t q0, uint32_t sb,
		uint32_t *toff, uint32_t *tk, size_t ns)
{
	if (q0 + 16 > n)
		return ns;
	uint32_t k = 0;
	for (size_t i = q0; i < q0 + 15; ++i)
		k = (k << 2) | NT2(s[i]);
	if (sb == 0) {
		for (size_t i = q0 + 15; i < n; ++i) {
			k = (k << 2) | NT2(s[i]);
			toff[ns] = (uint32_t)(i - 15);
			tk[ns] = k;
			++ns;
		}
	} else {
		const uint32_t shift = 32 - sb;
		for (size_t i = q0 + 15; i < n; ++i) {
			k = (k << 2) | NT2(s[i]);
			toff[ns] = (uint32_t)(i - 15);
			tk[ns] = k;
			ns += (KMIX(k) >> shift) == 0;
		}
	}
	return ns;
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define GXZ_X86_SIMD 1

// 16 positions per iteration: 2-bit codes -> 4-mer bytes Q -> 16-mers via
// pshufb on Q, Q+4, Q+8, Q+12 -> multiplicative mix -> sample mask.
__attribute__((target("sse4.1")))
static size_t
sample_sse41(const uint8_t *s, size_t n, uint32_t sb, uint32_t *toff,
		uint32_t *tk, size_t *qend)
{
	size_t ns = 0, q = 0;
	const __m128i m3 = _mm_set1_epi8(3);
	const __m128i shuf = _mm_setr_epi8(12, 8, 4, 0, 13, 9, 5, 1,
			14, 10, 6, 2, 15, 11, 7, 3);
	const __m128i mul = _mm_set1_epi32((int)0x9E3779B1u);
	const __m128i zero = _mm_setzero_si128();
	const int sh = (int)(32 - sb);
	uint32_t kb[16] __attribute__((aligned(16)));
	for (; q + 32 <= n; q += 16) {
		const __m128i v0 = _mm_loadu_si128((const __m128i *)(s + q));
		const __m128i v1 = _mm_loadu_si128((const __m128i *)(s + q + 16));
		const __m128i c0 = _mm_and_si128(_mm_xor_si128(_mm_srli_epi16(v0, 1),
				_mm_srli_epi16(v0, 2)), m3);
		const __m128i c1 = _mm_and_si128(_mm_xor_si128(_mm_srli_epi16(v1, 1),
				_mm_srli_epi16(v1, 2)), m3);
		const __m128i qa = _mm_or_si128(
				_mm_or_si128(_mm_slli_epi16(c0, 6),
					_mm_slli_epi16(_mm_alignr_epi8(c1, c0, 1), 4)),
				_mm_or_si128(_mm_slli_epi16(_mm_alignr_epi8(c1, c0, 2), 2),
					_mm_alignr_epi8(c1, c0, 3)));
		const __m128i qb = _mm_or_si128(
				_mm_or_si128(_mm_slli_epi16(c1, 6),
					_mm_slli_epi16(_mm_alignr_epi8(zero, c1, 1), 4)),
				_mm_or_si128(_mm_slli_epi16(_mm_alignr_epi8(zero, c1, 2), 2),
					_mm_alignr_epi8(zero, c1, 3)));
		const __m128i k0 = _mm_shuffle_epi8(qa, shuf);
		const __m128i k1 = _mm_shuffle_epi8(_mm_alignr_epi8(qb, qa, 4), shuf);
		const __m128i k2 = _mm_shuffle_epi8(_mm_alignr_epi8(qb, qa, 8), shuf);
		const __m128i k3 = _mm_shuffle_epi8(_mm_alignr_epi8(qb, qa, 12), shuf);
		uint32_t m;
		if (sb == 0) {
			m = 0xFFFF;
		} else {
			const __m128i t0 = _mm_cmpeq_epi32(_mm_srli_epi32(_mm_mullo_epi32(k0, mul), sh), zero);
			const __m128i t1 = _mm_cmpeq_epi32(_mm_srli_epi32(_mm_mullo_epi32(k1, mul), sh), zero);
			const __m128i t2 = _mm_cmpeq_epi32(_mm_srli_epi32(_mm_mullo_epi32(k2, mul), sh), zero);
			const __m128i t3 = _mm_cmpeq_epi32(_mm_srli_epi32(_mm_mullo_epi32(k3, mul), sh), zero);
			m = (uint32_t)_mm_movemask_ps(_mm_castsi128_ps(t0))
				| (uint32_t)_mm_movemask_ps(_mm_castsi128_ps(t1)) << 4
				| (uint32_t)_mm_movemask_ps(_mm_castsi128_ps(t2)) << 8
				| (uint32_t)_mm_movemask_ps(_mm_castsi128_ps(t3)) << 12;
		}
		if (m) {
			_mm_store_si128((__m128i *)kb, k0);
			_mm_store_si128((__m128i *)(kb + 4), k1);
			_mm_store_si128((__m128i *)(kb + 8), k2);
			_mm_store_si128((__m128i *)(kb + 12), k3);
			do {
				const uint32_t bit = (uint32_t)__builtin_ctz(m);
				toff[ns] = (uint32_t)(q + bit);
				tk[ns] = kb[bit];
				++ns;
				m &= m - 1;
			} while (m);
		}
	}
	*qend = q;
	return ns;
}

// 32 positions per iteration (two independent 16-position lanes).
__attribute__((target("avx2")))
static size_t
sample_avx2(const uint8_t *s, size_t n, uint32_t sb, uint32_t *toff,
		uint32_t *tk, size_t *qend)
{
	size_t ns = 0, q = 0;
	const __m256i m3 = _mm256_set1_epi8(3);
	const __m256i shuf = _mm256_setr_epi8(12, 8, 4, 0, 13, 9, 5, 1,
			14, 10, 6, 2, 15, 11, 7, 3, 12, 8, 4, 0, 13, 9, 5, 1,
			14, 10, 6, 2, 15, 11, 7, 3);
	const __m256i mul = _mm256_set1_epi32((int)0x9E3779B1u);
	const __m256i zero = _mm256_setzero_si256();
	const int sh = (int)(32 - sb);
	uint32_t kb[32] __attribute__((aligned(32)));
	for (; q + 48 <= n; q += 32) {
		// Lane 0 covers q..q+15 (bytes q..q+31), lane 1 covers
		// q+16..q+31 (bytes q+16..q+47).
		const __m256i va = _mm256_loadu_si256((const __m256i *)(s + q));
		const __m256i vb = _mm256_loadu_si256((const __m256i *)(s + q + 16));
		const __m256i c0 = _mm256_and_si256(_mm256_xor_si256(
				_mm256_srli_epi16(va, 1), _mm256_srli_epi16(va, 2)), m3);
		const __m256i c1 = _mm256_and_si256(_mm256_xor_si256(
				_mm256_srli_epi16(vb, 1), _mm256_srli_epi16(vb, 2)), m3);
		const __m256i qa = _mm256_or_si256(
				_mm256_or_si256(_mm256_slli_epi16(c0, 6),
					_mm256_slli_epi16(_mm256_alignr_epi8(c1, c0, 1), 4)),
				_mm256_or_si256(_mm256_slli_epi16(_mm256_alignr_epi8(c1, c0, 2), 2),
					_mm256_alignr_epi8(c1, c0, 3)));
		const __m256i qb = _mm256_or_si256(
				_mm256_or_si256(_mm256_slli_epi16(c1, 6),
					_mm256_slli_epi16(_mm256_alignr_epi8(zero, c1, 1), 4)),
				_mm256_or_si256(_mm256_slli_epi16(_mm256_alignr_epi8(zero, c1, 2), 2),
					_mm256_alignr_epi8(zero, c1, 3)));
		const __m256i k0 = _mm256_shuffle_epi8(qa, shuf);
		const __m256i k1 = _mm256_shuffle_epi8(_mm256_alignr_epi8(qb, qa, 4), shuf);
		const __m256i k2 = _mm256_shuffle_epi8(_mm256_alignr_epi8(qb, qa, 8), shuf);
		const __m256i k3 = _mm256_shuffle_epi8(_mm256_alignr_epi8(qb, qa, 12), shuf);
		uint32_t m0, m1, m2, m3m;
		if (sb == 0) {
			m0 = m1 = m2 = m3m = 0xFF;
		} else {
			m0 = (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(
				_mm256_srli_epi32(_mm256_mullo_epi32(k0, mul), sh), zero)));
			m1 = (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(
				_mm256_srli_epi32(_mm256_mullo_epi32(k1, mul), sh), zero)));
			m2 = (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(
				_mm256_srli_epi32(_mm256_mullo_epi32(k2, mul), sh), zero)));
			m3m = (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(
				_mm256_srli_epi32(_mm256_mullo_epi32(k3, mul), sh), zero)));
		}
		// Position-ordered 32-bit mask: bit p <-> position q + p.
		uint32_t m = (m0 & 15) | (m1 & 15) << 4 | (m2 & 15) << 8
				| (m3m & 15) << 12 | (m0 >> 4) << 16 | (m1 >> 4) << 20
				| (m2 >> 4) << 24 | (m3m >> 4) << 28;
		if (m) {
			_mm256_store_si256((__m256i *)kb, k0);
			_mm256_store_si256((__m256i *)(kb + 8), k1);
			_mm256_store_si256((__m256i *)(kb + 16), k2);
			_mm256_store_si256((__m256i *)(kb + 24), k3);
			do {
				const uint32_t p = (uint32_t)__builtin_ctz(m);
				const uint32_t lo = p & 15;
				toff[ns] = (uint32_t)(q + p);
				tk[ns] = kb[(lo >> 2) * 8 + (lo & 3) + ((p >> 4) << 2)];
				++ns;
				m &= m - 1;
			} while (m);
		}
	}
	*qend = q;
	return ns;
}
#endif

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define GXZ_NEON_SIMD 1

// Left-pack tables: for a 4-bit lane mask m, LP_IDX[m] gathers the 32-bit
// lanes whose bit is set to the front (0x80 = zero byte); LP_CNT[m] = popcount.
static const uint8_t LP_IDX[16][16] = {
	{ 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x04, 0x05, 0x06, 0x07, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x08, 0x09, 0x0a, 0x0b, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x08, 0x09, 0x0a, 0x0b, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b, 0x80, 0x80, 0x80, 0x80 },
	{ 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x04, 0x05, 0x06, 0x07, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80 },
	{ 0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80 },
	{ 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f, 0x80, 0x80, 0x80, 0x80 },
	{ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f },
};
static const uint8_t LP_CNT[16] = { 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4 };

// 16 positions per iteration: 2-bit codes -> 4-mer bytes -> 16-mers (TBL on
// Q, Q+4, Q+8, Q+12) -> multiplicative mix -> 4-lane sample masks. Sampled
// (offset, 16-mer) pairs are written branch-free by left-packing each 4-lane
// group (table-driven TBL + full-width store, count += popcount): with ~1
// sample per 16 positions, per-sample branches mispredicted on most
// iterations and cost 3/4 of the kernel time on the M1 (1.0 -> 0.41 ns/B).
// Output arrays need 4 elements of slack beyond the sample count.
static size_t
sample_neon(const uint8_t *s, size_t n, uint32_t sb, uint32_t *toff,
		uint32_t *tk, size_t *qend)
{
	size_t ns = 0, q = 0;
	const uint8x16_t m3 = vdupq_n_u8(3);
	static const uint8_t shufb[16] = { 12, 8, 4, 0, 13, 9, 5, 1,
			14, 10, 6, 2, 15, 11, 7, 3 };
	static const uint32_t bitsv[4] = { 1, 2, 4, 8 };
	static const uint32_t iotav[4] = { 0, 1, 2, 3 };
	const uint8x16_t shuf = vld1q_u8(shufb);
	const uint8x16_t zero = vdupq_n_u8(0);
	const uint32x4_t mul = vdupq_n_u32(0x9E3779B1u);
	// (h >> (32 - sb)) == 0  <=>  h <= 2^(32 - sb) - 1 (all for sb = 0)
	const uint32x4_t thr = vdupq_n_u32(sb ? ((uint32_t)1 << (32 - sb)) - 1
			: UINT32_MAX);
	const uint32x4_t bits = vld1q_u32(bitsv);
	const uint32x4_t iota = vld1q_u32(iotav);
	for (; q + 32 <= n; q += 16) {
		const uint8x16_t v0 = vld1q_u8(s + q);
		const uint8x16_t v1 = vld1q_u8(s + q + 16);
		const uint8x16_t c0 = vandq_u8(veorq_u8(vshrq_n_u8(v0, 1), vshrq_n_u8(v0, 2)), m3);
		const uint8x16_t c1 = vandq_u8(veorq_u8(vshrq_n_u8(v1, 1), vshrq_n_u8(v1, 2)), m3);
		const uint8x16_t qa = vorrq_u8(vorrq_u8(vshlq_n_u8(c0, 6),
				vshlq_n_u8(vextq_u8(c0, c1, 1), 4)),
				vorrq_u8(vshlq_n_u8(vextq_u8(c0, c1, 2), 2), vextq_u8(c0, c1, 3)));
		const uint8x16_t qb = vorrq_u8(vorrq_u8(vshlq_n_u8(c1, 6),
				vshlq_n_u8(vextq_u8(c1, zero, 1), 4)),
				vorrq_u8(vshlq_n_u8(vextq_u8(c1, zero, 2), 2), vextq_u8(c1, zero, 3)));
		uint8x16_t kk[4];
		kk[0] = vqtbl1q_u8(qa, shuf);
		kk[1] = vqtbl1q_u8(vextq_u8(qa, qb, 4), shuf);
		kk[2] = vqtbl1q_u8(vextq_u8(qa, qb, 8), shuf);
		kk[3] = vqtbl1q_u8(vextq_u8(qa, qb, 12), shuf);
		const uint32x4_t vq = vaddq_u32(vdupq_n_u32((uint32_t)q), iota);
		for (uint32_t g = 0; g < 4; ++g) {
			const uint32x4_t t = vcleq_u32(vmulq_u32(
					vreinterpretq_u32_u8(kk[g]), mul), thr);
			const uint32_t m4 = vaddvq_u32(vandq_u32(t, bits));
			const uint8x16_t idx = vld1q_u8(LP_IDX[m4]);
			vst1q_u8((uint8_t *)(tk + ns), vqtbl1q_u8(kk[g], idx));
			vst1q_u8((uint8_t *)(toff + ns), vqtbl1q_u8(vreinterpretq_u8_u32(
					vaddq_u32(vq, vdupq_n_u32(4 * g))), idx));
			ns += LP_CNT[m4];
		}
	}
	*qend = q;
	return ns;
}
#endif

// Prefetch distance (samples) of the head-slot read-modify-writes when
// linking: 64 hides DRAM latency for the 32 MiB head table on the M1
// (linking -28% vs. 16 on sp400); GXZ_PFD overrides.
size_t gxz_pf_dist = 64;
static int g_simd = -1;   // 0 scalar, 1 sse4.1, 2 avx2, 3 neon

static int
simd_level(void)
{
	if (g_simd >= 0)
		return g_simd;
	int lvl = 0;
#if defined(GXZ_X86_SIMD)
	__builtin_cpu_init();
	if (__builtin_cpu_supports("avx2"))
		lvl = 2;
	else if (__builtin_cpu_supports("sse4.1"))
		lvl = 1;
#elif defined(GXZ_NEON_SIMD)
	lvl = 3;
#endif
	const char *pf = getenv("GXZ_PFD");
	if (pf && *pf)
		gxz_pf_dist = (size_t)atoi(pf);
	const char *ev = getenv("GXZ_SIMD");
	if (ev && *ev)
		lvl = atoi(ev) < lvl ? atoi(ev) : lvl;
	g_simd = lvl;
	return lvl;
}

size_t
gx_dna_sample(const uint8_t *s, size_t n, uint32_t sb, uint32_t *toff,
		uint32_t *tk)
{
	if (n < 16)
		return 0;
	size_t ns = 0, q = 0;
	switch (simd_level()) {
#if defined(GXZ_X86_SIMD)
	case 2:
		ns = sample_avx2(s, n, sb, toff, tk, &q);
		break;
	case 1:
		ns = sample_sse41(s, n, sb, toff, tk, &q);
		break;
#endif
#if defined(GXZ_NEON_SIMD)
	case 3:
		ns = sample_neon(s, n, sb, toff, tk, &q);
		break;
#endif
	default:
		break;
	}
	ns = sample_scalar(s, n, q, sb, toff, tk, ns);
	// Drop homopolymer 16-mers (incl. N runs).
	size_t m = 0;
	for (size_t j = 0; j < ns; ++j) {
		const uint32_t km = tk[j];
		if (km == 0 || km == 0x55555555u || km == 0xAAAAAAAAu
				|| km == 0xFFFFFFFFu)
			continue;
		toff[m] = toff[j];
		tk[m] = km;
		++m;
	}
	return m;
}

uint32_t
gx_dna_slot(const gx_index *ix, uint32_t key)
{
	return KSLOT(key, ix->s_hshift);
}

void
gx_dna_link_part(gx_index *ix, uint64_t id0, uint64_t id1, const uint32_t *slots,
		uint32_t part, uint32_t nparts)
{
	// Partition = contiguous range of head slots (no false sharing).
	const uint32_t hbits = 32 - ix->s_hshift;
	const uint64_t lo = ((uint64_t)part << hbits) / nparts;
	const uint64_t hi = ((uint64_t)(part + 1) << hbits) / nparts;
	const uint32_t mask = ix->s_mask;
	uint32_t *head = ix->s_head;
	// Collect this partition's samples, then link them with prefetching
	// (latency- not compute-bound: one random head access per sample).
	const size_t n = (size_t)(id1 - id0);
	// Blocks of 64 Ki samples: branch-free compaction of this partition's
	// indices (an unpredictable range test otherwise dominates), then
	// linking with 16-ahead prefetch of the head slots.
	enum { BLK = 1 << 16 };
	uint32_t *sel = gxz_malloc((BLK + 64) * sizeof(uint32_t));
	const uint32_t lo32 = (uint32_t)lo, span = (uint32_t)(hi - lo);
	for (size_t b0 = 0; b0 < n; b0 += BLK) {
		const size_t b1 = b0 + BLK < n ? b0 + BLK : n;
		size_t m = 0;
		for (size_t j = b0; j < b1; ++j) {
			sel[m] = (uint32_t)j;
			m += (uint32_t)(slots[j] - lo32) < span;
		}
		const size_t pfd = gxz_pf_dist;
		for (size_t i = 0; i < m; ++i) {
			if (i + pfd < m)
				__builtin_prefetch(&head[slots[sel[i + pfd]]], 1);
			const uint32_t j = sel[i];
			const uint32_t slot = slots[j];
			const uint64_t id = id0 + j;
			ix->s_rec[id & mask].prev = head[slot];
			head[slot] = (uint32_t)id + 1;
		}
	}
	free(sel);
}

void
gx_dna_simd_init(void)
{
	(void)simd_level();
}

uint64_t
gx_dna_add(gx_index *ix, const uint8_t *buf, uint64_t base, uint64_t a,
		uint64_t b, uint64_t *end)
{
	const uint64_t first = ix->s_count;
	*end = first;
	if (b < a + 16)
		return first;
	const size_t n = (size_t)(b - a);
	const uint8_t *s = buf + (a - base);
	const uint32_t sb = ix->samp_bits;
	const double tp0 = gxz_verbose > 1 ? gxz_now() : 0;
	// Pass 1: content-defined sampling of 16-mers (rolling 2-bit k-mer).
	// Positions go straight into the ring; k-mers into scratch.
	if (ix->tmp_cap < n + 64) {
		free(ix->tmp_k);
		free(ix->tmp_off);
		ix->tmp_cap = n + n / 2 + 64;
		ix->tmp_k = gxz_malloc(ix->tmp_cap * sizeof(uint32_t));
		ix->tmp_off = gxz_malloc(ix->tmp_cap * sizeof(uint32_t));
	}
	uint32_t *tk = ix->tmp_k;
	uint32_t *toff = ix->tmp_off;
	size_t ns = 0, q = 0;
	switch (simd_level()) {
#if defined(GXZ_X86_SIMD)
	case 2:
		ns = sample_avx2(s, n, sb, toff, tk, &q);
		break;
	case 1:
		ns = sample_sse41(s, n, sb, toff, tk, &q);
		break;
#endif
#if defined(GXZ_NEON_SIMD)
	case 3:
		ns = sample_neon(s, n, sb, toff, tk, &q);
		break;
#endif
	default:
		break;
	}
	ns = sample_scalar(s, n, q, sb, toff, tk, ns);
	const double tq = gxz_verbose > 1 ? gxz_now() : 0;
	if (gxz_verbose > 1)
		ix->t_pass1 += tq - tp0;
	// Pass 2: drop homopolymer 16-mers (incl. N runs), append and link.
	uint64_t id = first;
	const uint32_t mask = ix->s_mask;
	const uint32_t hsh = ix->s_hshift;
	uint32_t *head = ix->s_head;
	const uint32_t a32 = (uint32_t)a;
	const size_t pfd = gxz_pf_dist;
	for (size_t j = 0; j < ns; ++j) {
		if (j + pfd < ns)
			__builtin_prefetch(&head[KSLOT(tk[j + pfd], hsh)], 1);
		const uint32_t km = tk[j];
		if (km == 0 || km == 0x55555555u || km == 0xAAAAAAAAu
				|| km == 0xFFFFFFFFu)
			continue;
		uint32_t *h = &head[KSLOT(km, hsh)];
		gx_srec *r = &ix->s_rec[id & mask];
		r->pos = a32 + toff[j];
		r->key = km;
		r->prev = *h;
		*h = (uint32_t)id + 1;
		++id;
	}
	ix->s_count = id;
	*end = id;
	if (gxz_verbose > 1)
		ix->t_pass2 += gxz_now() - tq;
	return first;
}

static inline uint32_t
ld32u(const uint8_t *p)
{
	uint32_t v;
	memcpy(&v, p, 4);
	return v;
}

uint64_t
gx_text_add(gx_index *ix, const uint8_t *buf, uint64_t base, uint64_t a,
		uint64_t b, uint64_t lim)
{
	const uint64_t first = ix->t_count;
	const uint32_t mask = ix->t_mask;
	const uint32_t hb = ix->t_hbits;
	uint32_t *head = ix->t_head;
	const uint8_t *s = buf + (a - base);
	uint64_t id = first;
	for (uint64_t x = a; x < b; ++x, ++s, ++id) {
		// Bytes at or beyond `lim` count as zero (they may belong to data
		// ingested concurrently; -T1 has zero slack there anyway).
		uint32_t v = ld32u(s);
		if (x + 4 > lim)
			v &= (uint32_t)((UINT64_C(1) << (8 * (lim - x))) - 1);
		const uint32_t h = (v * 2654435761u) >> (32 - hb);
		ix->t_rec[id & mask].pos = (uint32_t)x;
		ix->t_rec[id & mask].prev = head[h];
		head[h] = (uint32_t)id + 1;
	}
	ix->t_count = id;
	return first;
}

// ---------------------------------------------------------------------------
// Lazy, copy-aware indexing (single-threaded parser)
// ---------------------------------------------------------------------------

void
gx_lazy_begin(gx_index *ix, gx_lazy *lz, uint64_t a, uint64_t b,
		uint32_t member, uint32_t refresh)
{
	memset(lz, 0, sizeof(*lz));
	lz->a = a;
	lz->b = b;
	lz->until = a;
	lz->id0 = ix->s_count;
	lz->member = member;
	lz->refresh = refresh;
	lz->hint_id = UINT64_MAX;
}

static inline void
link_one(gx_index *ix, uint64_t id, uint32_t pos32, uint32_t km)
{
	const uint32_t mask = ix->s_mask;
	uint32_t *h = &ix->s_head[KSLOT(km, ix->s_hshift)];
	ix->s_rec[id & mask].pos = pos32;
	ix->s_rec[id & mask].key = km;
	ix->s_rec[id & mask].prev = *h;
	*h = (uint32_t)id + 1;
}

void
gx_lazy_sample(gx_index *ix, gx_lazy *lz, const uint8_t *buf, uint64_t base,
		uint64_t upto)
{
	// Samples are k-mer starts q with q + 16 <= b.
	if (lz->b < lz->a + 16)
		return;
	const uint64_t qmax = lz->b - 16;          // last valid start
	uint64_t end = upto < qmax + 1 ? upto : qmax + 1;
	if (end <= lz->until)
		return;
	const uint64_t q0 = lz->until;
	const size_t n = (size_t)(end - q0) + 15;  // bytes covering the k-mers
	if (ix->tmp_cap < n + 64) {
		free(ix->tmp_k);
		free(ix->tmp_off);
		ix->tmp_cap = n + n / 2 + 4096;
		ix->tmp_k = gxz_malloc(ix->tmp_cap * sizeof(uint32_t));
		ix->tmp_off = gxz_malloc(ix->tmp_cap * sizeof(uint32_t));
	}
	const size_t ns = gx_dna_sample(buf + (q0 - base), n, ix->samp_bits,
			ix->tmp_off, ix->tmp_k);
	const uint32_t hsh = ix->s_hshift;
	uint64_t id = ix->s_count;
	const uint32_t q32 = (uint32_t)q0;
	const size_t pfd = gxz_pf_dist;
	for (size_t j = 0; j < ns; ++j) {
		if (j + pfd < ns)
			__builtin_prefetch(&ix->s_head[KSLOT(ix->tmp_k[j + pfd], hsh)], 1);
		link_one(ix, id++, q32 + ix->tmp_off[j], ix->tmp_k[j]);
	}
	ix->s_count = id;
	lz->n_hashed += end - q0;
	lz->until = end;
}

/// First sample id >= lo_id whose position is >= p (positions increase
/// with ids). Linear from a hint when close, binary search otherwise.
static uint64_t
find_sample(const gx_index *ix, uint64_t p, uint64_t hint)
{
	const uint32_t mask = ix->s_mask;
	const uint64_t hi_id = ix->s_count;
	const uint64_t lo_id = hi_id > (uint64_t)mask ? hi_id - mask : 0;
	if (hint != UINT64_MAX && hint >= lo_id && hint <= hi_id) {
		uint64_t id = hint;
		if (id < hi_id && gx_abs(p, ix->s_rec[id & mask].pos) >= p) {
			// At or past the target: step back to the first >= p.
			for (int step = 0; step < 64; ++step) {
				if (id == lo_id || gx_abs(p, ix->s_rec[(id - 1) & mask].pos) < p)
					return id;
				--id;
			}
		} else {
			for (int step = 0; step < 64; ++step, ++id)
				if (id >= hi_id || gx_abs(p, ix->s_rec[id & mask].pos) >= p)
					return id;
		}
	}
	uint64_t lo = lo_id, hi = hi_id;
	while (lo < hi) {
		const uint64_t mid = lo + (hi - lo) / 2;
		if (gx_abs(p, ix->s_rec[mid & mask].pos) < p)
			lo = mid + 1;
		else
			hi = mid;
	}
	return lo;
}

void
gx_lazy_inherit(gx_index *ix, gx_lazy *lz, const uint8_t *buf, uint64_t base,
		uint64_t x, uint64_t len, uint32_t d, uint64_t src_hint)
{
	if (lz->b < lz->a + 16)
		return;
	// Samples straddling the copy start must be hashed first.
	gx_lazy_sample(ix, lz, buf, base, x);
	const uint64_t qmax = lz->b - 16;
	if (len < 16 || d < len)          // too short, or overlapping copy
		return;
	uint64_t q1 = x + len - 16;       // last inheritable start (inclusive)
	if (q1 > qmax)
		q1 = qmax;
	const uint64_t q0 = lz->until > x ? lz->until : x;
	if (q0 > q1)
		return;
	const uint32_t mask = ix->s_mask;
	const uint64_t hint = (d == lz->hint_d) ? lz->hint_id : src_hint;
	uint64_t sid = find_sample(ix, q0 - d, hint);
	uint64_t id = ix->s_count;
	// Refresh period rounded down to a power of two (mask, no division).
	uint32_t rmask = 0;
	if (lz->refresh > 1) {
		rmask = 1;
		while (rmask * 2 <= lz->refresh)
			rmask *= 2;
		rmask -= 1;
	}
	const uint32_t sched = lz->member & rmask;
	const uint32_t hsh = ix->s_hshift;
	gx_srec *sr = ix->s_rec;
	const uint32_t lim32 = (uint32_t)(q1 - d);   // last source start
	const uint32_t d32 = d;
	// Source records are scanned in position order; positions are
	// compared modulo 2^32 relative to the source start.
	const uint32_t src0 = (uint32_t)(q0 - d);
	while (sid < id) {
		const uint32_t sp32 = sr[sid & mask].pos;
		if ((uint32_t)(sp32 - src0) > (uint32_t)(lim32 - src0))
			break;
		const uint32_t km = sr[sid & mask].key;
		const uint64_t nid = id++;
		gx_srec *nr = &sr[nid & mask];
		nr->pos = sp32 + d32;
		nr->key = km;
		nr->prev = (uint32_t)sid + 1;
		if (((KMIX(km) >> 8) & rmask) == sched)
			ix->s_head[KSLOT(km, hsh)] = (uint32_t)nid + 1;
		++sid;
	}
	ix->s_count = id;
	lz->hint_d = d;
	lz->hint_id = sid;
	lz->n_inherited += q1 + 1 - q0;
	lz->until = q1 + 1;
}
