// SPDX-License-Identifier: 0BSD
//
// gxz genome engine: domain-specific LZMA2 encoder for tar streams of
// near-identical bacterial genomes.
//
// Pipeline per wave (a wave is nthreads slices of the tar stream):
//   1. index   - sampled k-mer hash chains over DNA bytes (shared, read-only
//                while parsing)
//   2. parse   - per slice: anchor lookup, exact extension, SNP-tolerant
//                diagonal following -> token list (literal runs, matches,
//                text spans)
//   3. encode  - serial: LZMA state machine + range coder -> LZMA2 chunks
//                (text spans are parsed here with adaptive prices)
//
// The output is one .xz Stream with one Block and CRC64; LZMA2 chunks
// never reset the dictionary after the first one.

#include "gxz.h"

#include <unistd.h>

#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <lzma.h>


////////////////////////////////////////////////////////////////////////
// Small helpers
////////////////////////////////////////////////////////////////////////

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#	error "gxz currently requires a little-endian target"
#endif

GXZ_INLINE uint64_t
ld64(const uint8_t *p)
{
	uint64_t v;
	memcpy(&v, p, 8);
	return v;
}

GXZ_INLINE uint32_t
ld32(const uint8_t *p)
{
	uint32_t v;
	memcpy(&v, p, 4);
	return v;
}

#if defined(__GNUC__) || defined(__clang__)
#	define ctz64(x) ((unsigned)__builtin_ctzll(x))
#	define clz64(x) ((unsigned)__builtin_clzll(x))
#	define clz32(x) ((unsigned)__builtin_clz(x))
#	define prefetch_r(p) __builtin_prefetch((p), 0, 3)
#	define prefetch_w(p) __builtin_prefetch((p), 1, 3)
#else
#	error "unsupported compiler"
#endif


GXZ_INLINE size_t
mlen_tail(const uint8_t *a, const uint8_t *b, size_t i, size_t max)
{
	while (i + 8 <= max) {
		const uint64_t x = ld64(a + i) ^ ld64(b + i);
		if (x != 0)
			return i + (ctz64(x) >> 3);
		i += 8;
	}
	while (i < max && a[i] == b[i])
		++i;
	return i;
}

// Long extensions (multi-kb copies between clonal genomes) are compared
// 16 or 32 bytes at a time; the variant is chosen once at start-up.
#if defined(__x86_64__) || defined(_M_X64)
#	include <immintrin.h>

static size_t
mlen_long_sse2(const uint8_t *a, const uint8_t *b, size_t i, size_t max)
{
	while (i + 16 <= max) {
		const __m128i x = _mm_loadu_si128((const __m128i *)(a + i));
		const __m128i y = _mm_loadu_si128((const __m128i *)(b + i));
		const unsigned m = (unsigned)_mm_movemask_epi8(
				_mm_cmpeq_epi8(x, y)) ^ 0xFFFFU;
		if (m != 0)
			return i + (unsigned)__builtin_ctz(m);
		i += 16;
	}
	return mlen_tail(a, b, i, max);
}

__attribute__((target("avx2")))
static size_t
mlen_long_avx2(const uint8_t *a, const uint8_t *b, size_t i, size_t max)
{
	while (i + 32 <= max) {
		const __m256i x = _mm256_loadu_si256((const __m256i *)(a + i));
		const __m256i y = _mm256_loadu_si256((const __m256i *)(b + i));
		const unsigned m = ~(unsigned)_mm256_movemask_epi8(
				_mm256_cmpeq_epi8(x, y));
		if (m != 0)
			return i + (unsigned)__builtin_ctz(m);
		i += 32;
	}
	return mlen_tail(a, b, i, max);
}

static size_t (*mlen_long)(const uint8_t *, const uint8_t *, size_t, size_t)
		= &mlen_long_sse2;

static void
simd_init(void)
{
	__builtin_cpu_init();
	if (__builtin_cpu_supports("avx2"))
		mlen_long = &mlen_long_avx2;
}

#elif defined(__aarch64__) || defined(__ARM_NEON)
#	include <arm_neon.h>

static size_t
mlen_long(const uint8_t *a, const uint8_t *b, size_t i, size_t max)
{
	while (i + 16 <= max) {
		const uint8x16_t eq = vceqq_u8(vld1q_u8(a + i), vld1q_u8(b + i));
		// 4 bits per byte: narrow the comparison mask to 64 bits.
		const uint64_t m = ~vget_lane_u64(vreinterpret_u64_u8(
				vshrn_n_u16(vreinterpretq_u16_u8(eq), 4)), 0);
		if (m != 0)
			return i + (ctz64(m) >> 2);
		i += 16;
	}
	return mlen_tail(a, b, i, max);
}

static void simd_init(void) { }

#else

static size_t
mlen_long(const uint8_t *a, const uint8_t *b, size_t i, size_t max)
{
	return mlen_tail(a, b, i, max);
}

static void simd_init(void) { }

#endif


/// Length of the common prefix of a and b, at most max bytes.
GXZ_INLINE size_t
mlen(const uint8_t *a, const uint8_t *b, size_t max)
{
	// Most comparisons end within a few words; only survivors pay the
	// call into the wide loop.
	size_t i = 0;
	const size_t head = max < 32 ? max : 32;
	while (i + 8 <= head) {
		const uint64_t x = ld64(a + i) ^ ld64(b + i);
		if (x != 0)
			return i + (ctz64(x) >> 3);
		i += 8;
	}
	if (max <= 32)
		return mlen_tail(a, b, i, max);
	return mlen_long(a, b, i, max);
}


/// Length of the common suffix of the bytes ending just before a and b.
GXZ_INLINE size_t
mlen_back(const uint8_t *a, const uint8_t *b, size_t max)
{
	size_t i = 0;
	while (i + 8 <= max) {
		const uint64_t x = ld64(a - i - 8) ^ ld64(b - i - 8);
		if (x != 0)
			return i + (clz64(x) >> 3);
		i += 8;
	}
	while (i < max && a[-1 - (ptrdiff_t)i] == b[-1 - (ptrdiff_t)i])
		++i;
	return i;
}


static double
now_sec(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}


static void *
xmalloc(size_t n)
{
	void *p = malloc(n ? n : 1);
	if (p == NULL)
		gxz_die("out of memory (%zu bytes)", n);
	return p;
}


static void *
xcalloc(size_t n, size_t sz)
{
	void *p = calloc(n ? n : 1, sz);
	if (p == NULL)
		gxz_die("out of memory (%zu bytes)", n * sz);
	return p;
}


////////////////////////////////////////////////////////////////////////
// Thread pool: fork-join over job indices (-T1 never creates threads)
////////////////////////////////////////////////////////////////////////

typedef void (*pool_fn)(void *arg, size_t job, unsigned tid);

typedef struct {
	pthread_mutex_t mu;
	pthread_cond_t cv_work;
	pthread_cond_t cv_done;
	pthread_t *threads;
	unsigned nthreads; // including the calling thread
	pool_fn fn;
	void *arg;
	size_t njobs;
	size_t next;
	size_t running;
	uint64_t epoch;
	bool stop;
	// One background job at a time: a worker runs it alongside any
	// number of pool_run() calls (and takes no jobs of those meanwhile).
	pool_fn bg_fn;
	void *bg_arg;
	bool bg_pending;
	bool bg_running;
} pool_t;

typedef struct {
	pool_t *pool;
	unsigned tid;
} pool_worker;


static void
pool_drain(pool_t *pl, unsigned tid)
{
	// Called with the mutex held.
	while (pl->next < pl->njobs) {
		const size_t job = pl->next++;
		++pl->running;
		pthread_mutex_unlock(&pl->mu);
		pl->fn(pl->arg, job, tid);
		pthread_mutex_lock(&pl->mu);
		--pl->running;
	}
}


static void *
pool_main(void *vp)
{
	pool_worker *w = vp;
	pool_t *pl = w->pool;
	const unsigned tid = w->tid;
	free(w);
	uint64_t seen = 0;
	pthread_mutex_lock(&pl->mu);
	for (;;) {
		while (!pl->stop && pl->epoch == seen && !pl->bg_pending)
			pthread_cond_wait(&pl->cv_work, &pl->mu);
		if (pl->stop)
			break;
		if (pl->bg_pending) {
			pl->bg_pending = false;
			pl->bg_running = true;
			pthread_mutex_unlock(&pl->mu);
			pl->bg_fn(pl->bg_arg, 0, tid);
			pthread_mutex_lock(&pl->mu);
			pl->bg_running = false;
			pthread_cond_broadcast(&pl->cv_done);
			continue;
		}
		seen = pl->epoch;
		pool_drain(pl, tid);
		if (pl->running == 0)
			pthread_cond_signal(&pl->cv_done);
	}
	pthread_mutex_unlock(&pl->mu);
	return NULL;
}


static pool_t *
pool_create(unsigned nthreads)
{
	pool_t *pl = xcalloc(1, sizeof(*pl));
	pl->nthreads = nthreads;
	pthread_mutex_init(&pl->mu, NULL);
	pthread_cond_init(&pl->cv_work, NULL);
	pthread_cond_init(&pl->cv_done, NULL);
	if (nthreads > 1) {
		pl->threads = xcalloc(nthreads - 1, sizeof(pthread_t));
		for (unsigned i = 0; i + 1 < nthreads; ++i) {
			pool_worker *w = xmalloc(sizeof(*w));
			w->pool = pl;
			w->tid = i + 1;
			if (pthread_create(&pl->threads[i], NULL, &pool_main,
					w) != 0)
				gxz_die("cannot create thread");
		}
	}
	return pl;
}


/// Run fn(arg, job, tid) for job = 0..njobs-1 on the pool, including
/// the calling thread (tid 0); returns when all jobs are done.
static void
pool_run(pool_t *pl, pool_fn fn, void *arg, size_t njobs)
{
	if (pl == NULL || pl->nthreads == 1 || njobs <= 1) {
		for (size_t j = 0; j < njobs; ++j)
			fn(arg, j, 0);
		return;
	}
	pthread_mutex_lock(&pl->mu);
	pl->fn = fn;
	pl->arg = arg;
	pl->njobs = njobs;
	pl->next = 0;
	++pl->epoch;
	pthread_cond_broadcast(&pl->cv_work);
	pool_drain(pl, 0);
	while (pl->running != 0)
		pthread_cond_wait(&pl->cv_done, &pl->mu);
	pl->njobs = 0;
	pthread_mutex_unlock(&pl->mu);
}


/// Start fn(arg, 0, tid) on one worker thread and return at once; the
/// pool keeps serving pool_run() with its other threads. One background
/// job at a time; pool_bg_wait() returns when it has finished.
static void
pool_bg_start(pool_t *pl, pool_fn fn, void *arg)
{
	pthread_mutex_lock(&pl->mu);
	pl->bg_fn = fn;
	pl->bg_arg = arg;
	pl->bg_pending = true;
	pthread_cond_broadcast(&pl->cv_work);
	pthread_mutex_unlock(&pl->mu);
}


static void
pool_bg_wait(pool_t *pl)
{
	pthread_mutex_lock(&pl->mu);
	while (pl->bg_pending || pl->bg_running)
		pthread_cond_wait(&pl->cv_done, &pl->mu);
	pthread_mutex_unlock(&pl->mu);
}


static void
pool_destroy(pool_t *pl)
{
	if (pl == NULL)
		return;
	pthread_mutex_lock(&pl->mu);
	pl->stop = true;
	pthread_cond_broadcast(&pl->cv_work);
	pthread_mutex_unlock(&pl->mu);
	for (unsigned i = 0; i + 1 < pl->nthreads; ++i)
		pthread_join(pl->threads[i], NULL);
	free(pl->threads);
	pthread_mutex_destroy(&pl->mu);
	pthread_cond_destroy(&pl->cv_work);
	pthread_cond_destroy(&pl->cv_done);
	free(pl);
}


////////////////////////////////////////////////////////////////////////
// LZMA model, range coder
////////////////////////////////////////////////////////////////////////

#define LZMA2_UMAX (UINT32_C(1) << 21)
#define LZMA2_CMAX (UINT32_C(1) << 16)
#define CHUNK_CLIMIT (LZMA2_CMAX - 128)
#define MATCH_MAX 273

typedef uint16_t prob_t;
#define PROB_INIT 1024
#define PRICE_SHIFT 6 // prices in 1/64 bit

typedef struct {
	prob_t choice;
	prob_t choice2;
	prob_t low[16][8];
	prob_t mid[16][8];
	prob_t high[256];
} len_model;

typedef struct {
	prob_t is_match[12][16];
	prob_t is_rep[12];
	prob_t is_rep0[12];
	prob_t is_rep1[12];
	prob_t is_rep2[12];
	prob_t is_rep0_long[12][16];
	prob_t dist_slot[4][64];
	prob_t dist_special[128];
	prob_t dist_align[16];
	len_model match_len;
	len_model rep_len;
	prob_t literal[0x300 << 4];
} lzma_model;

typedef struct {
	uint64_t low;
	uint64_t cache_size;
	uint32_t range;
	uint8_t cache;
	uint8_t *out;
} rc_t;

static uint16_t price_tab[2048 >> 4];


static void
price_init(void)
{
	// -log2(p) in 1/64 bit units by repeated squaring (integer only).
	for (uint32_t i = 8; i < 2048; i += 16) {
		uint32_t w = i;
		uint32_t bits = 0;
		for (int j = 0; j < PRICE_SHIFT; ++j) {
			w *= w;
			bits <<= 1;
			while (w >= (UINT32_C(1) << 16)) {
				w >>= 1;
				++bits;
			}
		}
		price_tab[i >> 4] = (uint16_t)((11U << PRICE_SHIFT) - 15 - bits);
	}
}

GXZ_INLINE uint32_t
price_bit(prob_t p, uint32_t bit)
{
	return price_tab[(p ^ ((0U - bit) & 2047)) >> 4];
}

GXZ_INLINE uint32_t price0(prob_t p) { return price_tab[p >> 4]; }
GXZ_INLINE uint32_t price1(prob_t p) { return price_tab[(p ^ 2047) >> 4]; }


GXZ_INLINE void
rc_reset(rc_t *rc, uint8_t *out)
{
	rc->low = 0;
	rc->cache_size = 1;
	rc->range = UINT32_MAX;
	rc->cache = 0;
	rc->out = out;
}

GXZ_INLINE void
rc_shift_low(rc_t *rc)
{
	if ((uint32_t)rc->low < UINT32_C(0xFF000000)
			|| (uint32_t)(rc->low >> 32) != 0) {
		const uint8_t carry = (uint8_t)(rc->low >> 32);
		uint8_t *o = rc->out;
		uint8_t c = rc->cache;
		do {
			*o++ = (uint8_t)(c + carry);
			c = 0xFF;
		} while (--rc->cache_size != 0);
		rc->out = o;
		rc->cache = (uint8_t)(rc->low >> 24);
	}
	++rc->cache_size;
	rc->low = (rc->low & 0x00FFFFFF) << 8;
}

GXZ_INLINE void
rc_bit(rc_t *rc, prob_t *prob, uint32_t bit)
{
	// Selects instead of branches: data-dependent bits of DNA literals
	// are unpredictable. The range is the loop-carried value of every
	// coding loop; its path is shift, multiply, subtract, select.
	const uint32_t p = *prob;
	const uint32_t range = rc->range;
	const uint32_t bound = (range >> 11) * p;
	uint32_t nr = bound;
	uint32_t np = p + ((2048 - p) >> 5);
	uint64_t add = 0;
	if (bit) {
		nr = range - bound;
		np = p - (p >> 5);
		add = bound;
	}
	*prob = (prob_t)np;
	rc->low += add;
	rc->range = nr;
	if (nr < (UINT32_C(1) << 24)) {
		rc->range = nr << 8;
		rc_shift_low(rc);
	}
}

GXZ_INLINE void
rc_direct(rc_t *rc, uint32_t value, unsigned nbits)
{
	do {
		rc->range >>= 1;
		if ((value >> --nbits) & 1)
			rc->low += rc->range;
		if (rc->range < (UINT32_C(1) << 24)) {
			rc->range <<= 8;
			rc_shift_low(rc);
		}
	} while (nbits != 0);
}

GXZ_INLINE void
rc_bittree(rc_t *rc, prob_t *probs, unsigned nbits, uint32_t sym)
{
	uint32_t m = 1;
	do {
		const uint32_t bit = (sym >> --nbits) & 1;
		rc_bit(rc, &probs[m], bit);
		m = (m << 1) | bit;
	} while (nbits != 0);
}

GXZ_INLINE void
rc_bittree_rev(rc_t *rc, prob_t *probs, unsigned nbits, uint32_t sym)
{
	uint32_t m = 1;
	do {
		const uint32_t bit = sym & 1;
		sym >>= 1;
		rc_bit(rc, &probs[m], bit);
		m = (m << 1) | bit;
	} while (--nbits != 0);
}

GXZ_INLINE uint32_t
price_bittree(const prob_t *probs, unsigned nbits, uint32_t sym)
{
	uint32_t price = 0;
	sym |= UINT32_C(1) << nbits;
	do {
		const uint32_t bit = sym & 1;
		sym >>= 1;
		price += price_bit(probs[sym], bit);
	} while (sym != 1);
	return price;
}

GXZ_INLINE uint32_t
price_bittree_rev(const prob_t *probs, unsigned nbits, uint32_t sym)
{
	uint32_t price = 0;
	uint32_t m = 1;
	do {
		const uint32_t bit = sym & 1;
		sym >>= 1;
		price += price_bit(probs[m], bit);
		m = (m << 1) | bit;
	} while (--nbits != 0);
	return price;
}


////////////////////////////////////////////////////////////////////////
// Engine state
////////////////////////////////////////////////////////////////////////

enum { SEG_TEXT = 0, SEG_DNA = 1 };

#define TOK_TEXT UINT32_MAX

// Nearest-occurrence tables for novel DNA (see dt_gather): longest seed
// and largest number of seed lengths.
#define DNA_PL_N 64 // lengths below this get a block-local price
#define DT_KMAX_MAX 14
#define DT_NK_MAX 10

typedef struct {
	uint32_t len;
	uint32_t dist; // 0 = literal run, TOK_TEXT = text span, else distance
} tok_t;

typedef struct {
	uint64_t len;
	uint8_t type;
} seg_t;

typedef struct {
	size_t off; // buffer offset
	size_t len;
	uint8_t type;
} piece_t;

typedef struct {
	uint64_t abs;
	uint32_t aoff;
	uint32_t len;
} tspan_t;

typedef struct {
	uint32_t price;
	uint32_t dist;   // 0 = literal; with len == 1: short rep
	uint32_t reps[4];
	uint16_t len;
	uint8_t state;
	// Two-step moves (see dp_relax2): lr = the edge is a literal followed
	// by a match of len at dist = rep0; pre != 0 = and before the literal
	// a match of pre bytes at the same distance.
	uint8_t lr;
	uint16_t pre;
} dp_node;

/// Compact copy of text spans (tar headers, FASTA headers) with hash
/// chains over 3-byte prefixes. One global arena holds the text of the
/// previous waves; every slice has a local one for its own text.
typedef struct {
	uint8_t *ta;
	uint32_t len;
	uint32_t cap;
	tspan_t *spans;
	size_t nspans;
	size_t spans_cap;
	uint32_t *blk;  // arena block (32 B) -> span index
	uint32_t *head;
	uint32_t *prev;
	unsigned hbits;
	// Second chain over 6-byte prefixes (default and --small): reaches
	// the long matches of a header line without a deep walk through
	// the many occurrences of its 3-byte prefixes.
	bool two;
	uint32_t *head2;
	uint32_t *prev2;
} tarena;

typedef struct {
	uint64_t lits;
	uint64_t matches;
	uint64_t reps;
	uint64_t match_bytes;
	uint64_t text_bytes;
	uint64_t text_out;
	uint64_t lookups;
	uint64_t cands;
	uint64_t chunks;
	uint64_t demoted;
	uint64_t lit_hist[8][2];
	uint64_t mat_hist[8][2];
	double t_index;
	double t_fine;
	double t_collect;
	double t_arena;
	double t_parse;
	double t_encode;
	double t_crc;
	double t_feed;
	double t_side; // read-ahead job of the pool (-T<N>)
	double t_wave; // inside run_wave
} stats_t;

/// One LZMA2 encoder: probability model, range coder, open chunk and
/// output buffer. The stream has one main encoder; when a wave is range
/// coded in parallel, every slice has its own (its first chunk resets
/// the LZMA state, never the dictionary).
typedef struct {
	lzma_model m;
	rc_t rc;
	uint32_t state;
	uint32_t reps[4]; // 1-based distances
	uint8_t *cbuf;
	size_t chunk_off;   // buffer offset where the open chunk started
	bool chunk_open;
	bool first_chunk;
	bool need_state_reset;
	uint8_t *obuf;
	size_t olen;
	size_t ocap;
	uint64_t csize;     // LZMA2 payload bytes produced
	stats_t *st;
} lzenc;

typedef struct {
	size_t off;
	size_t len;
	piece_t *pieces;
	size_t npieces;
	size_t pieces_cap;
	tok_t *toks;
	size_t ntoks;
	size_t toks_cap;
	uint64_t lookups;
	uint64_t cands;
	// Resolved symbols: literal runs, matches, short reps (len 1).
	tok_t *ftoks;
	size_t nftoks;
	size_t ftoks_cap;
	tarena lta;
	dp_node *dp;
	uint32_t *dp_edges;
	uint32_t *dk_slot; // nearest-occurrence tables: 16 bases per position
	uint32_t *dk_cand; // ... and the table entries, read ahead
	uint32_t *dp_hd;   // per DP position: distance of the DNA parser's
	uint16_t *dp_hl;   // match there (0 = none) and its remaining length
	uint64_t dna_dp_bytes;
	bool live_done; // resolved and range coded in one pass
	uint64_t text_bytes;
	uint64_t text_price;
	uint64_t demoted;
	uint64_t weak_bytes; // DNA bytes outside matches >= fine_max
	uint64_t dna_bytes;
	// Index entries collected for partitioned insertion (-T<N>): one
	// list per bucket partition, each in position order.
	uint64_t **ixp; // bucket << 32 | position with tag
	size_t *nixp;
	size_t *ixp_cap;
	// Encoder of the slice when the wave is range coded in parallel
	lzenc z;
	stats_t zst;
} slice_t;



typedef struct {
	gxz_archive base_iface;
	FILE *out;
	int verbose;
	bool raw; // raw stream: no tar EOF at the end

	// Parameters
	unsigned k;          // anchor k-mer length (bytes)
	unsigned s_log;      // log2 of the fine reference sampling step
	unsigned c_log;      // log2 of the coarse step (pre-parse index)
	unsigned c_log_mt;   // largest coarse log2 step in waves of several slices
	unsigned wave_c_log; // coarse step of the wave being processed
	unsigned fine_max;   // matches shorter than this get fine sampling
	unsigned hbits;      // hash table bits
	unsigned ring_bits;  // chain ring bits
	unsigned max_cands;  // chain candidates examined per lookup
	unsigned min_match;  // minimum anchored match length
	unsigned lc, lp, pb;
	size_t slice_size;
	unsigned nslices;    // slices per wave
	unsigned diag_pen;    // score penalty per mismatch on a diagonal
	unsigned diag_limit;  // diagonal is dropped above this score
	unsigned diag_accept; // run length that confirms a diagonal
	unsigned demote_max; // matches up to this length are price-checked
	unsigned switch_len; // bridged runs below this trigger a re-probe
	unsigned horizon;    // look-ahead of the candidate cost model
	size_t accel_after;  // failed probes before probing gets sparser
	size_t accel_keep;   // diagonal runs shorter than this keep the probe step
	unsigned sw_backoff; // max log2 of skipped re-probe checks
	unsigned sw_probes;  // positions probed at a weak mismatch
	unsigned sw_probes_coarse; // same, after a long (coarse-indexed) copy
	unsigned sw_probes_coarse_mt; // same, waves of several slices
	unsigned wave_sw_probes;      // value for the current wave

	// Window: buf[0] is absolute stream position `base`.
	uint8_t *buf;
	size_t cap;
	uint64_t base;
	uint64_t fill; // absolute end of buffered data
	uint64_t done; // absolute end of encoded data

	seg_t *segs;
	size_t nsegs;
	size_t segs_cap;

	slice_t *slices;
	pool_t *pool; // NULL when single-threaded
	size_t ix_nsl;   // slices of the wave being indexed
	bool ix_sorted;  // fine entries: keep chains sorted by position

	// DNA index
	uint32_t *head;
	uint32_t *chain;

	// Contig-start index: one entry per sequence line, keyed by its
	// first bases. Lets a contig start reuse the distance of a previous
	// contig that begins with the same sequence, so that the header
	// tail and the contig start share one match distance.
	uint32_t *cs_head;
	uint32_t *cs_pos;
	uint32_t *cs_prev;
	uint32_t cs_n;
	uint32_t cs_cap;

	// Text of the previous waves
	tarena gta;
	unsigned text_nice;
	unsigned text_depth;
	unsigned text_depth2; // depth of the 6-byte chain (0: not kept)
	// Nearest-occurrence tables for novel DNA (see dt_gather).
	uint32_t *dt[DT_KMAX_MAX + 1]; // dt[k]: last position of each k-mer
	uint32_t *dt_mem;
	uint32_t *dt_big;    // table of the longest seed, 64-byte aligned
	void *dt_big_mem;
	size_t hist;         // bytes of history kept in the window (>= 64 MiB):
	                     // the largest distance of a seed-table match
	size_t slide;        // slide space of the window
	uint32_t dt_ring;    // positions covered by dt_prev
	uint32_t *dt_prev;   // earlier occurrence of the longest seed, by position
	unsigned dt_chain;   // occurrences tried beyond the nearest (0 = none)
	unsigned text_inherit; // text: shortest match that is inherited (0 = off)
	unsigned text_inh_div; // ... and divisor of the chain depths then (0: no search)
	unsigned dt_nsm;     // seed lengths with a table of their own
	unsigned dt_ks[DT_NK_MAX]; // ... in increasing order
	unsigned dt_nk;      // all seed lengths: those and the three longest
	unsigned dt_kmin, dt_kmax;
	unsigned dk_ins;     // 1: positions inside matches are inserted too
	bool text_live;      // text DP: block prices and two-step moves as DNA
	bool dna_lr;      // two-step moves (literal + rep0) in that parse
	uint32_t dna_anchor; // matches of the DNA parser from this length on
	                     // stay as they are; 0: only literal runs are parsed
	unsigned dna_dp_min; // shortest literal run that is parsed optimally
	unsigned dna_nice;   // nice length of that parse
	bool dna_dp;
	bool live;           // -T1: resolve with live prices (see live_flush)

	// Probabilities at the end of the previous wave: the price model of
	// the parse stage (read-only while slices are parsed in parallel),
	// with length, distance-slot and align prices tabulated per wave.
	lzma_model snap;
	uint32_t pt_len[2][16][MATCH_MAX + 1]; // [match|rep][pos_state][len]
	uint32_t pt_slot[4][64];
	uint32_t pt_align[16];
	unsigned cur_nslices; // slices of the next wave (ramps up to nslices)
	// -T<N>: a parsed wave is range coded while the next wave is parsed.
	slice_t *lag_slices; // slices of the wave waiting for range coding
	size_t lag_nsl;      // their number (0: no wave is waiting)
	size_t lag_w0;       // buffer offset where the waiting wave starts
	uint64_t lag_end;    // stream position where it ends
	bool lag_par;        // it is range coded per slice (state resets)
	size_t enc_jobs;     // range coding jobs at the head of a job list
	size_t wave_nsl;     // parse jobs that follow them
	size_t bg_off, bg_len; // bytes of the wave for the background CRC
	bool bg_encode;      // the background job range codes the waiting wave
	void (*side_job)(void *ctx); // extra job(s) of every wave (read-ahead)
	void *side_ctx;
	size_t side_jobs;
	size_t wave_members; // tar members begun since the last wave
	uint64_t parsed;     // stream position parsed so far (>= done)
	uint64_t aged;       // stream position of the last index_age()
	uint64_t last_in;    // input bytes of the wave range coded last
	uint64_t last_out;   // its compressed bytes
	uint64_t lag_total;  // input bytes of the waiting wave

	// Main LZMA encoder
	lzenc z0;
	uint32_t pb_mask;
	uint32_t lp_mask;
	bool par_encode;    // range code the next wave in parallel
	bool par_index;     // partitioned parallel index insertion
	bool fine_pre;      // next wave: fine grid before parsing
	bool incr;          // this wave: index each piece as it is parsed
	bool incr_ok;       // incremental indexing allowed (tuning switch)
	unsigned text_gta_skip; // text: the arena of earlier waves is searched
	                        // only if the local one has no match this long
	unsigned fine_pre_pct; // weak-byte share of a wave that triggers it
	size_t par_min;     // compressed bytes per slice that justify it

	// Output
	uint64_t emitted;   // bytes written to the file
	uint64_t usize;
	uint64_t crc;
	uint32_t block_header_size;
	lzma_options_lzma opt_lzma;
	lzma_filter filters[2];

	stats_t st;
} genc;


////////////////////////////////////////////////////////////////////////
// Output and LZMA2 chunk framing
////////////////////////////////////////////////////////////////////////

static void
out_reserve(genc *e, lzenc *z, size_t n)
{
	(void)e;
	if (z->ocap - z->olen >= n)
		return;
	size_t ncap = z->ocap * 2 + n;
	z->obuf = realloc(z->obuf, ncap);
	if (z->obuf == NULL)
		gxz_die("out of memory");
	z->ocap = ncap;
}


static int
out_flush(genc *e)
{
	lzenc *const z = &e->z0;
	if (z->olen > 0) {
		if (fwrite(z->obuf, 1, z->olen, e->out) != z->olen)
			return -1;
		e->emitted += z->olen;
		z->olen = 0;
	}
	return 0;
}


static void
model_reset(genc *e, lzenc *z)
{
	prob_t *p = (prob_t *)&z->m;
	const size_t n = (sizeof(z->m) - sizeof(z->m.literal)) / sizeof(prob_t)
			+ ((size_t)0x300 << (e->lc + e->lp));
	for (size_t i = 0; i < n; ++i)
		p[i] = PROB_INIT;
	z->state = 0;
	z->reps[0] = z->reps[1] = z->reps[2] = z->reps[3] = 1;
}


GXZ_INLINE size_t
chunk_csize(const lzenc *z)
{
	return (size_t)(z->rc.out - z->cbuf) + (size_t)z->rc.cache_size + 4;
}


static void
chunk_begin(genc *e, lzenc *z, size_t off)
{
	rc_reset(&z->rc, z->cbuf);
	z->chunk_off = off;
	z->chunk_open = true;
	if (z->need_state_reset) {
		model_reset(e, z);
	}
}


static void
chunk_end(genc *e, lzenc *z, size_t off)
{
	if (!z->chunk_open)
		return;
	z->chunk_open = false;
	const size_t usize = off - z->chunk_off;
	if (usize == 0)
		return;

	for (int i = 0; i < 5; ++i)
		rc_shift_low(&z->rc);
	const size_t csize = (size_t)(z->rc.out - z->cbuf);
	if (csize > LZMA2_CMAX || usize > LZMA2_UMAX)
		gxz_die("internal error: LZMA2 chunk overflow (%zu, %zu)",
				csize, usize);

	out_reserve(e, z, csize + 8);
	uint8_t *h = z->obuf + z->olen;
	size_t n = 0;
	unsigned mode = 0;
	if (z->first_chunk)
		mode = 3;
	else if (z->need_state_reset)
		mode = 1;
	h[n++] = (uint8_t)(0x80 | (mode << 5) | ((usize - 1) >> 16));
	h[n++] = (uint8_t)((usize - 1) >> 8);
	h[n++] = (uint8_t)(usize - 1);
	h[n++] = (uint8_t)((csize - 1) >> 8);
	h[n++] = (uint8_t)(csize - 1);
	if (mode >= 2)
		h[n++] = (uint8_t)((e->pb * 5 + e->lp) * 9 + e->lc);
	memcpy(h + n, z->cbuf, csize);
	z->olen += n + csize;
	z->csize += n + csize;
	z->first_chunk = false;
	z->need_state_reset = false;
	++z->st->chunks;
}


/// Make sure the open chunk can take one more symbol; returns the
/// uncompressed room left in the chunk.
GXZ_INLINE size_t
chunk_room(genc *e, lzenc *z, size_t off)
{
	if (GXZ_UNLIKELY(!z->chunk_open)) {
		chunk_begin(e, z, off);
		return LZMA2_UMAX;
	}
	const size_t used = off - z->chunk_off;
	if (GXZ_UNLIKELY(used >= LZMA2_UMAX - 1
			|| chunk_csize(z) >= CHUNK_CLIMIT)) {
		chunk_end(e, z, off);
		chunk_begin(e, z, off);
		return LZMA2_UMAX;
	}
	return LZMA2_UMAX - used;
}


////////////////////////////////////////////////////////////////////////
// LZMA symbol encoding
////////////////////////////////////////////////////////////////////////

#define ST_IS_LIT(s) ((s) < 7)

GXZ_INLINE uint32_t
st_lit(uint32_t s)
{
	return s <= 3 ? 0 : (s <= 9 ? s - 3 : s - 6);
}

#define ST_MATCH(s) ((s) < 7 ? 7U : 10U)
#define ST_LONGREP(s) ((s) < 7 ? 8U : 11U)
#define ST_SHORTREP(s) ((s) < 7 ? 9U : 11U)


GXZ_INLINE size_t
lit_ctx(const genc *e, size_t off)
{
	const uint32_t prev = off > 0 ? e->buf[off - 1] : 0;
	const uint32_t pos = (uint32_t)(off + e->base);
	return (size_t)(((pos & e->lp_mask) << e->lc)
			| (prev >> (8 - e->lc))) * 0x300;
}


GXZ_INLINE void
enc_literal(genc *e, lzenc *z, size_t off)
{
	const uint32_t ps = (uint32_t)(off + e->base) & e->pb_mask;
	// The coder state is copied to locals for the symbol, so that it
	// stays in registers between the binary decisions.
	rc_t lrc = z->rc;
	rc_t *const rc = &lrc;
	rc_bit(rc, &z->m.is_match[z->state][ps], 0);
	prob_t *probs = z->m.literal + lit_ctx(e, off);
	uint32_t sym = e->buf[off];

	if (ST_IS_LIT(z->state)) {
		rc_bittree(rc, probs, 8, sym);
	} else {
		uint32_t mb = e->buf[off - z->reps[0]];
		uint32_t offset = 0x100;
		sym |= 0x100;
		do {
			mb <<= 1;
			const uint32_t match_bit = mb & offset;
			const uint32_t idx = offset + match_bit + (sym >> 8);
			const uint32_t bit = (sym >> 7) & 1;
			rc_bit(rc, &probs[idx], bit);
			sym <<= 1;
			offset &= ~(mb ^ sym);
		} while (sym < (UINT32_C(1) << 16));
	}
	z->rc = lrc;
	z->state = st_lit(z->state);
}


GXZ_INLINE uint32_t
price_literal(const genc *e, const lzma_model *m, size_t off,
		uint32_t state, uint32_t rep0)
{
	const uint32_t ps = (uint32_t)(off + e->base) & e->pb_mask;
	uint32_t price = price0(m->is_match[state][ps]);
	const prob_t *probs = m->literal + lit_ctx(e, off);
	uint32_t sym = e->buf[off];

	if (ST_IS_LIT(state)) {
		price += price_bittree(probs, 8, sym);
	} else {
		uint32_t mb = e->buf[off - rep0];
		uint32_t offset = 0x100;
		sym |= 0x100;
		do {
			mb <<= 1;
			const uint32_t match_bit = mb & offset;
			const uint32_t idx = offset + match_bit + (sym >> 8);
			const uint32_t bit = (sym >> 7) & 1;
			price += price_bit(probs[idx], bit);
			sym <<= 1;
			offset &= ~(mb ^ sym);
		} while (sym < (UINT32_C(1) << 16));
	}
	return price;
}


GXZ_INLINE void
enc_len(rc_t *rc, len_model *lm, uint32_t ps, uint32_t len)
{
	len -= 2;
	if (len < 8) {
		rc_bit(rc, &lm->choice, 0);
		rc_bittree(rc, lm->low[ps], 3, len);
	} else if (len < 16) {
		rc_bit(rc, &lm->choice, 1);
		rc_bit(rc, &lm->choice2, 0);
		rc_bittree(rc, lm->mid[ps], 3, len - 8);
	} else {
		rc_bit(rc, &lm->choice, 1);
		rc_bit(rc, &lm->choice2, 1);
		rc_bittree(rc, lm->high, 8, len - 16);
	}
}


GXZ_INLINE uint32_t
price_len(const len_model *lm, uint32_t ps, uint32_t len)
{
	len -= 2;
	if (len < 8)
		return price0(lm->choice) + price_bittree(lm->low[ps], 3, len);
	if (len < 16)
		return price1(lm->choice) + price0(lm->choice2)
				+ price_bittree(lm->mid[ps], 3, len - 8);
	return price1(lm->choice) + price1(lm->choice2)
			+ price_bittree(lm->high, 8, len - 16);
}


GXZ_INLINE uint32_t
dist_slot_of(uint32_t d0)
{
	if (d0 < 4)
		return d0;
	const uint32_t n = 31 - clz32(d0);
	return (n << 1) | ((d0 >> (n - 1)) & 1);
}


GXZ_INLINE uint32_t
price_dist(const lzma_model *m, uint32_t dist, uint32_t len)
{
	const uint32_t d0 = dist - 1;
	const uint32_t slot = dist_slot_of(d0);
	const uint32_t ls = len < 6 ? len - 2 : 3;
	uint32_t price = price_bittree(m->dist_slot[ls], 6, slot);
	if (slot >= 4) {
		const uint32_t footer = (slot >> 1) - 1;
		const uint32_t dbase = (2 | (slot & 1)) << footer;
		const uint32_t red = d0 - dbase;
		if (slot < 14) {
			price += price_bittree_rev(
					m->dist_special + dbase - slot - 1,
					footer, red);
		} else {
			price += (footer - 4) << PRICE_SHIFT;
			price += price_bittree_rev(m->dist_align, 4,
					red & 15);
		}
	}
	return price;
}


/// Encode a match of len bytes (2..273, or 1 for a short rep0) at
/// 1-based distance dist. Rep distances are detected here.
GXZ_INLINE void
enc_match(genc *e, lzenc *z, size_t off, uint32_t dist, uint32_t len)
{
	const uint32_t ps = (uint32_t)(off + e->base) & e->pb_mask;
	// Coder state in locals (registers) for the whole symbol.
	rc_t lrc = z->rc;
	rc_t *const rc = &lrc;
	const uint32_t st = z->state;
	rc_bit(rc, &z->m.is_match[st][ps], 1);

	if (dist == z->reps[0]) {
		rc_bit(rc, &z->m.is_rep[st], 1);
		rc_bit(rc, &z->m.is_rep0[st], 0);
		rc_bit(rc, &z->m.is_rep0_long[st][ps], len != 1);
		if (len == 1) {
			z->state = ST_SHORTREP(st);
			z->rc = lrc;
			return;
		}
		enc_len(rc, &z->m.rep_len, ps, len);
		z->state = ST_LONGREP(st);
		++z->st->reps;
		z->rc = lrc;
		return;
	}

	if (dist == z->reps[1]) {
		rc_bit(rc, &z->m.is_rep[st], 1);
		rc_bit(rc, &z->m.is_rep0[st], 1);
		rc_bit(rc, &z->m.is_rep1[st], 0);
		z->reps[1] = z->reps[0];
	} else if (dist == z->reps[2]) {
		rc_bit(rc, &z->m.is_rep[st], 1);
		rc_bit(rc, &z->m.is_rep0[st], 1);
		rc_bit(rc, &z->m.is_rep1[st], 1);
		rc_bit(rc, &z->m.is_rep2[st], 0);
		z->reps[2] = z->reps[1];
		z->reps[1] = z->reps[0];
	} else if (dist == z->reps[3]) {
		rc_bit(rc, &z->m.is_rep[st], 1);
		rc_bit(rc, &z->m.is_rep0[st], 1);
		rc_bit(rc, &z->m.is_rep1[st], 1);
		rc_bit(rc, &z->m.is_rep2[st], 1);
		z->reps[3] = z->reps[2];
		z->reps[2] = z->reps[1];
		z->reps[1] = z->reps[0];
	} else {
		rc_bit(rc, &z->m.is_rep[st], 0);
		enc_len(rc, &z->m.match_len, ps, len);
		const uint32_t d0 = dist - 1;
		const uint32_t slot = dist_slot_of(d0);
		rc_bittree(rc, z->m.dist_slot[len < 6 ? len - 2 : 3], 6, slot);
		if (slot >= 4) {
			const uint32_t footer = (slot >> 1) - 1;
			const uint32_t dbase = (2 | (slot & 1)) << footer;
			const uint32_t red = d0 - dbase;
			if (slot < 14) {
				rc_bittree_rev(rc,
					z->m.dist_special + dbase - slot - 1,
					footer, red);
			} else {
				rc_direct(rc, red >> 4, footer - 4);
				rc_bittree_rev(rc, z->m.dist_align, 4, red & 15);
			}
		}
		z->reps[3] = z->reps[2];
		z->reps[2] = z->reps[1];
		z->reps[1] = z->reps[0];
		z->reps[0] = dist;
		z->state = ST_MATCH(st);
		++z->st->matches;
		z->rc = lrc;
		return;
	}

	z->reps[0] = dist;
	enc_len(rc, &z->m.rep_len, ps, len);
	z->state = ST_LONGREP(st);
	++z->st->reps;
	z->rc = lrc;
}


/// Parse-stage view of the encoder: the price model (probabilities at
/// the end of the previous wave) plus the LZMA state and rep distances
/// implied by the symbols emitted so far in the slice. Rep distances
/// are 0 while unknown (start of a slice).
typedef struct {
	const lzma_model *m;
	uint32_t state;
	uint32_t reps[4];
} simctx;


GXZ_INLINE void
sim_lits(simctx *s, size_t n)
{
	for (size_t i = 0; i < n && i < 3; ++i)
		s->state = st_lit(s->state);
}


GXZ_INLINE void
sim_match(simctx *s, uint32_t dist, size_t len)
{
	uint32_t *r = s->reps;
	if (dist == r[0]) {
		s->state = ST_LONGREP(s->state);
	} else if (dist == r[1] || dist == r[2] || dist == r[3]) {
		if (dist != r[1]) {
			if (dist != r[2])
				r[3] = r[2];
			r[2] = r[1];
		}
		r[1] = r[0];
		r[0] = dist;
		s->state = ST_LONGREP(s->state);
	} else {
		r[3] = r[2];
		r[2] = r[1];
		r[1] = r[0];
		r[0] = dist;
		s->state = ST_MATCH(s->state);
	}
	if (len > MATCH_MAX)
		s->state = 11; // continued as rep0 matches
}


/// Price of coding len bytes (2..273) at dist in the simulated state.
static uint32_t
price_match(const genc *e, const simctx *sim, size_t off, uint32_t dist,
		uint32_t len)
{
	const lzma_model *m = sim->m;
	const uint32_t ps = (uint32_t)(off + e->base) & e->pb_mask;
	const uint32_t st = sim->state;
	uint32_t price = price1(m->is_match[st][ps]);

	if (dist == sim->reps[0]) {
		price += price1(m->is_rep[st]) + price0(m->is_rep0[st])
				+ price1(m->is_rep0_long[st][ps]);
		return price + price_len(&m->rep_len, ps, len);
	}
	if (dist == sim->reps[1]) {
		price += price1(m->is_rep[st]) + price1(m->is_rep0[st])
				+ price0(m->is_rep1[st]);
		return price + price_len(&m->rep_len, ps, len);
	}
	if (dist == sim->reps[2]) {
		price += price1(m->is_rep[st]) + price1(m->is_rep0[st])
				+ price1(m->is_rep1[st])
				+ price0(m->is_rep2[st]);
		return price + price_len(&m->rep_len, ps, len);
	}
	if (dist == sim->reps[3]) {
		price += price1(m->is_rep[st]) + price1(m->is_rep0[st])
				+ price1(m->is_rep1[st])
				+ price1(m->is_rep2[st]);
		return price + price_len(&m->rep_len, ps, len);
	}
	price += price0(m->is_rep[st]);
	price += price_len(&m->match_len, ps, len);
	return price + price_dist(m, dist, len);
}


/// Encode n literals starting at off.
static void
enc_lit_run(genc *e, lzenc *z, size_t off, size_t n)
{
	z->st->lits += n;
	while (n > 0) {
		size_t room = chunk_room(e, z, off);
		// Encode a batch without re-checking the compressed limit
		// for every byte: 32 literals take well under 128 bytes.
		size_t batch = n < 32 ? n : 32;
		if (batch > room)
			batch = room;
		// The first literal may follow a match (matched-literal
		// coding); the others are plain literals. Their coding loop
		// keeps the range coder in registers.
		enc_literal(e, z, off);
		if (batch > 1) {
			rc_t rc = z->rc;
			uint32_t state = z->state;
			const uint8_t *const buf = e->buf;
			const uint32_t delta = (uint32_t)e->base;
			const uint32_t pb_mask = e->pb_mask;
			const uint32_t lp_mask = e->lp_mask;
			const unsigned lc = e->lc;
			uint32_t prev = buf[off];
			for (size_t i = 1; i < batch; ++i) {
				const uint32_t pos = (uint32_t)(off + i) + delta;
				rc_bit(&rc, &z->m.is_match[state][pos & pb_mask], 0);
				prob_t *probs = z->m.literal + (size_t)(
					((pos & lp_mask) << lc) | (prev >> (8 - lc)))
					* 0x300;
				const uint32_t sym = buf[off + i];
				uint32_t m = 1;
				int b = 7;
				if ((sym & 0xE0) == 0x40) {
					// Uppercase letter (every base): the three
					// high bits are 0, 1, 0. Coding known
					// bits as constants shortens the range
					// update of each (no select).
					rc_bit(&rc, &probs[1], 0);
					rc_bit(&rc, &probs[2], 1);
					rc_bit(&rc, &probs[5], 0);
					const uint32_t b4 = (sym >> 4) & 1;
					rc_bit(&rc, &probs[10], b4);
					m = 20 | b4;
					b = 3;
					if ((sym & 8) == 0) {
						// A, C, G, T: bit 3 is 0 as well.
						rc_bit(&rc, &probs[m], 0);
						m <<= 1;
						b = 2;
					}
				}
				for (; b >= 0; --b) {
					const uint32_t bit = (sym >> b) & 1;
					rc_bit(&rc, &probs[m], bit);
					m = (m << 1) | bit;
				}
				prev = sym;
				state = st_lit(state);
			}
			z->rc = rc;
			z->state = state;
		}
		off += batch;
		n -= batch;
	}
}


#define REP_BATCH 8 // maximum-length rep0 matches coded per group

/// Encode a match of arbitrary length (>= 2), splitting into LZMA
/// matches of at most 273 bytes and across LZMA2 chunk boundaries.
static void
enc_match_run(genc *e, lzenc *z, size_t off, uint32_t dist, size_t len)
{
	z->st->match_bytes += len;
	while (len > 0) {
		if (len == 1) {
			// Cannot happen through the splitting below, but keep
			// the encoder total: a single byte goes out as literal.
			enc_lit_run(e, z, off, 1);
			return;
		}
		size_t room = chunk_room(e, z, off);
		if (room < 2) {
			chunk_end(e, z, off);
			chunk_begin(e, z, off);
			room = LZMA2_UMAX;
		}
		if (z->state == 11 && dist == z->reps[0]
				&& len >= REP_BATCH * MATCH_MAX + 2
				&& room >= REP_BATCH * MATCH_MAX) {
			// Inside a long copy: maximum-length matches at the
			// current distance, one after another. All fourteen
			// binary decisions of each are known in advance, so
			// a group is coded with the coder state in registers
			// and without selects. (A group adds at most 11 bytes
			// per symbol, within the slack that chunk_room left.)
			rc_t rc = z->rc;
			lzma_model *const m = &z->m;
			for (unsigned i = 0; i < REP_BATCH; ++i) {
				const uint32_t ps = (uint32_t)(off + e->base)
						& e->pb_mask;
				rc_bit(&rc, &m->is_match[11][ps], 1);
				rc_bit(&rc, &m->is_rep[11], 1);
				rc_bit(&rc, &m->is_rep0[11], 0);
				rc_bit(&rc, &m->is_rep0_long[11][ps], 1);
				rc_bit(&rc, &m->rep_len.choice, 1);
				rc_bit(&rc, &m->rep_len.choice2, 1);
				for (uint32_t t = 1; t < 256; t = 2 * t + 1)
					rc_bit(&rc, &m->rep_len.high[t], 1);
				off += MATCH_MAX;
			}
			z->rc = rc;
			z->st->reps += REP_BATCH;
			len -= REP_BATCH * MATCH_MAX;
			continue;
		}
		size_t l = len < MATCH_MAX ? len : MATCH_MAX;
		if (l > room)
			l = room;
		if (len - l == 1)
			--l;
		if (l < 2) {
			// room == 2 and len == 3: start a new chunk instead.
			chunk_end(e, z, off);
			chunk_begin(e, z, off);
			continue;
		}
		enc_match(e, z, off, dist, (uint32_t)l);
		off += l;
		len -= l;
	}
}


////////////////////////////////////////////////////////////////////////
// DNA index
////////////////////////////////////////////////////////////////////////

GXZ_INLINE uint64_t
kmer_hash64(const uint8_t *p, unsigned k)
{
	const uint64_t a = ld64(p);
	const uint64_t b = ld64(p + k - 8);
	uint64_t h = (a * UINT64_C(0x9E3779B185EBCA87))
			^ (b * UINT64_C(0xC2B2AE3D27D4EB4F));
	h = (h ^ (h >> 29)) * UINT64_C(0x165667B19E3779F9);
	return h;
}

GXZ_INLINE uint32_t
kmer_hash(const uint8_t *p, unsigned k, unsigned hbits)
{
	return (uint32_t)(kmer_hash64(p, k) >> (64 - hbits));
}

// Index entries are absolute positions (mod 2^32) on the fine sampling
// grid; their low s_log bits are free and hold a tag taken from the
// k-mer hash, so that most entries of other k-mers sharing the bucket
// are rejected without touching the window.
#define HASH_BUCKET(h, hbits) ((uint32_t)((h) >> (64 - (hbits))))
#define HASH_TAG(h, tmask) ((uint32_t)((h) >> 12) & (tmask))


/// Insert the sampled k-mers of a DNA piece into the hash chains.
static void
index_piece(genc *e, size_t off, size_t len, unsigned step_log)
{
	const unsigned k = e->k;
	if (len < k)
		return;
	const uint32_t step = UINT32_C(1) << step_log;
	const uint32_t ring_mask = (UINT32_C(1) << e->ring_bits) - 1;
	const uint8_t *buf = e->buf;
	uint32_t *head = e->head;
	uint32_t *chain = e->chain;

	// First sampled absolute position >= piece start.
	const uint64_t abs0 = (off + e->base + step - 1) & ~(uint64_t)(step - 1);
	size_t p = (size_t)(abs0 - e->base);
	const size_t end = off + len - k; // last valid k-mer start
	const uint32_t delta = (uint32_t)e->base; // pos32 = off + delta

	enum { BATCH = 32 };
	uint32_t hs[BATCH];
	uint32_t tg[BATCH];
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	while (p <= end) {
		unsigned nb = 0;
		size_t q = p;
		for (; nb < BATCH && q <= end; q += step) {
			const uint64_t h64 = kmer_hash64(buf + q, k);
			const uint32_t h = HASH_BUCKET(h64, e->hbits);
			hs[nb] = h;
			tg[nb++] = HASH_TAG(h64, tmask);
			prefetch_w(&head[h]);
		}
		q = p;
		for (unsigned i = 0; i < nb; ++i, q += step) {
			const uint64_t w = ld64(buf + q);
			// Skip homopolymer k-mers (N runs): handled as runs.
			if (GXZ_UNLIKELY(w == ((w >> 8) | (w << 56))))
				continue;
			const uint32_t pos32 = (uint32_t)q + delta;
			chain[(pos32 >> e->s_log) & ring_mask] = head[hs[i]];
			head[hs[i]] = pos32 | tg[i];
		}
		p = q;
	}
}


/// Fine sampling of [a, b) (buffer offsets; every k-mer starting there
/// fits its piece), done after parsing: positions on the coarse grid are
/// already indexed. Chains stay sorted by position, so an entry is
/// linked behind newer entries of the same bucket (coarse entries of
/// later positions in the wave).
static void
index_fine(genc *e, size_t a, size_t b)
{
	const unsigned k = e->k;
	const uint32_t step = UINT32_C(1) << e->s_log;
	const uint32_t cmask = (UINT32_C(1) << e->wave_c_log) - 1;
	const uint32_t ring_mask = (UINT32_C(1) << e->ring_bits) - 1;
	const uint8_t *buf = e->buf;
	uint32_t *head = e->head;
	uint32_t *chain = e->chain;
	const uint32_t delta = (uint32_t)e->base;

	const uint64_t abs0 = (a + e->base + step - 1) & ~(uint64_t)(step - 1);
	size_t p = (size_t)(abs0 - e->base);

	enum { BATCH = 32 };
	uint32_t hs[BATCH];
	uint32_t tg[BATCH];
	const uint32_t tmask = step - 1;
	while (p < b) {
		unsigned nb = 0;
		size_t q = p;
		for (; nb < BATCH && q < b; q += step) {
			const uint64_t h64 = kmer_hash64(buf + q, k);
			const uint32_t h = HASH_BUCKET(h64, e->hbits);
			hs[nb] = h;
			tg[nb++] = HASH_TAG(h64, tmask);
			prefetch_w(&head[h]);
		}
		q = p;
		for (unsigned i = 0; i < nb; ++i, q += step) {
			const uint32_t x = (uint32_t)q + delta;
			if ((x & cmask) == 0)
				continue; // on the coarse grid
			const uint64_t w = ld64(buf + q);
			if (GXZ_UNLIKELY(w == ((w >> 8) | (w << 56))))
				continue;
			const uint32_t slot = (x >> e->s_log) & ring_mask;
			uint32_t c = head[hs[i]] & ~tmask;
			if (GXZ_LIKELY(c - x - 1 >= (UINT32_C(1) << 31))) {
				chain[slot] = head[hs[i]];
				head[hs[i]] = x | tg[i];
				continue;
			}
			// c is newer than x: find the last entry newer than x.
			unsigned steps = 16;
			for (;;) {
				const uint32_t nx = chain[(c >> e->s_log) & ring_mask]
						& ~tmask;
				if (nx - x - 1 >= (UINT32_C(1) << 31)
						|| c - nx - 1 >= (UINT32_C(1) << 31)
						|| --steps == 0)
					break;
				c = nx;
			}
			if (steps != 0) {
				const uint32_t cs = (c >> e->s_log) & ring_mask;
				chain[slot] = chain[cs];
				chain[cs] = x | tg[i];
			}
		}
		p = q;
	}
}


/// Fine-index the parts of a parsed slice that are not covered by long
/// matches: novel or divergent sequence, where later genomes need short
/// anchors. Long copies stay on the coarse grid only.
/// Collect the index entries of the k-mers starting in [a, b) on the
/// given sampling grid (buffer offsets), for partitioned insertion.
static void
collect_range(const genc *e, slice_t *sl, size_t a, size_t b,
		unsigned step_log, bool skip_coarse)
{
	const unsigned k = e->k;
	const uint32_t step = UINT32_C(1) << step_log;
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	const uint32_t cmask = (UINT32_C(1) << e->wave_c_log) - 1;
	const uint8_t *buf = e->buf;
	const uint32_t delta = (uint32_t)e->base;
	const uint64_t nparts = e->pool->nthreads;
	const uint64_t abs0 = (a + e->base + step - 1) & ~(uint64_t)(step - 1);

	for (size_t q = (size_t)(abs0 - e->base); q < b; q += step) {
		const uint32_t x = (uint32_t)q + delta;
		if (skip_coarse && (x & cmask) == 0)
			continue;
		const uint64_t w = ld64(buf + q);
		if (GXZ_UNLIKELY(w == ((w >> 8) | (w << 56))))
			continue;
		const uint64_t h64 = kmer_hash64(buf + q, k);
		const uint64_t bucket = HASH_BUCKET(h64, e->hbits);
		const size_t part = (size_t)((bucket * nparts) >> e->hbits);
		if (GXZ_UNLIKELY(sl->nixp[part] == sl->ixp_cap[part])) {
			sl->ixp_cap[part] = sl->ixp_cap[part] * 2 + (1U << 13);
			sl->ixp[part] = realloc(sl->ixp[part],
					sl->ixp_cap[part] * sizeof(uint64_t));
			if (sl->ixp[part] == NULL)
				gxz_die("out of memory");
		}
		sl->ixp[part][sl->nixp[part]++] = (bucket << 32) | x
				| HASH_TAG(h64, tmask);
	}
}


/// Reset the partition lists of a slice (allocated on first use).
static void
collect_begin(const genc *e, slice_t *sl)
{
	const size_t nparts = e->pool->nthreads;
	if (sl->ixp == NULL) {
		sl->ixp = xcalloc(nparts, sizeof(uint64_t *));
		sl->nixp = xcalloc(nparts, sizeof(size_t));
		sl->ixp_cap = xcalloc(nparts, sizeof(size_t));
	}
	for (size_t t = 0; t < nparts; ++t)
		sl->nixp[t] = 0;
}


#define IX_DONE UINT64_C(0xFFFFFFFF)

/// Phase 1 of partitioned insertion for one entry: update the bucket
/// head and leave in the entry the value that its chain slot must get
/// (written in phase 2 by the thread that owns the slice, so that no two
/// threads write neighbouring chain slots). With sorted, an entry older
/// than the head (a coarse entry of a later position) is linked behind
/// the newer entries at once; this only reads chain slots of coarse
/// entries, which are complete.
GXZ_INLINE void
ix_insert(genc *e, uint64_t *entp, bool sorted)
{
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	const uint32_t ring_mask = (UINT32_C(1) << e->ring_bits) - 1;
	uint32_t *head = e->head;
	uint32_t *chain = e->chain;
	const uint64_t ent = *entp;
	const uint32_t b = (uint32_t)(ent >> 32);
	const uint32_t xt = (uint32_t)ent;
	const uint32_t x = xt & ~tmask;
	uint32_t c = head[b] & ~tmask;
	if (!sorted || c - x - 1 >= (UINT32_C(1) << 31)) {
		*entp = ((uint64_t)head[b] << 32) | xt;
		head[b] = xt;
		return;
	}
	unsigned steps = 16;
	for (;;) {
		const uint32_t nx = chain[(c >> e->s_log) & ring_mask] & ~tmask;
		if (nx - x - 1 >= (UINT32_C(1) << 31)
				|| c - nx - 1 >= (UINT32_C(1) << 31)
				|| --steps == 0)
			break;
		c = nx;
	}
	if (steps != 0) {
		const uint32_t cs = (c >> e->s_log) & ring_mask;
		chain[(x >> e->s_log) & ring_mask] = chain[cs];
		chain[cs] = xt;
	}
	*entp = (IX_DONE << 32) | xt;
}


/// Phase 1 for bucket partition `part`: a bucket is owned by one thread
/// and entries are visited in stream order, so the result equals serial
/// insertion. A short ring delays each insertion until its bucket has
/// been prefetched.
static void
index_apply_job(void *arg, size_t part, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	const bool sorted = e->ix_sorted;
	enum { Q = 16 };
	uint64_t *ring[Q];
	unsigned rn = 0, rh = 0;

	for (size_t j = 0; j < e->ix_nsl; ++j) {
		uint64_t *ix = e->slices[j].ixp[part];
		const size_t n = e->slices[j].nixp[part];
		for (size_t i = 0; i < n; ++i) {
			prefetch_w(&e->head[ix[i] >> 32]);
			if (rn == Q) {
				ix_insert(e, ring[rh], sorted);
				ring[rh] = &ix[i];
				rh = (rh + 1) % Q;
			} else {
				ring[(rh + rn++) % Q] = &ix[i];
			}
		}
	}
	while (rn > 0) {
		ix_insert(e, ring[rh], sorted);
		rh = (rh + 1) % Q;
		--rn;
	}
}


/// Phase 2 for one slice: write the chain slots of its positions.
static void
index_chain_job(void *arg, size_t job, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	const slice_t *sl = &e->slices[job];
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	const uint32_t ring_mask = (UINT32_C(1) << e->ring_bits) - 1;
	uint32_t *chain = e->chain;
	const size_t nparts = e->pool->nthreads;
	for (size_t t = 0; t < nparts; ++t) {
		const uint64_t *ix = sl->ixp[t];
		const size_t n = sl->nixp[t];
		for (size_t i = 0; i < n; ++i) {
			const uint64_t old = ix[i] >> 32;
			if (old != IX_DONE)
				chain[(((uint32_t)ix[i] & ~tmask) >> e->s_log)
					& ring_mask] = (uint32_t)old;
		}
	}
}


static void
index_slice_fine(genc *e, slice_t *sl, bool collect)
{
	if (collect)
		collect_begin(e, sl);
	if (e->s_log >= e->wave_c_log)
		return;
	const size_t k = e->k;
	size_t off = sl->off;
	size_t ti = 0;
	for (size_t pi = 0; pi < sl->npieces; ++pi) {
		const piece_t *pc = &sl->pieces[pi];
		const size_t pend = pc->off + pc->len;
		if (pc->type != SEG_DNA || pc->len < k) {
			while (ti < sl->ntoks && off < pend)
				off += sl->toks[ti++].len;
			continue;
		}
		const size_t kend = pend - k + 1; // k-mer starts are < kend
		size_t ia = 0, ib = 0;            // open interval of weak bytes
		while (ti < sl->ntoks && off < pend) {
			const tok_t t = sl->toks[ti++];
			const bool weak = t.dist == 0 || t.len < e->fine_max;
			if (weak) {
				if (ib == 0)
					ia = off;
				ib = off + t.len;
			} else if (ib != 0) {
				const size_t lo = ia > pc->off + (k - 1)
						? ia - (k - 1) : pc->off;
				{
				const size_t hi = ib < kend ? ib : kend;
				if (collect)
					collect_range(e, sl, lo, hi, e->s_log, true);
				else
					index_fine(e, lo, hi);
			}
				ib = 0;
			}
			off += t.len;
		}
		if (ib != 0) {
			const size_t lo = ia > pc->off + (k - 1)
					? ia - (k - 1) : pc->off;
			{
				const size_t hi = ib < kend ? ib : kend;
				if (collect)
					collect_range(e, sl, lo, hi, e->s_log, true);
				else
					index_fine(e, lo, hi);
			}
		}
	}
}


/// Incremental variant for waves of one slice: fine-index the weak bytes
/// of one parsed DNA piece, whose tokens are toks[ti..ntoks).
static void
index_piece_fine(genc *e, const slice_t *sl, const piece_t *pc, size_t ti)
{
	const size_t k = e->k;
	if (e->s_log >= e->wave_c_log || pc->len < k)
		return;
	const size_t pend = pc->off + pc->len;
	const size_t kend = pend - k + 1; // k-mer starts are < kend
	size_t off = pc->off;
	size_t ia = 0, ib = 0; // open interval of weak bytes
	for (; ti < sl->ntoks && off < pend; ++ti) {
		const tok_t t = sl->toks[ti];
		if (t.dist == 0 || t.len < e->fine_max) {
			if (ib == 0)
				ia = off;
			ib = off + t.len;
		} else if (ib != 0) {
			index_fine(e, ia > pc->off + (k - 1) ? ia - (k - 1)
					: pc->off, ib < kend ? ib : kend);
			ib = 0;
		}
		off += t.len;
	}
	if (ib != 0)
		index_fine(e, ia > pc->off + (k - 1) ? ia - (k - 1) : pc->off,
				ib < kend ? ib : kend);
}


#define CS_HBITS 14
#define CS_K 16

static void
cs_insert(genc *e, size_t off)
{
	if (e->cs_n == e->cs_cap) {
		e->cs_cap = e->cs_cap * 2 + 4096;
		e->cs_pos = realloc(e->cs_pos, e->cs_cap * sizeof(uint32_t));
		e->cs_prev = realloc(e->cs_prev, e->cs_cap * sizeof(uint32_t));
		if (e->cs_pos == NULL || e->cs_prev == NULL)
			gxz_die("out of memory");
	}
	const uint32_t h = kmer_hash(e->buf + off, CS_K, CS_HBITS);
	e->cs_pos[e->cs_n] = (uint32_t)off + (uint32_t)e->base;
	e->cs_prev[e->cs_n] = e->cs_head[h];
	e->cs_head[h] = ++e->cs_n;
}


////////////////////////////////////////////////////////////////////////
// DNA parser (parse stage; thread-safe on distinct slices)
////////////////////////////////////////////////////////////////////////

GXZ_INLINE void
tok_push(slice_t *sl, uint32_t len, uint32_t dist)
{
	if (GXZ_UNLIKELY(sl->ntoks == sl->toks_cap)) {
		sl->toks_cap = sl->toks_cap * 2 + 4096;
		sl->toks = realloc(sl->toks, sl->toks_cap * sizeof(tok_t));
		if (sl->toks == NULL)
			gxz_die("out of memory");
	}
	sl->toks[sl->ntoks].len = len;
	sl->toks[sl->ntoks].dist = dist;
	++sl->ntoks;
}


GXZ_INLINE void
tok_lits(slice_t *sl, size_t n)
{
	while (n > 0) {
		const uint32_t l = n > UINT32_C(0x40000000)
				? UINT32_C(0x40000000) : (uint32_t)n;
		tok_push(sl, l, 0);
		n -= l;
	}
}


GXZ_INLINE void
tok_match(slice_t *sl, size_t n, uint32_t dist)
{
	while (n > 0) {
		uint32_t l = n > UINT32_C(0x40000000)
				? UINT32_C(0x40000000) : (uint32_t)n;
		tok_push(sl, l, dist);
		n -= l;
	}
}


#define DIAG_TMP 96
#define SW_PROBES_MAX 64 // probe positions of one re-probe check

// Static cost model of the parser, in 1/8 bit.
#define C_LIT 18   // literal base
#define C_NEW 264  // match at a new distance
#define C_REPN 80  // match at one of the three older recent distances
#define C_REP0 64  // match resuming the current distance
#define C_SNP 72   // rep0 match after a mismatch run
#define C_INF 0x3FFFFFFF


/// Scan diagonal d to the right of q (first mismatch after a match).
/// Mismatch runs are bridged while a penalty score stays under the
/// limit; a matching run of at least diag_accept bytes (or reaching the
/// end of the piece) confirms the diagonal. On success the bridged
/// tokens are in tmp[0..*n), followed by *lits literals and a match of
/// *r bytes (possibly 0) that starts at the returned position.
GXZ_INLINE bool
scan_fwd(const genc *e, const uint8_t *D, size_t q, size_t z, uint32_t d,
		tok_t *tmp, unsigned *np, size_t *xp, size_t *rp, size_t *lp)
{
	const unsigned pen = e->diag_pen;
	const unsigned limit = e->diag_limit;
	const size_t accept = e->diag_accept;
	unsigned n = 0;
	size_t x = q;
	size_t lits = 0;
	size_t r = 0;
	unsigned score = 0;
	bool ok = false;

	while (n + 2 < DIAG_TMP) {
		while (x < z && D[x] != D[x - d]) {
			++x;
			++lits;
			score += pen;
			if (score > limit)
				break;
		}
		if (score > limit)
			break;
		if (x >= z) {
			ok = n > 0;
			r = 0;
			break;
		}
		r = mlen(D + x, D + x - d, z - x);
		if (r >= accept || (r >= 2 && x + r >= z)) {
			ok = true;
			break;
		}
		if (r >= 2) {
			if (lits > 0) {
				tmp[n].len = (uint32_t)lits;
				tmp[n++].dist = 0;
				lits = 0;
			}
			tmp[n].len = (uint32_t)r;
			tmp[n++].dist = d;
		} else {
			lits += r;
		}
		score = score > r ? score - (unsigned)r : 0;
		x += r;
	}

	*np = n;
	*xp = x;
	*rp = r;
	*lp = lits;
	return ok;
}


/// Mirror of scan_fwd: extend diagonal d to the left of ms, not before
/// lit. Accepted tokens are stored in reverse order in tmp; returns the
/// new left boundary.
static size_t
diag_back(const genc *e, const uint8_t *D, size_t lit, size_t ms,
		uint32_t d, tok_t *tmp, unsigned *ntmp)
{
	const unsigned pen = e->diag_pen;
	const unsigned limit = e->diag_limit;
	const size_t accept = e->diag_accept;
	size_t y = ms;
	unsigned n = 0;
	// Positions x - 1 - d must stay inside the buffer.
	const size_t lo = lit > d ? lit : d;

	for (;;) {
		unsigned nn = n;
		size_t x = y;
		size_t lits = 0;
		size_t r = 0;
		unsigned score = 0;
		bool ok = false;

		while (nn + 2 < DIAG_TMP) {
			while (x > lo && D[x - 1] != D[x - 1 - d]) {
				--x;
				++lits;
				score += pen;
				if (score > limit)
					break;
			}
			if (score > limit || x <= lo)
				break;
			r = mlen_back(D + x, D + x - d, x - lo);
			if (r >= accept) {
				ok = true;
				break;
			}
			if (r >= 2) {
				if (lits > 0) {
					tmp[nn].len = (uint32_t)lits;
					tmp[nn++].dist = 0;
					lits = 0;
				}
				tmp[nn].len = (uint32_t)r;
				tmp[nn++].dist = d;
			} else {
				lits += r;
			}
			score = score > r ? score - (unsigned)r : 0;
			x -= r;
		}

		if (!ok)
			break;
		if (lits > 0) {
			tmp[nn].len = (uint32_t)lits;
			tmp[nn++].dist = 0;
		}
		tmp[nn].len = (uint32_t)r;
		tmp[nn++].dist = d;
		n = nn;
		y = x - r;
	}

	*ntmp = n;
	return y;
}


/// Estimated cost of coding [x, end) on diagonal d, with x at the first
/// byte after a match: mismatch runs cost literals plus a rep0 match; a
/// run of 8 mismatches is taken as the end of the diagonal.
///
/// The bytes are compared eight at a time: per word, a bit mask of the
/// mismatching bytes gives the number of mismatches, the number of
/// mismatch runs that end inside [x, end) (each followed by a rep0 match)
/// and the length of the run that is open at the end of the word.
static uint32_t
diag_cost(const uint8_t *D, size_t x, size_t end, uint32_t d)
{
	uint32_t c = 0;
	unsigned m = 0; // length of the mismatch run that ends just before x

	while (x + 8 <= end) {
		const uint64_t v = ld64(D + x) ^ ld64(D + x - d);
		if (v == 0) {
			if (m > 0) {
				c += C_SNP;
				m = 0;
			}
			x += 8;
			continue;
		}
		// Bit i of mm: byte i of the word differs.
		const uint64_t nz = ((v & UINT64_C(0x7F7F7F7F7F7F7F7F))
				+ UINT64_C(0x7F7F7F7F7F7F7F7F)) | v;
		const unsigned mm = (unsigned)(((nz & UINT64_C(0x8080808080808080))
				>> 7) * UINT64_C(0x0102040810204080) >> 56);
		// Mismatches that continue the open run.
		const unsigned lead = (unsigned)__builtin_ctz(~mm & 0x1FF);
		if (m + lead >= 8) {
			// The 8th mismatch of the run is byte 7 - m.
			x += 8 - m;
			return c + (uint32_t)__builtin_popcount(mm
						& ((1U << (8 - m)) - 1)) * C_LIT
					+ (uint32_t)(end - x) * C_LIT + C_NEW;
		}
		// Runs ending in this word: a matching byte preceded by a
		// mismatching one (the byte before the word counts through m).
		const unsigned prev = (mm << 1) | (m > 0);
		c += (uint32_t)__builtin_popcount(mm) * C_LIT
				+ (uint32_t)__builtin_popcount(prev & ~mm & 0xFF)
					* C_SNP;
		// Open run at the end of the word (mm != 0xFF here).
		const unsigned trail = (unsigned)__builtin_clz(
				(~mm & 0xFF) << 24);
		m = trail == 8 ? m + 8 : trail;
		x += 8;
	}

	// Tail: byte by byte.
	while (x < end) {
		if (D[x] != D[x - d]) {
			++x;
			c += C_LIT;
			if (++m >= 8)
				return c + (uint32_t)(end - x) * C_LIT + C_NEW;
		} else {
			if (m > 0) {
				c += C_SNP;
				m = 0;
			}
			++x;
		}
	}
	return c;
}


typedef struct {
	int32_t cost;
	uint32_t d;
	size_t ms;  // match start (after exact backward extension)
	size_t len; // exact match length from ms
	bool full;  // the forward comparison reached its bound
} cand_t;


/// Distances already evaluated during one re-probe check, each with the
/// end of the exact run that was compared: a later probe position inside
/// that run would yield the same match start at no lower cost.
#define SEEN_MAX 8

typedef struct {
	uint32_t d[SEEN_MAX];
	size_t end[SEEN_MAX];
	unsigned n;
} seen_t;


GXZ_INLINE bool
seen_has(const seen_t *s, uint32_t d, size_t pp)
{
	const unsigned n = s->n < SEEN_MAX ? s->n : SEEN_MAX;
	for (unsigned i = 0; i < n; ++i)
		if (s->d[i] == d && pp < s->end[i])
			return true;
	return false;
}


GXZ_INLINE void
seen_add(seen_t *s, uint32_t d, size_t end)
{
	s->d[s->n % SEEN_MAX] = d;
	s->end[s->n % SEEN_MAX] = end;
	++s->n;
}


GXZ_INLINE unsigned
rec_index(const uint32_t *rec, uint32_t d)
{
	return rec[0] == d ? 0 : rec[1] == d ? 1 : rec[2] == d ? 2
			: rec[3] == d ? 3 : 4;
}


GXZ_INLINE void
rec_use(uint32_t *rec, uint32_t d)
{
	const unsigned i = rec_index(rec, d);
	for (unsigned j = i < 3 ? i : 3; j > 0; --j)
		rec[j] = rec[j - 1];
	rec[0] = d;
}


/// Evaluate distance d as a candidate at probe position pp, where the
/// first 8 bytes are known to match. lo bounds the backward extension,
/// q is the origin of the cost comparison (bytes [q, ms) are literals).
/// Returns the end of the exact run compared.
GXZ_INLINE size_t
cand_eval(const uint8_t *D, size_t lo, size_t q, size_t pp, size_t z,
		uint32_t d, int32_t entry, size_t horizon, cand_t *best)
{
	// Candidates are ranked on a bounded window; the winner is extended
	// to its full length afterwards (cand_finish).
	size_t fmax = z - (pp + 8);
	if (fmax > 64 * horizon)
		fmax = 64 * horizon;
	size_t bmax = pp - lo;
	if (bmax > pp - d)
		bmax = pp - d;
	const size_t b = mlen_back(D + pp, D + pp - d, bmax);
	const size_t ms = pp - b;
	int32_t cost = entry + ((int32_t)ms - (int32_t)q) * C_LIT;
	// The forward comparison (up to 16 kB) can only add cost and at
	// most 8 + fmax bytes: skip it when even a match up to the bound
	// would not replace the best candidate.
	if (cost > best->cost
			|| (cost == best->cost && b + 8 + fmax <= best->len))
		return pp + 8;
	const size_t f = 8 + mlen(D + pp + 8, D + pp + 8 - d, fmax);
	size_t end = pp + horizon;
	if (end > z)
		end = z;
	if (pp + f < end)
		cost += (int32_t)diag_cost(D, pp + f, end, d);
	if (cost < best->cost || (cost == best->cost && b + f > best->len)) {
		best->cost = cost;
		best->d = d;
		best->ms = ms;
		best->len = b + f;
		best->full = f == 8 + fmax;
	}
	return pp + f;
}


/// Extend the selected candidate to its full exact length.
GXZ_INLINE void
cand_finish(const uint8_t *D, size_t z, cand_t *c)
{
	const size_t e = c->ms + c->len;
	if (e < z && D[e] == D[e - c->d])
		c->len += mlen(D + e, D + e - c->d, z - e);
}


/// Collect and evaluate all candidates at probe position pp: the recent
/// distances (except skip_d) and, unless rec_only, the hash chain entries
/// of the bucket of h64 (the hash of the k-mer at pp). seen is NULL or
/// the distances evaluated so far in a re-probe check.
GXZ_INLINE void
probe(const genc *e, const uint8_t *D, size_t lo, size_t q, size_t pp,
		size_t z, const uint32_t *rec, uint32_t skip_d, cand_t *best,
		uint64_t *lookups, uint64_t *ncands, uint64_t h64,
		seen_t *seen, bool rec_only)
{
	const uint64_t w = ld64(D + pp);
	const size_t horizon = e->horizon;

	for (unsigned i = 0; i < 4; ++i) {
		const uint32_t d = rec[i];
		if (d == 0 || d == skip_d || d > pp)
			continue;
		if (ld64(D + pp - d) == w) {
			if (seen != NULL && seen_has(seen, d, pp))
				continue;
			const size_t end = cand_eval(D, lo, q, pp, z, d,
					i == 0 ? C_REP0 : C_REPN, horizon, best);
			if (seen != NULL)
				seen_add(seen, d, end);
		}
	}
	if (rec_only)
		return;

	++*lookups;
	const uint32_t ring_mask = (UINT32_C(1) << e->ring_bits) - 1;
	const uint32_t p32 = (uint32_t)pp + (uint32_t)e->base;
	const uint32_t maxd = pp < GXZ_DICT_SIZE ? (uint32_t)pp : GXZ_DICT_SIZE;
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	const uint32_t tag = HASH_TAG(h64, tmask);
	uint32_t ct = e->head[HASH_BUCKET(h64, e->hbits)];
	unsigned left = e->max_cands;
	unsigned hops = 64;
	for (;;) {
		const uint32_t c = ct & ~tmask;
		const uint32_t dd = p32 - c;
		if (dd - 1 < maxd) {
			if ((ct & tmask) == tag) {
				++*ncands;
				if (ld64(D + pp - dd) == w && dd != skip_d
						&& rec_index(rec, dd) == 4
						&& !(seen != NULL
							&& seen_has(seen, dd, pp))) {
					const size_t end = cand_eval(D, lo, q, pp,
							z, dd, C_NEW, horizon, best);
					if (seen != NULL)
						seen_add(seen, dd, end);
				}
				if (--left == 0)
					break;
			}
		} else if (dd - 1 < (UINT32_C(1) << 31)) {
			break; // older than the dictionary
		}
		// (else: position ahead of pp within the wave)
		if (--hops == 0)
			break;
		const uint32_t nt = e->chain[(c >> e->s_log) & ring_mask];
		if (c - (nt & ~tmask) - 1 >= (UINT32_C(1) << 31))
			break; // not older: stale ring slot
		ct = nt;
	}
}


static void
parse_dna(const genc *e, slice_t *sl, size_t a, size_t z, uint32_t *rec)
{
	const uint8_t *const D = e->buf;
	const unsigned k = e->k;
	size_t p = a;
	size_t lit = a;
	uint32_t d = 0;
	bool on = false;
	uint64_t lookups = 0;
	uint64_t ncands = 0;
	size_t misses = 0;     // consecutive failed literal-mode probes
	unsigned sw_fail = 0;  // consecutive re-probe checks without switch
	unsigned sw_skip = 0;  // weak mismatches to pass without a check
	size_t run_before = 0; // length of the match that just ended
	size_t misses_kept = 0; // literal-mode misses before the last anchor
	size_t anchor_at = a;   // start of the diagonal run in progress
	// Hashes of the literal-mode prefetch pipeline: the k-mer hashed for
	// the bucket prefetch is the one of the second stage 8 probes later
	// and of the probe 16 probes later (while the probe step is
	// unchanged; the stored position tells).
	struct {
		size_t pos;
		uint64_t h;
	} hq[16];
	for (unsigned i = 0; i < 16; ++i)
		hq[i].pos = SIZE_MAX;
	unsigned it = 0;
	bool cold = true; // a literal run begins: the pipeline is empty

	const size_t need_tail = k > 9 ? k : 9;
	if (z - a < need_tail + 1) {
		tok_lits(sl, z - a);
		return;
	}
	const size_t last = z - need_tail;

	for (;;) {
		if (on) {
			// p is the first mismatch after a match on diagonal d.
			if (p >= z)
				break;
			tok_t tmp[DIAG_TMP];
			unsigned n;
			size_t x, r, lits;
			const bool alive = scan_fwd(e, D, p, z, d, tmp, &n, &x,
					&r, &lits);

			if (alive && r < e->switch_len && sw_skip > 0) {
				// Recent checks on this diagonal found nothing
				// better: back off.
				--sw_skip;
			} else if (!(alive && r >= e->switch_len)) {
				// The diagonal continues only weakly: look for a
				// better one around the mismatch.
				// After a long copy the source was indexed on the
				// coarse grid only: probe a full coarse step.
				const size_t probes = run_before >= e->fine_max
						? e->wave_sw_probes : e->sw_probes;
				cand_t best = { C_INF, 0, 0, 0, false };
				size_t pe = p + probes;
				if (pe > last + 1)
					pe = last + 1;
				// Three passes, so that the cache misses of all
				// probe positions overlap: buckets; then (buckets
				// cached) candidate bytes and chain slots; then
				// the probes themselves.
				uint64_t hs[SW_PROBES_MAX];
				for (size_t pp = p; pp < pe; ++pp) {
					hs[pp - p] = kmer_hash64(D + pp, k);
					prefetch_r(&e->head[HASH_BUCKET(hs[pp - p],
							e->hbits)]);
				}
				{
					const uint32_t tm = (UINT32_C(1) << e->s_log)
							- 1;
					const uint32_t rm = (UINT32_C(1)
							<< e->ring_bits) - 1;
					for (size_t pp = p; pp < pe; ++pp) {
						const uint64_t h = hs[pp - p];
						const uint32_t ct = e->head[
							HASH_BUCKET(h, e->hbits)];
						const uint32_t c = ct & ~tm;
						const uint32_t dd = (uint32_t)pp
							+ (uint32_t)e->base - c;
						if (dd - 1 < GXZ_DICT_SIZE && dd <= pp) {
							if ((ct & tm) == HASH_TAG(h, tm))
								prefetch_r(D + pp - dd);
							prefetch_r(&e->chain[
								(c >> e->s_log) & rm]);
						}
					}
				}
				// A candidate that starts at p and matches up to
				// the comparison bound cannot be beaten at its
				// entry cost: at a recent distance the check
				// ends; at a new distance only recent distances
				// within the next few positions could still be
				// cheaper (C_REPN + n * C_LIT < C_NEW).
				seen_t seen;
				seen.n = 0;
				bool rec_only = false;
				for (size_t pp = p; pp < pe; ++pp) {
					probe(e, D, p, p, pp, z, rec, d, &best,
							&lookups, &ncands, hs[pp - p],
							&seen, rec_only);
					if (!rec_only && best.full && best.ms == p
							&& best.cost <= C_NEW) {
						if (best.cost < C_NEW)
							break;
						rec_only = true;
						const size_t pr = p + 1
							+ (C_NEW - C_REPN) / C_LIT;
						if (pe > pr)
							pe = pr;
					}
				}
				if (best.cost < C_INF) {
					size_t end = p + probes + e->horizon;
					if (end > z)
						end = z;
					const int32_t cost_a = alive
						? (int32_t)diag_cost(D, p, end, d)
						: (int32_t)((end - p) * C_LIT + C_NEW);
					// Candidate costs were measured up to
					// pp + horizon <= end; charge the rest
					// neutrally by ignoring it (bias to stay).
					const bool acceptable = best.len >= e->min_match
						|| rec_index(rec, best.d) < 4;
					if (acceptable && best.cost + 16 < cost_a) {
						cand_finish(D, z, &best);
						tok_lits(sl, best.ms - p);
						tok_match(sl, best.len, best.d);
						d = best.d;
						rec_use(rec, d);
						p = best.ms + best.len;
						lit = p;
						run_before = best.len;
						sw_fail = 0;
						sw_skip = 0;
						continue;
					}
				}
				if (alive && e->sw_backoff) {
					if (sw_fail < e->sw_backoff)
						++sw_fail;
					sw_skip = (1U << sw_fail) - 1;
				}
			}

			if (alive) {
				for (unsigned i = 0; i < n; ++i)
					tok_push(sl, tmp[i].len, tmp[i].dist);
				tok_lits(sl, lits);
				if (r > 0)
					tok_match(sl, r, d);
				p = x + r;
				lit = p;
				run_before = r;
				continue;
			}
			on = false;
			lit = p;
			// A diagonal that covered little (a chance k-mer hit in
			// novel or highly divergent sequence) does not end the
			// sparse probing of a long novel run.
			if (p - anchor_at < e->accel_keep)
				misses = misses_kept;
			cold = true;
			continue;
		}

		if (p > last)
			break;

		// Homopolymer run (e.g. N stretches): distance-1 match.
		if (GXZ_UNLIKELY(ld64(D + p) == ld64(D + p + 1))) {
			const size_t r = 9 + mlen(D + p + 9, D + p + 8,
					z - (p + 9));
			tok_lits(sl, p + 1 - lit);
			tok_match(sl, r - 1, 1);
			p += r;
			lit = p;
			continue;
		}

		// The probe of a later position will miss the cache on the
		// hash table: request its bucket now.
		// Two-stage software pipeline: bucket of the probe 16 steps
		// ahead, then (bucket now cached) the candidate bytes and
		// chain slot of the probe 8 steps ahead. The distances follow
		// the current probe step, so the prefetched positions are the
		// ones that will be probed.
		const size_t pstep = misses < e->accel_after ? 1
				: misses < 8 * e->accel_after ? 3 : 5;
		if (cold) {
			// Entering a literal run: request the buckets of the
			// first 16 probe positions now. Without this the probes
			// between the positions covered by the preceding check
			// and those reached by the pipeline below wait for
			// memory one by one (most of them when the run starts
			// with a sparse step).
			cold = false;
			for (unsigned i = 0; i < 16; ++i) {
				const size_t x = p + i * pstep;
				if (x > last)
					break;
				const uint64_t h = kmer_hash64(D + x, k);
				hq[(it + i) & 15].pos = x;
				hq[(it + i) & 15].h = h;
				prefetch_r(&e->head[HASH_BUCKET(h, e->hbits)]);
			}
		}
		const uint64_t h0 = hq[it & 15].pos == p ? hq[it & 15].h
				: kmer_hash64(D + p, k);
		if (p + 16 * pstep <= last) {
			const size_t p2 = p + 16 * pstep;
			const size_t p1 = p + 8 * pstep;
			const uint64_t h2 = kmer_hash64(D + p2, k);
			hq[it & 15].pos = p2;
			hq[it & 15].h = h2;
			prefetch_r(&e->head[HASH_BUCKET(h2, e->hbits)]);
			const uint32_t tm = (UINT32_C(1) << e->s_log) - 1;
			const uint64_t h1 = hq[(it + 8) & 15].pos == p1
					? hq[(it + 8) & 15].h
					: kmer_hash64(D + p1, k);
			const uint32_t ct = e->head[HASH_BUCKET(h1, e->hbits)];
			const uint32_t c = ct & ~tm;
			const uint32_t dd = (uint32_t)p1 + (uint32_t)e->base - c;
			if (dd - 1 < GXZ_DICT_SIZE && dd <= p1) {
				if ((ct & tm) == HASH_TAG(h1, tm))
					prefetch_r(D + p1 - dd);
				prefetch_r(&e->chain[(c >> e->s_log)
					& ((UINT32_C(1) << e->ring_bits) - 1)]);
			}
		}

		cand_t best = { C_INF, 0, 0, 0, false };
		++it;
		probe(e, D, lit, p, p, z, rec, 0, &best, &lookups, &ncands,
				h0, NULL, false);
		bool shared = false;
		if (p == a && a > 0 && D[a - 1] == '\n'
				&& z - a >= 2 * CS_K) {
			// Start of a sequence line: previous contigs beginning
			// with the same bases whose header tail also matches.
			// The header parse can then use the same distance, so
			// its entry cost is that of a repeated distance.
			const uint32_t p32 = (uint32_t)a + (uint32_t)e->base;
			const uint32_t maxd = a < GXZ_DICT_SIZE
					? (uint32_t)a : GXZ_DICT_SIZE;
			const uint64_t w = ld64(D + a);
			uint32_t c = e->cs_head[kmer_hash(D + a, CS_K, CS_HBITS)];
			unsigned left = 24;
			const cand_t before = best;
			while (c != 0 && left > 0) {
				const uint32_t dd = p32 - e->cs_pos[c - 1];
				c = e->cs_prev[c - 1];
				if (dd - 1 >= maxd) {
					if (dd - 1 < (UINT32_C(1) << 31))
						break; // left the dictionary
					continue;  // ahead of this piece in the wave
				}
				--left;
				if (ld64(D + a - dd) != w
						|| rec_index(rec, dd) != 4)
					continue;
				size_t tmax = a - dd < 48 ? a - dd : 48;
				const size_t tb = mlen_back(D + a, D + a - dd,
						tmax);
				if (tb >= 12)
					cand_eval(D, a, a, a, z, dd,
						C_REPN + 16 - (int32_t)tb, e->horizon,
						&best);
			}
			shared = best.d != before.d || best.ms != before.ms
					|| best.len != before.len;
		}
		if (best.cost == C_INF || (best.len < e->min_match
				&& !shared && rec_index(rec, best.d) == 4)) {
			// In a long run of novel sequence only long matches
			// matter: probe every 3rd, then every 5th position (a
			// probe step coprime to the sampling step still finds
			// every sufficiently long match).
			// (the step in force for this probe, so that the next
			// position is one that was prefetched)
			++misses;
			p += pstep;
			continue;
		}
		misses_kept = misses;
		misses = 0;
		sw_fail = 0;
		sw_skip = 0;

		{
			// Extend the diagonal to the left through mismatches,
			// then emit: literals, left extension, anchor match.
			tok_t tmp[DIAG_TMP];
			unsigned ntmp = 0;
			cand_finish(D, z, &best);
			size_t y = best.ms;
			if (best.ms > lit)
				y = diag_back(e, D, lit, best.ms, best.d, tmp,
						&ntmp);
			tok_lits(sl, y - lit);
			while (ntmp > 0) {
				--ntmp;
				tok_push(sl, tmp[ntmp].len, tmp[ntmp].dist);
			}
			tok_match(sl, best.len, best.d);
			anchor_at = y;
			d = best.d;
			rec_use(rec, d);
			p = best.ms + best.len;
			lit = p;
			run_before = best.len;
			on = true;
		}
	}

	tok_lits(sl, z - lit);
	sl->lookups += lookups;
	sl->cands += ncands;
}


////////////////////////////////////////////////////////////////////////
// Text spans: arenas and price-driven optimal parse (parse stage)
////////////////////////////////////////////////////////////////////////

/// Tabulate the prices that the text parse asks for most often.
static void
price_tables(genc *e)
{
	const lzma_model *m = &e->snap;
	for (uint32_t ps = 0; ps <= e->pb_mask; ++ps)
		for (uint32_t l = 2; l <= MATCH_MAX; ++l) {
			e->pt_len[0][ps][l] = price_len(&m->match_len, ps, l);
			e->pt_len[1][ps][l] = price_len(&m->rep_len, ps, l);
		}
	for (unsigned ls = 0; ls < 4; ++ls)
		for (uint32_t slot = 0; slot < 64; ++slot)
			e->pt_slot[ls][slot] = price_bittree(m->dist_slot[ls], 6,
					slot);
	for (uint32_t a = 0; a < 16; ++a)
		e->pt_align[a] = price_bittree_rev(m->dist_align, 4, a);
}


/// price_dist() through the per-wave tables.
GXZ_INLINE uint32_t
pt_dist(const genc *e, uint32_t dist, uint32_t len)
{
	const uint32_t d0 = dist - 1;
	const uint32_t slot = dist_slot_of(d0);
	uint32_t price = e->pt_slot[len < 6 ? len - 2 : 3][slot];
	if (slot >= 4) {
		const uint32_t footer = (slot >> 1) - 1;
		const uint32_t dbase = (2 | (slot & 1)) << footer;
		const uint32_t red = d0 - dbase;
		if (slot < 14)
			price += price_bittree_rev(
				e->snap.dist_special + dbase - slot - 1,
				footer, red);
		else
			price += ((footer - 4) << PRICE_SHIFT)
				+ e->pt_align[red & 15];
	}
	return price;
}

#define TA_BLK_SHIFT 5
#define DP_MAX 1024
#define DP_INF UINT32_C(0x3FFFFFFF)
#define DP_CANDS 48

GXZ_INLINE uint32_t
thash(const uint8_t *p, unsigned hbits)
{
	return ((ld32(p) & 0xFFFFFF) * UINT32_C(2654435761)) >> (32 - hbits);
}


static void
ta_reserve(tarena *A, uint64_t need)
{
	if (need <= A->cap)
		return;
	uint64_t ncap = A->cap ? A->cap : (1U << 16);
	while (ncap < need)
		ncap *= 2;
	if (ncap > UINT32_C(0xC0000000))
		gxz_die("text arena overflow");
	A->cap = (uint32_t)ncap;
	A->ta = realloc(A->ta, A->cap);
	A->prev = realloc(A->prev, (size_t)A->cap * sizeof(uint32_t));
	A->blk = realloc(A->blk, ((size_t)(A->cap >> TA_BLK_SHIFT) + 2)
			* sizeof(uint32_t));
	if (!A->ta || !A->prev || !A->blk)
		gxz_die("out of memory");
	if (A->two) {
		A->prev2 = realloc(A->prev2, (size_t)A->cap * sizeof(uint32_t));
		if (!A->prev2)
			gxz_die("out of memory");
	}
}


static void
ta_init(tarena *A, uint32_t cap, unsigned hbits, bool two)
{
	memset(A, 0, sizeof(*A));
	A->hbits = hbits;
	A->two = two;
	A->head = xcalloc((size_t)1 << hbits, sizeof(uint32_t));
	if (two)
		A->head2 = xcalloc((size_t)1 << hbits, sizeof(uint32_t));
	ta_reserve(A, cap);
}


static void
ta_free(tarena *A)
{
	free(A->ta);
	free(A->spans);
	free(A->blk);
	free(A->head);
	free(A->prev);
	free(A->head2);
	free(A->prev2);
}


GXZ_INLINE void
ta_insert(tarena *A, uint32_t a, size_t avail)
{
	const uint32_t h = thash(A->ta + a, A->hbits);
	A->prev[a] = A->head[h];
	A->head[h] = a + 1;
	if (A->two && avail >= 6) {
		const uint32_t h2 = (uint32_t)(((ld64(A->ta + a)
				& UINT64_C(0xFFFFFFFFFFFF))
				* UINT64_C(0x9E3779B185EBCA87)) >> (64 - A->hbits));
		A->prev2[a] = A->head2[h2];
		A->head2[h2] = a + 1;
	}
}


GXZ_INLINE void
ta_map_span(tarena *A, size_t k)
{
	const tspan_t *sp = &A->spans[k];
	if (sp->len == 0)
		return;
	const uint32_t b0 = (sp->aoff + (1U << TA_BLK_SHIFT) - 1)
			>> TA_BLK_SHIFT;
	const uint32_t b1 = (sp->aoff + sp->len - 1) >> TA_BLK_SHIFT;
	for (uint32_t b = b0; b <= b1; ++b)
		A->blk[b] = (uint32_t)k;
}


static void
ta_rebuild(tarena *A)
{
	memset(A->head, 0, sizeof(uint32_t) << A->hbits);
	if (A->two)
		memset(A->head2, 0, sizeof(uint32_t) << A->hbits);
	for (size_t k = 0; k < A->nspans; ++k) {
		const tspan_t *sp = &A->spans[k];
		ta_map_span(A, k);
		for (uint32_t i = 0; i + 3 <= sp->len; ++i)
			ta_insert(A, sp->aoff + i, sp->len - i);
	}
}


/// Append a text span (n bytes at absolute position abs); returns the
/// span index. With expire, spans that left the dictionary are dropped
/// first when the arena is full.
static size_t
ta_append(tarena *A, uint64_t abs, const uint8_t *src, size_t n,
		bool expire)
{
	if ((uint64_t)A->len + n + 512 > A->cap) {
		if (expire) {
			size_t keep = 0;
			while (keep < A->nspans && A->spans[keep].abs
					+ A->spans[keep].len + GXZ_DICT_SIZE < abs)
				++keep;
			const uint32_t shift = keep < A->nspans
					? A->spans[keep].aoff : A->len;
			memmove(A->ta, A->ta + shift, A->len - shift);
			A->len -= shift;
			memmove(A->spans, A->spans + keep,
					(A->nspans - keep) * sizeof(tspan_t));
			A->nspans -= keep;
			for (size_t k = 0; k < A->nspans; ++k)
				A->spans[k].aoff -= shift;
			if ((uint64_t)A->len + n + 512 > A->cap / 2)
				ta_reserve(A, 2 * ((uint64_t)A->len + n + 512));
			ta_rebuild(A);
		} else {
			ta_reserve(A, (uint64_t)A->len + n + 512);
		}
	}

	if (A->nspans == A->spans_cap) {
		A->spans_cap = A->spans_cap * 2 + 256;
		A->spans = realloc(A->spans, A->spans_cap * sizeof(tspan_t));
		if (A->spans == NULL)
			gxz_die("out of memory");
	}
	const size_t k = A->nspans++;
	tspan_t *sp = &A->spans[k];
	sp->abs = abs;
	sp->aoff = A->len;
	sp->len = (uint32_t)n;
	memcpy(A->ta + sp->aoff, src, n);
	memset(A->ta + sp->aoff + n, 0, 16);
	A->len += (uint32_t)n;
	ta_map_span(A, k);
	return k;
}


GXZ_INLINE size_t
ta_span_of(const tarena *A, uint32_t a)
{
	size_t k = A->blk[a >> TA_BLK_SHIFT];
	// The block may start in an earlier span than `a` belongs to.
	while (k + 1 < A->nspans && A->spans[k + 1].aoff <= a)
		++k;
	while (A->spans[k].aoff > a)
		--k;
	return k;
}


/// Collect matches of the bytes at cp (absolute position cur_abs) from
/// one arena: for every length above *best the nearest distance, in
/// increasing length. self is the span that contains cp itself in this
/// arena (overlapping matches allowed) or SIZE_MAX.
GXZ_INLINE void
ta_gather(const tarena *A, size_t self, const uint8_t *cp, uint64_t cur_abs,
		size_t avail, unsigned depth, unsigned depth2,
		const uint32_t *reps,
		size_t *best, uint32_t *mlens, uint32_t *mdist, unsigned *nm)
{
	// First the 3-byte chain (near, short candidates), then the 6-byte
	// chain: its entries are a subset of the first chain's, so the ones
	// seen again are no longer than *best and the rest lie further back.
	for (int pass = 0; pass < 2; ++pass) {
		const uint32_t *const prev = pass ? A->prev2 : A->prev;
		uint32_t c;
		if (pass == 0) {
			c = A->head[thash(cp, A->hbits)];
		} else {
			if (!A->two || depth2 == 0 || avail < 6)
				break;
			depth = depth2;
			c = A->head2[(uint32_t)(((ld64(cp)
				& UINT64_C(0xFFFFFFFFFFFF))
				* UINT64_C(0x9E3779B185EBCA87)) >> (64 - A->hbits))];
		}

		while (c != 0 && depth-- > 0) {
			const uint32_t cand = c - 1;
			// A candidate can only improve on *best if the byte at that
			// offset matches: test it before resolving the span (the
			// arena is padded, so the read is always in bounds).
			if (A->ta[cand + *best] != cp[*best]) {
				c = prev[cand];
				continue;
			}
			const size_t ks = ta_span_of(A, cand);
			const tspan_t *sp = &A->spans[ks];
			const uint64_t dist = cur_abs - (sp->abs + (cand - sp->aoff));
			if (dist > GXZ_DICT_SIZE)
				break;
			size_t maxl = ks == self ? avail : sp->aoff + sp->len - cand;
			if (maxl > avail)
				maxl = avail;
			if (maxl > *best) {
				const size_t l = mlen(cp, A->ta + cand, maxl);
				if (l > *best && dist != reps[0] && dist != reps[1]
						&& dist != reps[2] && dist != reps[3]) {
					*best = l;
					mlens[*nm] = (uint32_t)l;
					mdist[*nm] = (uint32_t)dist;
					if (++*nm == DP_CANDS || l == avail)
						return;
				}
			}
			c = prev[cand];
		}
	}
}


GXZ_INLINE void
ftok_push(slice_t *sl, uint32_t len, uint32_t dist)
{
	if (GXZ_UNLIKELY(sl->nftoks == sl->ftoks_cap)) {
		sl->ftoks_cap = sl->ftoks_cap * 2 + 4096;
		sl->ftoks = realloc(sl->ftoks, sl->ftoks_cap * sizeof(tok_t));
		if (sl->ftoks == NULL)
			gxz_die("out of memory");
	}
	sl->ftoks[sl->nftoks].len = len;
	sl->ftoks[sl->nftoks].dist = dist;
	++sl->nftoks;
}


GXZ_INLINE void
ftok_lits(slice_t *sl, uint32_t n)
{
	if (sl->nftoks > 0 && sl->ftoks[sl->nftoks - 1].dist == 0
			&& sl->ftoks[sl->nftoks - 1].len < UINT32_C(0x40000000))
		sl->ftoks[sl->nftoks - 1].len += n;
	else
		ftok_push(sl, n, 0);
}


////////////////////////////////////////////////////////////////////////
// Nearest-occurrence tables for novel DNA
////////////////////////////////////////////////////////////////////////
//
// Stock xz -9 codes novel DNA mostly as 9-12-byte matches to the nearest
// earlier occurrence of those bytes (measured with bench/lzstat on the
// B9 archives: distances of 2^11...2^18 at 18-22 bits per match), which
// its binary-tree match finder returns for every length (S&M Section
// 6.26; xz:lz/lz_encoder_mf.c, bt4) and which pays once matches dominate
// and their flags are nearly free. The sampled 16-mer index cannot see
// such matches. Here direct-address tables (2 bits per base, 4^k
// entries) hold the most recent position of every k-mer for a set of
// seed lengths k; a query returns, like bt4, the nearest candidate for
// each of those lengths (see dt_read for the three longest). The tables are queried only inside literal
// runs, by the optimal parser (dp_block). Entries are absolute positions
// mod 2^32; a stale entry, or one of a non-ACGT byte aliased by the
// 2-bit code, is harmless because every candidate is compared with the
// window bytes before it is used.

#define DT_LOOK 16    // bases packed per position (lookahead of a query)
#define DT_PF 12      // read-ahead distance of the entries, in positions

/// 2-bit code of a base: A 0, C 1, T 2, G 3 (bits 1-2 of the ASCII code).
#define DT_CODE(c) (((uint32_t)(c) >> 1) & 3)

/// Slot of the position v in the ring of earlier occurrences (dt_prev):
/// a mask for the 64 MiB ring, the remainder for a ring of another size.
#define DT_RING_IX(e, v) ((e)->dt_ring == GXZ_DICT_SIZE \
		? ((v) & (GXZ_DICT_SIZE - 1)) : (v) % (e)->dt_ring)

/// The 16 bases at p, first base in the top bits.
GXZ_INLINE uint32_t
dt_word(const uint8_t *p)
{
	uint32_t w = 0;
	for (unsigned j = 0; j < DT_LOOK; ++j)
		w = (w << 2) | DT_CODE(p[j]);
	return w;
}


GXZ_INLINE void
dt_put(const genc *e, uint32_t w, size_t off)
{
	const uint32_t v = (uint32_t)(off + e->base);
	for (unsigned j = 0; j < e->dt_nsm; ++j) {
		const unsigned k = e->dt_ks[j];
		e->dt[k][w >> (32 - 2 * k)] = v;
	}
	uint32_t *const slot = &e->dt_big[w >> (32 - 2 * e->dt_kmax)];
	// Chain of the occurrences of a kmax-mer: the previous one is kept
	// under the position of the new one (ring over one dictionary).
	if (e->dt_prev != NULL)
		e->dt_prev[DT_RING_IX(e, v)] = *slot;
	*slot = v;
}


/// The entry nearest to abs32 among g[0..n).
GXZ_INLINE uint32_t
dt_nearest(const uint32_t *g, unsigned n, uint32_t abs32)
{
	uint32_t best = g[0];
	uint32_t ba = abs32 - g[0] - 1; // an entry at abs32 itself: farthest
	for (unsigned j = 1; j < n; ++j) {
		const uint32_t a = abs32 - g[j] - 1;
		if (a < ba) {
			ba = a;
			best = g[j];
		}
	}
	return best;
}


/// Table entries for the position abs32 with base word w: one per seed
/// length, shortest first. The three longest come from one cache line of
/// the big table: the entries of the kmax-mers that share the first
/// kmax - 2 bases are adjacent (16 entries, 64 bytes), so the nearest of
/// the 4 that share kmax - 1 bases is the last occurrence of that
/// (kmax - 1)-mer, and the nearest of all 16 that of the (kmax - 2)-mer.
GXZ_INLINE void
dt_read(const genc *e, uint32_t w, uint32_t abs32, uint32_t *ent)
{
	const unsigned kmax = e->dt_kmax;
	unsigned j = 0;
	for (; j < e->dt_nsm; ++j) {
		const unsigned k = e->dt_ks[j];
		ent[j] = e->dt[k][w >> (32 - 2 * k)];
	}
	const uint32_t key = w >> (32 - 2 * kmax);
	const uint32_t *const g = e->dt_big + (key & ~UINT32_C(15));
	ent[j++] = dt_nearest(g, 16, abs32);
	ent[j++] = dt_nearest(g + (key & 12), 4, abs32);
	ent[j] = g[key & 15];
}


/// Insert the positions [off, off + len) that have DT_LOOK bytes before
/// lim.
static void
dt_insert_range(const genc *e, size_t off, size_t len, size_t lim)
{
	if (off + DT_LOOK > lim)
		return;
	size_t end = off + len;
	if (end + DT_LOOK > lim + 1)
		end = lim + 1 - DT_LOOK;
	if (off >= end)
		return;
	const uint8_t *const buf = e->buf;
	const unsigned kmax = e->dt_kmax;
	enum { W = 16 };
	uint32_t ws[W];
	uint32_t w = dt_word(buf + off);
	while (off < end) {
		const size_t n = end - off < W ? end - off : W;
		for (size_t i = 0; i < n; ++i) {
			ws[i] = w;
			prefetch_w(e->dt_big + (w >> (32 - 2 * kmax)));
			w = (w << 2) | DT_CODE(buf[off + i + DT_LOOK]);
		}
		for (size_t i = 0; i < n; ++i)
			dt_put(e, ws[i], off + i);
		off += n;
	}
}


/// Candidates for the bytes at cur from the table entries ent (one per
/// seed length, shortest first): for every length above *best the
/// nearest distance, in increasing length.
GXZ_INLINE void
dt_gather(const genc *e, const uint32_t *ent, size_t cur, size_t avail,
		const uint32_t *reps, size_t *best, uint32_t *mlens,
		uint32_t *mdist, unsigned *nm)
{
	const uint8_t *const cp = e->buf + cur;
	const uint32_t abs32 = (uint32_t)(cur + e->base);
	const unsigned nk = e->dt_nk;
	uint32_t last = 0;
	for (unsigned j = 0; j < nk; ++j) {
		const uint32_t d = abs32 - ent[j];
		if (d == last || d == 0 || d > e->hist || d > cur)
			continue;
		last = d;
		if (*best >= avail || cp[*best] != (cp - d)[*best])
			continue;
		const size_t l = mlen(cp, cp - d, avail);
		if (l > *best && d != reps[0] && d != reps[1]
				&& d != reps[2] && d != reps[3]) {
			*best = l;
			mlens[*nm] = (uint32_t)l;
			mdist[*nm] = d;
			if (++*nm == DP_CANDS)
				return;
		}
	}
	// Earlier occurrences of the longest seed, nearest first: among
	// several copies of a locus the nearest is not the one that
	// continues longest (BT4 of liblzma returns the longest match).
	if (e->dt_prev != NULL) {
		uint32_t p = ent[nk - 1];
		uint32_t dp = abs32 - p;
		if (dp == 0 || dp > e->hist || dp > cur)
			return;
		for (unsigned left = e->dt_chain; left > 0; --left) {
			if (dp > e->dt_ring)
				break; // its ring slot has been reused
			const uint32_t q = e->dt_prev[DT_RING_IX(e, p)];
			const uint32_t d = abs32 - q;
			if (d <= dp || d > e->hist || d > cur)
				break; // not older, or out of the history
			p = q;
			dp = d;
			if (*best >= avail || cp[*best] != (cp - d)[*best])
				continue;
			const size_t l = mlen(cp, cp - d, avail);
			if (l > *best && d != reps[0] && d != reps[1]
					&& d != reps[2] && d != reps[3]) {
				*best = l;
				mlens[*nm] = (uint32_t)l;
				mdist[*nm] = d;
				if (++*nm == DP_CANDS)
					return;
			}
		}
	}
}


/// Price of the distance of a new-distance match: from the wave's tables
/// (text; dps == NULL) or, for DNA, from the block's slot prices dps and
/// the coder's current model m.
GXZ_INLINE uint32_t
xpt_dist(const genc *e, const uint32_t (*dps)[64], const lzma_model *m,
		uint32_t dist, uint32_t len)
{
	if (dps == NULL)
		return pt_dist(e, dist, len);
	const uint32_t d0 = dist - 1;
	const uint32_t slot = dist_slot_of(d0);
	uint32_t price = dps[len < 6 ? len - 2 : 3][slot];
	if (slot >= 4) {
		const uint32_t footer = (slot >> 1) - 1;
		const uint32_t dbase = (2 | (slot & 1)) << footer;
		const uint32_t red = d0 - dbase;
		if (slot < 14)
			price += price_bittree_rev(
				m->dist_special + dbase - slot - 1, footer, red);
		else
			price += ((footer - 4) << PRICE_SHIFT)
				+ price_bittree_rev(m->dist_align, 4, red & 15);
	}
	return price;
}


/// The same for the four length states at once (pd[t]: lengths t + 2,
/// t = 3 for 5 and more): the slot and the bits below it are priced once.
GXZ_INLINE void
xpt_dist4(const genc *e, const uint32_t (*dps)[64], const lzma_model *m,
		uint32_t dist, uint32_t pd[4])
{
	if (dps == NULL) {
		for (uint32_t t = 0; t < 4; ++t)
			pd[t] = pt_dist(e, dist, t + 2);
		return;
	}
	const uint32_t d0 = dist - 1;
	const uint32_t slot = dist_slot_of(d0);
	uint32_t tail = 0;
	if (slot >= 4) {
		const uint32_t footer = (slot >> 1) - 1;
		const uint32_t dbase = (2 | (slot & 1)) << footer;
		const uint32_t red = d0 - dbase;
		if (slot < 14)
			tail = price_bittree_rev(
				m->dist_special + dbase - slot - 1, footer, red);
		else
			tail = ((footer - 4) << PRICE_SHIFT)
				+ price_bittree_rev(m->dist_align, 4, red & 15);
	}
	for (uint32_t t = 0; t < 4; ++t)
		pd[t] = dps[t][slot] + tail;
}


GXZ_INLINE void
dp_relax(dp_node *nodes, size_t j, size_t n, uint32_t next_d,
		uint32_t next_pen, uint32_t price, uint32_t len, uint32_t dist,
		uint32_t state, uint32_t r0, uint32_t r1, uint32_t r2,
		uint32_t r3)
{
	dp_node *nd = &nodes[j];
	if (j == n && next_d != 0) {
		// The span is followed by a match at next_d: charge what
		// that match will cost given the final rep distances.
		if (r0 != next_d)
			price += (r1 == next_d || r2 == next_d || r3 == next_d)
				? (5U << PRICE_SHIFT) : next_pen;
	}
	if (price < nd->price) {
		nd->price = price;
		nd->len = (uint16_t)len;
		nd->dist = dist;
		nd->state = (uint8_t)state;
		nd->lr = 0;
		nd->pre = 0;
		nd->reps[0] = r0;
		nd->reps[1] = r1;
		nd->reps[2] = r2;
		nd->reps[3] = r3;
	}
}


/// Two-step move into node j: [a match of pre bytes at dist,] one literal,
/// then a match of len bytes at the same distance (rep0). A node keeps a
/// single best way in, so the nodes between the steps may belong to other
/// paths; the literal + rep0 continuation of a match through a mismatch
/// would be lost there (the same device as the "literal + rep0" and
/// "match + literal + rep0" trials of xz:lzma/lzma_encoder_optimum_normal.c).
GXZ_INLINE void
dp_relax2(dp_node *nodes, size_t j, size_t n, uint32_t next_d,
		uint32_t next_pen, uint32_t price, uint32_t len, uint32_t dist,
		uint32_t state, uint32_t r0, uint32_t r1, uint32_t r2,
		uint32_t r3, uint32_t pre)
{
	dp_node *nd = &nodes[j];
	if (j == n && next_d != 0 && r0 != next_d)
		price += (r1 == next_d || r2 == next_d || r3 == next_d)
			? (5U << PRICE_SHIFT) : next_pen;
	if (price < nd->price) {
		nd->price = price;
		nd->len = (uint16_t)len;
		nd->dist = dist;
		nd->state = (uint8_t)state;
		nd->lr = 1;
		nd->pre = (uint16_t)pre;
		nd->reps[0] = r0;
		nd->reps[1] = r1;
		nd->reps[2] = r2;
		nd->reps[3] = r3;
	}
}


/// Optimal parse of buf[off, off + n) (n <= DP_MAX) under the prices of
/// sim->m; la is the position of the first byte in the slice's local
/// arena, lsi its span there. Appends the symbols to the slice and
/// advances the simulated state.
///
/// With dna set the block is a run of novel DNA: candidates come from the
/// dense short-seed table instead of the text arenas (la and lsi are
/// unused), and every position whose seed ends before dk_lim is inserted
/// into that table as the parse passes it. hd/hl (or NULL): for every
/// position inside a match of the DNA parser its distance and the
/// length that remains, offered to the parse as one more candidate.
static void
dp_block(const genc *e, slice_t *sl, simctx *sim, size_t off, size_t n,
		uint32_t la, size_t lsi, uint32_t next_d, const bool dna,
		size_t dk_lim, const uint32_t *hd, const uint16_t *hl)
{
	dp_node *nodes = sl->dp;
	const lzma_model *const m = sim->m;
	const uint8_t *const buf = e->buf;
	tarena *const L = &sl->lta;
	const uint32_t span_end = dna ? 0
			: L->spans[lsi].aoff + L->spans[lsi].len;
	const unsigned nice = dna ? e->dna_nice : e->text_nice;
	// DNA: length and slot prices of this block, from the coder's
	// current model (the wave's tables for long matches). The parse and
	// the model then evolve together from the first byte, as in liblzma:
	// from the flat initial model, where a literal costs 8 bits, the
	// parse codes novel DNA with short matches to the nearest earlier
	// occurrence, and the model learns their lengths, distance slots and
	// flags. A model that has first learned literals (2.15 bits per
	// base) prices such matches out for good; that state is 3-4% larger
	// on novel DNA (Stage 2 log, 2026-12-15).
	uint32_t dpl[4][MATCH_MAX + 1];
	uint32_t drl[4][MATCH_MAX + 1];
	uint32_t dps_tab[4][64];
	// (Text is priced the same way when the slice is resolved live;
	// e->text_live == false keeps the wave's tables for it.)
	const bool lv = dna || (e->text_live && m != &e->snap);
	const uint32_t (*const dps)[64] = lv ? dps_tab : NULL;
	if (lv) {
		for (uint32_t ps = 0; ps <= e->pb_mask; ++ps)
			for (uint32_t l = 2; l <= MATCH_MAX; ++l) {
				const bool now = l < DNA_PL_N;
				dpl[ps][l] = now ? price_len(&m->match_len, ps, l)
						: e->pt_len[0][ps][l];
				drl[ps][l] = now ? price_len(&m->rep_len, ps, l)
						: e->pt_len[1][ps][l];
			}
		for (unsigned ls = 0; ls < 4; ++ls)
			for (uint32_t k = 0; k < 64; ++k)
				dps_tab[ls][k] = price_bittree(m->dist_slot[ls], 6,
						k);
	}

	// Positions [0, nq) of the block have DT_LOOK bytes before dk_lim.
	size_t nq = 0;
	uint32_t *const dks = sl->dk_slot;
	uint32_t *const dkc = sl->dk_cand;
	const unsigned kmin = e->dt_kmin, kmax = e->dt_kmax;
	const unsigned nk = e->dt_nk;
	if (dna && off + DT_LOOK <= dk_lim) {
		nq = dk_lim + 1 - DT_LOOK - off;
		if (nq > n)
			nq = n;
		uint32_t w = dt_word(buf + off);
		for (size_t i = 0; i < nq; ++i) {
			dks[i] = w;
			w = (w << 2) | DT_CODE(buf[off + i + DT_LOOK]);
		}
		const size_t pc = nq < DT_PF ? nq : DT_PF;
		for (size_t i = 0; i < pc; ++i)
			dt_read(e, dks[i], (uint32_t)(off + i + e->base),
					dkc + i * nk);
	}

	for (size_t i = 1; i <= n; ++i)
		nodes[i].price = DP_INF;
	nodes[0].price = 0;
	nodes[0].state = (uint8_t)sim->state;
	memcpy(nodes[0].reps, sim->reps, sizeof(sim->reps));

	// If the following match (distance next_d) also covers the end of
	// this span, tstart is where that shared tail begins: long matches
	// committed before it must leave the parser a way to stop there.
	size_t tstart = n;
	// Extra cost of opening next_d as a new distance after the span
	// instead of continuing it as rep0.
	const uint32_t next_pen = next_d == 0 ? 0
			: pt_dist(e, next_d, 6) + (2U << PRICE_SHIFT);
	if (next_d != 0 && next_d <= off) {
		const size_t tb = mlen_back(buf + off + n,
				buf + off + n - next_d, n);
		if (tb >= 4)
			tstart = n - tb;
	}

	size_t skip = 0;
	size_t inh_at = SIZE_MAX; // text: position that inherits a match
	uint32_t inh_len = 0, inh_dist = 0;
	for (size_t i = 0; i < n; ++i) {
		const dp_node *nd = &nodes[i];
		const uint32_t ca = la + (uint32_t)i;

		if (i >= skip && nd->price < DP_INF) {
			const size_t cur = off + i;
			const uint32_t ps = (uint32_t)(cur + e->base) & e->pb_mask;
			const uint32_t st = nd->state;
			const uint32_t r0 = nd->reps[0], r1 = nd->reps[1];
			const uint32_t r2 = nd->reps[2], r3 = nd->reps[3];
			size_t avail = n - i;
			if (avail > MATCH_MAX)
				avail = MATCH_MAX;

			// Literal
			const uint32_t f0 = price0(m->is_match[st][ps]);
			(void)f0;
			dp_relax(nodes, i + 1, n, next_d, next_pen,
				nd->price + price_literal(e, m, cur, st, r0),
				1, 0, st_lit(st), r0, r1, r2, r3);

			// Price of a rep0 match of l2 bytes that follows a literal
			// coded in state sa at position pa.
#define DP_REP0_AFTER_LIT(sa, pa, l2) \
	(price1(m->is_match[st_lit(sa)][((pa) + 1 + e->base) & e->pb_mask]) \
	+ price1(m->is_rep[st_lit(sa)]) + price0(m->is_rep0[st_lit(sa)]) \
	+ price1(m->is_rep0_long[st_lit(sa)] \
		[((pa) + 1 + e->base) & e->pb_mask]) \
	+ (lv ? drl[((pa) + 1 + e->base) & e->pb_mask] \
		: e->pt_len[1][((pa) + 1 + e->base) & e->pb_mask])[l2])
			// Literal + rep0 (DNA): the mismatch inside a diverged copy.
			if (lv && e->dna_lr && r0 != 0 && r0 <= cur && avail >= 3
					&& buf[cur] != buf[cur - r0]) {
				const size_t l2 = mlen(buf + cur + 1,
						buf + cur + 1 - r0, avail - 1);
				if (l2 >= 2)
					dp_relax2(nodes, i + 1 + l2, n, next_d, next_pen,
						nd->price
						+ price_literal(e, m, cur, st, r0)
						+ DP_REP0_AFTER_LIT(st, cur, l2),
						(uint32_t)l2, r0, ST_LONGREP(st_lit(st)),
						r0, r1, r2, r3, 0);
			}
			// Match of L bytes at d (price bp, state sm after it,
			// repeated distances q) + literal + rep0.
#define DP_TRY_MLR(L, d, bp, sm, q0, q1, q2, q3) do { \
		const size_t L_ = (L); \
		if (lv && e->dna_lr && i + L_ + 3 <= n) { \
			const size_t p_ = cur + L_; \
			size_t av_ = n - i - L_ - 1; \
			if (av_ > MATCH_MAX) \
				av_ = MATCH_MAX; \
			const size_t l2_ = buf[p_] == buf[p_ - (d)] ? 0 \
				: mlen(buf + p_ + 1, buf + p_ + 1 - (d), av_); \
			if (l2_ >= 2) \
				dp_relax2(nodes, i + L_ + 1 + l2_, n, next_d, \
					next_pen, (bp) \
					+ price_literal(e, m, p_, (sm), (d)) \
					+ DP_REP0_AFTER_LIT((sm), p_, l2_), \
					(uint32_t)l2_, (d), \
					ST_LONGREP(st_lit(sm)), \
					(q0), (q1), (q2), (q3), (uint32_t)L_); \
		} \
	} while (0)

			const uint32_t p_match = nd->price
					+ price1(m->is_match[st][ps]);
			const uint32_t *const plen = lv ? dpl[ps]
					: e->pt_len[0][ps];
			const uint32_t p_rep = p_match + price1(m->is_rep[st]);
			const uint32_t p_norm = p_match + price0(m->is_rep[st]);
			const uint32_t *const prlen = lv ? drl[ps]
					: e->pt_len[1][ps];

			// Rep matches
			uint32_t rep_len[4];
			uint32_t rep_price[4];
			size_t longest = 0;
			for (unsigned k = 0; k < 4; ++k) {
				const uint32_t d = nd->reps[k];
				rep_len[k] = 0;
				if (d == 0 || d > cur)
					continue;
				if ((k > 0 && d == r0) || (k > 1 && d == r1)
						|| (k > 2 && d == r2))
					continue;
				const size_t l = mlen(buf + cur, buf + cur - d,
						avail);
				if (k == 0) {
					if (l >= 1)
						dp_relax(nodes, i + 1, n, next_d, next_pen,
							p_rep + price0(m->is_rep0[st])
							+ price0(m->is_rep0_long[st][ps]),
							1, d, ST_SHORTREP(st),
							r0, r1, r2, r3);
					rep_price[0] = p_rep
						+ price0(m->is_rep0[st])
						+ price1(m->is_rep0_long[st][ps]);
				} else if (k == 1) {
					rep_price[1] = p_rep
						+ price1(m->is_rep0[st])
						+ price0(m->is_rep1[st]);
				} else {
					rep_price[k] = p_rep
						+ price1(m->is_rep0[st])
						+ price1(m->is_rep1[st])
						+ price_bit(m->is_rep2[st], k - 2);
				}
				if (l < 2)
					continue;
				rep_len[k] = (uint32_t)l;
				if (l > longest)
					longest = l;
			}

			// Normal matches: nearest distance for each length, first
			// from the text of this slice, then from earlier waves.
			uint32_t mlens[DP_CANDS];
			uint32_t mdist[DP_CANDS];
			unsigned nm = 0;
			if (dna) {
				if (i < nq) {
					// The small tables stay in the cache and are read
					// now, so that occurrences within the last DT_PF
					// positions (short tandem repeats) are seen.
					for (unsigned j = 0; j < e->dt_nsm; ++j) {
						const unsigned k = e->dt_ks[j];
						dkc[i * nk + j]
							= e->dt[k][dks[i] >> (32 - 2 * k)];
					}
					size_t best = kmin - 1;
					dt_gather(e, dkc + i * nk, cur, avail,
							nd->reps, &best, mlens, mdist, &nm);
					if (best > longest && nm > 0)
						longest = best;
				}
				if (hd != NULL && hd[i] != 0) {
					const uint32_t d = hd[i];
					uint32_t hlen = hl[i];
					if (hlen > avail)
						hlen = (uint32_t)avail;
					bool use = hlen >= 2 && d != r0 && d != r1
							&& d != r2 && d != r3
							&& nm < DP_CANDS;
					for (unsigned q = 0; use && q < nm; ++q)
						if (mlens[q] >= hlen && mdist[q] <= d)
							use = false; // a table candidate is better
					if (use) {
						// Keep the list sorted by length; drop the
						// candidates that the hint makes useless.
						uint32_t tl[DP_CANDS], td[DP_CANDS];
						unsigned w = 0;
						bool placed = false;
						for (unsigned q = 0; q < nm; ++q) {
							if (mlens[q] <= hlen && mdist[q] >= d)
								continue;
							if (!placed && mlens[q] > hlen) {
								tl[w] = hlen;
								td[w++] = d;
								placed = true;
							}
							tl[w] = mlens[q];
							td[w++] = mdist[q];
						}
						if (!placed) {
							tl[w] = hlen;
							td[w++] = d;
						}
						memcpy(mlens, tl, w * sizeof(uint32_t));
						memcpy(mdist, td, w * sizeof(uint32_t));
						nm = w;
						if (hlen > longest)
							longest = hlen;
					}
				}
			} else if (avail >= 3) {
				size_t best = 2;
				unsigned td = e->text_depth, td2 = e->text_depth2;
				// The longest match of the previous position goes
				// on here, one byte shorter: it is taken over, and
				// the chains are searched to an eighth of their
				// depth for something longer.
				if (inh_at == i && inh_len > avail)
					inh_len = (uint32_t)avail;
				if (inh_at == i && inh_len >= e->text_inherit
						&& inh_dist != r0 && inh_dist != r1
						&& inh_dist != r2 && inh_dist != r3) {
					mlens[0] = inh_len;
					mdist[0] = inh_dist;
					nm = 1;
					best = inh_len;
					if (e->text_inh_div == 0) {
						td = 0;
						td2 = 0;
					} else {
						td = td / e->text_inh_div + 1;
						td2 /= e->text_inh_div;
					}
				}
				if (best < avail && td + td2 > 0)
					ta_gather(L, lsi, buf + cur, cur + e->base, avail,
						td, td2, nd->reps,
						&best, mlens, mdist, &nm);
				if (nm < DP_CANDS && best < avail && td + td2 > 0
						&& best < e->text_gta_skip)
					ta_gather(&e->gta, SIZE_MAX, buf + cur,
						cur + e->base, avail, td,
						td2, nd->reps, &best, mlens,
						mdist, &nm);
				if (best > longest && nm > 0)
					longest = best;
				if (e->text_inherit != 0 && nm > 0
						&& mlens[nm - 1] > e->text_inherit) {
					inh_at = i + 1;
					inh_len = mlens[nm - 1] - 1;
					inh_dist = mdist[nm - 1];
				}
			}

			// The distance of the following DNA match is a candidate
			// too: a header tail often continues into the contig.
			uint32_t xlen = 0;
			if (next_d != 0 && next_d <= cur && next_d != r0
					&& next_d != r1 && next_d != r2
					&& next_d != r3) {
				xlen = (uint32_t)mlen(buf + cur, buf + cur - next_d,
						avail);
				if (xlen < 2)
					xlen = 0;
				else if (nm < DP_CANDS && (nm == 0
						|| xlen > mlens[nm - 1])) {
					// Longest so far: it joins the candidate list
					// (the list stays sorted by length).
					mlens[nm] = xlen;
					mdist[nm] = next_d;
					++nm;
					if (xlen > longest)
						longest = xlen;
					xlen = 0;
				}
			}

			if (longest >= nice) {
				// Long match available: relax every candidate at its
				// full length only, then skip the nodes inside the
				// cheapest one (the bytes it leaves uncovered are
				// charged 3 bits each for the comparison).
				const bool cross = i < tstart && i + longest > tstart
						&& tstart - i >= 2;
				const uint32_t tl = (uint32_t)(tstart - i);
				uint32_t bprice = DP_INF;
				uint32_t blen = 0;
				for (unsigned k = 0; k < 4; ++k) {
					const uint32_t l = rep_len[k];
					if (l < 2)
						continue;
					uint32_t q[4] = { r0, r1, r2, r3 };
					for (unsigned t = k; t > 0; --t)
						q[t] = q[t - 1];
					q[0] = nd->reps[k];
					const uint32_t pr = rep_price[k]
						+ prlen[l];
					dp_relax(nodes, i + l, n, next_d, next_pen, pr, l,
						q[0], ST_LONGREP(st), q[0], q[1], q[2], q[3]);
					if (cross && l > tl)
						dp_relax(nodes, tstart, n, next_d, next_pen,
							rep_price[k] + prlen[tl],
							tl, q[0], ST_LONGREP(st),
							q[0], q[1], q[2], q[3]);
					const uint32_t cmp = pr + (uint32_t)(longest - l)
							* (3U << PRICE_SHIFT);
					if (cmp < bprice) {
						bprice = cmp;
						blen = l;
					}
				}
				for (unsigned j = 0; j < nm; ++j) {
					const uint32_t l = mlens[j];
					const uint32_t dj = mdist[j];
					const uint32_t pr = p_norm
						+ plen[l]
						+ xpt_dist(e, dps, m, dj, l);
					dp_relax(nodes, i + l, n, next_d, next_pen, pr, l,
						dj, ST_MATCH(st), dj, r0, r1, r2);
					if (cross && l > tl)
						dp_relax(nodes, tstart, n, next_d, next_pen,
							p_norm
							+ plen[tl]
							+ xpt_dist(e, dps, m, dj, tl),
							tl, dj, ST_MATCH(st), dj, r0, r1, r2);
					const uint32_t cmp = pr + (uint32_t)(longest - l)
							* (3U << PRICE_SHIFT);
					if (cmp < bprice) {
						bprice = cmp;
						blen = l;
					}
				}
				if (xlen >= 2)
					dp_relax(nodes, i + xlen, n, next_d, next_pen,
						p_norm + plen[xlen] + xpt_dist(e, dps, m, next_d, xlen),
						xlen, next_d, ST_MATCH(st),
						next_d, r0, r1, r2);
				// Nodes before the shared tail stay open so that
				// the parse can reach it through literals as well.
				if (!cross && (i + blen <= tstart || i >= tstart))
					skip = i + blen;
			} else {
				for (unsigned k = 0; k < 4; ++k) {
					if (rep_len[k] < 2)
						continue;
					uint32_t q[4] = { r0, r1, r2, r3 };
					for (unsigned t = k; t > 0; --t)
						q[t] = q[t - 1];
					q[0] = nd->reps[k];
					for (uint32_t l = 2; l <= rep_len[k]; ++l)
						dp_relax(nodes, i + l, n, next_d, next_pen,
							rep_price[k]
							+ prlen[l],
							l, q[0], ST_LONGREP(st),
							q[0], q[1], q[2], q[3]);
					DP_TRY_MLR(rep_len[k], q[0],
						rep_price[k] + prlen[rep_len[k]],
						ST_LONGREP(st), q[0], q[1], q[2], q[3]);
				}
				if (xlen >= 2) {
					uint32_t pd[4];
					xpt_dist4(e, dps, m, next_d, pd);
					for (uint32_t l = 2; l <= xlen; ++l)
						dp_relax(nodes, i + l, n, next_d, next_pen,
							p_norm
							+ plen[l]
							+ pd[l < 6 ? l - 2 : 3],
							l, next_d, ST_MATCH(st),
							next_d, r0, r1, r2);
				}
				// (DNA: a candidate of seed length k is relaxed from
				// kmin bytes on.)
				uint32_t l = dna ? kmin : 2;
				for (unsigned j = 0; j < nm; ++j) {
					const uint32_t d = mdist[j];
					uint32_t pd[4];
					xpt_dist4(e, dps, m, d, pd);
					for (; l <= mlens[j]; ++l)
						dp_relax(nodes, i + l, n, next_d, next_pen,
							p_norm
							+ plen[l]
							+ pd[l < 6 ? l - 2 : 3],
							l, d, ST_MATCH(st), d, r0, r1, r2);
					if (mlens[j] >= 2)
						DP_TRY_MLR(mlens[j], d, p_norm
							+ plen[mlens[j]]
							+ pd[mlens[j] < 6 ? mlens[j] - 2 : 3],
							ST_MATCH(st), d, r0, r1, r2);
				}
			}
		}

		if (dna) {
			if (i < nq) {
				// Read ahead the entries of the position DT_PF
				// ahead and the window bytes they point to.
				const size_t a = i + DT_PF;
				if (a < nq) {
					const uint32_t aabs = (uint32_t)(off + a + e->base);
					dt_read(e, dks[a], aabs, dkc + a * nk);
					uint32_t last = 0;
					for (unsigned j = 0; j < nk; ++j) {
						const uint32_t d = aabs - dkc[a * nk + j];
						if (d != last && d != 0
								&& d <= e->hist
								&& d <= off + a) {
							prefetch_r(buf + off + a - d);
							last = d;
						}
					}
				}
				if (i + 2 * DT_PF < nq)
					prefetch_w(e->dt_big + (dks[i + 2 * DT_PF]
							>> (32 - 2 * kmax)));
				dt_put(e, dks[i], off + i);
			}
		} else if (ca + 3 <= span_end) {
			ta_insert(L, ca, span_end - ca);
		}
	}

	// Backtrack, then emit in forward order.
	size_t ne = 0;
	for (size_t i = n; i > 0; ) {
		sl->dp_edges[ne++] = (uint32_t)i;
		i -= nodes[i].len + (nodes[i].lr ? 1U + nodes[i].pre : 0U);
	}
	while (ne > 0) {
		const dp_node *nd = &nodes[sl->dp_edges[--ne]];
		if (nd->lr) {
			if (nd->pre != 0)
				ftok_push(sl, nd->pre, nd->dist);
			ftok_lits(sl, 1);
			ftok_push(sl, nd->len, nd->dist);
		} else if (nd->dist == 0) {
			ftok_lits(sl, 1);
		} else {
			ftok_push(sl, nd->len, nd->dist);
		}
	}
	if (!dna)
		sl->text_price += nodes[n].price;
	sim->state = nodes[n].state;
	memcpy(sim->reps, nodes[n].reps, sizeof(sim->reps));
}


////////////////////////////////////////////////////////////////////////
// Encode stage: range coding of the resolved symbols (serial)
////////////////////////////////////////////////////////////////////////

/// Range code the resolved symbols of the slice that start at *poff and
/// advance *poff past them.
static void
encode_ftoks(genc *e, lzenc *z, slice_t *sl, size_t *poff)
{
	size_t off = *poff;
	for (size_t i = 0; i < sl->nftoks; ++i) {
		const tok_t t = sl->ftoks[i];
		if (e->verbose > 1) {
			static const uint32_t lim[8] = { 1, 4, 16, 64, 256, 1024,
					8192, UINT32_MAX };
			unsigned b = 0;
			while (t.len > lim[b])
				++b;
			if (t.dist == 0) {
				z->st->lit_hist[b][0] += 1;
				z->st->lit_hist[b][1] += t.len;
			} else if (t.dist != z->reps[0]) {
				z->st->mat_hist[b][0] += 1;
				z->st->mat_hist[b][1] += t.len;
			}
		}
		if (t.dist == 0) {
			enc_lit_run(e, z, off, t.len);
		} else if (t.len >= 2) {
			enc_match_run(e, z, off, t.dist, t.len);
		} else if (t.dist == z->reps[0] && chunk_room(e, z, off) >= 1) {
			enc_match(e, z, off, t.dist, 1); // short rep
			++z->st->match_bytes;
		} else {
			enc_lit_run(e, z, off, 1);
		}
		off += t.len;
	}
	*poff = off;
}


static void
encode_slice(genc *e, lzenc *z, slice_t *sl)
{
	// A slice resolved with live prices is already coded.
	if (sl->live_done)
		return;
	size_t off = sl->off;
	encode_ftoks(e, z, sl, &off);
	if (off != sl->off + sl->len)
		gxz_die("internal error: slice symbol length mismatch");
}


/// Live resolution (waves of one slice without a pool): code what has
/// been resolved so far, so that the next decision is priced with the
/// probabilities the coder actually has at that point (as the optimal
/// parser of liblzma does: xz:lzma/lzma_encoder_optimum_normal.c), and
/// take over the coder's state and repeated distances.
GXZ_INLINE void
live_flush(genc *e, lzenc *z, slice_t *sl, simctx *sim, size_t *eoff)
{
	encode_ftoks(e, z, sl, eoff);
	sl->nftoks = 0;
	sim->state = z->state;
	memcpy(sim->reps, z->reps, sizeof(sim->reps));
}


////////////////////////////////////////////////////////////////////////
// Slice parse: DNA tokens, then resolution into final symbols
////////////////////////////////////////////////////////////////////////

/// True if coding the short match as literals is cheaper under the
/// price model.
static bool
match_is_costly(const genc *e, const simctx *sim, size_t off,
		uint32_t dist, uint32_t len)
{
	const uint32_t pm = price_match(e, sim, off, dist, len);
	uint32_t pl = 0;
	uint32_t st = sim->state;
	for (uint32_t i = 0; i < len; ++i) {
		// (Matched-literal pricing needs a known rep0.)
		pl += price_literal(e, sim->m, off + i,
				sim->reps[0] != 0 && sim->reps[0] <= off + i
					? st : 0, sim->reps[0]);
		if (pl >= pm)
			return false;
		st = st_lit(st);
	}
	return true;
}


/// True if raw token i opens a new distance that the following tokens
/// keep using: the distance is then paid once for the whole diagonal,
/// so the match must not be judged on its own.
static bool
diag_continues(const simctx *sim, const slice_t *sl, size_t i)
{
	const uint32_t d = sl->toks[i].dist;
	if (d == sim->reps[0])
		return false;
	const size_t end = i + 5 < sl->ntoks ? i + 5 : sl->ntoks;
	for (size_t j = i + 1; j < end; ++j) {
		const uint32_t dj = sl->toks[j].dist;
		if (dj == d)
			return true;
		if (dj != 0)
			return false;
	}
	return false;
}


/// Turn the raw tokens of a slice into final LZMA symbols: price-check
/// short matches and parse text spans optimally. Runs in the parse
/// stage with the price model of the previous wave.
///
/// With z set (live resolution) the symbols are range coded as they are
/// resolved and the prices are those of the coder's current model.
static void
resolve_slice(genc *e, slice_t *sl, lzenc *z)
{
	simctx sim = { &e->snap, 0, { 0, 0, 0, 0 } };
	size_t eoff = sl->off;
	sl->live_done = z != NULL;
	if (z != NULL) {
		sim.m = &z->m;
		sim.state = z->state;
		memcpy(sim.reps, z->reps, sizeof(sim.reps));
	}
	if (sl->dp == NULL) {
		sl->dp = xmalloc((DP_MAX + 2) * sizeof(dp_node));
		sl->dp_edges = xmalloc((DP_MAX + 2) * sizeof(uint32_t));
		sl->dk_slot = xmalloc((DP_MAX + 2) * sizeof(uint32_t));
		sl->dk_cand = xmalloc((DP_MAX + 2) * DT_NK_MAX * sizeof(uint32_t));
		sl->dp_hd = xmalloc((DP_MAX + 2) * sizeof(uint32_t));
		sl->dp_hl = xmalloc((DP_MAX + 2) * sizeof(uint16_t));
		ta_init(&sl->lta, 1U << 16, 13, e->text_depth2 != 0);
	} else {
		sl->lta.len = 0;
		sl->lta.nspans = 0;
		memset(sl->lta.head, 0, sizeof(uint32_t) << sl->lta.hbits);
		if (sl->lta.two)
			memset(sl->lta.head2, 0,
					sizeof(uint32_t) << sl->lta.hbits);
	}
	sl->nftoks = 0;
	sl->text_bytes = 0;
	sl->text_price = 0;
	sl->demoted = 0;
	sl->dna_dp_bytes = 0;

	// Nearest-occurrence tables (waves of one slice only: the tables
	// follow the parse in stream order).
	const bool dk = e->dna_dp && e->incr;
	const size_t dk_lim = sl->off + sl->len;
	const bool dk_dp = dk;

	size_t off = sl->off;
	for (size_t i = 0; i < sl->ntoks; ++i) {
		const tok_t t = sl->toks[i];
#define IS_ANCHOR(x) ((x).dist == TOK_TEXT \
		|| ((x).dist != 0 && (x).len >= e->dna_anchor))
		if (dk_dp && e->dna_anchor != 0 && !IS_ANCHOR(t)) {
			// Region of literals and short matches between two long
			// matches (or text): parsed optimally as a whole, with
			// the short matches as candidates.
			size_t j = i;
			size_t rlen = 0;
			while (j < sl->ntoks && !IS_ANCHOR(sl->toks[j]))
				rlen += sl->toks[j++].len;
			if (rlen >= e->dna_dp_min) {
				uint32_t nd = 0;
				if (j < sl->ntoks && sl->toks[j].dist != TOK_TEXT)
					nd = sl->toks[j].dist;
				size_t ti = i;     // first token that reaches the block
				size_t tpos = off; // its start
				for (size_t b = 0; b < rlen; ) {
					const size_t take = rlen - b < DP_MAX
							? rlen - b : DP_MAX;
					const size_t b0 = off + b, b1 = b0 + take;
					memset(sl->dp_hd, 0, take * sizeof(uint32_t));
					size_t tp = tpos;
					for (size_t q = ti; q < j && tp < b1; ++q) {
						const tok_t u = sl->toks[q];
						const size_t te = tp + u.len;
						if (u.dist != 0 && u.len >= 2) {
							const size_t x0 = tp > b0 ? tp : b0;
							const size_t x1 = te < b1 ? te : b1;
							for (size_t x = x0; x < x1; ++x) {
								sl->dp_hd[x - b0] = u.dist;
								sl->dp_hl[x - b0] = (uint16_t)(te - x
									< 0xFFFF ? te - x : 0xFFFF);
							}
						}
						if (te <= b1) {
							ti = q + 1;
							tpos = te;
						}
						tp = te;
					}
					dp_block(e, sl, &sim, b0, take, 0, 0,
							b + take == rlen ? nd : 0, true,
							dk_lim, sl->dp_hd, sl->dp_hl);
					if (z != NULL)
						live_flush(e, z, sl, &sim, &eoff);
					b += take;
				}
				sl->dna_dp_bytes += rlen;
				off += rlen;
				i = j - 1;
				continue;
			}
		}
		if (t.dist == 0) {
			if (dk_dp && t.len >= e->dna_dp_min) {
				// Novel DNA: optimal parse over chance matches.
				uint32_t nd = 0;
				if (i + 1 < sl->ntoks && sl->toks[i + 1].dist != TOK_TEXT)
					nd = sl->toks[i + 1].dist;
				for (size_t j = 0; j < t.len; ) {
					const size_t take = t.len - j < DP_MAX
							? t.len - j : DP_MAX;
					dp_block(e, sl, &sim, off + j, take, 0, 0,
							j + take == t.len ? nd : 0, true,
							dk_lim, NULL, NULL);
					if (z != NULL)
						live_flush(e, z, sl, &sim, &eoff);
					j += take;
				}
				sl->dna_dp_bytes += t.len;
			} else {
				ftok_lits(sl, t.len);
				sim_lits(&sim, t.len);
				if (dk)
					dt_insert_range(e, off, t.len, dk_lim);
			}
		} else if (t.dist == TOK_TEXT) {
			// Distance of the match that directly follows the span.
			uint32_t nd = 0;
			if (i + 1 < sl->ntoks && sl->toks[i + 1].dist != TOK_TEXT)
				nd = sl->toks[i + 1].dist;
			const size_t si = ta_append(&sl->lta, off + e->base,
					e->buf + off, t.len, false);
			const uint32_t a0 = sl->lta.spans[si].aoff;
			for (size_t j = 0; j < t.len; ) {
				const size_t take = t.len - j < DP_MAX
						? t.len - j : DP_MAX;
				dp_block(e, sl, &sim, off + j, take,
						a0 + (uint32_t)j, si,
						j + take == t.len ? nd : 0, false, 0, NULL, NULL);
				if (z != NULL)
					live_flush(e, z, sl, &sim, &eoff);
				j += take;
			}
			sl->text_bytes += t.len;
		} else if (t.len < 2) {
			ftok_lits(sl, t.len);
			sim_lits(&sim, t.len);
			if (dk)
				dt_insert_range(e, off, t.len, dk_lim);
		} else if (t.len <= e->demote_max
				&& rec_index(sim.reps, t.dist) == 4
				&& match_is_costly(e, &sim, off, t.dist, t.len)
				&& !diag_continues(&sim, sl, i)) {
			// Only matches that open a new distance are price-
			// checked: whether a short match at a repeated distance
			// pays off depends on the local symbol statistics, which
			// the wave-old price model does not capture (checking
			// them too cost +1.3% on divergent data).
			ftok_lits(sl, t.len);
			sim_lits(&sim, t.len);
			++sl->demoted;
			if (dk)
				dt_insert_range(e, off, t.len, dk_lim);
		} else {
			ftok_push(sl, t.len, t.dist);
			sim_match(&sim, t.dist, t.len);
			if (dk && e->dk_ins)
				dt_insert_range(e, off, t.len, dk_lim);
		}
		off += t.len;
		if (z != NULL)
			live_flush(e, z, sl, &sim, &eoff);
	}
	if (z != NULL && eoff != sl->off + sl->len)
		gxz_die("internal error: slice symbol length mismatch");
}


static void
parse_slice(genc *e, slice_t *sl)
{
	sl->ntoks = 0;
	sl->lookups = 0;
	sl->cands = 0;
	// Recent match distances survive header text: when the previous
	// genome breaks its contigs at the same places, the diagonal is the
	// same on both sides of a header.
	uint32_t rec[4] = { 0, 0, 0, 0 };
	for (size_t i = 0; i < sl->npieces; ++i) {
		const piece_t *pc = &sl->pieces[i];
		if (pc->type == SEG_TEXT) {
			size_t n = pc->len;
			while (n > 0) {
				// Bound text spans (arena spans are 32-bit).
				const uint32_t l = n > (1U << 20)
						? (1U << 20) : (uint32_t)n;
				tok_push(sl, l, TOK_TEXT);
				n -= l;
			}
		} else if (e->incr) {
			// Wave of one slice (always at -T1): the index follows
			// the parse piece by piece, so that a contig finds the
			// weak (finely indexed) bytes of every earlier contig
			// of the wave, not only their coarse grid. The piece
			// itself goes onto its pre-parse grid first (matches
			// within the contig).
			const size_t ti = sl->ntoks;
			index_piece(e, pc->off, pc->len,
					e->fine_pre ? e->s_log : e->wave_c_log);
			parse_dna(e, sl, pc->off, pc->off + pc->len, rec);
			if (!e->fine_pre)
				index_piece_fine(e, sl, pc, ti);
			if (pc->len >= 2 * CS_K && pc->off > 0
					&& e->buf[pc->off - 1] == '\n')
				cs_insert(e, pc->off);
		} else {
			parse_dna(e, sl, pc->off, pc->off + pc->len, rec);
		}
	}
	// Share of weakly matched DNA (drives the index mode of the next
	// wave).
	uint64_t weak = 0, dna = 0;
	for (size_t i = 0; i < sl->ntoks; ++i) {
		const tok_t t = sl->toks[i];
		if (t.dist == TOK_TEXT)
			continue;
		dna += t.len;
		if (t.dist == 0 || t.len < e->fine_max)
			weak += t.len;
	}
	sl->weak_bytes = weak;
	sl->dna_bytes = dna;
	resolve_slice(e, sl, e->live && e->incr ? &e->z0 : NULL);
}




////////////////////////////////////////////////////////////////////////
// Waves, feeding, container
////////////////////////////////////////////////////////////////////////

static void
piece_push(slice_t *sl, size_t off, size_t len, uint8_t type)
{
	if (sl->npieces == sl->pieces_cap) {
		sl->pieces_cap = sl->pieces_cap * 2 + 256;
		sl->pieces = realloc(sl->pieces,
				sl->pieces_cap * sizeof(piece_t));
		if (sl->pieces == NULL)
			gxz_die("out of memory");
	}
	sl->pieces[sl->npieces].off = off;
	sl->pieces[sl->npieces].len = len;
	sl->pieces[sl->npieces].type = type;
	++sl->npieces;
}


/// Range code one slice with its own encoder (first chunk: LZMA state
/// reset, the dictionary is kept).
static void
encode_one(genc *e, slice_t *sl)
{
	lzenc *z = &sl->z;
	if (z->cbuf == NULL) {
		z->cbuf = xmalloc(LZMA2_CMAX + 1024);
		z->ocap = 1U << 18;
		z->obuf = xmalloc(z->ocap);
		z->st = &sl->zst;
	}
	memset(&sl->zst, 0, sizeof(sl->zst));
	z->olen = 0;
	z->csize = 0;
	z->chunk_open = false;
	z->first_chunk = false;
	z->need_state_reset = true;
	encode_slice(e, z, sl);
	chunk_end(e, z, sl->off + sl->len);
}


static void
collect_coarse_job(void *arg, size_t job, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	slice_t *sl = &e->slices[job];
	collect_begin(e, sl);
	for (size_t i = 0; i < sl->npieces; ++i) {
		const piece_t *pc = &sl->pieces[i];
		if (pc->type == SEG_DNA && pc->len >= e->k)
			collect_range(e, sl, pc->off, pc->off + pc->len - e->k + 1,
					e->fine_pre ? e->s_log : e->wave_c_log, false);
	}
}


static void
collect_fine_job(void *arg, size_t job, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	index_slice_fine(e, &e->slices[job], true);
}


static void
parse_job(void *arg, size_t job, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	parse_slice(e, &e->slices[job]);
}


/// Jobs of one -T<N> wave: the range coding of the waiting wave (one job
/// for the main encoder, or one per slice when it is coded with state
/// resets), then the parse of the slices of the current wave. The two do
/// not share data: the range coder reads the tokens and bytes of the
/// waiting wave; the parser prices with the snapshot taken before the
/// jobs start.
static void
wave_job(void *arg, size_t job, unsigned tid)
{
	(void)tid;
	genc *e = arg;
	if (job >= e->enc_jobs + e->wave_nsl) {
		// (timed for the first of the read-ahead jobs only)
		const bool first = job == e->enc_jobs + e->wave_nsl;
		const double ts = first ? now_sec() : 0.0;
		e->side_job(e->side_ctx);
		if (first)
			e->st.t_side += now_sec() - ts;
	} else if (job >= e->enc_jobs) {
		parse_slice(e, &e->slices[job - e->enc_jobs]);
	} else if (e->lag_par) {
		encode_one(e, &e->lag_slices[job]);
	} else {
		for (size_t j = 0; j < e->lag_nsl; ++j)
			encode_slice(e, &e->z0, &e->lag_slices[j]);
	}
}


/// Background job of a -T<N> wave, on one pool thread while the others
/// index and parse the wave: the CRC64 of the wave's bytes and, when the
/// waiting wave goes through the main encoder, its range coding. Neither
/// shares data with the index or the parser.
static void
wave_bg_job(void *arg, size_t job, unsigned tid)
{
	(void)job;
	(void)tid;
	genc *e = arg;
	e->crc = gxz_crc64(e->buf + e->bg_off, e->bg_len, e->crc);
	if (e->bg_encode)
		for (size_t j = 0; j < e->lag_nsl; ++j)
			encode_slice(e, &e->z0, &e->lag_slices[j]);
}


/// The waiting wave has been range coded: collect per-slice output,
/// advance the encoded position, decide how the next wave is coded.
static int
lag_finish(genc *e, uint64_t out_before)
{
	lzenc *const z = &e->z0;
	const size_t nsl = e->lag_nsl;
	if (e->lag_par) {
		for (size_t j = 0; j < nsl; ++j) {
			slice_t *sl = &e->lag_slices[j];
			out_reserve(e, z, sl->z.olen);
			memcpy(z->obuf + z->olen, sl->z.obuf, sl->z.olen);
			z->olen += sl->z.olen;
			z->csize += sl->z.olen;
			e->st.lits += sl->zst.lits;
			e->st.matches += sl->zst.matches;
			e->st.reps += sl->zst.reps;
			e->st.match_bytes += sl->zst.match_bytes;
			e->st.chunks += sl->zst.chunks;
		}
		// The stream continues from the state of the last slice.
		const lzenc *last = &e->lag_slices[nsl - 1].z;
		memcpy(&z->m, &last->m, sizeof(z->m));
		z->state = last->state;
		memcpy(z->reps, last->reps, sizeof(z->reps));
		z->need_state_reset = false;
	}
	e->done = e->lag_end;
	e->last_in = e->lag_total;
	e->last_out = z->csize - out_before + (z->chunk_open
			? (size_t)(z->rc.out - z->cbuf) : 0);
	// Parallel range coding costs one state reset per slice: use it
	// for the next wave only if slices are large in compressed terms
	// (deterministic for a given thread count).
	e->par_encode = (z->csize - out_before + (z->chunk_open
			? (size_t)(z->rc.out - z->cbuf) : 0)) / nsl >= e->par_min;
	e->lag_nsl = 0;
	return out_flush(e);
}


/// Range code the waiting wave now (before a window slide, a batch
/// decision or the end of the stream).
static int
lag_drain(genc *e)
{
	if (e->lag_nsl == 0)
		return 0;
	lzenc *const z = &e->z0;
	const uint64_t out_before = z->csize;
	if (e->lag_par)
		chunk_end(e, z, e->lag_w0);
	e->enc_jobs = e->lag_par ? e->lag_nsl : 1;
	e->wave_nsl = 0;
	pool_run(e->pool, &wave_job, e, e->enc_jobs);
	return lag_finish(e, out_before);
}


/// Age the bucket table. Entries are positions modulo 2^32 and are
/// classified by their distance from the current position: within the
/// dictionary, older than it (< 2^31), or ahead in the wave (>= 2^31). A
/// bucket that is not hit again keeps its entry, and once that entry is
/// more than 2^31 bytes old it would be taken for one ahead of the
/// parser (and later, past 2^32, for a valid candidate): probes and
/// sorted insertions would then walk chain slots that belong to other
/// k-mers. Every 2^30 bytes of input, entries older than the dictionary
/// are therefore reset to a position just older than the dictionary.
static void
index_age(genc *e)
{
	const uint32_t tmask = (UINT32_C(1) << e->s_log) - 1;
	const uint32_t cur = (uint32_t)e->parsed;
	const uint32_t old = (cur - GXZ_DICT_SIZE - (UINT32_C(1) << 20)) & ~tmask;
	uint32_t *const head = e->head;
	const size_t n = (size_t)1 << e->hbits;
	for (size_t i = 0; i < n; ++i) {
		const uint32_t c = head[i] & ~tmask;
		if (cur - c - 1 >= GXZ_DICT_SIZE)
			head[i] = old;
	}
	e->aged = e->parsed;
}


static int
run_wave(genc *e)
{
	lzenc *const z = &e->z0;
	const size_t w0 = (size_t)(e->parsed - e->base);
	const size_t total = (size_t)(e->fill - e->parsed);
	if (total == 0)
		return 0;
	if (e->parsed - e->aged >= (UINT64_C(1) << 30))
		index_age(e);

	double t0 = now_sec();
	uint64_t out_before = z->csize;
	if (e->pool != NULL) {
		// The parser prices with the model as it stands now (the
		// end of the wave before the waiting one); then the checksum
		// of this wave and the range coding of the waiting wave go
		// to one pool thread for the duration of the wave.
		memcpy(&e->snap, &z->m, sizeof(e->snap));
		price_tables(e);
		e->bg_off = w0;
		e->bg_len = total;
		e->bg_encode = e->lag_nsl != 0 && !e->lag_par;
		pool_bg_start(e->pool, &wave_bg_job, e);
	} else {
		e->crc = gxz_crc64(e->buf + w0, total, e->crc);
	}
	e->usize += total;
	double t1 = now_sec();
	e->st.t_crc += t1 - t0;

	// Cut the pending segments into slices.
	const size_t nsl = (total + e->slice_size - 1) / e->slice_size;
	for (size_t j = 0; j < nsl; ++j) {
		slice_t *sl = &e->slices[j];
		sl->off = w0 + j * e->slice_size;
		sl->len = (j + 1 == nsl) ? total - j * e->slice_size
				: e->slice_size;
		sl->npieces = 0;
	}
	{
		size_t off = w0;
		for (size_t i = 0; i < e->nsegs; ++i) {
			size_t len = (size_t)e->segs[i].len;
			while (len > 0) {
				const size_t j = (off - w0) / e->slice_size;
				const size_t send = e->slices[j].off
						+ e->slices[j].len;
				const size_t take = len < send - off
						? len : send - off;
				piece_push(&e->slices[j], off, take,
						e->segs[i].type);
				off += take;
				len -= take;
			}
		}
		e->nsegs = 0;
	}

	// Stage 1: index
	const bool par_index = e->pool != NULL && nsl > 1 && e->par_index;
	// Divergent regime (most bytes of the previous wave were novel or
	// weakly matched): the whole wave goes onto the fine grid before
	// parsing, so that its slices can anchor on each other and on
	// themselves; otherwise the coarse grid first and the fine grid for
	// weak bytes afterwards.
	const bool fine_pre = e->fine_pre;
	// Coarse step of this wave: slices of one wave see each other only
	// through the coarse grid, so waves of several slices keep the
	// denser one (at most every 16th position).
	// Several slices: at most the multi-slice step; and the dense step
	// (16) when the wave holds more than two tar members per slice
	// (small genomes: the nearest relatives of most genomes are then in
	// the same wave and visible through this grid only).
	e->wave_c_log = e->c_log;
	if (nsl > 1 && e->c_log > e->c_log_mt)
		e->wave_c_log = e->wave_members > 2 * nsl && e->c_log_mt > 4
				? 4 : e->c_log_mt;
	if (e->wave_c_log < e->s_log)
		e->wave_c_log = e->s_log;
	e->wave_members = 0;
	e->incr = nsl == 1 && e->incr_ok;
	e->wave_sw_probes = nsl > 1 ? e->sw_probes_coarse_mt
			: e->sw_probes_coarse;
	if (par_index) {
		// Hash in parallel per slice, insert in parallel per bucket
		// range.
		e->ix_nsl = nsl;
		e->ix_sorted = false;
		const double tc0 = now_sec();
		pool_run(e->pool, &collect_coarse_job, e, nsl);
		e->st.t_collect += now_sec() - tc0;
		pool_run(e->pool, &index_apply_job, e, e->pool->nthreads);
		pool_run(e->pool, &index_chain_job, e, nsl);
	}
	for (size_t j = 0; j < nsl && !e->incr; ++j) {
		const slice_t *sl = &e->slices[j];
		for (size_t i = 0; i < sl->npieces; ++i) {
			const piece_t *pc = &sl->pieces[i];
			if (pc->type != SEG_DNA)
				continue;
			if (!par_index)
				index_piece(e, pc->off, pc->len,
						fine_pre ? e->s_log : e->wave_c_log);
			if (pc->len >= 2 * CS_K && pc->off > 0
					&& e->buf[pc->off - 1] == '\n')
				cs_insert(e, pc->off);
		}
	}
	double t2 = now_sec();
	e->st.t_index += t2 - t1;

	// Stage 2: parse. With a pool, the wave parsed before this one is
	// range coded at the same time; the parser then prices with the
	// model as it stands now (the end of the wave before that one).
	int lag_ret = 0;
	if (e->pool != NULL) {
		// A waiting wave that is coded per slice (state resets) has
		// its coding jobs here; one that goes through the main
		// encoder is being coded by the background job.
		e->enc_jobs = e->lag_nsl != 0 && e->lag_par ? e->lag_nsl : 0;
		if (e->enc_jobs != 0)
			chunk_end(e, z, e->lag_w0);
		e->wave_nsl = nsl;
		pool_run(e->pool, &wave_job, e, e->enc_jobs + nsl
				+ (e->side_job != NULL ? e->side_jobs : 0));
	} else {
		pool_run(e->pool, &parse_job, e, nsl);
	}
	for (size_t j = 0; j < nsl; ++j) {
		e->st.lookups += e->slices[j].lookups;
		e->st.cands += e->slices[j].cands;
	}
	double t2b = now_sec();
	uint64_t weak = 0, dna = 0;
	if (par_index && !fine_pre) {
		e->ix_sorted = true;
		pool_run(e->pool, &collect_fine_job, e, nsl);
		pool_run(e->pool, &index_apply_job, e, e->pool->nthreads);
		pool_run(e->pool, &index_chain_job, e, nsl);
	}
	for (size_t j = 0; j < nsl; ++j) {
		slice_t *sl = &e->slices[j];
		e->st.text_bytes += sl->text_bytes;
		e->st.text_out += sl->text_price >> (PRICE_SHIFT + 3);
		e->st.demoted += sl->demoted;
		if (!par_index && !fine_pre && !e->incr)
			index_slice_fine(e, sl, false);
		weak += sl->weak_bytes;
		dna += sl->dna_bytes;
	}
	e->fine_pre = e->fine_pre_pct <= 100
			&& weak * 100 > dna * e->fine_pre_pct;
	double t2c = now_sec();
	e->st.t_fine += t2c - t2b;
	// The text of the wave joins the global arena (same spans as the
	// text tokens: pieces cut at 1 MiB).
	for (size_t j = 0; j < nsl; ++j) {
		const slice_t *sl = &e->slices[j];
		for (size_t i = 0; i < sl->npieces; ++i) {
			const piece_t *pc = &sl->pieces[i];
			if (pc->type != SEG_TEXT)
				continue;
			for (size_t o = 0; o < pc->len; ) {
				const size_t n = pc->len - o > (1U << 20)
						? (1U << 20) : pc->len - o;
				const size_t si = ta_append(&e->gta,
						pc->off + o + e->base,
						e->buf + pc->off + o, n, true);
				const uint32_t a0 = e->gta.spans[si].aoff;
				for (uint32_t x = 0; x + 3 <= n; ++x)
					ta_insert(&e->gta, a0 + x, n - x);
				o += n;
			}
		}
	}
	double t3 = now_sec();
	e->st.t_arena += t3 - t2c;
	e->st.t_parse += t2b - t2;

	if (e->pool != NULL) {
		// The background job (checksum; range coding of the waiting
		// wave) ends before the slice sets are swapped. Stage 3 of
		// this wave then runs with the next wave.
		pool_bg_wait(e->pool);
		if (e->lag_nsl != 0)
			lag_ret = lag_finish(e, out_before);
		slice_t *const sw = e->slices;
		e->slices = e->lag_slices;
		e->lag_slices = sw;
		e->lag_nsl = nsl;
		e->lag_total = total;
		e->lag_w0 = w0;
		e->lag_end = e->fill;
		e->lag_par = e->par_encode && nsl > 1;
		e->parsed = e->fill;
		if (e->cur_nslices < e->nslices)
			e->cur_nslices = e->cur_nslices * 2 < e->nslices
					? e->cur_nslices * 2 : e->nslices;
		return lag_ret;
	}

	// Stage 3: encode
	for (size_t j = 0; j < nsl; ++j)
		encode_slice(e, z, &e->slices[j]);
	e->last_in = total;
	e->last_out = z->csize - out_before + (z->chunk_open
			? (size_t)(z->rc.out - z->cbuf) : 0);
	e->done = e->fill;
	e->parsed = e->fill;
	// Price model of the next wave.
	memcpy(&e->snap, &z->m, sizeof(e->snap));
	price_tables(e);
	double t4 = now_sec();
	e->st.t_encode += t4 - t3;

	return out_flush(e);
}


static int
feed(genc *e, uint8_t type, const uint8_t *data, size_t n)
{
	lzenc *const z = &e->z0;
	while (n > 0) {
		const size_t wave = e->slice_size * e->cur_nslices;
		size_t pending = (size_t)(e->fill - e->parsed);
		if (pending >= wave) {
			const double tw = now_sec();
			const int wr = run_wave(e);
			e->st.t_wave += now_sec() - tw;
			if (wr != 0)
				return -1;
			pending = 0;
		}
		size_t take = wave - pending;
		if (take > n)
			take = n;

		size_t foff = (size_t)(e->fill - e->base);
		if (foff + take > e->cap) {
			// Slide: keep the dictionary before `done` plus the
			// pending bytes (a wave waiting for range coding goes
			// out first, so that no stored offset moves).
			if (lag_drain(e) != 0)
				return -1;
			const size_t doff = (size_t)(e->done - e->base);
			const size_t keep_from = doff > e->hist
					? doff - e->hist : 0;
			memmove(e->buf, e->buf + keep_from, foff - keep_from);
			e->base += keep_from;
			foff -= keep_from;
			if (z->chunk_open)
				z->chunk_off -= keep_from;
		}

		memcpy(e->buf + foff, data, take);
		e->fill += take;
		if (e->nsegs > 0 && e->segs[e->nsegs - 1].type == type) {
			e->segs[e->nsegs - 1].len += take;
		} else {
			if (e->nsegs == e->segs_cap) {
				e->segs_cap = e->segs_cap * 2 + 1024;
				e->segs = realloc(e->segs,
						e->segs_cap * sizeof(seg_t));
				if (e->segs == NULL)
					gxz_die("out of memory");
			}
			e->segs[e->nsegs].len = take;
			e->segs[e->nsegs].type = type;
			++e->nsegs;
		}
		data += take;
		n -= take;
	}
	return 0;
}


#define DNA_LINE_MIN 64

/// Classify lines and feed them: '>' headers and short lines are text,
/// longer lines are DNA (their LF goes to the following text span). The
/// classes only select the parser; every byte value is coded exactly.
static int
feed_lines(genc *e, const uint8_t *data, size_t len)
{
	int ret = 0;
	size_t p = 0;
	while (ret == 0 && p < len) {
		const uint8_t *nl = memchr(data + p, '\n', len - p);
		const size_t le = nl ? (size_t)(nl - data) : len;
		const size_t next = nl ? le + 1 : len;
		if (data[p] == '>' || le - p < DNA_LINE_MIN) {
			ret = feed(e, SEG_TEXT, data + p, next - p);
		} else {
			ret = feed(e, SEG_DNA, data + p, le - p);
			if (ret == 0 && next > le)
				ret = feed(e, SEG_TEXT, data + le, next - le);
		}
		p = next;
	}
	return ret;
}


/// Raw stream: bytes without tar framing (gxz_archive.add_raw).
static int
genc_add_raw(gxz_archive *a, const uint8_t *data, size_t len)
{
	genc *e = (genc *)a;
	const double t0 = now_sec();
	const int ret = feed_lines(e, data, len);
	e->st.t_feed += now_sec() - t0;
	return ret;
}


static int
genc_add(gxz_archive *a, const char *name, const uint8_t *data, size_t len)
{
	genc *e = (genc *)a;
	const double t0 = now_sec();

	++e->wave_members;
	uint8_t *hdr = xmalloc(2048 + 2 * strlen(name));
	const size_t hlen = gxz_tar_header(hdr, name, len);
	int ret = feed(e, SEG_TEXT, hdr, hlen);
	free(hdr);

	if (ret == 0)
		ret = feed_lines(e, data, len);

	if (ret == 0 && (len & 511) != 0) {
		static const uint8_t zeros[512];
		ret = feed(e, SEG_TEXT, zeros, 512 - (len & 511));
	}
	e->st.t_feed += now_sec() - t0;
	return ret;
}


static uint64_t
genc_emitted(gxz_archive *a, uint64_t limit)
{
	genc *e = (genc *)a;
	lzenc *const z = &e->z0;
	const uint64_t pending = e->fill - e->done;
	if (pending > 0) {
		// Estimate the compressed size of the buffered input from
		// the ratio so far (2 bits per byte before any output) and
		// encode it now if the batch limit may have been reached.
		const uint64_t out = e->emitted + z->olen;
		const uint64_t in = e->done;
		uint64_t est = in > 0 && out < in
				? pending / (in / (out + 1) + 1) : pending / 4;
		// The wave coded last says more about the buffered input
		// than the archive as a whole (a run of novel genomes
		// compresses many times worse than the average): take
		// twice its ratio when that gives more.
		if (e->last_in > 0) {
			const uint64_t recent = 2 * pending * e->last_out
					/ e->last_in;
			if (recent > est)
				est = recent;
		}
		if (est > pending)
			est = pending;
		if (out + est + (64U << 10) >= limit) {
			if (run_wave(e) != 0 || lag_drain(e) != 0)
				gxz_die("write error");
		}
	}
	return e->emitted + z->olen + (z->chunk_open
			? (size_t)(z->rc.out - z->cbuf) : 0);
}


static int
genc_finish(gxz_archive *a)
{
	genc *e = (genc *)a;
	lzenc *const z = &e->z0;
	static const uint8_t zeros[1024];
	int ret = e->raw ? 0 : feed(e, SEG_TEXT, zeros, sizeof(zeros));
	if (ret == 0)
		ret = run_wave(e);
	if (ret == 0)
		ret = lag_drain(e);

	if (ret == 0) {
		chunk_end(e, z, (size_t)(e->done - e->base));
		out_reserve(e, z, 64);
		z->obuf[z->olen++] = 0x00; // LZMA2 end marker
		++z->csize;

		// Block padding, check, index, stream footer.
		lzma_block blk;
		memset(&blk, 0, sizeof(blk));
		blk.version = 0;
		blk.check = LZMA_CHECK_CRC64;
		blk.filters = e->filters;
		blk.header_size = e->block_header_size;
		blk.compressed_size = z->csize;
		blk.uncompressed_size = e->usize;
		for (size_t pad = (4 - (z->csize & 3)) & 3; pad > 0; --pad)
			z->obuf[z->olen++] = 0;
		for (int i = 0; i < 8; ++i)
			z->obuf[z->olen++] = (uint8_t)(e->crc >> (8 * i));

		lzma_index *idx = lzma_index_init(NULL);
		if (idx == NULL || lzma_index_append(idx, NULL,
				lzma_block_unpadded_size(&blk),
				e->usize) != LZMA_OK)
			gxz_die("cannot build the .xz index");
		const lzma_vli isize = lzma_index_size(idx);
		out_reserve(e, z, (size_t)isize + 64);
		size_t ipos = 0;
		if (lzma_index_buffer_encode(idx, z->obuf + z->olen, &ipos,
				(size_t)isize) != LZMA_OK)
			gxz_die("cannot encode the .xz index");
		z->olen += ipos;
		lzma_index_end(idx, NULL);

		lzma_stream_flags sf;
		memset(&sf, 0, sizeof(sf));
		sf.version = 0;
		sf.check = LZMA_CHECK_CRC64;
		sf.backward_size = isize;
		if (lzma_stream_footer_encode(&sf, z->obuf + z->olen)
				!= LZMA_OK)
			gxz_die("cannot encode the .xz stream footer");
		z->olen += LZMA_STREAM_HEADER_SIZE;
		ret = out_flush(e);
	}

	if (e->verbose) {
		const stats_t *s = &e->st;
		fprintf(stderr,
			"gxz: in=%llu out=%llu lits=%llu matches=%llu reps=%llu "
			"match_bytes=%llu chunks=%llu demoted=%llu\n"
			"gxz: text_in=%llu text_est=%llu lookups=%llu "
			"cands=%llu\n"
			"gxz: time feed(total)=%.2f crc=%.2f index=%.2f "
			"parse=%.2f fine=%.2f arena=%.2f encode=%.2f collect=%.2f s\n",
			(unsigned long long)e->usize,
			(unsigned long long)e->emitted,
			(unsigned long long)s->lits,
			(unsigned long long)s->matches,
			(unsigned long long)s->reps,
			(unsigned long long)s->match_bytes,
			(unsigned long long)s->chunks,
			(unsigned long long)s->demoted,
			(unsigned long long)s->text_bytes,
			(unsigned long long)s->text_out,
			(unsigned long long)s->lookups,
			(unsigned long long)s->cands,
			s->t_feed, s->t_crc, s->t_index, s->t_parse, s->t_fine,
			s->t_arena,
			s->t_encode, s->t_collect);
		fprintf(stderr, "gxz: time waves=%.2f read-ahead job=%.2f "
				"feed outside waves=%.2f s\n", s->t_wave,
				s->t_side, s->t_feed - s->t_wave);
	}

	if (e->verbose > 1) {
		static const char *const lab[8] = { "1", "2-4", "5-16", "17-64",
				"65-256", "257-1k", "1k-8k", ">8k" };
		for (int b = 0; b < 8; ++b)
			fprintf(stderr, "gxz: len %-7s litruns=%llu (%llu B)  "
				"non-rep0 matches=%llu (%llu B)\n", lab[b],
				(unsigned long long)z->st->lit_hist[b][0],
				(unsigned long long)z->st->lit_hist[b][1],
				(unsigned long long)z->st->mat_hist[b][0],
				(unsigned long long)z->st->mat_hist[b][1]);
	}

	for (unsigned w = 0; w < 2; ++w) {
		slice_t *const set = w == 0 ? e->slices : e->lag_slices;
		for (unsigned j = 0; j < e->nslices; ++j) {
			free(set[j].pieces);
			free(set[j].toks);
			free(set[j].ftoks);
			if (set[j].ixp != NULL) {
				for (unsigned t = 0; t < e->pool->nthreads; ++t)
					free(set[j].ixp[t]);
				free(set[j].ixp);
				free(set[j].nixp);
				free(set[j].ixp_cap);
			}
			free(set[j].z.cbuf);
			free(set[j].z.obuf);
			free(set[j].dp);
			free(set[j].dp_edges);
			free(set[j].dk_slot);
			free(set[j].dk_cand);
			free(set[j].dp_hd);
			free(set[j].dp_hl);
			if (set[j].dp != NULL)
				ta_free(&set[j].lta);
		}
		free(set);
	}
	pool_destroy(e->pool);
	free(e->segs);
	free(e->buf);
	free(e->dt_mem);
	free(e->dt_big_mem);
	free(e->dt_prev);
	free(e->head);
	free(e->chain);
	free(e->cs_head);
	free(e->cs_pos);
	free(e->cs_prev);
	ta_free(&e->gta);
	free(z->cbuf);
	free(z->obuf);
	free(e);
	return ret;
}


/// Policies of the data modes: values that differ from the preset defaults
/// set in gxz_genome_open, as (data mode, preset, tuning index, value).
/// This table and the defaults in gxz_genome_open are the only places
/// where encoder parameters are chosen. A data mode without rows here
/// uses the defaults (the Phylo policy); an explicit --tune=IDX:VALUE
/// overrides both. The tuning indices are those of the tune() calls in
/// gxz_genome_open.
static const struct {
	enum gxz_data data;
	enum gxz_mode mode;
	int idx;
	unsigned val;
} mode_policy[] = {
	// BMS superstrings, --fast. A superstring of k-mers has few repeats
	// of k or more bases; its redundancy is in shorter repeats (17...30
	// bases at k = 31: flanks shared by variants) and in diverged copies
	// with a mismatch every few bases (error k-mers of read sets). The
	// sparse index of Phylo --fast (a 16-mer at every 16th position,
	// every 64th in the coarse pass) finds a repeat of L bases with
	// probability about (L - 15) / 16; at every 4th position all
	// repeats of 19 or more bases are found. Diagonals are followed
	// through denser mismatches (accepted from 4 matching bytes on,
	// probing switched after 4), and candidates are compared over the
	// next 32 bytes, not 256. 100 MB prefixes, vs. xz -9, Phylo policy
	// -> this policy: E. coli pangenome k=31 +12.4% -> +4.2% (3.1 ->
	// 4.0 s), human microbiome k=31 +5.3% -> +2.6%, k=15 sets +1.9%
	// unchanged; 150 MB of human RNA-seq k=31: +12.9% with only the
	// denser index at every 8th position, +7.4% with all rows (8.0 ->
	// 9.6 s); the full RNA-seq set was +13.7%, over the cap, before.
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 1, 2 },   // fine grid: every 4th position
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 18, 2 },  // coarse grid: the same
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 3, 4 },   // index candidates per probe
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 10, 4 },  // diagonal accepted from 4 bytes
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 16, 4 },  // switch length
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 17, 32 }, // horizon of the comparison
	// Default and --small: the same locus occurs in several variants
	// far apart, and the nearest occurrence of a seed is often not the
	// one that continues longest. The optimal parse also tries earlier
	// occurrences of the longest seed (E. coli pangenome, k = 31,
	// 100 MB prefix, vs. xz -9: +1.31% with the nearest only, +0.95%,
	// +0.80%, +0.62%, +0.50%, +0.38% with 1, 2, 4, 8, 32 more; Phylo
	// prefixes change by -0.2...+0.1% and take 20-30% longer, so the
	// Phylo policy does not use it).
	{ GXZ_DATA_MS, GXZ_MODE_DEFAULT, 42, 4 },
	{ GXZ_DATA_MS, GXZ_MODE_SMALL, 42, 32 },
	// --small without the tables of the seeds of 5...10 bases: on
	// superstrings with k = 15 (few repeats of any length) they give
	// +2.1% instead of -0.9% vs. xz -9 (short chance matches).
	{ GXZ_DATA_MS, GXZ_MODE_SMALL, 34, 0x10 },
};


/// Tuning value: opts->tune[i] holds value + 1 (0 = not given).
static unsigned
tune(const gxz_opts *o, int i, unsigned def)
{
	if (o->tune[i] > 0)
		return (unsigned)(o->tune[i] - 1);
	for (size_t j = 0; j < sizeof(mode_policy) / sizeof(mode_policy[0]);
			++j)
		if (mode_policy[j].data == o->data
				&& mode_policy[j].mode == o->mode
				&& mode_policy[j].idx == i)
			return mode_policy[j].val;
	return def;
}


gxz_archive *
gxz_genome_open(FILE *out, const gxz_opts *opts)
{
	static bool tables_ready = false;
	if (!tables_ready) {
		price_init();
		simd_init();
		tables_ready = true;
	}

	genc *e = xcalloc(1, sizeof(*e));
	lzenc *const z = &e->z0;
	z->st = &e->st;
	e->base_iface.add = &genc_add;
	e->base_iface.add_raw = &genc_add_raw;
	e->raw = opts->raw;
	e->base_iface.emitted = &genc_emitted;
	e->base_iface.finish = &genc_finish;
	e->out = out;
	e->verbose = opts->verbose;
	e->side_job = opts->side_job;
	e->side_ctx = opts->side_ctx;
	e->side_jobs = opts->side_jobs > 0 ? (size_t)opts->side_jobs : 1;

	// Presets: --small = uniform fine sampling and exhaustive probing;
	// default = adaptive index density; --fast = sparser sampling, fewer
	// candidates, shorter text look-ahead, sparse probing of novel runs.
	const bool fast = opts->mode == GXZ_MODE_FAST;
	const bool small = opts->mode == GXZ_MODE_SMALL;
	e->k = tune(opts, 0, 16);
	// Fine grid: every 4th position; --fast every 16th (every 8th until
	// 5e32a96c: -9% time on divergent sequence for +0.2...+0.8% size).
	e->s_log = tune(opts, 1, fast ? 4 : 2);
	// Coarse grid: every 16th position (default), every 64th for --fast
	// in waves of one slice (every 16th in waves of several slices, see
	// run_wave), none for --small.
	e->c_log = tune(opts, 18, small ? 2 : fast ? 6 : 4);
	if (e->c_log < e->s_log)
		e->c_log = e->s_log;
	// Waves of several slices: coarse grid at most every 32nd position
	// (--fast; every 16th for the other presets and for waves of small
	// genomes, see run_wave).
	e->c_log_mt = tune(opts, 28, fast ? 5 : 4);
	if (e->c_log_mt < e->s_log)
		e->c_log_mt = e->s_log;
	e->wave_c_log = e->c_log;
	e->fine_max = tune(opts, 19, 64);
	// 2^25 buckets (128 MiB): on divergent data the index holds up to
	// 2^24 live entries, and shorter chains outweigh the larger table.
	e->hbits = tune(opts, 2, 25);
	// --small: 64 index candidates per probe and a horizon of 4096
	// bytes for their comparison (mpneumo_01: 959,760 B -> 956,644 B
	// with the candidates, 948,824 B with both and without the text
	// inheritance below; BMM 940,532 B. Settings found by the
	// supervisor's reviewer, GPT Astra 6.3, on 2026-12-15).
	e->max_cands = tune(opts, 3, fast ? 2 : small ? 64 : 8);
	// DNA has no byte alignment (pb=0); lc=4 lets the literal coder see
	// whether the previous base was T (A, C, G share the high nibble).
	e->lc = tune(opts, 4, 4);
	e->lp = tune(opts, 5, 0);
	e->pb = tune(opts, 6, 0);
	// One 4 MiB slice per wave at -T1; with a pool, three 2 MiB slices
	// per thread (see nslices below).
	e->slice_size = (size_t)tune(opts, 7, opts->pool_threads > 1 ? 2 : 4)
			<< 20;
	e->min_match = tune(opts, 8, e->k);
	e->diag_limit = tune(opts, 9, 24);
	e->diag_accept = tune(opts, 10, 8);
	e->diag_pen = tune(opts, 15, 6);
	e->demote_max = tune(opts, 11, 24);
	e->switch_len = tune(opts, 16, 64);
	e->horizon = tune(opts, 17, small ? 4096 : 256);
	e->accel_after = tune(opts, 20, fast ? 64 : small ? 0 : 1024);
	if (e->accel_after == 0)
		e->accel_after = SIZE_MAX / 16;
	// --fast: a diagonal that covers fewer than 32 bytes is taken as a
	// chance hit inside a novel run and leaves the probe step sparse.
	e->accel_keep = tune(opts, 31, fast ? 32 : 0);
	e->sw_backoff = tune(opts, 21, fast ? 4 : small ? 0 : 2);
	// A re-probe check covers one fine step; --fast half of one.
	e->sw_probes = tune(opts, 22, fast ? 8 : 1U << e->s_log);
	// After a long copy a re-probe check covers one coarse step (at most
	// 32 positions in waves of several slices, whose step is 16).
	e->sw_probes_coarse = tune(opts, 23, 1U << e->c_log);
	e->sw_probes_coarse_mt = e->sw_probes_coarse < 32
			? e->sw_probes_coarse : 32;
	if (e->sw_probes_coarse_mt < (1U << e->c_log_mt)
			&& (1U << e->c_log_mt) <= e->sw_probes_coarse)
		e->sw_probes_coarse_mt = 1U << e->c_log_mt;
	e->par_min = (size_t)tune(opts, 24, 96) << 10;
	e->par_index = tune(opts, 25, 1) != 0;
	e->fine_pre_pct = tune(opts, 29, 50);
	e->incr_ok = tune(opts, 30, 1) != 0;
	// --fast: text of earlier waves is searched only where the text of
	// the current slice offers no match at all (nearer sources code
	// more cheaply; -0.2...-0.7% size at equal time).
	e->text_gta_skip = tune(opts, 26, fast ? 3 : 1U << 20);
	if (e->sw_probes < 1 || e->sw_probes > SW_PROBES_MAX
			|| e->sw_probes_coarse < 1
			|| e->sw_probes_coarse > SW_PROBES_MAX)
		gxz_die("invalid tuning parameters");
	// --fast: matches of 13 or more bytes are taken at full length (the
	// size has a cliff below 12) and one chain entry per arena is tried;
	// the other presets parse every match shorter than 32 bytes in full
	// with two chain entries (deeper walks give larger output: far
	// candidates displace near ones).
	// Default and --small: optimal parse of all DNA outside long copies
	// with nearest-occurrence tables (see dt_gather and dp_block), at
	// -T1 (waves of one slice). --fast keeps the Stage 1 parser.
	e->dna_dp = tune(opts, 32, fast ? 0 : 1) != 0;
	if (opts->pool_threads > 1) {
		// The optimal parse follows the coder in stream order and is
		// not available to waves of several slices yet.
		// Said once per run, also without -v: the size targets of
		// these presets hold at -T1 only.
		static bool warned = false;
		if (e->dna_dp && !warned) {
			fprintf(stderr, "gxz: warning: with -T<N>, N > 1, the "
				"default and --small presets use the wave parser of "
				"--fast: the archive is larger than at -T1 and "
				"outside the preset's size target\n");
			warned = true;
		}
		e->dna_dp = false;
	}
	// Longest seed: 13 bases (table of 4^13 entries, 256 MiB). With 12
	// (64 MiB) the full dustbin_01 was +1.03% above B9 at 00cb47f2; on
	// its mid-collection prefix 13 gives +0.18% against +0.46%.
	e->dt_kmax = tune(opts, 33, 13);
	// Seed lengths with a table of their own, as a bit mask (bit k);
	// kmax - 2, kmax - 1 and kmax share the big table.
	// Default: 4 only (with kmax = 13: seeds of 4, 11, 12 and 13
	// bases); --small: 4...10. The tables of 5...9 change the size by
	// -0.1...+0.1% on the development prefixes and cost a third of the
	// parse time.
	const unsigned ksmask = tune(opts, 34, small ? 0x7F0 : 0x10);
	e->dt_nsm = 0;
	for (unsigned k = 3; k + 3 <= e->dt_kmax && k < 16; ++k)
		if (ksmask & (1U << k))
			e->dt_ks[e->dt_nsm++] = k;
	e->dt_nk = e->dt_nsm + 3;
	e->dt_kmin = e->dt_nsm > 0 ? e->dt_ks[0] : e->dt_kmax - 2;
	// Shortest region that is parsed optimally; matches of the DNA
	// parser from dna_anchor bytes on are kept as they are (0: only
	// literal runs are parsed).
	e->dna_dp_min = tune(opts, 35, 1);
	e->dna_nice = tune(opts, 36, 64);
	e->dk_ins = tune(opts, 37, 1);
	e->dna_anchor = tune(opts, 38, 32);
	e->dna_lr = tune(opts, 39, 1) != 0;
	e->text_live = tune(opts, 40, 1) != 0;
	// Occurrences of the longest seed tried beyond the nearest one
	// (chain of earlier occurrences, 256 MiB): 0 = none.
	e->dt_chain = e->dna_dp ? tune(opts, 42, 0) : 0;
	// Text (default preset): the longest match of the previous
	// position, one byte shorter, is taken over when it has at least
	// 16 bytes left, and the chains are not searched there (spneumo
	// prefix: 5.7 s -> 4.8 s and +0.23% -> +0.15%; with a search to an
	// eighth of the depths +0.27%; threshold 12: +0.37%, 24: +0.16%).
	// (--small searches every position: 955,956 B instead of 959,760 B
	// on mpneumo_01.)
	e->text_inherit = tune(opts, 46, fast || small ? 0 : 16);
	e->text_inh_div = tune(opts, 47, 0);
	if (e->dt_kmax < 6 || e->dt_kmax > DT_KMAX_MAX
			|| e->dt_nk > DT_NK_MAX
			|| e->dna_dp_min < 1 || e->dna_nice < 8)
		gxz_die("invalid tuning parameters");
	e->text_nice = tune(opts, 13, fast ? 13 : 64);
	e->text_depth = tune(opts, 14, fast ? 1 : 8);
	// 6-byte chain: 128 entries (spneumo prefix: +0.91% without it,
	// +0.10% with 32, -0.02% with 128, -0.30% with 512; 3-byte chain
	// alone at depth 128: +0.19% at twice the text time).
	e->text_depth2 = tune(opts, 41, fast ? 0 : small ? 512 : 128);
	if (e->text_nice < 4)
		e->text_nice = 4;
	if (e->k < 8 || e->k > 16 || e->s_log > 6 || e->hbits < 16
			|| e->hbits > 28 || e->lc + e->lp > 4 || e->pb > 4
			|| e->max_cands < 1 || e->diag_accept < 2
			|| e->slice_size < (1U << 16))
		gxz_die("invalid tuning parameters");
	// History kept in the window. Up to 64 MiB back every index works;
	// beyond that only the nearest-occurrence seed tables do (their
	// entries are absolute positions, and every candidate is compared
	// byte by byte before use), i.e. the optimal parse of --small.
	// --small: up to the 1500 MiB of the BMM reference, less when the
	// input is known to be shorter (size_hint) or when the host is
	// small: window (1.25 x history) and tables together stay under a
	// third of the physical memory. tune 43 = history in MiB.
	{
		uint64_t h = GXZ_DICT_SIZE;
		if (small && e->dna_dp) {
			h = (uint64_t)1500 << 20;
			const long pages = sysconf(_SC_PHYS_PAGES);
			const long psize = sysconf(_SC_PAGESIZE);
			if (pages > 0 && psize > 0) {
				const uint64_t ram = (uint64_t)pages * (uint64_t)psize;
				const uint64_t fixed = (uint64_t)1400 << 20;
				const uint64_t room = ram / 3 > fixed
						? (ram / 3 - fixed) / 5 * 4 : 0;
				if (h > room)
					h = room;
			}
			if (opts->size_hint > 0 && h > opts->size_hint)
				h = opts->size_hint;
		}
		const unsigned mib = tune(opts, 43, 0);
		if (mib != 0)
			h = (uint64_t)mib << 20;
		if (h < GXZ_DICT_SIZE)
			h = GXZ_DICT_SIZE;
		if (h > ((uint64_t)1500 << 20) || (!e->dna_dp
				&& h != GXZ_DICT_SIZE))
			gxz_die("invalid tuning parameters");
		e->hist = (size_t)h;
	}
	e->ring_bits = 27 - e->s_log;
	// One slice per pool thread: with a read-ahead loader (-T4 and above)
	// the pool has threads - 1 members, and a wave of `threads` slices
	// would leave one of them a second slice to parse while the others
	// wait.
	e->nslices = (unsigned)(opts->pool_threads > 0 ? opts->pool_threads
			: opts->threads);
	// Three slices per pool thread: smaller parse jobs pack better
	// around the single range-coding and read-ahead jobs of a wave
	// (-T4, 12 x 2 MiB instead of 4 x 4 MiB: -2...-13% wall time).
	if (e->nslices > 1)
		e->nslices *= tune(opts, 12, 3);
	if (e->slice_size * e->nslices > (GXZ_DICT_SIZE / 2))
		e->slice_size = (GXZ_DICT_SIZE / 2) / e->nslices;
	e->pb_mask = (1U << e->pb) - 1;
	e->lp_mask = (1U << e->lp) - 1;

	// Window: one dictionary of history, slide space and one wave. A
	// slide is a 64 MiB memmove. --fast and waves of several slices
	// slide once per 128 MiB of input (a slide per 32 MiB would cost
	// --fast several percent). The presets with the optimal parse hold
	// two more 256 MiB tables and stay under the 1 GB limit with 32 MiB
	// of slide space; their archives do not depend on it.
	e->slide = e->dna_dp ? (size_t)32 << 20 : (size_t)GXZ_DICT_SIZE * 2;
	if (tune(opts, 44, 0) != 0)
		e->slide = (size_t)tune(opts, 44, 0) << 20; // tune 44 = MiB
	if (e->slide < e->hist / 4)
		e->slide = e->hist / 4; // a slide moves the whole history
	e->cap = e->hist + e->slide + e->slice_size * e->nslices;
	e->buf = xmalloc(e->cap + 64);
	e->slices = xcalloc(e->nslices, sizeof(slice_t));
	e->lag_slices = xcalloc(e->nslices, sizeof(slice_t));
	if (opts->pool_threads > 1)
		e->pool = pool_create((unsigned)opts->pool_threads);
	e->live = e->dna_dp;
	if (e->dna_dp) {
		size_t tot = 1;
		for (unsigned j = 0; j < e->dt_nsm; ++j)
			tot += (size_t)1 << (2 * e->dt_ks[j]);
		e->dt_mem = xcalloc(tot, sizeof(uint32_t));
		tot = 0;
		for (unsigned j = 0; j < e->dt_nsm; ++j) {
			e->dt[e->dt_ks[j]] = e->dt_mem + tot;
			tot += (size_t)1 << (2 * e->dt_ks[j]);
		}
		const size_t bn = (size_t)4 << (2 * e->dt_kmax);
		e->dt_big_mem = xcalloc(bn + 64, 1);
		e->dt_big = (uint32_t *)(void *)((uint8_t *)e->dt_big_mem
				+ (64 - ((uintptr_t)e->dt_big_mem & 63)) % 64);
		if (e->dt_chain > 0) {
			// The chain reaches back over one ring of positions:
			// 64 MiB, or the whole history where that is longer
			// (E. coli pangenome k=31, 673 MB, --small: BMM + 1.75%
			// with a ring of 256 MiB, + 0.69% with the whole
			// history). It costs 4 bytes per position: at most a
			// quarter of the physical memory (tune 45: at most that
			// many MiB of positions).
			e->dt_ring = GXZ_DICT_SIZE;
			if (e->hist > GXZ_DICT_SIZE) {
				size_t r = e->hist;
				size_t lim = (size_t)1500 << 20;
				const long pages = sysconf(_SC_PHYS_PAGES);
				const long psize = sysconf(_SC_PAGESIZE);
				if (pages > 0 && psize > 0) {
					const uint64_t q = (uint64_t)pages
							* (uint64_t)psize / 16;
					if (lim > q)
						lim = (size_t)q;
				}
				if (opts->tune[45] > 0)
					lim = (size_t)tune(opts, 45, 0) << 20;
				if (r > lim)
					r = lim;
				if (r > GXZ_DICT_SIZE)
					e->dt_ring = (uint32_t)r;
			}
			e->dt_prev = xcalloc((size_t)e->dt_ring, sizeof(uint32_t));
		}
	}
	e->head = xcalloc((size_t)1 << e->hbits, sizeof(uint32_t));
	e->chain = xcalloc((size_t)1 << e->ring_bits, sizeof(uint32_t));
	e->cs_head = xcalloc((size_t)1 << CS_HBITS, sizeof(uint32_t));

	ta_init(&e->gta, 1U << 22, 16, e->text_depth2 != 0);
	e->cur_nslices = 1;
	{
		prob_t *pr = (prob_t *)&e->snap;
		for (size_t i = 0; i < sizeof(e->snap) / sizeof(prob_t); ++i)
			pr[i] = PROB_INIT;
	}
	e->pb_mask = (1U << e->pb) - 1;
	price_tables(e);

	z->cbuf = xmalloc(LZMA2_CMAX + 1024);
	z->ocap = 1U << 20;
	z->obuf = xmalloc(z->ocap);
	z->first_chunk = true;
	z->need_state_reset = true;

	// .xz Stream Header and Block Header
	lzma_stream_flags sf;
	memset(&sf, 0, sizeof(sf));
	sf.version = 0;
	sf.check = LZMA_CHECK_CRC64;
	if (lzma_stream_header_encode(&sf, z->obuf) != LZMA_OK)
		gxz_die("cannot encode the .xz stream header");
	z->olen = LZMA_STREAM_HEADER_SIZE;

	if (lzma_lzma_preset(&e->opt_lzma, 9))
		gxz_die("cannot initialize LZMA2 options");
	// (liblzma rounds this up to the next size LZMA2 can declare.)
	e->opt_lzma.dict_size = (uint32_t)e->hist;
	e->opt_lzma.lc = e->lc;
	e->opt_lzma.lp = e->lp;
	e->opt_lzma.pb = e->pb;
	e->filters[0].id = LZMA_FILTER_LZMA2;
	e->filters[0].options = &e->opt_lzma;
	e->filters[1].id = LZMA_VLI_UNKNOWN;
	e->filters[1].options = NULL;

	lzma_block blk;
	memset(&blk, 0, sizeof(blk));
	blk.version = 0;
	blk.check = LZMA_CHECK_CRC64;
	blk.filters = e->filters;
	blk.compressed_size = LZMA_VLI_UNKNOWN;
	blk.uncompressed_size = LZMA_VLI_UNKNOWN;
	if (lzma_block_header_size(&blk) != LZMA_OK
			|| lzma_block_header_encode(&blk, z->obuf + z->olen)
				!= LZMA_OK)
		gxz_die("cannot encode the .xz block header");
	e->block_header_size = blk.header_size;
	z->olen += blk.header_size;

	return &e->base_iface;
}
