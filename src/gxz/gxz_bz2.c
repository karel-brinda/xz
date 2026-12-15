// SPDX-License-Identifier: 0BSD
//
// gxz - bzip2 members of a BMS archive, written by the unmodified libbz2
// encoder at block size 9: the stream of `bzip2 -9` (= `bzip2 --best`),
// byte for byte.
//
// With one thread the file goes through one libbz2 stream. With several
// threads the same bytes are produced block by block: a bzip2 stream is a
// sequence of independently coded blocks (bit-aligned, each with its
// CRC) followed by a combined CRC, and libbz2 cuts the blocks by a simple
// rule on the output of its first run-length stage. That rule is followed
// here on the input (bz_scan) to find the input range of every block;
// each range is then compressed as a stream of its own by libbz2 in a
// worker thread, and the block of each such stream is spliced, bit by
// bit, into one stream with the combined CRC. Nothing of libbz2 is
// modified or copied; only its block-cutting rule (bzlib.c:
// ADD_CHAR_TO_BLOCK, add_pair_to_block, copy_input_until_stop) is
// re-stated. Every spliced block is checked to be the only block of its
// stream; if that ever fails, the member is written by the one-stream
// path instead.

#include "gxz.h"

#ifdef GXZ_HAVE_BZIP2

#include <bzlib.h>
#include <errno.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define BZ_IO_CHUNK ((size_t)1 << 22)
#define BZ_NBLOCK_MAX (100000U * 9 - 19) // libbz2: nblockMAX at block size 9
#define BZ_MAX_THREADS 64
// Input held for one round of blocks: a round is cut short when more is
// buffered (one block of a constant input covers 46 MB).
#define BZ_ROUND_BYTES ((size_t)256 << 20)


/// One libbz2 stream for the whole file (what the bzip2 program does).
static uint64_t
bz2_serial(FILE *in, const char *in_path, FILE *out)
{
	bz_stream bz;
	memset(&bz, 0, sizeof(bz));
	if (BZ2_bzCompressInit(&bz, 9, 0, 0) != BZ_OK)
		gxz_die("cannot initialize the bzip2 encoder");
	char *ibuf = malloc(BZ_IO_CHUNK);
	char *obuf = malloc(BZ_IO_CHUNK);
	if (ibuf == NULL || obuf == NULL)
		gxz_die("out of memory");
	uint64_t total = 0;
	int action = BZ_RUN;
	for (;;) {
		if (action == BZ_RUN && bz.avail_in == 0) {
			const size_t r = fread(ibuf, 1, BZ_IO_CHUNK, in);
			if (r == 0) {
				if (ferror(in))
					gxz_die("%s: read error", in_path);
				action = BZ_FINISH;
			}
			total += r;
			bz.next_in = ibuf;
			bz.avail_in = (unsigned)r;
		}
		bz.next_out = obuf;
		bz.avail_out = (unsigned)BZ_IO_CHUNK;
		const int rc = BZ2_bzCompress(&bz, action);
		const size_t have = BZ_IO_CHUNK - bz.avail_out;
		if (have > 0 && fwrite(obuf, 1, have, out) != have)
			gxz_die("write error: %s", strerror(errno));
		if (rc == BZ_STREAM_END)
			break;
		if (rc != BZ_RUN_OK && rc != BZ_FINISH_OK)
			gxz_die("bzip2 encoder error %d", rc);
	}
	BZ2_bzCompressEnd(&bz);
	free(ibuf);
	free(obuf);
	return total;
}


////////////////////////////////////////////////////////////////////////
// Bits
////////////////////////////////////////////////////////////////////////

typedef struct {
	uint8_t *buf;
	size_t len, cap;
	uint64_t acc; // pending bits, in the low nacc bits
	unsigned nacc;
} bitw;


static void
bw_put(bitw *w, uint32_t value, unsigned nbits)
{
	w->acc = (w->acc << nbits) | (value & (nbits == 32 ? UINT32_MAX
			: (UINT32_C(1) << nbits) - 1));
	w->nacc += nbits;
	if (w->len + 8 > w->cap) {
		w->cap = w->cap * 2 + (1U << 20);
		w->buf = realloc(w->buf, w->cap);
		if (w->buf == NULL)
			gxz_die("out of memory");
	}
	while (w->nacc >= 8) {
		w->nacc -= 8;
		w->buf[w->len++] = (uint8_t)(w->acc >> w->nacc);
	}
}


/// The nbits (<= 32) bits of src from bit position pos (first bit of a
/// byte is its most significant one).
static uint32_t
get_bits(const uint8_t *src, uint64_t pos, unsigned nbits)
{
	uint64_t v = 0;
	const size_t b = (size_t)(pos >> 3);
	for (unsigned i = 0; i < 5; ++i)
		v = (v << 8) | src[b + i]; // callers keep 5 bytes readable
	return (uint32_t)((v >> (40 - (pos & 7) - nbits))
			& (nbits == 32 ? UINT32_MAX : (UINT32_C(1) << nbits) - 1));
}


/// Append the bits [from, to) of src.
static void
bw_copy(bitw *w, const uint8_t *src, uint64_t from, uint64_t to)
{
	while (to - from >= 32) {
		bw_put(w, get_bits(src, from, 32), 32);
		from += 32;
	}
	if (to > from)
		bw_put(w, get_bits(src, from, (unsigned)(to - from)),
				(unsigned)(to - from));
}


////////////////////////////////////////////////////////////////////////
// Blocks
////////////////////////////////////////////////////////////////////////

/// State of libbz2's first run-length stage, as far as it decides where
/// a block is full: the current run and the number of bytes in the block.
typedef struct {
	uint32_t ch; // 256: no byte seen yet
	uint32_t len;
	uint32_t nblock;
} bz_scan;

typedef struct {
	const uint8_t *in;
	size_t n;
	uint8_t *out;
	unsigned outlen;
	int rc;
} bz_job;


static void *
bz_worker(void *vp)
{
	bz_job *j = vp;
	// Room for the stream of an incompressible block, and for get_bits.
	unsigned cap = (unsigned)(j->n + j->n / 100 + 600 + 8);
	j->out = malloc(cap);
	if (j->out == NULL) {
		j->rc = BZ_MEM_ERROR;
		return NULL;
	}
	memset(j->out + cap - 8, 0, 8);
	j->outlen = cap - 8;
	j->rc = BZ2_bzBuffToBuffCompress((char *)j->out, &j->outlen,
			(char *)(uintptr_t)j->in, (unsigned)j->n, 9, 0, 0);
	return NULL;
}


/// Splice the single block of the stream in j into w and fold its CRC
/// into *combined. Returns false if the stream is not "header, one block,
/// end mark, CRC of that block".
static bool
bz_splice(bitw *w, const bz_job *j, uint32_t *combined)
{
	const uint8_t *s = j->out;
	const uint64_t bits = (uint64_t)j->outlen * 8;
	if (j->outlen < 4 + 10 + 10 || memcmp(s, "BZh9", 4) != 0
			|| get_bits(s, 32, 24) != 0x314159
			|| get_bits(s, 56, 24) != 0x265359)
		return false;
	const uint32_t crc = get_bits(s, 80, 32);
	uint64_t end = 0;
	unsigned found = 0;
	for (unsigned pad = 0; pad < 8; ++pad) {
		const uint64_t pos = bits - pad - 80;
		if (get_bits(s, pos, 24) == 0x177245
				&& get_bits(s, pos + 24, 24) == 0x385090
				&& get_bits(s, pos + 48, 32) == crc
				&& (pad == 0 || get_bits(s, bits - pad, pad) == 0)) {
			end = pos;
			++found;
		}
	}
	if (found != 1)
		return false;
	bw_copy(w, s, 32, end);
	*combined = ((*combined << 1) | (*combined >> 31)) ^ crc;
	return true;
}


/// Write the complete bytes collected so far; the pending bits stay.
static void
bw_flush(bitw *w, FILE *out)
{
	if (w->len > 0 && fwrite(w->buf, 1, w->len, out) != w->len)
		gxz_die("write error: %s", strerror(errno));
	w->len = 0;
}


/// The stream of bz2_serial, block by block on up to nthreads threads.
/// Returns false (with the output cut back to where the member started
/// and the input rewound) if a consistency check failed.
static bool
bz2_parallel(FILE *in, const char *in_path, FILE *out, unsigned nthreads,
		uint64_t *total_out, uint64_t *blocks_out)
{
	const off_t start = ftello(out);
	if (start < 0)
		return false; // not seekable: one stream
	bitw w;
	memset(&w, 0, sizeof(w));
	uint64_t blocks = 0;
	bw_put(&w, 0x425A6839, 32); // "BZh9"
	uint32_t combined = 0;
	uint8_t *buf = NULL;
	size_t cap = 0, fill = 0, scan = 0;
	bz_scan st = { 256, 0, 0 };
	size_t bounds[BZ_MAX_THREADS + 2];
	unsigned nb = 0;
	bounds[0] = 0;
	bool eof = false, ok = true;
	uint64_t total = 0;

	for (;;) {
		// Find the ends of the next blocks (bz_scan: what libbz2
		// does with every input byte while it runs).
		while (nb < nthreads && !(nb > 0 && fill > BZ_ROUND_BYTES)) {
			if (scan == fill) {
				if (eof)
					break;
				if (fill + BZ_IO_CHUNK > cap) {
					cap = cap + cap / 2 + 2 * BZ_IO_CHUNK;
					buf = realloc(buf, cap);
					if (buf == NULL)
						gxz_die("out of memory");
				}
				const size_t r = fread(buf + fill, 1, BZ_IO_CHUNK, in);
				if (r == 0) {
					if (ferror(in))
						gxz_die("%s: read error", in_path);
					eof = true;
					continue;
				}
				fill += r;
				total += r;
			}
			while (scan < fill) {
				if (st.nblock >= BZ_NBLOCK_MAX) {
					// Block full: the pending run opens the next.
					bounds[++nb] = scan - st.len;
					st.nblock = 0;
					if (nb == nthreads)
						break;
				}
				const uint32_t c = buf[scan];
				if (c != st.ch && st.len == 1) {
					++st.nblock;
					st.ch = c;
				} else if (c != st.ch || st.len == 255) {
					if (st.ch < 256)
						st.nblock += st.len < 4 ? st.len : 5;
					st.ch = c;
					st.len = 1;
				} else {
					++st.len;
				}
				++scan;
			}
		}
		bool final = false;
		unsigned nr = nb;
		if (nb < nthreads && eof && scan == fill) { // end of the input
			final = true;
			if (st.nblock >= BZ_NBLOCK_MAX) {
				// Full at the last byte: libbz2 closes the block
				// before the caller finishes the stream.
				bounds[++nb] = scan - st.len;
				st.nblock = 0;
				nr = nb;
			}
			if (nb == nthreads) {
				// (the rest goes into the next round, so that no
				// round has more jobs than threads)
				final = false;
			} else if (fill > bounds[nb]) {
				bounds[nb + 1] = fill;
				nr = nb + 1;
			}
		}

		bz_job jobs[BZ_MAX_THREADS + 1];
		pthread_t th[BZ_MAX_THREADS + 1];
		for (unsigned i = 0; i < nr; ++i) {
			jobs[i].in = buf + bounds[i];
			jobs[i].n = bounds[i + 1] - bounds[i];
			jobs[i].out = NULL;
			jobs[i].rc = BZ_OK;
		}
		for (unsigned i = 1; i < nr; ++i)
			if (pthread_create(&th[i], NULL, &bz_worker, &jobs[i]) != 0)
				gxz_die("cannot create a thread");
		if (nr > 0)
			bz_worker(&jobs[0]);
		for (unsigned i = 1; i < nr; ++i)
			pthread_join(th[i], NULL);
		for (unsigned i = 0; i < nr; ++i) {
			if (jobs[i].rc == BZ_MEM_ERROR)
				gxz_die("out of memory");
			if (ok && (jobs[i].rc != BZ_OK
					|| !bz_splice(&w, &jobs[i], &combined)))
				ok = false;
			free(jobs[i].out);
		}
		if (ok && getenv("GXZ_TEST_BZ2_FALLBACK") != NULL && blocks > 0)
			ok = false; // test hook: exercise the fallback
		blocks += nr;
		if (!ok || final)
			break;
		bw_flush(&w, out);
		// Keep the bytes after the last finished block.
		const size_t done = bounds[nr];
		memmove(buf, buf + done, fill - done);
		fill -= done;
		scan -= done;
		bounds[0] = 0;
		nb = 0;
	}
	free(buf);
	if (ok) {
		bw_put(&w, 0x177245, 24); // end of stream
		bw_put(&w, 0x385090, 24);
		bw_put(&w, combined, 32);
		if (w.nacc > 0)
			bw_put(&w, 0, 8 - w.nacc);
		bw_flush(&w, out);
		*total_out = total;
		*blocks_out = blocks;
	} else {
		// Cut the member back to its start and read the input again.
		if (fflush(out) != 0 || fseeko(out, start, SEEK_SET) != 0
				|| ftruncate(fileno(out), start) != 0
				|| fseeko(in, 0, SEEK_SET) != 0)
			gxz_die("%s: cannot restart the bzip2 member: %s",
					in_path, strerror(errno));
	}
	free(w.buf);
	return ok;
}


uint64_t
gxz_bz2_stream(FILE *in, const char *in_path, FILE *out, int threads,
		uint64_t *blocks)
{
	if (threads > BZ_MAX_THREADS)
		threads = BZ_MAX_THREADS;
	uint64_t total;
	*blocks = 0;
	if (threads > 1 && bz2_parallel(in, in_path, out, (unsigned)threads,
			&total, blocks))
		return total;
	return bz2_serial(in, in_path, out);
}

#endif // GXZ_HAVE_BZIP2
