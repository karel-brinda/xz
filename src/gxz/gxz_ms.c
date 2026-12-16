// SPDX-License-Identifier: 0BSD
//
// gxz - MS data mode: input adapter and codec routing for the components
// of a BMS (BiGreedy Masked Superstring) archive.
//
// The components are the plain-text files written by `kmercamel bms`
// (KmerCamel, MIT; src/bms.h) or by `kmercamel ms2mssep`:
//
//   superstring  one DNA line, stored uppercase     -> .xz  (gxz)
//   mask         one line over 01                   -> .bz2 (libbz2)
//   joins        optional: one line over 01         -> .bz2 (libbz2)
//   abundances   optional: one number per line      -> .bz2 (libbz2)
//
// i.e. the streams of `xz -9 -T1 x.superstr` and `bzip2 --best x.mask
// x.joins x.abundances` of the KmerCamel documentation, with the
// superstring coded by the gxz encoder instead of stock xz. They are
// packed, in this order, into one ustar archive whose members are named
// after the input files (x.superstr.xz, x.mask.bz2, ...). Every member is
// a complete standard stream: `tar -xf`, then stock `xz -d` and
// `bzip2 -d` recover the uppercase sequence and the other files exactly.
//
// Split case-encoded input before calling gxz. The 0/1 mask records
// membership. Only the superstring is uppercased, preserving all positions
// and symbols. The other components are coded byte for byte. Three
// consistency checks are made before any output is written: mask and
// joins are one line of digits 0 and 1 each; they have one digit per
// position of the superstring (final line feeds are optional and not
// counted); and, when abundances are given, there are as many of them as
// the mask and the joins encode unitigs.

#include "gxz.h"

#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/time.h>


#define MS_IO_CHUNK ((size_t)1 << 22)


static double
ms_now(void)
{
	struct timeval tv;
	gettimeofday(&tv, NULL);
	return (double)tv.tv_sec + (double)tv.tv_usec * 1e-6;
}


/// Stream a file into an archive instance as a raw .xz Stream.
static uint64_t
ms_xz_stream(FILE *in, const char *in_path, FILE *out, const gxz_opts *opts,
		bool superstring)
{
	gxz_opts o = *opts;
	o.raw = true;
	o.dir = NULL;
	o.batch_bytes = 0;
	o.side_job = NULL;
	o.side_ctx = NULL;
	o.pool_threads = o.threads;
	{
		struct stat st;
		if (fstat(fileno(in), &st) == 0 && S_ISREG(st.st_mode))
			o.size_hint = (uint64_t)st.st_size;
	}
	gxz_archive *ar = gxz_archive_open(out, &o);
	if (ar == NULL)
		gxz_die("cannot initialize encoder");
	uint8_t *buf = malloc(MS_IO_CHUNK);
	if (buf == NULL)
		gxz_die("out of memory");
	uint64_t total = 0;
	for (;;) {
		const size_t r = fread(buf, 1, MS_IO_CHUNK, in);
		if (r == 0)
			break;
		total += r;
		if (superstring)
			gxz_copy_upper(buf, buf, r);
		if (ar->add_raw(ar, buf, r) != 0)
			gxz_die("write error");
	}
	if (ferror(in))
		gxz_die("%s: read error", in_path);
	free(buf);
	if (ar->finish(ar) != 0)
		gxz_die("write error");
	return total;
}




int
gxz_raw_main(const gxz_opts *opts, const char *in_path, const char *out_path)
{
	FILE *in = strcmp(in_path, "-") == 0 ? stdin : fopen(in_path, "rb");
	if (in == NULL)
		gxz_die("%s: %s", in_path, strerror(errno));
	gxz_input_register(in_path);
	FILE *out = gxz_out_open(out_path);
	ms_xz_stream(in, in_path, out, opts, false);
	if (in != stdin)
		fclose(in);
	gxz_out_close(out);
	return 0;
}


/// Checks that a mask or a join vector is one line over the digits 0 and
/// 1, with or without a final line feed, and counts its digits (the
/// positions of the superstring that it describes). Returns false on any
/// other byte. The bytes themselves are stored as they are.
static bool
ms_check_bits(FILE *f, const char *path, uint64_t *positions)
{
	uint8_t *b = malloc(MS_IO_CHUNK);
	if (b == NULL)
		gxz_die("out of memory");
	uint64_t total = 0;
	unsigned bad = 0;
	int last = -1; // the last byte read so far: it may be the line feed
	for (;;) {
		const size_t r = fread(b, 1, MS_IO_CHUNK, f);
		if (r == 0)
			break;
		if (last >= 0)
			bad |= (unsigned)last ^ '0';
		uint8_t acc = 0;
		for (size_t i = 0; i + 1 < r; ++i)
			acc |= b[i] ^ '0';
		bad |= acc;
		last = b[r - 1];
		total += r;
		if (bad > 1)
			break;
	}
	free(b);
	if (ferror(f))
		gxz_die("%s: read error", path);
	rewind(f);
	if (bad > 1)
		return false;
	if (last == '\n')
		--total;
	else if (last >= 0 && ((unsigned)last ^ '0') > 1)
		return false;
	*positions = total;
	return true;
}


/// Number of positions of the superstring: its bytes without the final
/// line feed, if there is one. The content is not interpreted.
static uint64_t
ms_superstr_positions(FILE *f, const char *path, uint64_t size)
{
	if (size == 0)
		return 0;
	if (fseeko(f, -1, SEEK_END) != 0)
		gxz_die("%s: %s", path, strerror(errno));
	const int c = fgetc(f);
	if (c == EOF)
		gxz_die("%s: read error", path);
	rewind(f);
	return size - (c == '\n');
}


/// Number of unitigs encoded by the first `positions` digits of a mask
/// and a join vector, both checked by ms_check_bits() (the rule of the
/// decoder, `kmercamel bms2unitigs`: BMSToUnitigs in src/bms.h): a unitig
/// starts at every one of the mask that is the first of its run or has a
/// one in the joins. Without joins it is the number of runs of ones.
static uint64_t
ms_count_unitigs(FILE *mask, FILE *joins, uint64_t positions)
{
	uint8_t *mb = malloc(MS_IO_CHUNK);
	uint8_t *jb = malloc(MS_IO_CHUNK);
	if (mb == NULL || jb == NULL)
		gxz_die("out of memory");
	uint64_t n = 0;
	unsigned prev = 0;
	while (positions > 0) {
		const size_t want = positions < MS_IO_CHUNK
				? (size_t)positions : MS_IO_CHUNK;
		if (fread(mb, 1, want, mask) != want || (joins != NULL
				&& fread(jb, 1, want, joins) != want))
			gxz_die("read error while counting the unitigs");
		for (size_t i = 0; i < want; ++i) {
			const unsigned one = mb[i] & 1;
			const unsigned j = joins != NULL ? jb[i] & 1 : 0;
			n += one & ((prev ^ 1) | j);
			prev = one;
		}
		positions -= want;
	}
	free(mb);
	free(jb);
	rewind(mask);
	if (joins != NULL)
		rewind(joins);
	return n;
}


/// Number of abundances: integers separated by white space, each with an
/// optional minus sign and 1 to 18 digits, as `kmercamel bms2unitigs`
/// reads them (IntegerReader in src/bms.h). Returns false if anything else
/// is in the file.
static bool
ms_count_integers(FILE *f, const char *path, uint64_t *count)
{
	uint8_t *b = malloc(MS_IO_CHUNK);
	if (b == NULL)
		gxz_die("out of memory");
	uint64_t n = 0;
	int digits = -1; // -1: between numbers; 0: after a minus sign
	bool ok = true;
	for (;;) {
		const size_t r = fread(b, 1, MS_IO_CHUNK, f);
		if (r == 0)
			break;
		for (size_t i = 0; ok && i < r; ++i) {
			const uint8_t c = b[i];
			if (c >= '0' && c <= '9') {
				if (digits < 0)
					digits = 0;
				if (++digits > 18)
					ok = false;
			} else if (c == ' ' || (c >= '\t' && c <= '\r')) {
				if (digits == 0)
					ok = false; // a minus sign alone
				n += digits > 0;
				digits = -1;
			} else if (c == '-' && digits < 0) {
				digits = 0;
			} else {
				ok = false;
			}
		}
		if (!ok)
			break;
	}
	if (ferror(f))
		gxz_die("%s: read error", path);
	free(b);
	rewind(f);
	if (digits == 0)
		ok = false;
	*count = n + (digits > 0);
	return ok;
}


enum { MS_SUPERSTR = 0, MS_MASK = 1, MS_JOINS = 2, MS_ABUND = 3, MS_NCOMP = 4 };

// Role, codec and member suffix of the components, in the order of the
// members. To add a component, add a role above, a row here and an
// option in gxz.c.
static const struct {
	const char *role;
	const char *cext;
	bool bz2;
} ms_components[MS_NCOMP] = {
	{ "superstring", ".xz", false },
	{ "mask", ".bz2", true },
	{ "joins", ".bz2", true },
	{ "abundances", ".bz2", true },
};


int
gxz_ms_main(const gxz_opts *opts, const char *const paths[4],
		const char *out_path)
{
#ifndef GXZ_HAVE_BZIP2
	(void)opts; (void)paths; (void)out_path;
	gxz_die("bms needs libbz2, which was not available at build time");
#else
	if (strcmp(out_path, "-") == 0)
		gxz_die("bms cannot write to stdout (the archive is written "
				"with seeks)");

	// Open and check all components before any output is created.
	FILE *in[MS_NCOMP];
	char *name[MS_NCOMP];
	uint64_t size[MS_NCOMP];
	for (size_t c = 0; c < MS_NCOMP; ++c) {
		in[c] = NULL;
		name[c] = NULL;
		size[c] = 0;
		if (paths[c] == NULL)
			continue;
		gxz_input_register(paths[c]);
		in[c] = fopen(paths[c], "rb");
		if (in[c] == NULL)
			gxz_die("%s: %s", paths[c], strerror(errno));
		struct stat st;
		if (fstat(fileno(in[c]), &st) != 0 || !S_ISREG(st.st_mode))
			gxz_die("%s: not a regular file", paths[c]);
		size[c] = (uint64_t)st.st_size;
		// Member: [dir/]<file name><.xz|.bz2>
		const size_t nlen = strlen(paths[c]) + 8;
		char *file = malloc(nlen);
		if (file == NULL)
			gxz_die("out of memory");
		snprintf(file, nlen, "%s%s", paths[c], ms_components[c].cext);
		name[c] = gxz_member_name(file, opts->dir);
		free(file);
		if (strlen(name[c]) > 100)
			gxz_die("%s: member name longer than 100 bytes",
					name[c]);
		for (size_t d = 0; d < c; ++d)
			if (name[d] != NULL && strcmp(name[d], name[c]) == 0)
				gxz_die("%s and %s map to the same archive "
					"member '%s'", paths[d], paths[c],
					name[c]);
	}
	// Superstring, mask and joins describe the same positions: the mask
	// and the joins are digits 0 and 1, one per position of the
	// superstring; a final line feed is not a position. (Test hook:
	// GXZ_TEST_BMS_NOCHECK packs the components as they are, for tests of
	// the bzip2 path with arbitrary bytes.)
	const bool nocheck = getenv("GXZ_TEST_BMS_NOCHECK") != NULL;
	if (nocheck)
		fprintf(stderr, "gxz: test hook GXZ_TEST_BMS_NOCHECK: the "
				"components are not checked\n");
	const uint64_t positions = ms_superstr_positions(in[MS_SUPERSTR],
			paths[MS_SUPERSTR], size[MS_SUPERSTR]);
	for (size_t c = MS_MASK; c <= MS_JOINS && !nocheck; ++c) {
		if (in[c] == NULL)
			continue;
		uint64_t bits;
		if (!ms_check_bits(in[c], paths[c], &bits))
			gxz_die("%s: not one line of digits 0 and 1 (the %s of "
				"a BMS archive)", paths[c], ms_components[c].role);
		if (bits != positions)
			gxz_die("%s has %llu positions, but %s has %llu digits: "
				"not the components of one BMS archive",
				paths[MS_SUPERSTR], (unsigned long long)positions,
				paths[c], (unsigned long long)bits);
	}
	// One abundance per unitig.
	if (in[MS_ABUND] != NULL && !nocheck) {
		const uint64_t unitigs = ms_count_unitigs(in[MS_MASK],
				in[MS_JOINS], positions);
		uint64_t lines;
		if (!ms_count_integers(in[MS_ABUND], paths[MS_ABUND], &lines))
			gxz_die("%s: not a list of integers separated by white "
				"space", paths[MS_ABUND]);
		if (lines != unitigs)
			gxz_die("%s has %llu abundances, but the mask%s "
				"encode%s %llu unitigs", paths[MS_ABUND],
				(unsigned long long)lines,
				in[MS_JOINS] != NULL ? " and the joins" : "",
				in[MS_JOINS] != NULL ? "" : "s",
				(unsigned long long)unitigs);
	}

	FILE *out = gxz_out_open(out_path);

	static const uint8_t zeros[1024];
	uint8_t hdr[4096];
	uint64_t tot_in = 0;
	const double t_all = ms_now();
	for (size_t c = 0; c < MS_NCOMP; ++c) {
		if (in[c] == NULL)
			continue;
		// Header placeholder, stream, padding; then the header with
		// the size of the stream.
		const off_t hpos = ftello(out);
		if (hpos < 0 || fwrite(zeros, 1, 512, out) != 512)
			gxz_die("write error: %s", strerror(errno));
		const double t0 = ms_now();
		uint64_t bzblocks = 0;
		const uint64_t n = ms_components[c].bz2
				? gxz_bz2_stream(in[c], paths[c], out, opts->threads,
						&bzblocks)
				: ms_xz_stream(in[c], paths[c], out, opts,
						c == MS_SUPERSTR);
		const double t1 = ms_now();
		if (n != size[c])
			gxz_die("%s: changed while being read", paths[c]);
		const off_t epos = ftello(out);
		if (epos < 0)
			gxz_die("write error: %s", strerror(errno));
		const uint64_t csize = (uint64_t)(epos - hpos) - 512;
		const size_t pad = (size_t)((512 - (csize & 511)) & 511);
		if (fwrite(zeros, 1, pad, out) != pad)
			gxz_die("write error: %s", strerror(errno));
		if (gxz_tar_header(hdr, name[c], csize) != 512)
			gxz_die("%s: unsupported member name", name[c]);
		if (fseeko(out, hpos, SEEK_SET) != 0
				|| fwrite(hdr, 1, 512, out) != 512
				|| fseeko(out, 0, SEEK_END) != 0)
			gxz_die("write error: %s", strerror(errno));
		if (opts->verbose)
			fprintf(stderr, "gxz: bms\t%s\t%s\t%s\tin=%llu\tout=%llu\t"
				"time=%.3f s\tblocks=%llu%s\n", ms_components[c].role,
				name[c], ms_components[c].bz2 ? "bzip2-9" : "xz",
				(unsigned long long)n,
				(unsigned long long)csize, t1 - t0,
				(unsigned long long)bzblocks,
				!ms_components[c].bz2 ? " (n/a)" : bzblocks > 0
				? " (parallel)" : " (one stream)");
		tot_in += n;
		free(name[c]);
		fclose(in[c]);
	}
	if (fwrite(zeros, 1, 1024, out) != 1024)
		gxz_die("write error: %s", strerror(errno));
	const off_t end = ftello(out);
	gxz_out_close(out);
	if (opts->verbose)
		fprintf(stderr, "gxz: bms\ttotal\t-\t-\tin=%llu\tout=%llu\t"
			"time=%.3f s\n", (unsigned long long)tot_in,
			(unsigned long long)end, ms_now() - t_all);
	return 0;
#endif
}
