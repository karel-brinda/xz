// SPDX-License-Identifier: 0BSD
//
// gxz (called bxz, "bacterial xz", in Stage 1 from 2026-11-29) - genome
// archiver emitting MiniPhy-style .tar.xz
//
// CLI, genome list handling, batching driver.

#include "gxz.h"

#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>


void
gxz_die(const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	fputs("gxz: ", stderr);
	vfprintf(stderr, fmt, ap);
	fputc('\n', stderr);
	va_end(ap);
	exit(1);
}


static enum gxz_data usage_data;
static bool usage_general;

static void
usage(FILE *f)
{
	if (usage_general)
		fputs(
"Usage: gxz <command> [options] ...\n"
"\n"
"Domain-specialized XZ encoders: every output decompresses with stock\n"
"xz (and stock bzip2 for the bit vectors of BMS archives).\n"
"\n"
"Commands:\n"
"  phylo   ordered collection of bacterial genomes -> MiniPhy-style .tar.xz\n"
"  bms     components of a BMS (BiGreedy Masked Superstring) archive -> .bms\n"
"\n"
"Both commands accept nucleotides in either case. Phylo uppercases FASTA\n"
"sequences. BMS stores the superstring in uppercase and the mask exactly.\n"
"\n"
"`gxz <command> -h` prints the options of a command. Without a command,\n"
"`gxz [options] <genome_list.txt> <output.tar.xz>` is `gxz phylo`.\n", f);
	else if (usage_data == GXZ_DATA_MS)
		fputs(
"Usage: gxz bms [options] <superstring> <mask> <output.bms>\n"
"\n"
"Pack the components of one k-mer set, as written by `kmercamel bms` or\n"
"`kmercamel ms2mssep`, into a BMS archive: a tar of independently\n"
"compressed members, named after the input files, that stock tar, xz and\n"
"bzip2 can unpack.\n"
"\n"
"  <superstring>         one DNA sequence line   -> .xz  (gxz encoder)\n"
"  <mask>                one line of 0/1         -> .bz2 (bzip2 -9)\n"
"  -j, --joins=FILE      unitig joins, 0/1       -> .bz2 (bzip2 -9)\n"
"  -a, --abundances=FILE one number per unitig   -> .bz2 (bzip2 -9)\n"
"\n"
"GXZ stores every nucleotide in order, in uppercase. The separate 0/1\n"
"mask is preserved byte for byte, as are joins and abundances. Split\n"
"case-encoded input with kmercamel ms2mssep before changing case.\n"
"\n"
"Mask and joins must be digits 0 and 1, one per position of the\n"
"superstring (a final line feed is optional and not counted), and there\n"
"must be as many abundances as the mask and the joins encode unitigs.\n"
"\n"
"Effort preset of the superstring encoder (at most one; none = default):\n"
"      --fast          maximum throughput\n"
"      --small         smallest archive\n"
"\n"
"  -T, --threads=N     compute threads of the superstring encoder (default 1;\n"
"                      0 = half of the cores; N > 1 with --fast only)\n"
"  -d, --dir=DIR       directory prefix of archive members (--prefix)\n"
"      --stock         superstring with the unmodified liblzma -9 encoder\n"
"      --raw           <file> <output.xz> instead: one file of raw bytes\n"
"                      as one .xz stream (benchmarks of the encoder alone)\n"
"  -v, --verbose       print sizes and times per component to stderr\n"
"  -h, --help          this help\n", f);
	else
		fputs(
"Usage: gxz phylo [options] <genome_list.txt> <output.tar.xz>\n"
"       gxz phylo [options] -i <genome.fa> [-i ...] <output.tar.xz>\n"
"       gxz phylo [options] -o <output.tar.xz> <genome.fa> [...]\n"
"\n"
"Archive phylogenetically ordered bacterial genome FASTA files (raw or\n"
".gz) as a MiniPhy-style .tar.xz (ustar, LZMA2, CRC64) readable with\n"
"stock xz and tar. Uppercase and lowercase bases are equivalent. GXZ\n"
"writes each sequence on one uppercase line and preserves header case.\n"
"\n"
"Effort preset (at most one; none = default effort):\n"
"      --fast          maximum throughput\n"
"      --small         smallest archive\n"
"\n"
"  -T, --threads=N     compute threads (default 1; 0 = half of the cores)\n"
"  -d, --dir=DIR       directory prefix of archive members (--prefix)\n"
"  -0 ... -9           accepted for compatibility (-9 default)\n"
"      --batch-size=S  soft compressed size per archive in MB\n"
"                      (e.g. 50, 100M, 1G); writes <prefix>__NNNN.tar.xz\n"
"  -i FILE             genome FASTA input (repeatable)\n"
"  -o FILE             output archive; positional args are genomes\n"
"      --stock         use the unmodified liblzma -9 encoder\n"
"      --raw           <file> <output.xz> instead: one file of raw bytes\n"
"                      as one .xz stream, without FASTA or tar handling\n"
"  -v, --verbose       print statistics to stderr\n"
"  -h, --help          this help\n", f);
}


typedef struct {
	char **v;
	size_t n;
	size_t cap;
} strvec;


static void
strvec_push(strvec *sv, const char *s, size_t len)
{
	if (sv->n == sv->cap) {
		sv->cap = sv->cap ? sv->cap * 2 : 256;
		sv->v = realloc(sv->v, sv->cap * sizeof(char *));
		if (sv->v == NULL)
			gxz_die("out of memory");
	}
	char *c = malloc(len + 1);
	if (c == NULL)
		gxz_die("out of memory");
	memcpy(c, s, len);
	c[len] = '\0';
	sv->v[sv->n++] = c;
}


static void
read_list(const char *path, strvec *sv)
{
	FILE *f = strcmp(path, "-") == 0 ? stdin : fopen(path, "rb");
	if (f == NULL)
		gxz_die("%s: %s", path, strerror(errno));

	size_t cap = 1 << 16;
	size_t n = 0;
	char *buf = malloc(cap);
	if (buf == NULL)
		gxz_die("out of memory");
	for (;;) {
		if (n == cap) {
			cap *= 2;
			buf = realloc(buf, cap);
			if (buf == NULL)
				gxz_die("out of memory");
		}
		const size_t r = fread(buf + n, 1, cap - n, f);
		if (r == 0)
			break;
		n += r;
	}
	if (ferror(f))
		gxz_die("%s: read error", path);
	if (f != stdin)
		fclose(f);

	size_t i = 0;
	while (i < n) {
		size_t j = i;
		while (j < n && buf[j] != '\n')
			++j;
		size_t e = j;
		while (e > i && (buf[e - 1] == '\r' || buf[e - 1] == ' '
				|| buf[e - 1] == '\t'))
			--e;
		size_t b = i;
		while (b < e && (buf[b] == ' ' || buf[b] == '\t'))
			++b;
		if (e > b)
			strvec_push(sv, buf + b, e - b);
		i = j + 1;
	}
	free(buf);
}


static uint64_t
parse_size_mb(const char *s)
{
	char *end;
	errno = 0;
	const double v = strtod(s, &end);
	if (end == s || errno != 0 || v < 0)
		gxz_die("invalid size: %s", s);
	double mul = 1e6;
	if (*end != '\0') {
		switch (*end) {
		case 'k': case 'K': mul = 1e3; break;
		case 'm': case 'M': mul = 1e6; break;
		case 'g': case 'G': mul = 1e9; break;
		case 'b': case 'B': mul = 1; break;
		default: gxz_die("invalid size suffix: %s", s);
		}
		++end;
		// Accept "MB", "MiB"-style tails loosely (decimal semantics).
		while (*end == 'i' || *end == 'b' || *end == 'B')
			++end;
		if (*end != '\0')
			gxz_die("invalid size: %s", s);
	}
	const double b = v * mul;
	if (b >= 1.8e19)
		gxz_die("size too large: %s", s);
	return (uint64_t)(b + 0.5);
}


/// Thread count: decimal digits only (0 = automatic), at most 64.
static int
parse_threads(const char *s)
{
	if (*s == '\0' || strlen(s) > 4)
		gxz_die("invalid thread count: '%s'", s);
	int v = 0;
	for (const char *c = s; *c != '\0'; ++c) {
		if (*c < '0' || *c > '9')
			gxz_die("invalid thread count: '%s'", s);
		v = v * 10 + (*c - '0');
	}
	return v;
}


// Returns the option argument for "-x VAL", "-xVAL", "--long VAL" or
// "--long=VAL"; advances *i when the value is a separate argv element.
static const char *
opt_arg(int argc, char **argv, int *i, const char *inl)
{
	if (inl != NULL)
		return inl;
	if (*i + 1 >= argc)
		gxz_die("option %s requires an argument", argv[*i]);
	return argv[++*i];
}


static bool
long_opt(const char *arg, const char *name, const char **inl)
{
	const size_t n = strlen(name);
	if (strncmp(arg, name, n) != 0)
		return false;
	if (arg[n] == '\0') {
		*inl = NULL;
		return true;
	}
	if (arg[n] == '=') {
		*inl = arg + n + 1;
		return true;
	}
	return false;
}


gxz_archive *
gxz_archive_open(FILE *out, const gxz_opts *opts)
{
#ifdef GXZ_HAVE_GENOME_ENGINE
	if (opts->engine == GXZ_ENGINE_GENOME)
		return gxz_genome_open(out, opts);
#endif
	return gxz_stock_open(out, opts);
}


static char **dup_names;

static int
dup_cmp(const void *a, const void *b)
{
	const size_t ia = *(const size_t *)a;
	const size_t ib = *(const size_t *)b;
	const int c = strcmp(dup_names[ia], dup_names[ib]);
	if (c != 0)
		return c;
	return ia < ib ? -1 : ia > ib;
}


////////////////////////////////////////////////////////////////////////
// Read-ahead loader (-T4 and above): one thread reads, decompresses and
// normalizes the next genomes while the engine works. It takes one of
// the N threads; -T1 never creates it.
////////////////////////////////////////////////////////////////////////

#define ADVISE_AHEAD 24 // files named to the kernel ahead of the -T1 loader
#define LOADER_SLOTS 16
#define LOADER_AHEAD ((size_t)32 << 20) // bytes read ahead per wave

typedef struct {
	char **paths;
	size_t n;
	size_t loaded; // genomes 0 .. loaded - 1 are ready or failed
	size_t taken;  // genomes 0 .. taken - 1 have been consumed
	size_t advised; // genomes 0 .. advised - 1 were named to the kernel
	// Read-ahead jobs of one wave claim genomes under the mutex and load
	// them in parallel; all of them have finished when the wave returns.
	pthread_mutex_t mu;
	size_t wave_bytes; // bytes read ahead since the main loop last ran
	gxz_buf buf[LOADER_SLOTS];
	int status[LOADER_SLOTS];
} loader_t;


/// Load the next genome into its slot (main loop; no read-ahead job is
/// running). The caller checked that a slot is free.
static void
loader_step(loader_t *L)
{
	const size_t k = L->loaded;
	// The kernel reads the files of the following waves meanwhile.
	while (L->advised < L->n && L->advised < k + 1 + 2 * LOADER_SLOTS)
		gxz_advise_file(L->paths[L->advised++]);
	L->status[k % LOADER_SLOTS] = gxz_load_genome(L->paths[k],
			&L->buf[k % LOADER_SLOTS]);
	L->loaded = k + 1;
}


/// Side job of the engine's pool: while a wave is parsed and range
/// coded, one thread reads and normalizes the genomes of the next wave.
/// It only runs while the main loop is inside a call into the archive,
/// so the two never touch the loader at the same time.
static void
loader_side(void *vp)
{
	loader_t *L = vp;
	pthread_mutex_lock(&L->mu);
	// Several of these jobs run at once: each claims the next genome,
	// loads it without the lock, and accounts for it afterwards.
	while (L->loaded < L->n && L->loaded - L->taken < LOADER_SLOTS
			&& L->wave_bytes < LOADER_AHEAD) {
		const size_t k = L->loaded++;
		while (L->advised < L->n
				&& L->advised < k + 1 + 2 * LOADER_SLOTS)
			gxz_advise_file(L->paths[L->advised++]);
		gxz_buf *b = &L->buf[k % LOADER_SLOTS];
		// Count the claim at once (by the size of the previous
		// occupant of the slot or 1 MiB), so that the jobs together
		// stop near the budget.
		const size_t guess = b->len > 0 ? b->len : (size_t)1 << 20;
		L->wave_bytes += guess;
		pthread_mutex_unlock(&L->mu);
		const int st = gxz_load_genome(L->paths[k], b);
		pthread_mutex_lock(&L->mu);
		L->status[k % LOADER_SLOTS] = st;
	}
	pthread_mutex_unlock(&L->mu);
}


int
main(int argc, char **argv)
{
	gxz_opts opts;
	memset(&opts, 0, sizeof(opts));
	opts.threads = 1;
	opts.level = 9;
#ifdef GXZ_HAVE_GENOME_ENGINE
	opts.engine = GXZ_ENGINE_GENOME;
#else
	opts.engine = GXZ_ENGINE_STOCK;
#endif

	strvec inputs = { NULL, 0, 0 };
	strvec pos = { NULL, 0, 0 };
	const char *out_path = NULL;
	bool have_i = false;
	bool no_more_opts = false;
	const char *ms_paths[4] = { NULL, NULL, NULL, NULL };
	const char *list_path = NULL;

	// Command: the first argument. Without one the arguments are those
	// of `gxz phylo` (the command line of Stage 1).
	int first = 1;
	if (argc > 1 && strcmp(argv[1], "phylo") == 0) {
		opts.data = GXZ_DATA_PHYLO;
		first = 2;
	} else if (argc > 1 && strcmp(argv[1], "bms") == 0) {
		opts.data = GXZ_DATA_MS;
		first = 2;
	} else if (argc < 2 || strcmp(argv[1], "-h") == 0
			|| strcmp(argv[1], "--help") == 0) {
		usage_general = true;
		usage(argc < 2 ? stderr : stdout);
		return argc < 2 ? 2 : 0;
	}
	usage_data = opts.data;

	for (int i = first; i < argc; ++i) {
		const char *a = argv[i];
		const char *inl = NULL;

		if (no_more_opts || a[0] != '-' || a[1] == '\0') {
			strvec_push(&pos, a, strlen(a));
			continue;
		}

		if (a[1] == '-') {
			if (a[2] == '\0') {
				no_more_opts = true;
			} else if (long_opt(a, "--threads", &inl)) {
				opts.threads = parse_threads(
						opt_arg(argc, argv, &i, inl));
			} else if (long_opt(a, "--dir", &inl)
					|| long_opt(a, "--prefix", &inl)) {
				opts.dir = opt_arg(argc, argv, &i, inl);
			} else if (long_opt(a, "--batch-size", &inl)
					|| long_opt(a, "--max-size", &inl)) {
				opts.batch_bytes = parse_size_mb(
						opt_arg(argc, argv, &i, inl));
			} else if (strcmp(a, "--small") == 0) {
				if (opts.mode == GXZ_MODE_FAST)
					gxz_die("--fast and --small are mutually "
							"exclusive");
				opts.mode = GXZ_MODE_SMALL;
			} else if (strcmp(a, "--fast") == 0) {
				if (opts.mode == GXZ_MODE_SMALL)
					gxz_die("--fast and --small are mutually "
							"exclusive");
				opts.mode = GXZ_MODE_FAST;
			} else if (opts.data == GXZ_DATA_MS
					&& long_opt(a, "--joins", &inl)) {
				ms_paths[2] = opt_arg(argc, argv, &i, inl);
			} else if (opts.data == GXZ_DATA_MS
					&& long_opt(a, "--abundances", &inl)) {
				ms_paths[3] = opt_arg(argc, argv, &i, inl);
			} else if (strcmp(a, "--raw") == 0) {
				opts.raw = true;
			} else if (strcmp(a, "--stock") == 0) {
				opts.engine = GXZ_ENGINE_STOCK;
			} else if (strcmp(a, "--verbose") == 0) {
				++opts.verbose;
			} else if (long_opt(a, "--tune", &inl)) {
				// --tune=IDX:VALUE[,IDX:VALUE...] (development)
				const char *t = opt_arg(argc, argv, &i, inl);
				while (*t != '\0') {
					char *e;
					const long idx = strtol(t, &e, 10);
					if (*e != ':' || idx < 0 || idx >= 48)
						gxz_die("invalid --tune");
					opts.tune[idx] = (int)strtol(e + 1, &e, 10) + 1;
					t = (*e == ',') ? e + 1 : e;
					if (*e != ',' && *e != '\0')
						gxz_die("invalid --tune");
				}
			} else if (strcmp(a, "--help") == 0) {
				usage(stdout);
				return 0;
			} else {
				gxz_die("unknown option: %s (try --help)", a);
			}
			continue;
		}

		// Short options (possibly clustered: -9v, -T4, -dDIR).
		for (const char *c = a + 1; *c != '\0'; ++c) {
			if (*c >= '0' && *c <= '9') {
				opts.level = *c - '0';
			} else if (*c == 'v') {
				++opts.verbose;
			} else if (*c == 'h') {
				usage(stdout);
				return 0;
			} else if (opts.data == GXZ_DATA_MS
					&& (*c == 'j' || *c == 'a')) {
				ms_paths[*c == 'j' ? 2 : 3] = opt_arg(argc, argv,
						&i, c[1] != '\0' ? c + 1 : NULL);
				break;
			} else if (*c == 'T' || *c == 'd' || *c == 'i'
					|| *c == 'o') {
				const char *val = opt_arg(argc, argv, &i,
						c[1] != '\0' ? c + 1 : NULL);
				if (*c == 'T') {
					opts.threads = parse_threads(val);
				} else if (*c == 'd') {
					opts.dir = val;
				} else if (*c == 'i') {
					strvec_push(&inputs, val, strlen(val));
					have_i = true;
				} else {
					out_path = val;
				}
				break;
			} else {
				gxz_die("unknown option: -%c (try --help)", *c);
			}
		}
	}

	if (opts.threads < 0)
		gxz_die("invalid thread count");
	if (opts.threads == 0) {
		// Auto-detect: half of the logical cores (never all of them).
		const long nc = sysconf(_SC_NPROCESSORS_ONLN);
		opts.threads = nc > 1 ? (int)(nc / 2) : 1;
	}
	if (opts.threads > 64)
		opts.threads = 64;

	if (opts.data == GXZ_DATA_MS) {
		// The optimal parse of the default and --small presets is
		// serial; only --fast has a parser for waves of several slices.
		if (opts.threads != 1 && opts.mode != GXZ_MODE_FAST
				&& opts.engine == GXZ_ENGINE_GENOME)
			gxz_die("bms: -T<N> with N > 1 is available with --fast "
					"only in this version");
	}
	if (opts.raw || opts.data == GXZ_DATA_MS) {
		// --raw: <input file> <output.xz>;
		// bms: <superstring> <mask> <output.bms>.
		if (have_i || out_path != NULL || opts.batch_bytes > 0)
			gxz_die("-i, -o and --batch-size are not available "
					"with %s", opts.raw ? "--raw" : "bms");
		if (pos.n != (opts.raw ? 2U : 3U)) {
			usage(stderr);
			return 2;
		}
		opts.pool_threads = opts.threads;
		if (opts.raw) {
			if (opts.dir != NULL || ms_paths[2] != NULL
					|| ms_paths[3] != NULL)
				gxz_die("-d, --joins and --abundances are not "
						"available with --raw");
			return gxz_raw_main(&opts, pos.v[0], pos.v[1]);
		}
		if (opts.dir != NULL && opts.dir[0] == '\0')
			opts.dir = NULL;
		ms_paths[0] = pos.v[0];
		ms_paths[1] = pos.v[1];
		return gxz_ms_main(&opts, ms_paths, pos.v[2]);
	}

	if (out_path != NULL) {
		// -o OUT: every positional argument is a genome file.
		for (size_t k = 0; k < pos.n; ++k)
			strvec_push(&inputs, pos.v[k], strlen(pos.v[k]));
	} else if (have_i) {
		if (pos.n != 1)
			gxz_die("expected exactly one output path with -i "
					"(try --help)");
		out_path = pos.v[0];
	} else {
		if (pos.n != 2) {
			usage(stderr);
			return 2;
		}
		read_list(pos.v[0], &inputs);
		list_path = pos.v[0];
		out_path = pos.v[1];
	}

	if (opts.dir != NULL && opts.dir[0] == '\0')
		opts.dir = NULL;

	// No output may be one of the inputs (checked in gxz_out_open, before
	// anything is truncated): the list and every genome file.
	if (list_path != NULL)
		gxz_input_register(list_path);
	for (size_t k = 0; k < inputs.n; ++k)
		gxz_input_register(inputs.v[k]);

	// Upper bound of the tar stream, so that --small declares no larger
	// dictionary than the input can use: file sizes (eight times the
	// size for names ending in .gz) plus headers. A wrong guess only
	// changes how far back matches reach, never what is decoded.
	{
		uint64_t hint = 1024;
		for (size_t k = 0; k < inputs.n; ++k) {
			struct stat st;
			const size_t nl = strlen(inputs.v[k]);
			if (stat(inputs.v[k], &st) != 0 || st.st_size < 0) {
				hint = 0; // unknown: the loader reports it
				break;
			}
			const bool gz = nl > 3
					&& strcmp(inputs.v[k] + nl - 3, ".gz") == 0;
			hint += (uint64_t)st.st_size * (gz ? 8 : 1) + 2048;
		}
		opts.size_hint = hint;
	}

	// Two inputs must not map to the same archive member (the batch
	// number is not part of the comparison: order is global). Checked
	// before any output is created.
	{
		char **names = malloc((inputs.n + 1) * sizeof(char *));
		size_t *order = malloc((inputs.n + 1) * sizeof(size_t));
		if (names == NULL || order == NULL)
			gxz_die("out of memory");
		for (size_t k = 0; k < inputs.n; ++k) {
			names[k] = gxz_member_name(inputs.v[k], NULL);
			order[k] = k;
		}
		dup_names = names;
		qsort(order, inputs.n, sizeof(size_t), &dup_cmp);
		for (size_t k = 1; k < inputs.n; ++k)
			if (strcmp(names[order[k - 1]], names[order[k]]) == 0)
				gxz_die("inputs '%s' and '%s' map to the same "
					"archive member '%s'",
					inputs.v[order[k - 1]], inputs.v[order[k]],
					names[order[k]]);
		for (size_t k = 0; k < inputs.n; ++k)
			free(names[k]);
		free(names);
		free(order);
	}

	const bool batching = opts.batch_bytes > 0;
	char *prefix = NULL;
	char *dir_base = NULL;
	if (batching) {
		if (strcmp(out_path, "-") == 0)
			gxz_die("--batch-size cannot write to stdout");
		size_t plen = strlen(out_path);
		if (plen >= 7 && strcmp(out_path + plen - 7, ".tar.xz") == 0)
			plen -= 7;
		prefix = malloc(plen + 32);
		if (prefix == NULL)
			gxz_die("out of memory");
		memcpy(prefix, out_path, plen);
		prefix[plen] = '\0';
		if (opts.dir != NULL) {
			size_t dlen = strlen(opts.dir);
			while (dlen > 0 && opts.dir[dlen - 1] == '/')
				--dlen;
			dir_base = malloc(dlen + 1);
			if (dir_base == NULL)
				gxz_die("out of memory");
			memcpy(dir_base, opts.dir, dlen);
			dir_base[dlen] = '\0';
		}
	}

	gxz_buf g = { NULL, 0, 0 };

	// Thread budget: with four or more threads one of them reads ahead.
	// Thread budget: all N threads belong to the engine's pool; with two
	// or more of them, reading ahead is a job of that pool (one of the
	// jobs of every wave), not a thread of its own.
	const bool use_loader = opts.threads >= 2 && inputs.n > 1;
	opts.pool_threads = opts.threads;
	loader_t *L = NULL;
	if (use_loader) {
		L = calloc(1, sizeof(*L));
		if (L == NULL)
			gxz_die("out of memory");
		L->paths = inputs.v;
		L->n = inputs.n;
		pthread_mutex_init(&L->mu, NULL);
		opts.side_job = &loader_side;
		opts.side_ctx = L;
		// Two read-ahead jobs per wave from four threads on (one job
		// reads and normalizes about 2.7 GB/s, less than four threads
		// parse on clonal collections).
		opts.side_jobs = opts.threads >= 4 ? 2 : 1;
	}
	gxz_archive *ar = NULL;
	FILE *out = NULL;
	size_t advised = 0;
	unsigned batch_no = 0;
	char *batch_dir = NULL;
	char *batch_path = NULL;
	int ret = 0;

	for (size_t k = 0; k <= inputs.n; ++k) {
		// Close the active batch at a genome boundary once the soft
		// limit is reached (or at the end of the input).
		if (ar != NULL && (k == inputs.n
				|| (batching && ar->emitted(ar, opts.batch_bytes)
					>= opts.batch_bytes))) {
			if (ar->finish(ar) != 0)
				gxz_die("write error");
			ar = NULL;
			gxz_out_close(out);
			out = NULL;
		}

		if (ar == NULL && (k < inputs.n || batch_no == 0)) {
			++batch_no;
			if (batching) {
				free(batch_path);
				const size_t plen = strlen(prefix);
				batch_path = malloc(plen + 32);
				if (batch_path == NULL)
					gxz_die("out of memory");
				snprintf(batch_path, plen + 32, "%s__%04u.tar.xz",
						prefix, batch_no);
				out = gxz_out_open(batch_path);
				if (dir_base != NULL) {
					free(batch_dir);
					const size_t dlen = strlen(dir_base);
					batch_dir = malloc(dlen + 32);
					if (batch_dir == NULL)
						gxz_die("out of memory");
					snprintf(batch_dir, dlen + 32, "%s__%04u",
							dir_base, batch_no);
				}
			} else {
				out = gxz_out_open(out_path);
			}
			ar = gxz_archive_open(out, &opts);
			if (ar == NULL)
				gxz_die("cannot initialize encoder");
		}

		if (k == inputs.n) {
			if (ar != NULL) {
				// Empty input list: emit an empty archive.
				if (ar->finish(ar) != 0)
					gxz_die("write error");
				ar = NULL;
				gxz_out_close(out);
				out = NULL;
			}
			break;
		}

		const gxz_buf *gp = &g;
		if (L != NULL) {
			// Slots below k are free; genome k is loaded here if
			// the pool has not read that far ahead.
			L->taken = k;
			L->wave_bytes = 0;
			while (L->loaded <= k)
				loader_step(L);
			if (L->status[k % LOADER_SLOTS] != 0) {
				ret = 1;
				break;
			}
			gp = &L->buf[k % LOADER_SLOTS];
		} else {
			// -T1: no read-ahead of our own; name the next files to
			// the kernel so that their reads do not wait for the
			// disk.
			while (advised < inputs.n && advised < k + 1 + ADVISE_AHEAD)
				gxz_advise_file(inputs.v[advised++]);
			if (gxz_load_genome(inputs.v[k], &g) != 0) {
				ret = 1;
				break;
			}
		}
		char *name = gxz_member_name(inputs.v[k],
				batching ? batch_dir : opts.dir);
		if (ar->add(ar, name, gp->buf, gp->len) != 0)
			gxz_die("write error");
		free(name);
	}

	if (L != NULL) {
		for (int i = 0; i < LOADER_SLOTS; ++i)
			free(L->buf[i].buf);
		pthread_mutex_destroy(&L->mu);
		free(L);
	}

	if (ret != 0) {
		// Do not leave a truncated archive behind (an archive that
		// was there before stays as it was).
		gxz_out_discard(out);
		return ret;
	}

	free(g.buf);
	return 0;
}
