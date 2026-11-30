// SPDX-License-Identifier: 0BSD
// gxz: bacterial genome .tar.xz archiver — command line driver.

#include "gxz.h"
#include "gxz_enc.h"
#include "gxz_xz.h"

#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void
usage(FILE *f)
{
	fputs(
"Usage: bxz [options] <genome_list.txt> <output.tar.xz>\n"
"       bxz [options] -i <genome.fa> [-i ...] <output.tar.xz>\n"
"       bxz [options] -o <output.tar.xz> <genome1.fa> [genome2.fa ...]\n"
"\n"
"Compress an ordered list of bacterial genome FASTA files (raw or .gz) into a\n"
"deterministic POSIX ustar archive of normalized single-line uppercase FASTA\n"
"records, compressed as a standard single-block .xz (LZMA2, 64 MiB dictionary).\n"
"Decompress with stock tools: xz -dc out.tar.xz | tar -xf -  (or tar -xJf).\n"
"\n"
"Options:\n"
"  -T, --threads=N      compute threads (default 1; 0 = logical cores / 2).\n"
"                       N > 1 keeps one .xz Block with a continuous\n"
"                       64 MiB dictionary\n"
"  -d, --dir=DIR        archive directory prefix (alias --prefix)\n"
"      --small          tightest-ratio preset\n"
"      --fast           maximum-throughput preset (also the default)\n"
"  -0 .. -9             accepted for compatibility (64 MiB dictionary is kept)\n"
"      --batch-size=SZ  soft compressed size per archive (decimal MB; suffixes\n"
"                       K, M, G); writes <prefix>__0001.tar.xz, ... (alias\n"
"                       --max-size)\n"
"  -i, --input=FILE     add one genome FASTA file\n"
"  -o, --output=FILE    output archive ('-' = stdout)\n"
"  -v, --verbose        print timing/statistics to stderr\n"
"  -h, --help           show this help\n"
"  -V, --version        show version\n", f);
}

typedef struct {
	char **v;
	size_t n, cap;
} strvec;

static void
sv_push(strvec *s, char *x)
{
	if (s->n == s->cap) {
		s->cap = s->cap ? s->cap * 2 : 64;
		s->v = gxz_realloc(s->v, s->cap * sizeof(char *));
	}
	s->v[s->n++] = x;
}

static char *
xstrdup(const char *s)
{
	size_t n = strlen(s);
	char *d = gxz_malloc(n + 1);
	memcpy(d, s, n + 1);
	return d;
}

static void
read_list(const char *path, strvec *out)
{
	FILE *f = strcmp(path, "-") == 0 ? stdin : fopen(path, "rb");
	if (f == NULL)
		gxz_die("%s: %s", path, strerror(errno));
	char *line = NULL;
	size_t cap = 0;
	ssize_t n;
	while ((n = getline(&line, &cap, f)) >= 0) {
		while (n > 0 && (line[n - 1] == '\n' || line[n - 1] == '\r'
				|| line[n - 1] == ' ' || line[n - 1] == '\t'))
			line[--n] = '\0';
		size_t s = 0;
		while (line[s] == ' ' || line[s] == '\t')
			++s;
		if (line[s] == '\0')
			continue;
		sv_push(out, xstrdup(line + s));
	}
	free(line);
	if (f != stdin)
		fclose(f);
}

static uint64_t
parse_size(const char *s)
{
	char *end;
	errno = 0;
	double v = strtod(s, &end);
	if (end == s || errno != 0 || v < 0)
		gxz_die("invalid size: %s", s);
	double mult = 1e6; // default unit: decimal MB
	if (*end) {
		char u = *end;
		if (u >= 'a' && u <= 'z')
			u = (char)(u - 32);
		bool binary = (end[1] == 'i' || end[1] == 'I');
		switch (u) {
		case 'B': mult = 1; break;
		case 'K': mult = binary ? 1024.0 : 1e3; break;
		case 'M': mult = binary ? 1048576.0 : 1e6; break;
		case 'G': mult = binary ? 1073741824.0 : 1e9; break;
		case 'T': mult = binary ? 1099511627776.0 : 1e12; break;
		default: gxz_die("invalid size suffix: %s", s);
		}
	}
	double r = v * mult;
	if (r < 1)
		r = 1;
	return (uint64_t)r;
}

static char **g_names;

static int
cmp_name_idx(const void *a, const void *b)
{
	const size_t i = *(const size_t *)a, j = *(const size_t *)b;
	const int c = strcmp(g_names[i], g_names[j]);
	return c ? c : (i < j ? -1 : i > j);
}

static long
parse_threads(const char *s)
{
	char *end;
	long t = strtol(s, &end, 10);
	if (end == s || *end || t < 0 || t > 4096)
		gxz_die("invalid thread count: %s", s);
	if (t == 0) {
		// AGENTS.md 2.3: -T0 resolves to J = logical cores / 2.
		long n = sysconf(_SC_NPROCESSORS_ONLN);
		t = n > 1 ? n / 2 : 1;
	}
	return t;
}

int
main(int argc, char **argv)
{
	gxz_options opt;
	memset(&opt, 0, sizeof(opt));
	opt.threads = 1;
	opt.preset = GXZ_PRESET_DEFAULT;
	opt.level = 9;

	strvec inputs = { 0 }, pos = { 0 };
	const char *output = NULL;
	const char *dir = NULL;
	bool opts_done = false;

	if (getenv("GXZ_SELFTEST_CRC")) {
		const int bad = gxz_crc64_selftest();
		fprintf(stderr, "bxz: CRC64 self-test: %d mismatches\n", bad);
		return bad != 0;
	}

	for (int i = 1; i < argc; ++i) {
		char *a = argv[i];
		if (opts_done || a[0] != '-' || a[1] == '\0') {
			sv_push(&pos, a);
			continue;
		}
		if (strcmp(a, "--") == 0) {
			opts_done = true;
			continue;
		}
		// Long options (with "=value" or separate value).
		if (a[1] == '-') {
			const char *name = a + 2;
			const char *val = strchr(name, '=');
			size_t nl = val ? (size_t)(val - name) : strlen(name);
			if (val)
				++val;
#define LONGOPT(s) (nl == strlen(s) && strncmp(name, s, nl) == 0)
#define NEEDVAL() do { if (!val) { if (i + 1 >= argc) \
		gxz_die("option --%.*s requires an argument", (int)nl, name); \
		val = argv[++i]; } } while (0)
			if (LONGOPT("threads")) {
				NEEDVAL();
				opt.threads = (int)parse_threads(val);
			} else if (LONGOPT("dir") || LONGOPT("prefix")) {
				NEEDVAL();
				dir = val;
			} else if (LONGOPT("small")) {
				opt.preset = GXZ_PRESET_SMALL;
			} else if (LONGOPT("fast")) {
				opt.preset = GXZ_PRESET_FAST;
			} else if (LONGOPT("batch-size") || LONGOPT("max-size")) {
				NEEDVAL();
				opt.batch_size = parse_size(val);
			} else if (LONGOPT("input")) {
				NEEDVAL();
				sv_push(&inputs, (char *)val);
			} else if (LONGOPT("output")) {
				NEEDVAL();
				output = val;
			} else if (LONGOPT("verbose")) {
				++gxz_verbose;
			} else if (LONGOPT("help")) {
				usage(stdout);
				return 0;
			} else if (LONGOPT("version")) {
				printf("bxz %s (liblzma %s)\n", GXZ_VERSION,
						gxz_liblzma_version());
				return 0;
			} else if (LONGOPT("force") || LONGOPT("keep")
					|| LONGOPT("quiet") || LONGOPT("extreme")) {
				// accepted for compatibility
			} else {
				gxz_die("unknown option: %s", a);
			}
#undef LONGOPT
#undef NEEDVAL
			continue;
		}
		// Short options, possibly bundled (-vf, -T4, -ddir).
		for (char *c = a + 1; *c; ++c) {
			const char *val = NULL;
			switch (*c) {
			case 'T': case 'd': case 'i': case 'o':
				if (c[1]) {
					val = c + 1;
				} else {
					if (i + 1 >= argc)
						gxz_die("option -%c requires an argument", *c);
					val = argv[++i];
				}
				if (*c == 'T')
					opt.threads = (int)parse_threads(val);
				else if (*c == 'd')
					dir = val;
				else if (*c == 'i')
					sv_push(&inputs, (char *)val);
				else
					output = val;
				c += strlen(c) - 1;
				break;
			case '0': case '1': case '2': case '3': case '4':
			case '5': case '6': case '7': case '8': case '9':
				opt.level = *c - '0';
				break;
			case 'v':
				++gxz_verbose;
				break;
			case 'f': case 'k': case 'q': case 'e':
				break;
			case 'h':
				usage(stdout);
				return 0;
			case 'V':
				printf("bxz %s (liblzma %s)\n", GXZ_VERSION,
						gxz_liblzma_version());
				return 0;
			default:
				gxz_die("unknown option: -%c (see --help)", *c);
			}
		}
	}

	// Resolve inputs/outputs.
	strvec genomes = { 0 };
	if (output != NULL) {
		for (size_t k = 0; k < inputs.n; ++k)
			sv_push(&genomes, inputs.v[k]);
		for (size_t k = 0; k < pos.n; ++k)
			sv_push(&genomes, pos.v[k]);
	} else if (inputs.n > 0) {
		if (pos.n != 1)
			gxz_die("expected exactly one output path after -i inputs");
		for (size_t k = 0; k < inputs.n; ++k)
			sv_push(&genomes, inputs.v[k]);
		output = pos.v[0];
	} else {
		if (pos.n != 2) {
			usage(stderr);
			return 1;
		}
		read_list(pos.v[0], &genomes);
		output = pos.v[1];
	}
	if (genomes.n == 0)
		gxz_die("no input genomes");

	// Normalize the directory prefix (strip trailing '/').
	char *dirn = NULL;
	if (dir != NULL && dir[0] != '\0') {
		dirn = xstrdup(dir);
		size_t l = strlen(dirn);
		while (l > 0 && dirn[l - 1] == '/')
			dirn[--l] = '\0';
		if (l == 0) {
			free(dirn);
			dirn = NULL;
		}
	}
	opt.dir = dirn;
	opt.output = output;

	// Reject duplicate member paths before writing any output
	// (e.g. a/x.fa and b/x.fa, or x.fa and x.fa.gz).
	{
		char **names = gxz_malloc(genomes.n * sizeof(char *));
		size_t *ord = gxz_malloc(genomes.n * sizeof(size_t));
		for (size_t k = 0; k < genomes.n; ++k) {
			names[k] = gxz_member_name(genomes.v[k], NULL);
			ord[k] = k;
		}
		g_names = names;
		qsort(ord, genomes.n, sizeof(size_t), cmp_name_idx);
		for (size_t k = 1; k < genomes.n; ++k)
			if (strcmp(names[ord[k - 1]], names[ord[k]]) == 0)
				gxz_die("duplicate member name '%s' from inputs '%s' "
						"and '%s'", names[ord[k]],
						genomes.v[ord[k - 1] < ord[k] ? ord[k - 1] : ord[k]],
						genomes.v[ord[k - 1] < ord[k] ? ord[k] : ord[k - 1]]);
		for (size_t k = 0; k < genomes.n; ++k)
			free(names[k]);
		free(names);
		free(ord);
	}
	if (opt.threads < 1)
		opt.threads = 1;

	double t0 = gxz_now();
	gxz_stats st;
	memset(&st, 0, sizeof(st));
	gxz_run(&opt, (const char *const *)genomes.v, genomes.n, &st);
	double t1 = gxz_now();
	if (gxz_verbose) {
		fprintf(stderr, "bxz: %zu genomes, %llu FASTA bytes -> %llu tar "
				"bytes -> %llu xz bytes in %zu archive(s); "
				"%.2f s, %.2f MB/s, ratio %.1fx\n",
				genomes.n,
				(unsigned long long)st.fasta_bytes,
				(unsigned long long)st.tar_bytes,
				(unsigned long long)st.xz_bytes,
				st.archives, t1 - t0,
				(double)st.fasta_bytes / 1e6 / (t1 - t0),
				st.xz_bytes ? (double)st.fasta_bytes
					/ (double)st.xz_bytes : 0.0);
	}
	return 0;
}
