// SPDX-License-Identifier: 0BSD
#include "compress.h"
#include "ustar.h"

#include "lzma.h"

#include <ctype.h>
#include <errno.h>
#include <getopt.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static uint32_t
detect_half_cores(void)
{
	long n = sysconf(_SC_NPROCESSORS_ONLN);
	if (n < 2)
		return 1;
	long j = n / 2;
	return j >= 1 ? (uint32_t)j : 1u;
}

static char *
xstrdup(const char *s)
{
	size_t n = strlen(s) + 1;
	char *p = malloc(n);
	if (p != NULL)
		memcpy(p, s, n);
	return p;
}

static char *
strip_trailing_slashes(const char *s)
{
	if (s == NULL)
		return NULL;
	size_t len = strlen(s);
	while (len > 0 && s[len - 1] == '/')
		--len;
	if (len == 0)
		return NULL;
	char *out = malloc(len + 1);
	if (out != NULL) {
		memcpy(out, s, len);
		out[len] = '\0';
	}
	return out;
}

static char *
extract_member_basename(const char *path)
{
	const char *slash = strrchr(path, '/');
	const char *base = slash ? slash + 1 : path;
	size_t len = strlen(base);
	if (len >= 3 && strcmp(base + len - 3, ".gz") == 0)
		len -= 3;
	char *out = malloc(len + 1);
	if (out != NULL) {
		memcpy(out, base, len);
		out[len] = '\0';
	}
	return out;
}

static bool
ci_eq(const char *a, const char *b)
{
	while (*a != '\0' && *b != '\0') {
		if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
			return false;
		++a;
		++b;
	}
	return *a == *b;
}

static bool
parse_batch_size(const char *arg, uint64_t *out_bytes)
{
	if (arg == NULL || arg[0] == '\0')
		return true;

	char *end = NULL;
	errno = 0;
	double val = strtod(arg, &end);
	if (errno != 0 || end == arg || !(val > 0.0) || !isfinite(val))
		return true;

	while (*end != '\0' && isspace((unsigned char)*end))
		++end;

	double mult = 1e6; // Default unit: decimal MB
	if (*end != '\0') {
		if (ci_eq(end, "K") || ci_eq(end, "KB")) {
			mult = 1e3;
		} else if (ci_eq(end, "M") || ci_eq(end, "MB")) {
			mult = 1e6;
		} else if (ci_eq(end, "G") || ci_eq(end, "GB")) {
			mult = 1e9;
		} else if (ci_eq(end, "B")) {
			mult = 1.0;
		} else {
			return true;
		}
	}

	double total = val * mult;
	if (total < 1.0 || total >= (double)UINT64_MAX)
		return true;
	*out_bytes = (uint64_t)llround(total);
	return *out_bytes == 0;
}

static bool
parse_threads(const char *arg, uint32_t *out_threads)
{
	if (arg == NULL || arg[0] == '\0')
		return true;
	char *end = NULL;
	errno = 0;
	unsigned long v = strtoul(arg, &end, 10);
	if (errno != 0 || end == arg || *end != '\0' || v > 1024)
		return true;
	if (v == 0)
		*out_threads = detect_half_cores();
	else
		*out_threads = (uint32_t)v;
	return false;
}

static uint64_t
fnv1a_hash(const char *s)
{
	uint64_t h = UINT64_C(14695981039346656037);
	for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
		h ^= *p;
		h *= UINT64_C(1099511628211);
	}
	return h;
}

static bool
check_duplicates_and_ustar(const char *const *inputs, const char *const *members,
		size_t count, const char *dir_prefix, bool batched)
{
	if (count == 0)
		return false;

	size_t cap = 16;
	while (cap < count * 2)
		cap *= 2;
	size_t *slots = malloc(cap * sizeof(size_t));
	if (slots == NULL) {
		fprintf(stderr, "bxz: out of memory\n");
		return true;
	}
	for (size_t i = 0; i < cap; ++i)
		slots[i] = SIZE_MAX;

	uint8_t dummy_hdr[512];
	const size_t dir_len = dir_prefix ? strlen(dir_prefix) : 0;

	for (size_t i = 0; i < count; ++i) {
		if (members[i][0] == '\0') {
			fprintf(stderr, "bxz: empty member name for input '%s'\n",
					inputs[i]);
			free(slots);
			return true;
		}

		// Validate ustar member path length before opening output.
		char sample_member[512];
		if (dir_len > 0) {
			if (batched)
				snprintf(sample_member, sizeof(sample_member),
						"%s__0001/%s", dir_prefix, members[i]);
			else
				snprintf(sample_member, sizeof(sample_member),
						"%s/%s", dir_prefix, members[i]);
		} else {
			snprintf(sample_member, sizeof(sample_member), "%s", members[i]);
		}
		if (bxz_ustar_make_header(dummy_hdr, sample_member, 0)) {
			fprintf(stderr, "bxz: member path exceeds ustar limits: '%s'\n",
					sample_member);
			free(slots);
			return true;
		}

		const uint64_t h = fnv1a_hash(members[i]);
		size_t idx = (size_t)(h & (cap - 1));
		while (slots[idx] != SIZE_MAX) {
			const size_t prev = slots[idx];
			if (strcmp(members[prev], members[i]) == 0) {
				if (dir_len > 0) {
					fprintf(stderr,
						"bxz: duplicate archive member '%s/%s' from '%s' and '%s'\n",
						dir_prefix, members[i],
						inputs[prev], inputs[i]);
				} else {
					fprintf(stderr,
						"bxz: duplicate archive member '%s' from '%s' and '%s'\n",
						members[i], inputs[prev], inputs[i]);
				}
				free(slots);
				return true;
			}
			idx = (idx + 1) & (cap - 1);
		}
		slots[idx] = i;
	}

	free(slots);
	return false;
}

typedef struct {
	char **items;
	size_t count;
	size_t cap;
} str_vec;

static bool
str_vec_push(str_vec *v, char *s)
{
	if (s == NULL)
		return true;
	if (v->count == v->cap) {
		size_t new_cap = v->cap ? v->cap * 2 : 64;
		char **p = realloc(v->items, new_cap * sizeof(char *));
		if (p == NULL)
			return true;
		v->items = p;
		v->cap = new_cap;
	}
	v->items[v->count++] = s;
	return false;
}

static void
str_vec_free(str_vec *v)
{
	for (size_t i = 0; i < v->count; ++i)
		free(v->items[i]);
	free(v->items);
	v->items = NULL;
	v->count = 0;
	v->cap = 0;
}

static bool
read_fofn(const char *list_path, str_vec *out)
{
	FILE *fp = fopen(list_path, "rb");
	if (fp == NULL) {
		fprintf(stderr, "bxz: failed to open list '%s': %s\n",
				list_path, strerror(errno));
		return true;
	}

	char *line = NULL;
	size_t cap = 0;
	ssize_t nread;
	while ((nread = getline(&line, &cap, fp)) != -1) {
		size_t len = (size_t)nread;
		while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
			--len;
		size_t start = 0;
		while (start < len && (line[start] == ' ' || line[start] == '\t'))
			++start;
		while (len > start && (line[len - 1] == ' ' || line[len - 1] == '\t'))
			--len;
		if (len == start)
			continue;
		char *path = malloc(len - start + 1);
		if (path == NULL || str_vec_push(out, path)) {
			free(path);
			free(line);
			fclose(fp);
			fprintf(stderr, "bxz: out of memory reading '%s'\n", list_path);
			return true;
		}
		memcpy(path, line + start, len - start);
		path[len - start] = '\0';
	}

	free(line);
	if (ferror(fp)) {
		fprintf(stderr, "bxz: error reading list '%s': %s\n",
				list_path, strerror(errno));
		fclose(fp);
		return true;
	}
	fclose(fp);
	return false;
}

static void
print_usage(FILE *fp)
{
	fprintf(fp,
		"Usage:\n"
		"  bxz [options] <genome_list.txt> <output.tar.xz>\n"
		"  bxz [options] -i <genome.fa> [<output.tar.xz>]\n"
		"  bxz [options] -o <output.tar.xz> <g1.fa> [g2.fa ...]\n"
		"\n"
		"Options:\n"
		"  -T, --threads=<N>     Compute threads (default 1; 0 = auto half cores)\n"
		"  -d, --dir, --prefix   Archive directory prefix\n"
		"      --small           64 MiB dictionary preset optimized for size\n"
		"      --fast            64 MiB dictionary preset optimized for speed (default)\n"
		"  -0 .. -9              Compression preset level (default 9)\n"
		"      --batch-size <SZ> Soft compressed-size batch threshold in decimal MB\n"
		"  -i, --input <file>    Direct input FASTA (.fa/.gz); may be repeated\n"
		"  -o, --output <file>   Output .tar.xz path (or prefix with --batch-size)\n"
		"  -h, --help            Show this help\n"
		"  -V, --version         Show version\n");
}

int
main(int argc, char **argv)
{
	enum {
		OPT_SMALL = 256,
		OPT_FAST,
		OPT_BATCH_SIZE
	};

	static const struct option long_opts[] = {
		{ "threads",    required_argument, NULL, 'T' },
		{ "dir",        required_argument, NULL, 'd' },
		{ "prefix",     required_argument, NULL, 'd' },
		{ "small",      no_argument,       NULL, OPT_SMALL },
		{ "fast",       no_argument,       NULL, OPT_FAST },
		{ "batch-size", required_argument, NULL, OPT_BATCH_SIZE },
		{ "max-size",   required_argument, NULL, OPT_BATCH_SIZE },
		{ "input",      required_argument, NULL, 'i' },
		{ "output",     required_argument, NULL, 'o' },
		{ "help",       no_argument,       NULL, 'h' },
		{ "version",    no_argument,       NULL, 'V' },
		{ NULL,         0,                 NULL, 0 }
	};

	bxz_preset_mode preset = BXZ_PRESET_DEFAULT;
	uint32_t level = 9;
	uint32_t threads = 1;
	uint64_t batch_size = 0;
	const char *dir_arg = NULL;
	const char *out_arg = NULL;

	str_vec direct_inputs = { 0 };
	int opt;
	while ((opt = getopt_long(argc, argv, "T:d:i:o:0123456789hV",
			long_opts, NULL)) != -1) {
		switch (opt) {
		case 'T':
			if (parse_threads(optarg, &threads)) {
				fprintf(stderr, "bxz: invalid thread count '%s'\n", optarg);
				str_vec_free(&direct_inputs);
				return 2;
			}
			break;
		case 'd':
			dir_arg = optarg;
			break;
		case 'i':
			if (str_vec_push(&direct_inputs, xstrdup(optarg))) {
				fprintf(stderr, "bxz: out of memory\n");
				str_vec_free(&direct_inputs);
				return 1;
			}
			break;
		case 'o':
			out_arg = optarg;
			break;
		case OPT_SMALL:
			preset = BXZ_PRESET_SMALL;
			break;
		case OPT_FAST:
			preset = BXZ_PRESET_FAST;
			break;
		case OPT_BATCH_SIZE:
			if (parse_batch_size(optarg, &batch_size)) {
				fprintf(stderr, "bxz: invalid batch size '%s'\n", optarg);
				str_vec_free(&direct_inputs);
				return 2;
			}
			break;
		case '0': case '1': case '2': case '3': case '4':
		case '5': case '6': case '7': case '8': case '9':
			level = (uint32_t)(opt - '0');
			break;
		case 'h':
			print_usage(stdout);
			str_vec_free(&direct_inputs);
			return 0;
		case 'V':
			printf("bxz (xz-bact / XZ Utils %s)\n", LZMA_VERSION_STRING);
			str_vec_free(&direct_inputs);
			return 0;
		default:
			print_usage(stderr);
			str_vec_free(&direct_inputs);
			return 2;
		}
	}

	const int pos_argc = argc - optind;
	char **pos_argv = argv + optind;

	str_vec inputs = { 0 };
	const char *output_path = out_arg;

	if (direct_inputs.count > 0 && output_path == NULL) {
		if (pos_argc != 1) {
			fprintf(stderr, "bxz: expected <output.tar.xz> with -i\n");
			str_vec_free(&direct_inputs);
			return 2;
		}
		output_path = pos_argv[0];
		inputs = direct_inputs;
		direct_inputs = (str_vec){ 0 };
	} else if (output_path != NULL) {
		for (size_t i = 0; i < direct_inputs.count; ++i) {
			if (str_vec_push(&inputs, direct_inputs.items[i])) {
				str_vec_free(&direct_inputs);
				str_vec_free(&inputs);
				return 1;
			}
			direct_inputs.items[i] = NULL;
		}
		str_vec_free(&direct_inputs);
		for (int i = 0; i < pos_argc; ++i) {
			if (str_vec_push(&inputs, xstrdup(pos_argv[i]))) {
				str_vec_free(&inputs);
				return 1;
			}
		}
		if (inputs.count == 0) {
			fprintf(stderr, "bxz: no input genomes specified\n");
			str_vec_free(&inputs);
			return 2;
		}
	} else {
		if (pos_argc != 2) {
			print_usage(stderr);
			str_vec_free(&direct_inputs);
			return 2;
		}
		if (read_fofn(pos_argv[0], &inputs)) {
			str_vec_free(&inputs);
			return 1;
		}
		output_path = pos_argv[1];
	}

	if (batch_size > 0 && strcmp(output_path, "-") == 0) {
		fprintf(stderr, "bxz: --batch-size cannot write to stdout '-'\n");
		str_vec_free(&inputs);
		return 2;
	}

	char *dir_prefix = strip_trailing_slashes(dir_arg);
	if (dir_arg != NULL && dir_arg[0] != '\0' && dir_prefix == NULL) {
		// e.g. "/" -> strip to empty
	}

	str_vec members = { 0 };
	for (size_t i = 0; i < inputs.count; ++i) {
		char *m = extract_member_basename(inputs.items[i]);
		if (m == NULL || str_vec_push(&members, m)) {
			free(m);
			fprintf(stderr, "bxz: out of memory\n");
			free(dir_prefix);
			str_vec_free(&members);
			str_vec_free(&inputs);
			return 1;
		}
	}

	if (check_duplicates_and_ustar((const char *const *)inputs.items,
			(const char *const *)members.items, inputs.count,
			dir_prefix, batch_size > 0)) {
		free(dir_prefix);
		str_vec_free(&members);
		str_vec_free(&inputs);
		return 1;
	}

	const bxz_config cfg = {
		.input_paths = (const char *const *)inputs.items,
		.member_names = (const char *const *)members.items,
		.num_inputs = inputs.count,
		.dir_prefix = dir_prefix,
		.output_path = output_path,
		.preset = preset,
		.level = level,
		.threads = threads,
		.batch_size_bytes = batch_size,
	};

	const int rc = bxz_compress_archive(&cfg);

	free(dir_prefix);
	str_vec_free(&members);
	str_vec_free(&inputs);
	return rc;
}
