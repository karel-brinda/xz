// SPDX-License-Identifier: 0BSD
//
// gxz - output files that cannot destroy an input.
//
// Every input path is registered before the first output is opened. An
// output that is the same file as an input (same device and inode: the
// same path spelled differently, a symbolic link or a hard link) is
// refused before anything is truncated. A regular-file output is written
// to a temporary file next to its destination and renamed over it after a
// successful close, so that an existing file is replaced only by a
// complete archive; the temporary file is removed when the program stops
// for any reason before that. A destination that is a symbolic link is
// resolved first, so the same holds for its target. If the temporary file
// cannot be created the run fails; nothing is ever written in place over
// a regular file.

#include "gxz.h"

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

typedef struct {
	dev_t dev;
	ino_t ino;
	char *path;
} in_id;

static in_id *ins;
static size_t nins, ins_cap;

// The output being written (one at a time).
static FILE *cur_f;
static char *cur_dest;
static char *cur_tmp; // NULL: written in place (not a regular file)
static bool cleanup_set;


static void
out_cleanup(void)
{
	if (cur_tmp != NULL)
		unlink(cur_tmp);
}


void
gxz_input_register(const char *path)
{
	struct stat st;
	if (strcmp(path, "-") == 0) {
		// Standard input redirected from a regular file counts.
		if (fstat(STDIN_FILENO, &st) != 0 || !S_ISREG(st.st_mode))
			return;
		path = "(standard input)";
	} else if (stat(path, &st) != 0) {
		return; // missing: reported when it is opened
	}
	if (nins == ins_cap) {
		ins_cap = ins_cap * 2 + 64;
		ins = realloc(ins, ins_cap * sizeof(in_id));
		if (ins == NULL)
			gxz_die("out of memory");
	}
	ins[nins].dev = st.st_dev;
	ins[nins].ino = st.st_ino;
	ins[nins].path = strdup(path);
	if (ins[nins].path == NULL)
		gxz_die("out of memory");
	++nins;
}


FILE *
gxz_out_open(const char *path)
{
	if (cur_f != NULL)
		gxz_die("internal error: two outputs open");
	if (strcmp(path, "-") == 0)
		return stdout;

	struct stat st;
	const bool exists = stat(path, &st) == 0;
	if (exists) {
		for (size_t i = 0; i < nins; ++i)
			if (ins[i].dev == st.st_dev && ins[i].ino == st.st_ino)
				gxz_die("%s: the output is the input file %s; "
					"nothing was written", path, ins[i].path);
		if (S_ISDIR(st.st_mode))
			gxz_die("%s: is a directory", path);
	}
	// A symbolic link is followed: its target is the destination (and
	// is replaced by rename like any regular file; the link stays).
	char *real = NULL;
	struct stat lst;
	if (lstat(path, &lst) == 0 && S_ISLNK(lst.st_mode)) {
		real = realpath(path, NULL);
		if (real == NULL)
			gxz_die("%s: symbolic link that cannot be resolved: %s",
					path, strerror(errno));
	}
	cur_dest = real != NULL ? real : strdup(path);
	if (cur_dest == NULL)
		gxz_die("out of memory");
	// Anything that exists and is not a regular file (a device, a FIFO)
	// is written in place.
	if (exists && !S_ISREG(st.st_mode)) {
		cur_f = fopen(cur_dest, "wb");
		if (cur_f == NULL)
			gxz_die("%s: %s", path, strerror(errno));
		return cur_f;
	}
	const size_t n = strlen(cur_dest) + 40;
	cur_tmp = malloc(n);
	if (cur_tmp == NULL)
		gxz_die("out of memory");
	snprintf(cur_tmp, n, "%s.gxz-tmp.%ld", cur_dest, (long)getpid());
	if (!cleanup_set) {
		atexit(&out_cleanup);
		cleanup_set = true;
	}
	// A replacement never has wider permissions than the file it
	// replaces (a new file gets the usual 0666 under the umask).
	const mode_t mode = exists ? (st.st_mode & 0777) : 0666;
	const int fd = open(cur_tmp, O_WRONLY | O_CREAT | O_EXCL, mode);
	if (fd >= 0 && exists)
		fchmod(fd, mode); // exactly the old mode, whatever the umask
	if (fd < 0) {
		const int err = errno;
		free(cur_tmp);
		cur_tmp = NULL;
		gxz_die("%s: cannot create the temporary output file next to "
				"it: %s", path, strerror(err));
	}
	cur_f = fdopen(fd, "wb");
	if (cur_f == NULL)
		gxz_die("%s: %s", cur_tmp, strerror(errno));
	return cur_f;
}


void
gxz_out_close(FILE *f)
{
	if (f == stdout) {
		if (fflush(f) != 0)
			gxz_die("write error: %s", strerror(errno));
		return;
	}
	if (f != cur_f)
		gxz_die("internal error: unknown output");
	cur_f = NULL;
	if (fclose(f) != 0)
		gxz_die("%s: write error: %s", cur_dest, strerror(errno));
	if (cur_tmp != NULL) {
		if (rename(cur_tmp, cur_dest) != 0)
			gxz_die("%s: %s", cur_dest, strerror(errno));
		free(cur_tmp);
		cur_tmp = NULL;
	}
	free(cur_dest);
	cur_dest = NULL;
}


void
gxz_out_discard(FILE *f)
{
	if (f == NULL || f == stdout || f != cur_f)
		return;
	cur_f = NULL;
	fclose(f);
	if (cur_tmp != NULL)
		unlink(cur_tmp);
	free(cur_tmp);
	cur_tmp = NULL;
	free(cur_dest);
	cur_dest = NULL;
}
