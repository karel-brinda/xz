#!/usr/bin/env python3
# SPDX-License-Identifier: 0BSD
"""Binds the stock references of BMS superstrings (B9, BMM) to their input.

A reference is valid for a superstring only if it decodes to the bytes
that gxz stores: the superstring with ASCII a-z in upper case (AGENTS.md,
Sections 2.2 and 5.2). The file name alone does not show that, so each
reference has a sidecar with the SHA-256 of its decoded bytes:

  <reference>.sha256               digest, then size and mtime of the reference
  <superstring>.upper.sha256       digest of the uppercase superstring (cache),
                                   then size and mtime of the superstring

A sidecar is trusted only while the size and mtime in it are those of the
file; otherwise the digest is computed again (input) or the reference
counts as unbound.

Usage:
  ms_refsum.py input <superstring>
      print the SHA-256 of the uppercase superstring
  ms_refsum.py bind <xz> <reference.xz> <superstring>
      decode the reference with <xz> -dc, require the digest of the
      uppercase superstring and write the sidecar; exit 1 on a mismatch
      or a decoding error (no sidecar is written)
  ms_refsum.py check <reference.xz> <superstring>
      exit 0 if the reference is bound to this input (nothing is decoded),
      1 otherwise, with the reason on stderr
"""
import hashlib
import os
import subprocess
import sys

CHUNK = 1 << 22


def sig(path):
    st = os.stat(path)
    return "%d %d" % (st.st_size, st.st_mtime_ns)


def read_sidecar(path, target):
    """The digest in a sidecar, or None if it is absent or stale."""
    try:
        with open(path) as f:
            lines = f.read().split("\n")
    except OSError:
        return None
    if len(lines) < 2 or len(lines[0]) != 64 or lines[1] != sig(target):
        return None
    return lines[0]


def write_sidecar(path, digest, target):
    tmp = "%s.tmp.%d" % (path, os.getpid())
    with open(tmp, "w") as f:
        f.write("%s\n%s\n" % (digest, sig(target)))
    os.replace(tmp, path)


def input_digest(superstr):
    side = superstr + ".upper.sha256"
    d = read_sidecar(side, superstr)
    if d is not None:
        return d
    before = sig(superstr)
    h = hashlib.sha256()
    with open(superstr, "rb") as f:
        while True:
            b = f.read(CHUNK)
            if not b:
                break
            h.update(b.upper())  # bytes.upper() changes ASCII a-z only
    if sig(superstr) != before:
        sys.exit("%s: changed while being read" % superstr)
    d = h.hexdigest()
    try:
        write_sidecar(side, d, superstr)
    except OSError:
        pass  # a cache only
    return d


def decoded_digest(xz, ref):
    env = dict(os.environ, XZ_OPT="", XZ_DEFAULTS="")
    p = subprocess.Popen([xz, "-dc", ref], stdout=subprocess.PIPE, env=env)
    h = hashlib.sha256()
    while True:
        b = p.stdout.read(CHUNK)
        if not b:
            break
        h.update(b)
    if p.wait() != 0:
        sys.exit("%s: %s -dc failed (status %d)" % (ref, xz, p.returncode))
    return h.hexdigest()


def main(argv):
    if len(argv) == 3 and argv[1] == "input":
        print(input_digest(argv[2]))
        return 0
    if len(argv) == 5 and argv[1] == "bind":
        xz, ref, superstr = argv[2:5]
        want = input_digest(superstr)
        got = decoded_digest(xz, ref)
        if got != want:
            sys.stderr.write("%s: decodes to %s, but the uppercase %s is %s: "
                             "not a reference for this input\n" % (ref, got, superstr, want))
            return 1
        write_sidecar(ref + ".sha256", got, ref)
        print("%s  %s" % (got, ref))
        return 0
    if len(argv) == 4 and argv[1] == "check":
        ref, superstr = argv[2:4]
        got = read_sidecar(ref + ".sha256", ref)
        if got is None:
            sys.stderr.write("%s: not bound to an input (no current %s.sha256; "
                             "run ms_refsum.py bind)\n" % (ref, ref))
            return 1
        want = input_digest(superstr)
        if got != want:
            sys.stderr.write("%s: bound to %s, but the uppercase %s is %s\n" % (ref, got, superstr, want))
            return 1
        return 0
    sys.stderr.write(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
