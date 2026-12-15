#!/usr/bin/env python3
"""Synthetic edge-case suite for gxz (AGENTS.md Section 4.3).

Builds small FASTA inputs covering gzip/raw mixes, CRLF multi-line records,
mixed case, IUPAC codes, N runs, arbitrary ASCII headers, empty sequences,
header-less and empty files, tiny lists, duplicate member names and
--batch-size, runs gxz at several thread counts and presets, and compares
the stock `xz -dc` output byte-for-byte with an independent Python model of
the normalization and ustar framing. Also extracts to disk with `tar -xf`.

Usage (from the xz-bact root):
    edge_suite.py <gxz> <xz-baseline> <workdir> [threads ...]
Exit status 0 iff every check passes.
"""

import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tarfile
import tempfile

GXZ, XZ, WORK = sys.argv[1], sys.argv[2], sys.argv[3]
THREADS = [int(t) for t in sys.argv[4:]] or [1, 4, 8]
MODES = [[], ["--fast"], ["--small"]]
failures = []
checks = 0


def normalize(data):
    out = bytearray()
    st = 0
    for line in data.split(b"\n"):
        if line.endswith(b"\r"):
            line = line[:-1]
        if not line:
            continue
        if line[:1] == b">":
            if st != 0:
                out += b"\n"
            out += line + b"\n"
            st = 1
        else:
            out += line.upper()
            st = 2
    if st != 0:
        out += b"\n"
    return bytes(out)


def member_name(path, prefix):
    base = os.path.basename(path)
    if base.endswith(".gz"):
        base = base[:-3]
    return f"{prefix}/{base}" if prefix else base


def ustar(members):
    out = bytearray()
    for name, data in members:
        info = tarfile.TarInfo(name=name)
        info.size = len(data)
        info.mode = 0o644
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mtime = 0
        info.type = tarfile.REGTYPE
        out += info.tobuf(format=tarfile.USTAR_FORMAT)
        out += data
        out += b"\0" * (-len(data) % 512)
    out += b"\0" * 1024
    return bytes(out)


def read_raw(path):
    data = open(path, "rb").read()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def check(cond, what):
    global checks
    checks += 1
    if not cond:
        failures.append(what)
        print("FAIL:", what)


def xz_dc(path):
    return subprocess.run([XZ, "-dc", path], capture_output=True, check=True).stdout


def blocks(path):
    out = subprocess.run([XZ, "--list", "--verbose", path],
                         capture_output=True, text=True, check=True).stdout
    s = b = None
    for line in out.splitlines():
        f = line.split()
        if len(f) == 2 and f[0] == "Streams:" and s is None:
            s = f[1]
        if len(f) == 2 and f[0] == "Blocks:" and b is None:
            b = f[1]
    return s, b


def run(args):
    return subprocess.run([GXZ] + args, capture_output=True)


def write(name, data):
    path = os.path.join(WORK, "in", name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    return path


def mutate(rng, seq, rate):
    b = bytearray(seq)
    for i in range(len(b)):
        if rng.random() < rate:
            b[i] = rng.choice(b"ACGT")
    return bytes(b)


def wrap(seq, width, eol=b"\n"):
    return eol.join(seq[i:i + width] for i in range(0, len(seq), width)) + eol


def main():
    # A fresh directory inside the caller's work directory, which is
    # never deleted itself.
    global WORK
    os.makedirs(WORK, exist_ok=True)
    WORK = tempfile.mkdtemp(prefix="edge.", dir=WORK)
    os.makedirs(os.path.join(WORK, "in"))
    rng = random.Random(20261129)
    genome = bytes(rng.choice(b"ACGT") for _ in range(180000))

    inputs = []
    # 1. CRLF, multi-line, mixed case, IUPAC (both cases), blank lines
    inputs.append(write("crlf_mixed.fa",
        b">Seq1 MiXeD Case header \t with tab\r\n" + wrap(b"acgtnACGTN" * 40, 60, b"\r\n")
        + b"\r\n>seq2 iupac\r\nRYSWKMBDHVryswkmbdhv\r\nNNNNnnnn\r\n\r\n"))
    # 2. gzip input (suffix must be stripped)
    inputs.append(write("zipped.fa.gz", gzip.compress(
        b">gz1 some description\n" + wrap(genome[:70000].lower(), 80)
        + b">gz2\n" + wrap(genome[70000:90000], 70))))
    # 3. N homopolymers and long runs
    inputs.append(write("nruns.fa",
        b">n1\n" + b"N" * 5000 + b"\n>n2\n" + genome[:300] + b"N" * 777 + genome[300:900]
        + b"\n>n3\n" + b"A" * 3000 + b"T" * 12 + b"\n"))
    # 4. arbitrary ASCII headers, '>' alone, header-only records (empty sequences)
    inputs.append(write("headers.fasta",
        b">\n" + b">!\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~ 0123456789\n" + b"ACGT\n"
        + b">empty1\n>empty2\n\n>last has no sequence\n"))
    # 5. no trailing newline, sequence before any header
    inputs.append(write("noeol.fna", b"ACGTACGTAC\nGGGG\n>h\nacgt"))
    # 6. empty file and header-only file
    inputs.append(write("empty.fa", b""))
    inputs.append(write("onlyheader.fa", b">only"))
    # 7. multi-member gzip
    inputs.append(write("multi.fna.gz",
        gzip.compress(b">m1\nACGTTGCA\n") + gzip.compress(b">m2\nacgtacgt\ntt\n")))
    # 8. related genomes: exercises anchors, SNP bridging, contig headers
    for g in range(6):
        seq = mutate(rng, genome, 0.002 * g)
        rec = bytearray()
        pos = 0
        ci = 1
        while pos < len(seq):
            ln = rng.randint(2000, 60000)
            rec += b">S%04d.contig%05d len=%d cov=%.1f\n" % (g, ci, min(ln, len(seq) - pos),
                                                           rng.uniform(10, 60))
            rec += wrap(seq[pos:pos + ln], 60 if g % 2 else 10 ** 9)
            pos += ln
            ci += 1
        inputs.append(write("rel%d.fa" % g, bytes(rec)))
    # 9. unexpected characters in sequence lines (kept, ASCII lowercase uppercased)
    inputs.append(write("odd.fa", b">odd\nAC-GT*acgu.xyz\n>odd2\n1234 acgt\n"))

    raw = {p: read_raw(p) for p in inputs}

    def expect(paths, prefix):
        return ustar([(member_name(p, prefix), normalize(raw[p])) for p in paths])

    listfile = os.path.join(WORK, "all.list")
    with open(listfile, "wb") as fh:
        fh.write(b"\n".join(p.encode() for p in inputs[:3]) + b"\r\n\n"
                 + b"\n".join(p.encode() for p in inputs[3:]) + b"\n")

    for t in THREADS:
        for mode in MODES:
            tagm = (mode[0] if mode else "default") + " -T%d" % t
            # FOFN, with and without -d
            for prefix in ("", "my_dir__01"):
                out = os.path.join(WORK, "o.tar.xz")
                args = mode + ["-T", str(t)] + (["-d", prefix + "/"] if prefix else []) + [listfile, out]
                r = run(args)
                check(r.returncode == 0, f"{tagm} list prefix='{prefix}': exit {r.returncode} {r.stderr[-200:]}")
                if r.returncode == 0:
                    check(xz_dc(out) == expect(inputs, prefix), f"{tagm} list prefix='{prefix}': content")
                    check(blocks(out) == ("1", "1"), f"{tagm} list prefix='{prefix}': streams/blocks")
            # -o with positional genomes; --threads= and --dir= spellings
            out = os.path.join(WORK, "o2.tar.xz")
            r = run(mode + ["--threads=%d" % t, "--dir=px", "-o", out] + inputs[:5])
            check(r.returncode == 0 and xz_dc(out) == expect(inputs[:5], "px"), f"{tagm} -o positional")
            # -i single genome (tiny list: 1 genome under -T<N>)
            for p in (inputs[0], inputs[5], inputs[8]):
                r = run(mode + ["-T%d" % t, "-i", p, out])
                check(r.returncode == 0 and xz_dc(out) == expect([p], ""), f"{tagm} -i {os.path.basename(p)}")
            # two genomes (fewer than N)
            r = run(mode + ["-T%d" % t, "-o", out, inputs[8], inputs[9]])
            check(r.returncode == 0 and xz_dc(out) == expect(inputs[8:10], ""), f"{tagm} two genomes")
            # stdout
            r = run(mode + ["-T%d" % t, "-d", "s", listfile, "-"])
            got = subprocess.run([XZ, "-dc"], input=r.stdout, capture_output=True).stdout
            check(r.returncode == 0 and got == expect(inputs, "s"), f"{tagm} stdout")

        # batching: soft limit, numbered archives, per-batch directory prefix
        for limit in ("0.02M", "20K", "1"):
            bdir = os.path.join(WORK, "batch")
            shutil.rmtree(bdir, ignore_errors=True)
            os.makedirs(bdir)
            r = run(["-T%d" % t, "--batch-size", limit, "-d", "bd", listfile, os.path.join(bdir, "set.tar.xz")])
            check(r.returncode == 0, f"-T{t} batch {limit}: exit")
            names = sorted(os.listdir(bdir))
            check(names == ["set__%04d.tar.xz" % (i + 1) for i in range(len(names))] and names,
                  f"-T{t} batch {limit}: names {names[:3]}")
            payload = bytearray()
            members = []
            for i, n in enumerate(names):
                path = os.path.join(bdir, n)
                check(blocks(path) == ("1", "1"), f"-T{t} batch {limit}: {n} streams/blocks")
                with tarfile.open(fileobj=__import__("io").BytesIO(xz_dc(path))) as tf:
                    for m in tf.getmembers():
                        check(m.name.startswith("bd__%04d/" % (i + 1)), f"-T{t} batch {limit}: member dir {m.name}")
                        members.append(m.name.split("/", 1)[1])
                        payload += tf.extractfile(m).read()
                if limit != "1":
                    check(i == len(names) - 1 or os.path.getsize(path) >= 20000,
                          f"-T{t} batch {limit}: {n} below the soft limit")
            check(members == [member_name(p, "") for p in inputs], f"-T{t} batch {limit}: member order")
            check(bytes(payload) == b"".join(normalize(raw[p]) for p in inputs), f"-T{t} batch {limit}: payload")
            if limit == "1":
                check(len(names) == 1, f"-T{t} batch 1M: single archive")
            else:
                check(len(names) > 1, f"-T{t} batch {limit}: several archives")

    # duplicate member names must fail before any output is written
    dup = write("sub/crlf_mixed.fa.gz", gzip.compress(b">x\nAC\n"))
    out = os.path.join(WORK, "dup.tar.xz")
    r = run(["-o", out, inputs[0], dup])
    check(r.returncode != 0 and not os.path.exists(out), "duplicate member names rejected without output")
    r = run(["--batch-size", "1", "-o", os.path.join(WORK, "dupb.tar.xz"), inputs[0], dup])
    check(r.returncode != 0 and not os.path.exists(os.path.join(WORK, "dupb__0001.tar.xz")),
          "duplicate member names rejected (batch mode)")
    # missing input: non-zero exit, no truncated archive left
    out = os.path.join(WORK, "missing.tar.xz")
    r = run(["-o", out, inputs[0], os.path.join(WORK, "does-not-exist.fa")])
    check(r.returncode != 0 and not os.path.exists(out), "missing input fails without output")
    # gzip: zero padding after the last member is accepted, any other
    # trailing byte (such as the first byte of a cut second member) is not
    gz = gzip.compress(b">g\n" + genome[:5000] + b"\n")
    for label, tail, ok in (("zero padding", b"\0" * 512, True),
                            ("first byte of a second member", b"\x1f", False),
                            ("trailing text", b"x", False),
                            ("second member", gzip.compress(b">h\nACGT\n"), True)):
        p = os.path.join(WORK, "in", "tail.fa.gz")
        open(p, "wb").write(gz + tail)
        out = os.path.join(WORK, "tail.tar.xz")
        if os.path.exists(out):
            os.remove(out)
        r = run(["-o", out, p])
        check((r.returncode == 0 and os.path.exists(out)) if ok
              else (r.returncode != 0 and not os.path.exists(out)),
              f"gzip followed by {label}: {'accepted' if ok else 'rejected without output'}")

    # full disk extraction with tar -xf
    out = os.path.join(WORK, "disk.tar.xz")
    r = run(["-T%d" % THREADS[-1], "-d", "ex", listfile, out])
    xdir = os.path.join(WORK, "extract")
    os.makedirs(xdir)
    subprocess.run(["tar", "-xf", out, "-C", xdir], check=True)
    for p in inputs:
        got = open(os.path.join(xdir, member_name(p, "ex")), "rb").read()
        check(got == normalize(raw[p]), f"tar -xf {os.path.basename(p)}")
    check(len(os.listdir(os.path.join(xdir, "ex"))) == len(inputs), "tar -xf member count")

    digest = hashlib.sha256(expect(inputs, "")).hexdigest()[:16]
    print(f"edge suite: {checks - len(failures)}/{checks} checks passed "
          f"(threads {THREADS}, reference tar sha256 {digest})")
    shutil.rmtree(WORK, ignore_errors=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
