#!/usr/bin/env python3
"""Synthetic edge-case suite for gxz (AGENTS.md 4.3).

Builds synthetic genome files, runs gxz at several thread counts with and
without -d, extracts with stock xz + tar to disk, and compares every member
against an independent Python reference normalizer. Also checks duplicate
member names (must fail without output) and --batch-size splitting.

Usage: edge_suite.py <gxz> <xz> <workdir>
"""
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tarfile

GXZ, XZ, WORK = sys.argv[1], sys.argv[2], sys.argv[3]
rng = random.Random(20261129)
fails = []


def ref_normalize(data: bytes) -> bytes:
    """Independent reference of the MiniPhy normalization rules."""
    out = bytearray()
    in_record = False
    have_seq = False
    for line in data.split(b"\n"):
        if line.startswith(b">"):
            if have_seq or in_record:
                out += b"\n"
            if line.endswith(b"\r"):
                line = line[:-1]
            out += line + b"\n"
            in_record, have_seq = True, False
        else:
            seq = bytes(c for c in line if c not in b" \t\r\v\f\n")
            seq = seq.upper() if seq else seq
            # upper() only touches ASCII letters
            if seq:
                out += seq
                have_seq = True
    if have_seq or in_record:
        out += b"\n"
    return bytes(out)


def dna(n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def mutate(s, rate=0.01):
    out = []
    for c in s:
        r = rng.random()
        if r < rate / 3:
            out.append(rng.choice("ACGT"))
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c + rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def wrap(s, w):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w)) if s else ""


def build_inputs(d):
    os.makedirs(d, exist_ok=True)
    base = dna(60000)
    files = []
    # 1. plain normalized genome (2 contigs)
    g = ">g1.contig1 len=30000 cov=12.5\n%s\n>g1.contig2 len=30000\n%s\n" % (
        base[:30000], base[30000:])
    files.append(("g1.fa", g.encode(), False))
    # 2. gzipped related genome, multi-line, CRLF
    s = mutate(base)
    g = ">g2 contig_A CRLF test\r\n" + wrap(s[:25000], 70).replace("\n", "\r\n") + \
        "\r\n>g2 contig_B\r\n" + wrap(s[25000:], 61).replace("\n", "\r\n") + "\r\n"
    files.append(("g2.fa.gz", g.encode(), True))
    # 3. mixed case sequence with case-preserved header, blank lines inside
    s = mutate(base, 0.02)
    mixed = "".join(c.lower() if rng.random() < 0.4 else c for c in s)
    g = ">G3 MixedCase Header !@#$%%^&*()_+{}|:<>? ~`\n" + wrap(mixed[:20000], 80) + \
        "\n\n" + wrap(mixed[20000:], 80) + "\n"
    files.append(("g3.fasta", g.encode(), False))
    # 4. IUPAC codes, lowercase IUPAC, N homopolymers, odd characters
    iupac = "RYSWKMBDHVryswkmbdhv"
    s = list(mutate(base, 0.01))
    for _ in range(300):
        s[rng.randrange(len(s))] = rng.choice(iupac)
    s = "".join(s)
    s = s[:10000] + "N" * 5000 + s[10000:20000] + "n" * 777 + s[20000:] + "-*."
    g = ">g4 iupac and N runs\n" + wrap(s, 100) + "\n"
    files.append(("g4.fna", g.encode(), False))
    # 5. empty sequences, header-only records, missing final newline,
    #    leading headerless sequence, tabs/spaces inside sequence
    g = "acgtnnACGT  ac\tgt\n>empty1\n>empty2\r\n\n>g5 real\n" + \
        wrap(mutate(base[:5000]), 50) + "\n>trailing empty"
    files.append(("g5.fa", g.encode(), False))
    # 6. arbitrary 8-bit header bytes, very long header line
    hdr = b">" + bytes(rng.randrange(32, 256) for _ in range(3000)) + b"\n"
    g = hdr + mutate(base[10000:40000]).encode() + b"\n"
    files.append(("g6_long_header.fa", g, False))
    # 7. tiny genome
    files.append(("tiny.fa", b">t\nACGT\n", False))
    # 7b. long novel sequence (literal runs > 65,535 bytes in parallel parsers)
    g = ">novel\n" + dna(150000) + "\n"
    files.append(("novel_long.fa", g.encode(), False))
    # 8. completely empty file
    files.append(("empty.fa", b"", False))
    paths = []
    for name, data, gz in files:
        p = os.path.join(d, name)
        if gz:
            with gzip.open(p, "wb") as fh:
                fh.write(data)
        else:
            with open(p, "wb") as fh:
                fh.write(data)
        paths.append(p)
    return paths


def run(cmd, **kw):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, **kw)


def member_name(path, prefix):
    b = os.path.basename(path)
    if b.endswith(".gz"):
        b = b[:-3]
    return f"{prefix}/{b}" if prefix else b


def read_raw(p):
    if p.endswith(".gz"):
        with gzip.open(p, "rb") as fh:
            return fh.read()
    with open(p, "rb") as fh:
        return fh.read()


def check_archive(arc, paths, prefix, tag):
    xdir = arc + ".x"
    shutil.rmtree(xdir, ignore_errors=True)
    os.makedirs(xdir)
    r = run(f"'{XZ}' -dc '{arc}' | tar -xf - -C '{xdir}'", shell=True)
    if r.returncode:
        fails.append(f"{tag}: extraction failed: {r.stderr[:200]!r}")
        return
    lv = run([XZ, "-lv", arc]).stdout.decode()
    if "Blocks:            1" not in lv and "Blocks: 1" not in lv.replace("  ", " "):
        blocks = [l for l in lv.splitlines() if "Blocks:" in l]
        if not blocks or blocks[0].split()[-1] != "1":
            fails.append(f"{tag}: not a single block")
    names = run(f"'{XZ}' -dc '{arc}' | tar -tf -", shell=True).stdout.decode().split()
    exp = [member_name(p, prefix) for p in paths]
    if names != exp:
        fails.append(f"{tag}: member list mismatch {names} vs {exp}")
    for p in paths:
        m = member_name(p, prefix)
        got = open(os.path.join(xdir, m), "rb").read()
        want = ref_normalize(read_raw(p))
        if got != want:
            fails.append(f"{tag}: content mismatch for {m} ({len(got)} vs {len(want)} B)")
    shutil.rmtree(xdir, ignore_errors=True)


def main():
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    paths = build_inputs(os.path.join(WORK, "in"))
    lst = os.path.join(WORK, "list.txt")
    with open(lst, "w") as fh:
        fh.write("\n".join(paths) + "\n\n")
    ntests = 0
    for prefix in ("", "edge_dir"):
        for t in (1, 4, 8):
            for mode in ("--fast", "--small", None):
                arc = os.path.join(WORK, f"out_t{t}_{mode or 'def'}_{prefix or 'nod'}.tar.xz")
                cmd = [GXZ, f"-T{t}"] + ([mode] if mode else []) + \
                      (["-d", prefix] if prefix else []) + [lst, arc]
                r = run(cmd)
                ntests += 1
                tag = " ".join(cmd[1:-2])
                if r.returncode:
                    fails.append(f"{tag}: exit {r.returncode}: {r.stderr[:300]!r}")
                    continue
                check_archive(arc, paths, prefix, tag)
    # tiny lists: 1 genome and < N genomes, direct -i/-o inputs, stdout
    for t in (1, 4, 8):
        arc = os.path.join(WORK, f"one_t{t}.tar.xz")
        r = run([GXZ, f"-T{t}", "-i", paths[0], arc])
        ntests += 1
        if r.returncode:
            fails.append(f"-i single T{t}: exit {r.returncode}")
        else:
            check_archive(arc, paths[:1], "", f"-i single T{t}")
        arc = os.path.join(WORK, f"three_t{t}.tar.xz")
        r = run([GXZ, f"-T{t}", "-d", "x/", "-o", arc] + paths[:3])
        ntests += 1
        if r.returncode:
            fails.append(f"-o three T{t}: exit {r.returncode}")
        else:
            check_archive(arc, paths[:3], "x", f"-o three T{t}")
        arc = os.path.join(WORK, f"stdout_t{t}.tar.xz")
        with open(arc, "wb") as fh:
            r = subprocess.run([GXZ, f"-T{t}", lst, "-"], stdout=fh, stderr=subprocess.PIPE)
        ntests += 1
        if r.returncode:
            fails.append(f"stdout T{t}: exit {r.returncode}")
        else:
            check_archive(arc, paths, "", f"stdout T{t}")
    # duplicate member names must fail before writing output
    d2 = os.path.join(WORK, "dup")
    os.makedirs(d2)
    shutil.copy(paths[0], os.path.join(d2, "g1.fa"))
    with gzip.open(os.path.join(d2, "g7.fa.gz"), "wb") as fh:
        fh.write(b">x\nACGT\n")
    with open(os.path.join(d2, "g7.fa"), "wb") as fh:
        fh.write(b">y\nACGT\n")
    for dups in ([paths[0], os.path.join(d2, "g1.fa")],
                 [os.path.join(d2, "g7.fa.gz"), os.path.join(d2, "g7.fa")]):
        arc = os.path.join(WORK, "dup.tar.xz")
        if os.path.exists(arc):
            os.remove(arc)
        r = run([GXZ, "-o", arc] + dups)
        ntests += 1
        if r.returncode == 0 or os.path.exists(arc):
            fails.append(f"duplicate names not rejected: {dups}")
    # --batch-size: tiny threshold forces several batches; order preserved
    for t in (1, 4, 8):
        pre = os.path.join(WORK, f"batch_t{t}")
        r = run([GXZ, f"-T{t}", "--batch-size", "0.005", "-d", "bd", lst, pre + ".tar.xz"])
        ntests += 1
        if r.returncode:
            fails.append(f"batch T{t}: exit {r.returncode} {r.stderr[:200]!r}")
            continue
        k, got_paths, allnames = 1, [], []
        cat = bytearray()
        while os.path.exists(f"{pre}__{k:04d}.tar.xz"):
            arc = f"{pre}__{k:04d}.tar.xz"
            names = run(f"'{XZ}' -dc '{arc}' | tar -tf -", shell=True).stdout.decode().split()
            for nm in names:
                if not nm.startswith(f"bd__{k:04d}/"):
                    fails.append(f"batch T{t}: bad member prefix {nm}")
            allnames += [nm.split("/", 1)[1] for nm in names]
            cat += run(f"'{XZ}' -dc '{arc}' | tar -xOf -", shell=True).stdout
            lv = run([XZ, "-lv", arc]).stdout.decode()
            bl = [l for l in lv.splitlines() if l.strip().startswith("Blocks:")]
            if not bl or bl[0].split()[-1] != "1":
                fails.append(f"batch T{t}: {arc} not single-block")
            k += 1
        want = b"".join(ref_normalize(read_raw(p)) for p in paths)
        if allnames != [member_name(p, "") for p in paths]:
            fails.append(f"batch T{t}: names/order {allnames}")
        if bytes(cat) != want:
            fails.append(f"batch T{t}: concatenated payload mismatch")
        if k <= 2:
            fails.append(f"batch T{t}: expected several batches, got {k - 1}")
    print(f"edge suite: {ntests} runs, {len(fails)} failures")
    for f in fails:
        print("FAIL:", f)
    sys.exit(1 if fails else 0)


main()
