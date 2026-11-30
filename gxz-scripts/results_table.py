#!/usr/bin/env python3
"""Markdown rows for log Section 0 from tbench results + shared baselines.

Usage: results_table.py <results.tsv> <baseline dir> <commit> [mode:T ...]
results.tsv rows (tbench.sh): target mode T bytes real_s load1 max_ram_kb sha mem blocks
Takes the last row per (target, mode, T). Baseline size/time from the
shared archives and the first xz.9.t1.<target>.c row of timings.tsv.
"""
import os
import sys

res, bdir, commit = sys.argv[1], sys.argv[2], sys.argv[3]
want = [tuple(a.split(":")) for a in sys.argv[4:]] or [("fast", "1"), ("small", "1")]
order = ["mpneumo_01", "spneumo_13", "mtb_13", "salmonella_46", "ecoli_23",
         "kpneumo_04", "dustbin_01"]
ngen = {"mpneumo_01": 140, "spneumo_13": 3517, "mtb_13": 727,
        "salmonella_46": 1871, "ecoli_23": 749, "kpneumo_04": 1621,
        "dustbin_01": 1000}
short = {t: t.split("_")[0] for t in order}

last = {}
for line in open(res):
    f = line.rstrip("\n").split("\t")
    if len(f) < 10:
        continue
    last[(f[0], f[1], f[2])] = f

btime = {}
hdr = None
for line in open(os.path.join(bdir, "timings.tsv")):
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
        continue
    row = dict(zip(hdr, f))
    exp = row.get("experiment", "")
    if exp.startswith("xz.9.t1.") and exp.endswith(".c"):
        t = exp.split(".")[3]
        btime.setdefault(t, float(row["real_s"]))

for mode, T in want:
    for t in order:
        r = last.get((t, mode, T))
        if not r:
            continue
        size, real, load, ram = int(r[3]), float(r[4]), r[5], int(r[6])
        ok = "OK" if r[7] == "SHA_OK" and r[8] == "MEM_OK" else "FAIL"
        bfile = os.path.join(bdir, f"baseline_{short[t]}.tar.xz")
        bsize = os.path.getsize(bfile)
        bt = btime.get(short[t])
        gps = ngen[t] / real
        sp = f"{bt / real:.0f}x" if bt else "–"
        delta = 100.0 * (size / bsize - 1)
        print(f"| `{t}` | `--{mode} -T{T}` | `{commit}` | {real:.2f} | {load} | "
              f"{gps:.3g} | {sp} | {size:,} | {delta:+.2f}% | {ram / 1000:.0f} MB | {ok} |")
