#!/usr/bin/env python3
"""Print the final benchmark tables of the engineering log (AGENTS.md
Section 5, item 4) from the timing records of scripts/timed_run.sh.

Usage (from the xz-bact root): final_table.py <tag>

One table per collection: xz-baseline -9 -T1, bxz presets and thread
counts, and the mbgc2 / agc reference rows that exist in
benchmarking-files/baseline/timings.tsv. Every timing is a single run
(n=1): the most recent run of the experiment, or the most recent one
started before the datetime in BXZ_CUTOFF ("YYYY-MM-DD HH:MM") when that
environment variable is set; reference rows use the first run on record.
Sizes are read from the archives. Where the shared xz-baseline archive is
missing on this host, its size measured on another host is used (archive
bytes are deterministic; marked with a section sign); a missing baseline
timing gives "n/a" speed-ups.
"""

import csv
import os
import sys

DATASETS = {
    "mpneumo": (140, 115783378, "mycoplasma_pneumoniae__01"),
    "spneumo": (3517, 7300825348, "streptococcus_pneumoniae__13"),
    "mtb": (727, 3461186462, "mycobacterium_tuberculosis__13"),
    "salmonella": (1871, 8967558227, "salmonella_enterica__46"),
    "ecoli": (749, 3899073536, "escherichia_coli__23"),
    "kpneumo": (1621, 9228195786, "klebsiella_pneumoniae__04"),
    "dustbin": (1000, 3803461950, "dustbin__01"),
}


# make_ustar.py | xz-baseline -9 -T1 archive bytes (identical on every host).
BASE_SIZE = {
    "mpneumo": 965988,
    "spneumo": 24222620,
    "mtb": 55706512,
    "salmonella": 59150132,
    "ecoli": 50110396,
    "kpneumo": 84764332,
    "dustbin": 289071628,
}


def load(path, cutoff="9999"):
    runs = {}
    if os.path.exists(path):
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                # The cutoff applies to compression runs only.
                if r.get("status") == "ok" and (r["datetime"] < cutoff
                        or not r["experiment"].endswith(".c")):
                    runs.setdefault(r["experiment"], []).append(r)
    return runs


def fmt_row(label, size, raw, ngen, bsize, mark, c, d, btime):
    ratio = f"{raw / size:.1f}x" if size else "–"
    mb = f"{size / 1e6:.3f}" if size else "–"
    kbg = f"{size / 1e3 / ngen:.2f}" if size else "–"
    delta = f"{100.0 * (size / bsize - 1):+.2f}%{mark}" if size and bsize else "–"
    if c:
        ct = float(c["real_s"])
        ctime = f"{ct:.2f}"
        spg = f"{ct / ngen:.4f}"
        gps = f"{ngen / ct:.1f}"
        sp = f"{btime / ct:.1f}x" if btime else "n/a"
        mbs = f"{raw / 1e6 / ct:.1f}"
        cmem = f"{float(c['max_ram_kb']) / 1e3:.0f}"
        load1 = c["load1"]
    else:
        ctime = spg = gps = sp = mbs = cmem = "–"
        load1 = "–"
    if d:
        dtime = f"{float(d['real_s']):.2f}"
        dmem = f"{float(d['max_ram_kb']) / 1e3:.0f}"
    else:
        dtime = dmem = "–"
    return (f"| {label} | {ratio} | {mb} | {kbg} | {delta} | {ctime} | {load1} "
            f"| {spg} | {gps} | {sp} | {mbs} | {dtime} | {cmem} | {dmem} |")


def main():
    tag = sys.argv[1]
    out = f"benchmarking-files/{tag}"
    base = "benchmarking-files/baseline"
    mine = {k: v[-1] for k, v in load(f"{out}/timings.tsv",
            os.environ.get("BXZ_CUTOFF", "9999")).items()}
    ref = {k: v[0] for k, v in load(f"{base}/timings.tsv").items()}

    for ds, (ngen, raw, zen) in DATASETS.items():
        barch = f"{base}/baseline_{ds}.tar.xz"
        if os.path.exists(barch):
            bsize, mark = os.path.getsize(barch), ""
        else:
            bsize, mark = BASE_SIZE[ds], "§"
        bc = ref.get(f"xz.9.t1.{ds}.c")
        bd = ref.get(f"xz.9.t1.{ds}.d")
        btime = float(bc["real_s"]) if bc else None

        print(f"\n**`{ds}`** ({ngen:,} genomes, {raw:,} B raw FASTA)\n")
        print("| Tool / mode | `ratio` | MB | kB/genome | Δ size | `ctime` (s) | `load1` "
              "| sec/genome | genomes/s | Speedup | MB/s | `dtime` (s) | `cmem` (MB) | `dmem` (MB) |")
        print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        print(fmt_row("`xz-baseline -9 -T1`" + ("" if not mark else " (size§)"),
                      bsize, raw, ngen, bsize, "", bc, bd, btime))
        for mode in ("fast", "small", "default"):
            for thr in (1, 2, 4, 5, 8):
                c = mine.get(f"bxz.{mode}.t{thr}.{ds}.c")
                if not c:
                    continue
                ar = f"{out}/opt_{mode}_t{thr}_{ds}.tar.xz"
                size = os.path.getsize(ar) if os.path.exists(ar) else 0
                flag = f"--{mode} " if mode != "default" else ""
                print(fmt_row(f"`bxz {flag}-T{thr}`", size, raw, ngen, bsize, mark,
                              c, mine.get(f"bxz.{mode}.t{thr}.{ds}.d"), btime))
        for exp in sorted(ref):
            f = exp.split(".")
            if f[-1] != "c" or f[-2] != ds or f[0] not in ("mbgc2", "agc"):
                continue
            if f[0] == "mbgc2":
                ar = f"{base}/ref_{ds}.{f[1]}.{f[2]}.mbgc"
                label = f"`mbgc2 -m {f[1][1:]} -t {f[2][1:]}`"
            else:
                ar = f"{base}/ref_{ds}.{f[1]}.agc"
                label = f"`agc -t {f[1][1:]}`"
            size = os.path.getsize(ar) if os.path.exists(ar) else 0
            print(fmt_row(label, size, raw, ngen, bsize, mark, ref[exp],
                          ref.get(exp[:-1] + "d"), btime))


if __name__ == "__main__":
    main()
