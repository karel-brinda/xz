#!/usr/bin/env python3
"""Print the 'Current results' Markdown table of the engineering log from
benchmarking-files/<tag>/timings.tsv (scripts/timed_run.sh) and verify.tsv
(src/gxz/bench/run_timed.sh). Run from the xz-bact root.

Usage: status_table.py <tag> <commit-sha> [experiment-prefix ...]

Timings are single runs (AGENTS.md Section 4.3, "one run"): the row shows
the most recent run of each experiment, or the most recent run started
before the datetime in the environment variable BXZ_CUTOFF
("YYYY-MM-DD HH:MM") when it is set. All runs stay in timings.tsv.

Baseline sizes and times come from benchmarking-files/baseline/ when the
shared archive / timing row exists on this host. Archive bytes are
deterministic across hosts (AGENTS.md Section 3.5), so a missing shared
archive is replaced by the size measured on another host (BASE_SIZE,
engineering log Section 1.4; marked with a section sign). A missing
baseline timing gives "n/a": speed-ups are host-specific.
"""

import csv
import os
import statistics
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
ORDER = list(DATASETS)

# make_ustar.py | xz-baseline -9 -T1 archive bytes (host macbookpro-praskly,
# 2026-11-30; identical on every host).
BASE_SIZE = {
    "mpneumo": 965988,
    "spneumo": 24222620,
    "mtb": 55706512,
    "salmonella": 59150132,
    "ecoli": 50110396,
    "kpneumo": 84764332,
    "dustbin": 289071628,
}


def read_tsv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    tag, sha = sys.argv[1], sys.argv[2]
    prefixes = sys.argv[3:]
    out = f"benchmarking-files/{tag}"
    base = "benchmarking-files/baseline"

    cutoff = os.environ.get("BXZ_CUTOFF", "9999")
    runs = {}
    for r in read_tsv(f"{out}/timings.tsv"):
        if r.get("status") != "ok" or r["datetime"] >= cutoff:
            continue
        runs.setdefault(r["experiment"], []).append(r)

    verify = {}
    vpath = f"{out}/verify.tsv"
    if os.path.exists(vpath):
        for line in open(vpath):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                verify[f[0]] = (int(f[1]), f[2])

    base_time = {}
    for r in read_tsv(f"{base}/timings.tsv"):
        if r.get("status") == "ok" and r["experiment"] not in base_time:
            base_time[r["experiment"]] = float(r["real_s"])

    print("| Collection | Mode | Commit | `ctime` (s) | n | `load1` | genomes/s "
          "| Speedup | Archive (B) | Δ size | `cmem` (MB) | SHA-256 |")
    print("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    # The tool was called gxz until 2026-11-29: a bxz row supersedes the
    # gxz row of the same mode, thread count and collection.
    names = [e for e in runs if e.split(".")[0] in ("gxz", "bxz")
             and not (e.startswith("gxz.") and "bxz." + e[4:] in runs)]
    for exp in sorted(names, key=lambda e: (e.split(".")[1], e.split(".")[2],
                                            ORDER.index(e.split(".")[3]))):
        if prefixes and not any(exp.startswith(p) for p in prefixes):
            continue
        tool, mode, thr, ds, kind = exp.split(".")
        if kind != "c" or tool not in ("gxz", "bxz"):
            continue
        rows = runs[exp]
        real = float(rows[-1]["real_s"])
        load = rows[-1]["load1"]
        ram = float(rows[-1]["max_ram_kb"]) / 1000.0
        ngen = DATASETS[ds][0]
        bexp = f"xz.9.t1.{ds}.c"
        speed = f"{base_time[bexp] / real:.1f}x" if bexp in base_time else "n/a"
        size, ok = verify.get(exp, (0, "not verified"))
        barch = f"{base}/baseline_{ds}.tar.xz"
        mark = ""
        if os.path.exists(barch):
            bsize = os.path.getsize(barch)
        else:
            bsize = BASE_SIZE[ds]
            mark = "§"
        delta = f"{100.0 * (size / bsize - 1):+.2f}%{mark}" if size else "n/a"
        flag = "--" + mode if mode != "default" else "default"
        print(f"| `{ds}` | `{flag} -T{thr[1:]}` | `{sha}` | {real:.2f} | 1 "
              f"| {load} | {ngen / real:.1f} | {speed} | {size:,} | {delta} "
              f"| {ram:.0f} | {ok} |")


if __name__ == "__main__":
    main()
