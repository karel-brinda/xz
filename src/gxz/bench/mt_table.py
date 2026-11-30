#!/usr/bin/env python3
"""Print the continuous-dictionary parallel table of the engineering log
(AGENTS.md Section 5, item 4) for one preset from the timing records of
scripts/timed_run.sh and the archives written by run_timed.sh.

Usage (from the xz-bact root): mt_table.py <tag> <mode> <J> [postcheck-output]

Columns: -T1 / -T4 / -T<J> single-run wall times with load1, scaling vs.
-T1, size vs. own -T1 and vs. xz-baseline -9 -T1, state-reset chunks and
dictionary resets (from the "chunks -T<N> <collection>: ..." lines of
bench/postcheck.sh when given), peak RSS at -T<J>.
"""

import csv
import os
import re
import sys

ORDER = ["mpneumo", "spneumo", "mtb", "salmonella", "ecoli", "kpneumo", "dustbin"]
BASE_SIZE = {
    "mpneumo": 965988,
    "spneumo": 24222620,
    "mtb": 55706512,
    "salmonella": 59150132,
    "ecoli": 50110396,
    "kpneumo": 84764332,
    "dustbin": 289071628,
}


def main():
    tag, mode, J = sys.argv[1], sys.argv[2], int(sys.argv[3])
    out = f"benchmarking-files/{tag}"
    runs = {}
    with open(f"{out}/timings.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("status") == "ok":
                runs[r["experiment"]] = r
    resets = {}
    if len(sys.argv) > 4:
        for line in open(sys.argv[4]):
            m = re.match(r"chunks -T(\d+) (\w+): .*?(\d+) chunks, (\d+) state resets, "
                         r"(\d+) dict resets", line)
            if m:
                resets[(int(m.group(1)), m.group(2))] = (m.group(4), m.group(5))
    thr = [1, 4, J] if J != 4 else [1, 4]
    head = "| Collection | " + " | ".join(f"`-T{t}` (s) / `load1`" for t in thr)
    head += " | " + " | ".join(f"`-T{t}` scaling" for t in thr[1:])
    head += " | " + " | ".join(f"`-T{t}` size vs. `-T1`" for t in thr[1:])
    head += f" | `-T{J}` size vs. baseline | State-reset chunks `-T{J}` | Dictionary resets | `cmem` `-T{J}` (MB) |"
    print(head)
    print("|---|" + "---:|" * (len(thr) + 2 * (len(thr) - 1) + 4))
    for ds in ORDER:
        t, size = {}, {}
        for n in thr:
            r = runs.get(f"bxz.{mode}.t{n}.{ds}.c")
            ar = f"{out}/opt_{mode}_t{n}_{ds}.tar.xz"
            t[n] = r
            size[n] = os.path.getsize(ar) if os.path.exists(ar) else 0
        if not t[1]:
            continue
        cells = [f"`{ds}`"]
        for n in thr:
            cells.append(f"{float(t[n]['real_s']):.2f} / {t[n]['load1']}" if t[n] else "–")
        for n in thr[1:]:
            cells.append(f"{float(t[1]['real_s']) / float(t[n]['real_s']):.2f}x" if t[n] else "–")
        for n in thr[1:]:
            cells.append(f"{100.0 * (size[n] / size[1] - 1):+.2f}%" if size[n] and size[1] else "–")
        cells.append(f"{100.0 * (size[J] / BASE_SIZE[ds] - 1):+.2f}%" if size[J] else "–")
        sr, dr = resets.get((J, ds), ("–", "–"))
        cells += [sr, dr]
        cells.append(f"{float(t[J]['max_ram_kb']) / 1e3:.0f}" if t[J] else "–")
        print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
