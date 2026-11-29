#!/bin/sh
# Decompression time and memory of bxz archives with stock xz-baseline
# (AGENTS.md Section 4.3, step 2c): one locked timing per archive.
# Usage: run_dtime.sh <mode: fast|small|default> <threads> [datasets...]
# (run from the xz-bact root; archives are those written by run_timed.sh)
set -u
A=stage1-claude-fable-5.2-high
OUT=benchmarking-files/$A
mode=$1; thr=$2; shift 2
[ $# -gt 0 ] || set -- mpneumo spneumo mtb salmonella ecoli kpneumo dustbin
for ds in "$@"; do
	ar=$OUT/opt_${mode}_t${thr}_$ds.tar.xz
	[ -e "$ar" ] || continue
	scripts/timed_run.sh $A bxz.$mode.t$thr.$ds.d "./xz-baseline/build/xz -dc $ar > /dev/null"
done
