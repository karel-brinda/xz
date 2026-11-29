#!/bin/sh
# Baseline: deterministic ustar | xz-baseline -9 -T1 (AGENTS.md Section 4.3).
# Usage: run_baseline.sh <name> <dir-prefix> <list>   (run from the xz-bact root)
# Writes benchmarking-files/cf52h/baseline_<name>.tar.xz and .time (BSD /usr/bin/time -l).
set -eu
name=$1; dir=$2; list=$3
out=benchmarking-files/cf52h/baseline_$name.tar.xz
/usr/bin/time -l sh -c "python3 scripts/make_ustar.py -d $dir $list | ./xz-baseline/build/xz -9 -T1 -c > $out.tmp" 2> benchmarking-files/cf52h/baseline_$name.time
mv $out.tmp $out
stat -f%z $out > benchmarking-files/cf52h/baseline_$name.size
