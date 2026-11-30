#!/bin/sh
# Sequential xz-baseline -9 -T1 reference pass (Section 4.3 protocol).
# Usage: run_baseline.sh <xz-bact root> <outdir> [dataset ...]
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
set -u
ROOT=$1; OUT=$2; shift 2
. "$(dirname "$0")/datasets.sh"
cd "$ROOT" || exit 1
mkdir -p "$OUT"
echo "$GXZ_DATASETS" | while read -r name list dir; do
  [ -z "$name" ] && continue
  if [ $# -gt 0 ]; then case " $* " in *" $name "*) ;; *) continue;; esac; fi
  arc="$OUT/baseline_$name.tar.xz"
  [ -s "$OUT/baseline_$name.done" ] && continue
  /usr/bin/time -l sh -c "python3 scripts/make_ustar.py -d $dir benchmarking-files/$list | ./xz-baseline/build/xz -9 -T1 -c > $arc" 2> "$OUT/baseline_$name.ctime"
  /usr/bin/time -l ./xz-baseline/build/xz -dc "$arc" 2> "$OUT/baseline_$name.dtime" > /dev/null
  echo "$name $(fsize "$arc") $(date '+%Y-%m-%d %H:%M')" > "$OUT/baseline_$name.done"
done
