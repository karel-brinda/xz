#!/bin/sh
# Parameter sweep: sweep.sh <list> <dir> <tag> "ENV=.. ENV=.." ...  (runs <=4 in parallel)
# Prints: tag size seconds
G=/Users/karel/git/xz-bact/xz-stage1-claude-opus-5.5-extra/build/gxz
LIST=$1; DIR=$2; shift 2
OUT=/Users/karel/git/xz-bact/benchmarking-files/stage1-claude-opus-5.5-extra/sweep
cd /Users/karel/git/xz-bact
i=0
for cfg in "$@"; do
  (
    tag=$(echo "$cfg" | tr ' =' '_-')
    s=$(date +%s.%N 2>/dev/null || python3 -c 'import time;print(time.time())')
    env $cfg $G -T1 $GXZ_ARGS -d $DIR $LIST $OUT/$tag.tar.xz 2>/dev/null
    e=$(python3 -c 'import time;print(time.time())')
    printf '%-60s %10d %7.2f\n' "$cfg" $(stat -f%z $OUT/$tag.tar.xz) $(python3 -c "print($e-$s)")
    rm -f $OUT/$tag.tar.xz
  ) &
  i=$((i+1))
  if [ $i -ge 4 ]; then wait; i=0; fi
done
wait
