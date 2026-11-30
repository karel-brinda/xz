#!/bin/sh
# Untimed sweep: archive bytes and CPU seconds (user+sys) of two runs per config.
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
D=benchmarking-files/stage1-claude-opus-5.5-extra
mkdir -p "$D"
B=xz-stage1-claude-opus-5.5-extra/${BUILD:-build-dev}/bxz
MODE=${MODE:---fast}
for spec in $SPECS; do
  l=${spec%%:*}; d=${spec#*:}
  while read -r cfg; do
    [ -z "$cfg" ] && continue
    t=""
    for r in 1 2; do
      env $cfg /usr/bin/time -p $B $MODE -T1 -d $d $D/$l.list $D/sw.tar.xz 2> $D/sw.err
      c=$(awk '/^user/{u=$2}/^sys/{s=$2}END{printf "%.2f",u+s}' $D/sw.err)
      t="$t $c"
    done
    echo "$l [$cfg] $(fsize $D/sw.tar.xz) cpu$t"
  done < "$CFGS"
done
