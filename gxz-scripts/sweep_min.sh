#!/bin/sh
# Untimed sweep, interleaved: for each spec, R rounds over all configs; prints
# bytes and min/all CPU (user+sys) per config.
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
D=benchmarking-files/stage1-claude-opus-5.5-extra
mkdir -p "$D"
B=xz-stage1-claude-opus-5.5-extra/${BUILD:-build-dev}/bxz
MODE=${MODE:---fast}
R=${R:-3}
for spec in $SPECS; do
  l=${spec%%:*}; d=${spec#*:}
  rm -f $D/swm_*.txt
  r=0
  while [ $r -lt $R ]; do
    i=0
    while read -r cfg; do
      [ -z "$cfg" ] && continue
      i=$((i + 1))
      env $cfg /usr/bin/time -p $B $MODE -T1 -d $d $D/$l.list $D/swm.tar.xz 2> $D/swm.err
      awk '/^user/{u=$2}/^sys/{s=$2}END{printf "%.2f\n",u+s}' $D/swm.err >> $D/swm_$i.txt
      fsize $D/swm.tar.xz > $D/swm_size_$i.txt
    done < "$CFGS"
    r=$((r + 1))
  done
  i=0
  while read -r cfg; do
    [ -z "$cfg" ] && continue
    i=$((i + 1))
    mn=$(sort -n $D/swm_$i.txt | head -1)
    all=$(tr '\n' ' ' < $D/swm_$i.txt)
    echo "$l [$cfg] $(cat $D/swm_size_$i.txt) min $mn ($all)"
  done < "$CFGS"
done
