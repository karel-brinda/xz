#!/bin/sh
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
F=xz-stage1-claude-opus-5.5-extra/gxz-scripts/full_fast.sh
# J = half the logical cores (AGENTS.md 3.4): 8 on the x86_64 development
# host, 5 on the M1 reference host.
J=$(( $(getconf _NPROCESSORS_ONLN) / 2 )); [ "$J" -ge 1 ] || J=1
TS="1 4"; [ "$J" -ne 4 ] && [ "$J" -gt 1 ] && TS="$TS $J"
$F fast 1
$F fast 4
[ "$J" -ne 4 ] && $F fast "$J"
$F small 1
BC=xz-stage1-claude-opus-5.5-extra/gxz-scripts/batch_check.sh
for t in $TS; do
  $BC $t 10M benchmarking-files/spneumo_13.list streptococcus_pneumoniae__13 e13d533706c27de5c25209295d44cf74674e1f92edb9323b9cf1c6d6be17e125
done
echo VALIDATION_DONE
