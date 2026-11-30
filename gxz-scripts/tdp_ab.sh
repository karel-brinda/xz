#!/bin/sh
# Text parse A/B (untimed inner loop): DP (1) vs heuristic (2) vs greedy (0), --fast -T1.
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
D=benchmarking-files/stage1-claude-opus-5.5-extra
mkdir -p "$D"
S=xz-stage1-claude-opus-5.5-extra/gxz-scripts/ab.sh
for spec in sp400:streptococcus_pneumoniae__13 ec150:escherichia_coli__23 db60:dustbin__01 mtb60:mycobacterium_tuberculosis__13 sa150:salmonella_enterica__46 kp40:klebsiella_pneumoniae__04; do
  l=${spec%%:*}; d=${spec#*:}
  for tdp in 1 2 0; do
    BUILD=build-dev $S $D/$l.list $d ${l}_tdp$tdp GXZ_TDP=$tdp -- --fast -T1
    grep -o 'text [0-9.]* s, dna [0-9.]* s; text [0-9]*->[0-9]* B, dna [0-9]*->[0-9]* B' $D/ab/${l}_tdp$tdp.err
  done
done
