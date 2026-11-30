#!/bin/sh
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
TB=xz-stage1-claude-opus-5.5-extra/gxz-scripts/tbench.sh
MODE=${1:-fast}; T=${2:-1}
while read -r t l d; do
  $TB $MODE $T $t benchmarking-files/$l $d
done <<'LIST'
mpneumo_01 mpneumo_01.list mycoplasma_pneumoniae__01
mtb_13 mtb_13.list mycobacterium_tuberculosis__13
ecoli_23 ecoli_23.list escherichia_coli__23
dustbin_01 dustbin_01.list dustbin__01
spneumo_13 spneumo_13.list streptococcus_pneumoniae__13
salmonella_46 salmonella_46.list salmonella_enterica__46
kpneumo_04 kpneumo_04.list klebsiella_pneumoniae__04
LIST
