#!/bin/sh
# Single-genome (mostly novel DNA) archive size: stock xz -9 vs bxz --small/--fast.
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
D=benchmarking-files/stage1-claude-opus-5.5-extra
mkdir -p "$D"
B=xz-stage1-claude-opus-5.5-extra/build/bxz
for spec in mtb_13:mycobacterium_tuberculosis__13:1 dustbin_01:dustbin__01:5 ecoli_23:escherichia_coli__23:1; do
  l=${spec%%:*}; r=${spec#*:}; d=${r%%:*}; n=${r#*:}
  sed -n "${n}p" benchmarking-files/$l.list > $D/one.list
  python3 scripts/make_ustar.py -d $d $D/one.list | xz-baseline/build/xz -9 -T1 -c > $D/one.base.xz
  $B --small -T1 -d $d $D/one.list $D/one.small.tar.xz
  $B --fast -T1 -d $d $D/one.list $D/one.fast.tar.xz
  b=$(fsize $D/one.base.xz); s=$(fsize $D/one.small.tar.xz); f=$(fsize $D/one.fast.tar.xz)
  echo "$l genome $n: base $b small $s fast $f"
done
