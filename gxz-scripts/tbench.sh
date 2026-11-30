#!/bin/sh
# Protocol-compliant gxz benchmark (AGENTS.md 4.3): timing through
# scripts/timed_run.sh (host-wide lock, load1, galitime), then verification.
# Usage: tbench.sh <mode: fast|small|default> <threads> <target> <list> <dir> [gxz args]
# Prints one TSV line:
#   target mode T bytes real_s load1 max_ram_kb sha members blocks
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
set -u
MODE=$1; T=$2; TARGET=$3; LIST=$4; DIR=$5; shift 5
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
A=stage1-claude-opus-5.5-extra
OUT=$ROOT/benchmarking-files/$A
XZ=$ROOT/xz-baseline/build/xz
cd "$ROOT" || exit 1
mkdir -p "$OUT"
case $MODE in
fast) MARG=--fast ;;
small) MARG=--small ;;
*) MARG= ;;
esac
ARC=$OUT/bxz_${MODE}_t${T}_${TARGET}.tar.xz
EXP=bxz.$MODE.t$T.$TARGET.c
scripts/timed_run.sh "$A" "$EXP" ./xz-$A/build/bxz $MARG -T"$T" -d "$DIR" "$@" "$LIST" "$ARC" 2> "$OUT/.tbench.$$"
row=$(grep -F "	$EXP	" "$OUT/timings.tsv" | tail -n 1)
rm -f "$OUT/.tbench.$$"
load1=$(printf '%s\n' "$row" | cut -f 2)
# galitime columns follow datetime, load1: find real_s / max_ram_kb by header
hdr=$(head -n 1 "$OUT/timings.tsv")
col() { printf '%s\n' "$hdr" | tr '\t' '\n' | grep -n -x "$1" | cut -d: -f1; }
real=$(printf '%s\n' "$row" | cut -f "$(col real_s)")
ram=$(printf '%s\n' "$row" | cut -f "$(col max_ram_kb)")
size=$(fsize "$ARC" 2>/dev/null || stat -c%s "$ARC")
REFF=$OUT/ref_sha_$TARGET.txt
if [ ! -s "$REFF" ]; then
	xargs cat < "$LIST" | shasum -a 256 | cut -d' ' -f1 > "$REFF"
fi
got=$("$XZ" -dc "$ARC" | tar -xOf - | shasum -a 256 | cut -d' ' -f1)
sha=$([ "$got" = "$(cat "$REFF")" ] && echo SHA_OK || echo SHA_FAIL)
if [ -n "$DIR" ]; then
	sed "s|^.*/|$DIR/|; s|\.gz\$||" "$LIST" > "$OUT/.expm.$$"
else
	sed 's|^.*/||; s|\.gz$||' "$LIST" > "$OUT/.expm.$$"
fi
mem=$("$XZ" -dc "$ARC" | tar -tf - | cmp -s - "$OUT/.expm.$$" && echo MEM_OK || echo MEM_FAIL)
rm -f "$OUT/.expm.$$"
blocks=$("$XZ" -lv "$ARC" | awk '/^  Blocks:/{print $2; exit}')
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$TARGET" "$MODE" "$T" "$size" "$real" "$load1" "$ram" "$sha" "$mem" "$blocks" | tee -a "$OUT/results.tsv"
