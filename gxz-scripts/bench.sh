#!/bin/sh
# Benchmark one gxz configuration on one genome list with full verification.
# Usage: bench.sh <tag> <list> <dir-prefix> [gxz options...]
# Env: GXZ (binary), XZ (stock xz), REF_SHA (expected payload SHA-256; computed
#      from the list if unset), OUTDIR, KEEP=1 to keep the archive.
# Output (one line): tag size_B ctime_s user_s maxrss_B sha_ok members_ok blocks
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
set -u
TAG=$1; LIST=$2; DIR=$3; shift 3
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
GXZ=${GXZ:-$ROOT/xz-stage1-claude-opus-5.5-extra/build/bxz}
XZ=${XZ:-$ROOT/xz-baseline/build/xz}
OUTDIR=${OUTDIR:-$ROOT/benchmarking-files/stage1-claude-opus-5.5-extra/bench}
mkdir -p "$OUTDIR"
cd "$ROOT"
ARC=$OUTDIR/$TAG.tar.xz
TIMEF=$OUTDIR/$TAG.time
/usr/bin/time -l "$GXZ" "$@" -d "$DIR" "$LIST" "$ARC" 2> "$TIMEF"
real=$(awk '/ real /{print $1}' "$TIMEF")
user=$(awk '/ real /{print $3}' "$TIMEF")
rss=$(awk '/maximum resident set size/{print $1}' "$TIMEF")
size=$(fsize "$ARC")
if [ -z "${REF_SHA:-}" ]; then
  REF_SHA=$(xargs cat < "$LIST" | shasum -a 256 | cut -d' ' -f1)
fi
got=$("$XZ" -dc "$ARC" | tar -xOf - | shasum -a 256 | cut -d' ' -f1)
sha_ok=$([ "$got" = "$REF_SHA" ] && echo SHA_OK || echo SHA_FAIL)
if [ -n "$DIR" ]; then
  exp_members=$(sed "s|^.*/|$DIR/|; s|\.gz\$||" "$LIST")
else
  exp_members=$(sed 's|^.*/||; s|\.gz$||' "$LIST")
fi
echo "$exp_members" > "$OUTDIR/$TAG.expm"
mem_ok=$("$XZ" -dc "$ARC" | tar -tf - | cmp -s - "$OUTDIR/$TAG.expm" && echo MEM_OK || echo MEM_FAIL)
rm -f "$OUTDIR/$TAG.expm"
blocks=$("$XZ" -lv "$ARC" | awk '/^  Blocks:/{print $2; exit}')
echo "$TAG $size $real $user $rss $sha_ok $mem_ok blocks=$blocks"
[ "${KEEP:-0}" = 1 ] || rm -f "$ARC"
