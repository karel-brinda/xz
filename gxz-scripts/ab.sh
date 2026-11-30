#!/bin/sh
# A/B development run (untimed by the lock): ab.sh <list> <dir> <tag> [ENV=.. ...] -- [bxz args]
# Prints: tag bytes real_s maxrss_MB extra-verbose-lines
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
OUT=$ROOT/benchmarking-files/stage1-claude-opus-5.5-extra/ab
G=$ROOT/xz-stage1-claude-opus-5.5-extra/${BUILD:-build}/bxz
mkdir -p "$OUT"
LIST=$1; DIR=$2; TAG=$3; shift 3
ENVS=""
while [ $# -gt 0 ] && [ "$1" != "--" ]; do ENVS="$ENVS $1"; shift; done
[ "$1" = "--" ] && shift
cd "$ROOT" || exit 1
/usr/bin/time -l env $ENVS "$G" -vv "$@" -d "$DIR" "$LIST" "$OUT/$TAG.tar.xz" 2> "$OUT/$TAG.err"
size=$(fsize "$OUT/$TAG.tar.xz")
real=$(awk '/ real /{print $1}' "$OUT/$TAG.err")
rss=$(awk '/maximum resident/{print int($1/1000000)}' "$OUT/$TAG.err")
extra=$(grep -o 'hashed [0-9]*, inherited [0-9]*' "$OUT/$TAG.err")
echo "$TAG $size ${real}s ${rss}MB $extra"
if [ -n "${VERIFY:-}" ]; then
	got=$("$ROOT/xz-baseline/build/xz" -dc "$OUT/$TAG.tar.xz" | tar -xOf - | shasum -a 256 | cut -c1-16)
	echo "  sha $got"
fi
