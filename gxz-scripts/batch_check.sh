#!/bin/sh
# --batch-size validation: batch_check.sh <T> <size> <list> <dir> <expected sha256>
fsize() { stat -f%z "$@" 2>/dev/null || stat -c%s "$@"; }
set -u
T=$1; SZ=$2; LIST=$3; DIR=$4; REF=$5
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
A=stage1-claude-opus-5.5-extra
OUT=$ROOT/benchmarking-files/$A/${BATCH_DIR:-batch_t$T}   # BATCH_DIR: separate scratch for dev checks
XZ=$ROOT/xz-baseline/build/xz
cd "$ROOT" || exit 1
rm -rf "$OUT"; mkdir -p "$OUT"
./xz-$A/${BUILD:-build}/bxz -T"$T" --batch-size "$SZ" -d "$DIR" "$LIST" "$OUT/b.tar.xz" || { echo "batch T$T: bxz failed"; exit 1; }
n=0; ok=1; : > "$OUT/names.txt"
for f in "$OUT"/b__*.tar.xz; do
	n=$((n + 1))
	k=$(printf '%04d' $n)
	[ "$f" = "$OUT/b__$k.tar.xz" ] || { echo "batch T$T: unexpected name $f"; ok=0; }
	bl=$("$XZ" -lv "$f" | awk '/^  Blocks:/{print $2; exit}')
	st=$("$XZ" -lv "$f" | awk '/^  Streams:/{print $2; exit}')
	[ "$bl" = 1 ] && [ "$st" = 1 ] || { echo "batch T$T: $f streams=$st blocks=$bl"; ok=0; }
	"$XZ" -dc "$f" | tar -tf - > "$OUT/m.txt"
	grep -v "^${DIR}__$k/" "$OUT/m.txt" > /dev/null && { echo "batch T$T: bad member prefix in $f"; ok=0; }
	sed 's|^[^/]*/||' "$OUT/m.txt" >> "$OUT/names.txt"
done
got=$(for f in "$OUT"/b__*.tar.xz; do "$XZ" -dc "$f" | tar -xOf -; done | shasum -a 256 | cut -d' ' -f1)
sed 's|^.*/||' "$LIST" | cmp -s - "$OUT/names.txt" || { echo "batch T$T: member order mismatch"; ok=0; }
[ "$got" = "$REF" ] || { echo "batch T$T: SHA mismatch"; ok=0; }
sizes=$(fsize "$OUT"/b__*.tar.xz | tr '\n' ' ')
echo "batch T$T size=$SZ archives=$n ok=$ok sizes: $sizes"
