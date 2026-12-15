#!/bin/sh
# Verify a BMS archive written by `gxz bms` against its components, with
# stock tools only (AGENTS.md, Sections 5.2 and 6.3):
#   - member names and order (tar -tf);
#   - every .xz member: xz -t, one Stream and one Block, one dictionary
#     reset (lzstat, when given), decoded bytes equal to the uppercase
#     superstring, including unchanged line endings and nonletters;
#   - every .bz2 member: bzip2 -t, decoded bytes equal to the component,
#     and the member itself byte-identical to `bzip2 -9 -c <component>`.
# Usage (from the xz-bact root):
#   [DIRP=<dir prefix>] ms_verify.sh <archive.bms> <superstring> <mask> [<joins> [<abundances>]]
# (an empty <joins> skips it). Prints "OK <n members>" and exits 0, or the
# first failure and exits 1.
set -u
ar=$1; shift
dir=${DIRP:-}
xz=${XZ:-xz-baseline/build/xz}
lzstat=${LZSTAT:-benchmarking-files/stage2-claude-fable-5.2-high/lzstat}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/ms_verify.XXXXXX") || exit 1
trap 'rm -rf "$tmp"' EXIT
fail() { echo "FAIL: $*"; exit 1; }

# Expected members, in order, and the component file of each.
want=
i=0
: > "$tmp/map"
for f in "$@"; do
	i=$((i + 1))
	[ -n "$f" ] || continue
	case $i in 1) e=xz;; *) e=bz2;; esac
	m=$(basename "$f").$e
	[ -z "$dir" ] || m=$dir/$m
	want="$want$m
"
	printf '%s\t%s\n' "$m" "$f" >> "$tmp/map"
done
got=$(tar -tf "$ar") || fail "tar -tf"
[ "$got
" = "$want" ] || fail "members: got [$got], expected [$want]"

n=0
for m in $got; do
	comp=$(awk -F'\t' -v m="$m" '$1 == m { print $2 }' "$tmp/map")
	tar -xOf "$ar" "$m" > "$tmp/m" || fail "tar -xOf $m"
	case $m in
	*.xz)
		"$xz" -t "$tmp/m" || fail "xz -t $m"
		"$xz" --list --verbose "$tmp/m" > "$tmp/l" || fail "xz --list $m"
		grep -q 'Streams: *1$' "$tmp/l" && grep -q 'Blocks: *1$' "$tmp/l" \
			|| fail "$m: not one Stream with one Block"
		if [ -x "$lzstat" ] && [ -s "$comp" ]; then
			"$lzstat" "$tmp/m" | head -n 1 | grep -q ' 1 dict resets' \
				|| fail "$m: dictionary resets"
		fi
		# Compare in bounded chunks, independently of gxz's case conversion.
		python3 -I - "$xz" "$tmp/m" "$comp" <<'PY' || fail "$m: cannot decode or uppercase comparison failed"
import subprocess, sys
with open(sys.argv[3], "rb") as src, subprocess.Popen(
        [sys.argv[1], "-dc", sys.argv[2]], stdout=subprocess.PIPE) as dec:
    for data in iter(lambda: src.read(1048576), b""):
        if dec.stdout.read(len(data)) != data.upper():
            sys.exit(1)
    if dec.stdout.read(1) or dec.wait():
        sys.exit(1)
PY
		;;
	*.bz2)
		bzip2 -t "$tmp/m" || fail "bzip2 -t $m"
		bzip2 -dc "$tmp/m" | cmp -s - "$comp" || fail "$m: decoded bytes differ from $comp"
		bzip2 -9 -c "$comp" | cmp -s - "$tmp/m" || fail "$m: not byte-identical to bzip2 -9"
		;;
	*) fail "unexpected member $m";;
	esac
	n=$((n + 1))
done
echo "OK $n members"
