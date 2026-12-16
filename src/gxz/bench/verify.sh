#!/bin/sh
# Verify a gxz Phylo archive with stock xz-baseline + tar (AGENTS.md,
# Section 6.3). Usage (from the xz-bact root): verify.sh <dataset> <archive.tar.xz>
# Checks, all of which must pass:
#   xz -t            integrity of the .xz Stream (CRC64, index, footer)
#   tar              SHA-256 of the whole decompressed stream equals that of
#                    the canonical tar stream (scripts/make_ustar.py with
#                    the dataset's member prefix): headers, padding, member
#                    boundaries and the tar EOF, not only the payloads
#   members          member names and order (tar -tf)
#   sha256           SHA-256 of the concatenated payloads (AGENTS.md table)
#   streams/blocks   one Stream with one Block
# The canonical tar hash of a dataset is computed once and cached in
# benchmarking-files/stage2-claude-fable-5.2-high/canon/<dataset>.tar.sha256.
# (Dictionary resets are counted by the callers with bench/lzstat.)
set -u
ds=$1; ar=$2
case $ds in
mpneumo) list=mpneumo_01; dir=mycoplasma_pneumoniae__01; sha=d87feac13fcb73401c12c3faea2a172f52f6080c24ce72c967423815f014bd33;;
spneumo) list=spneumo_13; dir=streptococcus_pneumoniae__13; sha=e13d533706c27de5c25209295d44cf74674e1f92edb9323b9cf1c6d6be17e125;;
mtb) list=mtb_13; dir=mycobacterium_tuberculosis__13; sha=1268ad7255ada55602bc494f050f1e252f1e03fef2e2ab9ceb9c83abbbdb611c;;
salmonella) list=salmonella_46; dir=salmonella_enterica__46; sha=bbfef459f026ea9395f1b6d8c054017c3901b5ffecc49299c180544215de5483;;
ecoli) list=ecoli_23; dir=escherichia_coli__23; sha=4c6dd7eea85a55d605f02801876edd010638c340a3ed93a9b1dee4673a311f65;;
kpneumo) list=kpneumo_04; dir=klebsiella_pneumoniae__04; sha=1ba1f3af6c1c382fceab768a5ec5c30340888bf68f72fef7460aa17722ca4b1e;;
dustbin) list=dustbin_01; dir=dustbin__01; sha=0f7509dafd8f196ca99b32d3da667677baa004aa122a014f941cec90b247a94e;;
*) echo "unknown dataset $ds" >&2; exit 2;;
esac
XZ=./xz-baseline/build/xz
canon=benchmarking-files/stage2-claude-fable-5.2-high/canon
mkdir -p "$canon"
cf=$canon/$ds.tar.sha256
if [ ! -s "$cf" ]; then
	# The hash is cached only if the generator itself succeeded (a pipe
	# hides its exit status, and a cut stream still has a hash).
	st=$cf.failed.$$
	rm -f "$st"
	c=$({ python3 scripts/make_ustar.py -d "$dir" "benchmarking-files/$list.list" || echo failed > "$st"; } | shasum -a 256 | cut -d' ' -f1)
	if [ -s "$st" ] || [ ${#c} -ne 64 ]; then
		rm -f "$st"
		echo "$ds: cannot compute the canonical tar hash" >&2
		exit 2
	fi
	printf '%s\n' "$c" > "$cf.$$" && mv "$cf.$$" "$cf" || exit 2
fi
# One decompression feeds the three stream checks through FIFOs (whole-tar
# hash, member list, payload hash); `xz -t` is a second pass. A reader
# that stops early cannot make a check pass: the hashes would differ.
tmp=$(mktemp -d "${TMPDIR:-/tmp}/gxz_verify.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT
mkfifo "$tmp/f1" "$tmp/f2" "$tmp/f3" || exit 2
# Every stage reports its own failure (a pipe would hide all but the last):
# the decoder, tee and the two tar readers through status files, the
# background readers also through their exit statuses.
{ shasum -a 256 < "$tmp/f1" || echo shasum > "$tmp/st.1"; } | cut -d' ' -f1 > "$tmp/tar.sha" &
p1=$!
tar -tf - < "$tmp/f2" > "$tmp/members" 2> /dev/null &
p2=$!
{ { tar -xOf - < "$tmp/f3" 2> /dev/null || echo tar > "$tmp/st.3"; } | shasum -a 256 | cut -d' ' -f1 > "$tmp/payload.sha"; } &
p3=$!
{ "$XZ" -dc "$ar" 2> /dev/null || echo xz > "$tmp/st.x"; } \
	| (trap '' PIPE; tee "$tmp/f1" "$tmp/f2" > "$tmp/f3" || echo tee > "$tmp/st.t")
wait "$p1" || echo reader1 > "$tmp/st.w1"
wait "$p2" || echo reader2 > "$tmp/st.w2"
wait "$p3" || echo reader3 > "$tmp/st.w3"
stages=OK
for f in "$tmp"/st.*; do [ -e "$f" ] && stages="FAIL($(cat "$tmp"/st.* | tr '\n' ' '))" && break; done
if [ "$(cat "$tmp/tar.sha")" = "$(cat "$cf")" ]; then c=OK; else c=FAIL; fi
if sed 's|^benchmarking-files/||' "benchmarking-files/$list.list" | cmp -s - "$tmp/members"; then m=OK; else m=FAIL; fi
if [ "$(cat "$tmp/payload.sha")" = "$sha" ]; then s=OK; else s=FAIL; fi
if "$XZ" -t "$ar" 2> /dev/null; then t=OK; else t=FAIL; fi
sb=$("$XZ" --list --verbose "$ar" | awk '/Streams:/ && st == "" {st=$2} /Blocks:/ && b == "" {b=$2} END{print st "/" b}')
echo "$ds $(stat -f%z "$ar" 2>/dev/null || stat -c%s "$ar") xz-t=$t tar=$c members=$m sha256=$s streams/blocks=$sb stages=$stages"
[ "$t" = OK ] && [ "$c" = OK ] && [ "$m" = OK ] && [ "$s" = OK ] && [ "$sb" = 1/1 ] && [ "$stages" = OK ]
