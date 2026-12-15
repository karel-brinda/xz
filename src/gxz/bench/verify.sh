#!/bin/sh
# Verify a gxz archive with stock xz-baseline + tar (AGENTS.md Section 4.3).
# Usage: verify.sh <dataset> <archive.tar.xz>      (run from the xz-bact root)
# Checks member names/order, concatenated payload SHA-256, Streams/Blocks,
# and absence of mid-stream LZMA2 dictionary resets (via xz -lvv block list).
set -eu
ds=$1; ar=$2
case $ds in
mpneumo) list=mpneumo_01; sha=d87feac13fcb73401c12c3faea2a172f52f6080c24ce72c967423815f014bd33;;
spneumo) list=spneumo_13; sha=e13d533706c27de5c25209295d44cf74674e1f92edb9323b9cf1c6d6be17e125;;
mtb) list=mtb_13; sha=1268ad7255ada55602bc494f050f1e252f1e03fef2e2ab9ceb9c83abbbdb611c;;
salmonella) list=salmonella_46; sha=bbfef459f026ea9395f1b6d8c054017c3901b5ffecc49299c180544215de5483;;
ecoli) list=ecoli_23; sha=4c6dd7eea85a55d605f02801876edd010638c340a3ed93a9b1dee4673a311f65;;
kpneumo) list=kpneumo_04; sha=1ba1f3af6c1c382fceab768a5ec5c30340888bf68f72fef7460aa17722ca4b1e;;
dustbin) list=dustbin_01; sha=0f7509dafd8f196ca99b32d3da667677baa004aa122a014f941cec90b247a94e;;
*) echo "unknown dataset $ds" >&2; exit 2;;
esac
XZ=./xz-baseline/build/xz
tmp=$(mktemp "${TMPDIR:-/tmp}/gxz_verify.XXXXXX")
$XZ -dc "$ar" | tar -tf - > "$tmp"
if sed 's|^benchmarking-files/||' benchmarking-files/$list.list | cmp -s - "$tmp"; then m=OK; else m=FAIL; fi
got=$($XZ -dc "$ar" | tar -xOf - | shasum -a 256 | cut -d' ' -f1)
if [ "$got" = "$sha" ]; then s=OK; else s=FAIL; fi
sb=$($XZ --list --verbose "$ar" | awk '/Streams:/ && st == "" {st=$2} /Blocks:/ && b == "" {b=$2} END{print st "/" b}')
unlink "$tmp"
echo "$ds $(stat -f%z "$ar" 2>/dev/null || stat -c%s "$ar") members=$m sha256=$s streams/blocks=$sb"
[ "$m" = OK ] && [ "$s" = OK ] && [ "$sb" = 1/1 ]
