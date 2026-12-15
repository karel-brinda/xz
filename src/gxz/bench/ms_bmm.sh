#!/bin/sh
# BMM reference (AGENTS.md, Section 2.2) for BMS superstrings:
#   xz-baseline -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 --no-adjust
# timed with s2_timed.sh (host-wide lock). The encoder reserves 16,300 MiB;
# what it touches grows with the input (about 9.5 times the input plus the
# hash tables), so check the peak memory of the first run before a larger
# superstring is started on a 16 GiB host.
# Usage (from the xz-bact root): ms_bmm.sh <dataset> [<dataset> ...]
# Output: benchmarking-files/stage2-claude-fable-5.2-high/ms/ref/bmm_<dataset>.superstr.xz
set -u
A=stage2-claude-fable-5.2-high
D=benchmarking-files/$A/ms
here=$(dirname "$0")
mkdir -p "$D/ref"
for ds in "$@"; do
	s=$D/comp/$ds.superstr
	o=$D/ref/bmm_$ds.superstr.xz
	[ -s "$s" ] || { echo "missing $s" >&2; continue; }
	[ ! -s "$o" ] || continue
	XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "xz.bmm.t1.bms_$ds.superstr.c" \
		sh -c "xz-baseline/build/xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 --no-adjust -c '$s' > '$o.tmp'" && mv "$o.tmp" "$o"
done
