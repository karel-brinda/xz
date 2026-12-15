#!/bin/sh
# Stock references for BMS components (AGENTS.md, Sections 2.2 and 5.2):
# B9 (xz-baseline -9 -T1) of the superstring and bzip2 -9 of the mask and
# the other bit vectors, timed with s2_timed.sh (host-wide lock).
# Usage (from the xz-bact root): ms_ref.sh <dataset> [<dataset> ...]
# Components:  benchmarking-files/stage2-claude-fable-5.2-high/ms/comp/<dataset>.{superstr,mask,joins,abundances}
# References:  .../ms/ref/b9_<dataset>.superstr.xz, .../ms/ref/<dataset>.<component>.bz2
set -u
A=stage2-claude-fable-5.2-high
D=benchmarking-files/$A/ms
here=$(dirname "$0")
mkdir -p "$D/ref"
for ds in "$@"; do
	s=$D/comp/$ds.superstr
	[ -s "$s" ] || { echo "missing $s" >&2; continue; }
	o=$D/ref/b9_$ds.superstr.xz
	if [ ! -s "$o" ]; then
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "xz.9.t1.bms_$ds.superstr.c" \
			sh -c "xz-baseline/build/xz -9 -T1 -c '$s' > '$o.tmp'" && mv "$o.tmp" "$o"
	fi
	for c in mask joins abundances; do
		f=$D/comp/$ds.$c
		o=$D/ref/$ds.$c.bz2
		[ -s "$f" ] && [ ! -s "$o" ] || continue
		sh "$here/s2_timed.sh" $A "bzip2.9.bms_$ds.$c.c" \
			sh -c "bzip2 -9 -c '$f' > '$o.tmp'" && mv "$o.tmp" "$o"
	done
done
