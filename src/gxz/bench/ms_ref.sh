#!/bin/sh
# Stock references for BMS components (AGENTS.md, Sections 2.2 and 5.2):
# B9 (xz-baseline -9 -T1) of the uppercase superstring and bzip2 -9 of the
# mask and the other bit vectors, timed with s2_timed.sh (host-wide lock).
# Usage (from the xz-bact root): [MS_REF_UNTIMED=1] ms_ref.sh <dataset> [<dataset> ...]
# With MS_REF_UNTIMED=1 the references are made without the timing wrapper
# and its lock (exact sizes, no timing rows), so that several can run at
# the same time.
# Components:  benchmarking-files/stage2-claude-fable-5.2-high/ms/comp/<dataset>.{superstr,mask,joins,abundances}
# References:  .../ms/ref/b9_<dataset>.superstr.xz, .../ms/ref/<dataset>.<component>.bz2
#
# The reference encoder reads the bytes that gxz stores: the superstring
# with ASCII a-z in upper case (tr; a no-op on the uppercase superstrings
# of KmerCamel). Each new reference is then decoded and bound to the
# SHA-256 of that input (ms_refsum.py). An existing reference is reused
# only if it is bound to the current input; one that is not is reported
# and left in place (move it away to have it made again).
# Exit status: 1 if a reference is missing, unbound or could not be made.
set -u
A=stage2-claude-fable-5.2-high
D=benchmarking-files/$A/ms
here=$(dirname "$0")
xz=xz-baseline/build/xz
mkdir -p "$D/ref"
st=0
for ds in "$@"; do
	s=$D/comp/$ds.superstr
	[ -s "$s" ] || { echo "missing $s" >&2; st=1; continue; }
	o=$D/ref/b9_$ds.superstr.xz
	if [ ! -s "$o" ]; then
		if [ -n "${MS_REF_UNTIMED:-}" ]; then
			# Sizes only (several of these may run side by side).
			XZ_OPT= XZ_DEFAULTS= sh -c "LC_ALL=C tr a-z A-Z < '$s' | $xz -9 -T1 -c > '$o.tmp'"
		else
			XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "xz.9.t1.bms_$ds.superstr.c" \
				sh -c "LC_ALL=C tr a-z A-Z < '$s' | $xz -9 -T1 -c > '$o.tmp'"
		fi
		# The digest check below also catches a failed tr or a short read.
		if [ $? -eq 0 ] && python3 -I "$here/ms_refsum.py" bind "$xz" "$o.tmp" "$s" > /dev/null; then
			mv "$o.tmp" "$o" && mv "$o.tmp.sha256" "$o.sha256"
		else
			echo "B9 reference of $ds failed; partial output: $o.tmp" >&2; st=1
		fi
	fi
	python3 -I "$here/ms_refsum.py" check "$o" "$s" || st=1
	for c in mask joins abundances; do
		f=$D/comp/$ds.$c
		o=$D/ref/$ds.$c.bz2
		[ -s "$f" ] && [ ! -s "$o" ] || continue
		if [ -n "${MS_REF_UNTIMED:-}" ]; then
			bzip2 -9 -c "$f" > "$o.tmp" && mv "$o.tmp" "$o" || st=1
			continue
		fi
		sh "$here/s2_timed.sh" $A "bzip2.9.bms_$ds.$c.c" \
			sh -c "bzip2 -9 -c '$f' > '$o.tmp'" && mv "$o.tmp" "$o" || st=1
	done
done
exit $st
