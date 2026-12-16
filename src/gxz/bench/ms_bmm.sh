#!/bin/sh
# BMM reference (AGENTS.md, Section 2.2) for BMS superstrings:
#   xz-baseline -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 --no-adjust
# timed with s2_timed.sh (host-wide lock). The encoder reserves 16,300 MiB;
# what it touches grows with the input (about 9.5 times the input plus the
# hash tables), so check the peak memory of the first run before a larger
# superstring is started on a 16 GiB host.
# Usage (from the xz-bact root): [MS_REF_UNTIMED=1] ms_bmm.sh <dataset> [<dataset> ...]
# (MS_REF_UNTIMED=1: exact size without a timing row, as in ms_ref.sh)
# Output: benchmarking-files/stage2-claude-fable-5.2-high/ms/ref/bmm_<dataset>.superstr.xz
#
# As in ms_ref.sh, the encoder reads the uppercase superstring, and the
# reference is decoded and bound to the SHA-256 of that input
# (ms_refsum.py); an existing reference is reused only if it is bound to
# the current input.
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
	o=$D/ref/bmm_$ds.superstr.xz
	[ -s "$s" ] || { echo "missing $s" >&2; st=1; continue; }
	if [ ! -s "$o" ]; then
		if [ -n "${MS_REF_UNTIMED:-}" ]; then
			# Size only: no timing wrapper, lock or timing row.
			XZ_OPT= XZ_DEFAULTS= sh -c "LC_ALL=C tr a-z A-Z < '$s' | $xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 --no-adjust -c > '$o.tmp'"
		else
			XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "xz.bmm.t1.bms_$ds.superstr.c" \
				sh -c "LC_ALL=C tr a-z A-Z < '$s' | $xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 --no-adjust -c > '$o.tmp'"
		fi
		if [ $? -eq 0 ] && python3 -I "$here/ms_refsum.py" bind "$xz" "$o.tmp" "$s" > /dev/null; then
			mv "$o.tmp" "$o" && mv "$o.tmp.sha256" "$o.sha256"
		else
			echo "BMM reference of $ds failed; partial output: $o.tmp" >&2; st=1
		fi
	fi
	python3 -I "$here/ms_refsum.py" check "$o" "$s" || st=1
done
exit $st
