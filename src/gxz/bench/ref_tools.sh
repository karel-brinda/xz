#!/bin/sh
# Shared reference measurements of mbgc2 and agc (AGENTS.md Section 4.3):
# only experiments without a row in benchmarking-files/baseline/timings.tsv
# are run; existing archives are never overwritten.
# Usage: ref_tools.sh <threads> <mbgc-mode: 1|3|none> <agc: yes|no> [datasets...]
# (run from the xz-bact root; binaries from benchmarking-files/ref-tools/bin)
set -u
BASE=benchmarking-files/baseline
BIN=benchmarking-files/ref-tools/bin
t=$1; m=$2; do_agc=$3; shift 3
[ $# -gt 0 ] || set -- mpneumo spneumo mtb salmonella ecoli kpneumo dustbin
mkdir -p "$BASE"
have() { grep -q "	$1	" "$BASE/timings.tsv" 2>/dev/null; }
for ds in "$@"; do
	case $ds in
	mpneumo) list=mpneumo_01;; spneumo) list=spneumo_13;; mtb) list=mtb_13;;
	salmonella) list=salmonella_46;; ecoli) list=ecoli_23;;
	kpneumo) list=kpneumo_04;; dustbin) list=dustbin_01;;
	*) echo "unknown dataset $ds" >&2; continue;;
	esac
	L=benchmarking-files/$list.list
	if [ "$m" != none ]; then
		ar=$BASE/ref_$ds.m$m.t$t.mbgc
		if ! have mbgc2.m$m.t$t.$ds.c && [ ! -e "$ar" ]; then
			scripts/timed_run.sh baseline mbgc2.m$m.t$t.$ds.c $BIN/mbgc c -f -m $m -t $t $L $ar
		fi
		if [ -e "$ar" ] && ! have mbgc2.m$m.t$t.$ds.d; then
			scripts/timed_run.sh baseline mbgc2.m$m.t$t.$ds.d "$BIN/mbgc d -l 0 $ar - > /dev/null"
		fi
	fi
	if [ "$do_agc" = yes ]; then
		ar=$BASE/ref_$ds.t$t.agc
		rest=$BASE/$list.rest.list
		[ -e "$rest" ] || tail -n +2 $L > "$rest"
		if ! have agc.t$t.$ds.c && [ ! -e "$ar" ]; then
			scripts/timed_run.sh baseline agc.t$t.$ds.c $BIN/agc create -a -b 500 -s 1500 -t $t -i "$rest" -o $ar "$(head -n 1 $L)"
		fi
		if [ -e "$ar" ] && ! have agc.t$t.$ds.d; then
			scripts/timed_run.sh baseline agc.t$t.$ds.d "$BIN/agc getcol -t $t $ar > /dev/null"
		fi
	fi
done
