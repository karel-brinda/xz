#!/bin/sh
# Shared reference measurements (AGENTS.md 4.3): mbgc2 (-m 1 / -m 3) and agc
# (-a -b 500 -s 1500) at -t 1/4/J, compression + decompression, written to
# benchmarking-files/baseline/ through scripts/timed_run.sh with tag
# "baseline". Experiments that already have a row are skipped; existing
# archives are never overwritten.
# Usage: ref_runs.sh [target ...]   (default: all 7)
set -u
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
BASE=$ROOT/benchmarking-files/baseline
BIN=$ROOT/benchmarking-files/ref-tools/bin
J=$(( $(sysctl -n hw.logicalcpu 2>/dev/null || nproc) / 2 ))
cd "$ROOT" || exit 1
mkdir -p "$BASE"
has() { [ -f "$BASE/timings.tsv" ] && grep -q "	$1	" "$BASE/timings.tsv"; }
run() {   # run <experiment> <command string>
	if has "$1"; then echo "skip $1 (row exists)"; return; fi
	scripts/timed_run.sh baseline "$1" "$2"
}
TARGETS=${*:-"mpneumo mtb ecoli dustbin spneumo salmonella kpneumo"}
for t in $TARGETS; do
	case $t in
	mpneumo) L=mpneumo_01 ;; spneumo) L=spneumo_13 ;; mtb) L=mtb_13 ;;
	salmonella) L=salmonella_46 ;; ecoli) L=ecoli_23 ;; kpneumo) L=kpneumo_04 ;;
	dustbin) L=dustbin_01 ;; *) echo "unknown target $t"; continue ;;
	esac
	LIST=benchmarking-files/$L.list
	for th in 1 4 $J; do
		for m in 1 3; do
			A=$BASE/ref_$t.m$m.t$th.mbgc
			if [ ! -e "$A" ]; then
				run mbgc2.m$m.t$th.$t.c "$BIN/mbgc c -f -m $m -t $th $LIST $A.tmp.\$\$ && mv -n $A.tmp.\$\$ $A"
			fi
			[ -e "$A" ] && run mbgc2.m$m.t$th.$t.d "$BIN/mbgc d -t $th -l 0 $A - > /dev/null"
		done
		REST=$BASE/${L}.rest.list
		[ -e "$REST" ] || tail -n +2 "$LIST" > "$REST"
		A=$BASE/ref_$t.t$th.agc
		if [ ! -e "$A" ]; then
			run agc.t$th.$t.c "$BIN/agc create -a -b 500 -s 1500 -t $th -i $REST -o $A.tmp.\$\$.agc $(head -n 1 "$LIST") && mv -n $A.tmp.\$\$.agc $A"
		fi
		[ -e "$A" ] && run agc.t$th.$t.d "$BIN/agc getcol -t $th $A > /dev/null"
	done
done
