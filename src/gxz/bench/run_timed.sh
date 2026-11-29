#!/bin/sh
# Timed bxz runs through scripts/timed_run.sh (AGENTS.md Section 4.3):
# one locked timing per dataset, then verification with stock xz + tar
# outside the lock.
# Usage: run_timed.sh <bxz-binary> <mode: fast|small|default> <threads> [datasets...]
# (run from the xz-bact root). Timings go to
# benchmarking-files/stage1-claude-fable-5.2-high/timings.tsv; one line per
# run is appended to .../verify.tsv: experiment, bytes, verify status.
set -u
A=stage1-claude-fable-5.2-high
OUT=benchmarking-files/$A
bin=$1; mode=$2; thr=$3; shift 3
[ $# -gt 0 ] || set -- mpneumo spneumo mtb salmonella ecoli kpneumo dustbin
case $mode in
fast) flag=--fast;;
small) flag=--small;;
default) flag=;;
*) echo "unknown mode $mode" >&2; exit 2;;
esac
mkdir -p $OUT
for ds in "$@"; do
	case $ds in
	mpneumo) list=mpneumo_01; dir=mycoplasma_pneumoniae__01;;
	spneumo) list=spneumo_13; dir=streptococcus_pneumoniae__13;;
	mtb) list=mtb_13; dir=mycobacterium_tuberculosis__13;;
	salmonella) list=salmonella_46; dir=salmonella_enterica__46;;
	ecoli) list=ecoli_23; dir=escherichia_coli__23;;
	kpneumo) list=kpneumo_04; dir=klebsiella_pneumoniae__04;;
	dustbin) list=dustbin_01; dir=dustbin__01;;
	*) echo "unknown dataset $ds" >&2; continue;;
	esac
	exp=bxz.$mode.t$thr.$ds.c
	ar=$OUT/opt_${mode}_t${thr}_$ds.tar.xz
	scripts/timed_run.sh $A $exp $bin $flag -T$thr -d $dir benchmarking-files/$list.list $ar
	if v=$(sh "$(dirname "$0")"/verify.sh $ds $ar 2>&1); then ok=OK; else ok=FAIL; fi
	printf '%s\t%s\t%s\t%s\n' "$exp" "$(stat -f%z $ar 2>/dev/null || stat -c%s $ar)" "$ok" "$v" >> $OUT/verify.tsv
done
