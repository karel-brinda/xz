#!/bin/sh
# Publish missing shared xz-baseline -9 -T1 reference archives and their
# timings (AGENTS.md Section 4.3): one locked timing per dataset for
# compression and one for decompression. Existing archives and rows are
# never overwritten or re-measured.
# Usage: shared_baseline.sh <dataset> [...]   (run from the xz-bact root)
set -u
A=stage1-claude-fable-5.2-high
BASE=benchmarking-files/baseline
mkdir -p "$BASE"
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
	ar=$BASE/baseline_$ds.tar.xz
	if [ ! -e "$ar" ]; then
		scripts/timed_run.sh baseline xz.9.t1.$ds.c \
			"[ -e $ar ] || python3 scripts/make_ustar.py -d $dir benchmarking-files/$list.list | ./xz-baseline/build/xz -9 -T1 -c > $ar.$A.tmp" \
			&& [ -s "$ar.$A.tmp" ] && mv -n "$ar.$A.tmp" "$ar"
		[ -e "$ar.$A.tmp" ] && unlink "$ar.$A.tmp"
	fi
	if [ -e "$ar" ] && ! grep -q "xz.9.t1.$ds.d" "$BASE/timings.tsv" 2>/dev/null; then
		scripts/timed_run.sh baseline xz.9.t1.$ds.d "./xz-baseline/build/xz -dc $ar > /dev/null"
	fi
done
