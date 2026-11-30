#!/bin/sh
# Publish missing shared xz-baseline -9 -T1 reference timings and archives
# (AGENTS.md Section 4.3): one locked timing per dataset for compression
# and one for decompression. An experiment that already has a row in the
# shared timings.tsv is never re-measured, and an existing archive is
# never overwritten: when the archive exists but its timing row does not,
# the stream is compressed again for the timing only and the result is
# compared with the published archive (xz is deterministic).
# Usage: shared_baseline.sh <dataset> [...]   (run from the xz-bact root)
set -u
A=stage1-claude-fable-5.2-high
BASE=benchmarking-files/baseline
TSV=$BASE/timings.tsv
mkdir -p "$BASE"
has_row() { [ -e "$TSV" ] && cut -f 3 "$TSV" | grep -qx "$1"; }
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
	tmp=$ar.$A.tmp
	if ! has_row "xz.9.t1.$ds.c"; then
		scripts/timed_run.sh baseline xz.9.t1.$ds.c \
			"python3 scripts/make_ustar.py -d $dir benchmarking-files/$list.list | ./xz-baseline/build/xz -9 -T1 -c > $tmp"
		if [ -s "$tmp" ]; then
			if [ -e "$ar" ]; then
				if cmp -s "$tmp" "$ar"; then
					echo "$ds: timing output identical to the published archive"
				else
					echo "$ds: timing output DIFFERS from the published archive (kept: published)"
				fi
			else
				mv -n "$tmp" "$ar" && echo "$ds: archive published"
			fi
		else
			echo "$ds: compression produced no output"
		fi
		[ -e "$tmp" ] && unlink "$tmp"
	fi
	if [ -e "$ar" ] && ! has_row "xz.9.t1.$ds.d"; then
		scripts/timed_run.sh baseline xz.9.t1.$ds.d "./xz-baseline/build/xz -dc $ar > /dev/null"
	fi
done
