#!/bin/sh
# Stage 2 Phylo runs: time gxz on benchmark collections (s2_timed.sh), verify
# every archive with stock xz + tar (verify.sh), count LZMA2 dictionary
# resets (lzstat) and compare the exact size with the stock reference.
# Usage (from the xz-bact root):
#   s2_run.sh <gxz> <commit> <mode: fast|default|small> <threads> [datasets...]
# Reference: B9 (benchmarking-files/baseline/baseline_<ds>.tar.xz) for fast
# and default; BMM (benchmarking-files/baseline-bmm/bmm_<ds>.tar.xz) for
# small, reported as "NA" while that archive does not exist.
# Exit status: 0 if every row passed (verified, one dictionary reset, within
# the cap), 1 if any row failed, 3 if none failed but a cap could not be
# judged for lack of the reference archive.
# S2_UNTIMED=1: no timing wrapper and no lock (sizes and checks only, times
# NA), so that several datasets can run side by side.
# One TSV row per run is appended to
# benchmarking-files/stage2-claude-fable-5.2-high/results.tsv.
set -u
A=stage2-claude-fable-5.2-high
OUT=benchmarking-files/$A
here=$(dirname "$0")
bin=$1; commit=$2; mode=$3; thr=$4; shift 4
[ $# -gt 0 ] || set -- mpneumo spneumo mtb salmonella ecoli kpneumo dustbin
case $mode in
fast) flag=--fast; capn=110; capd=100;;
default) flag=; capn=101; capd=100;;
small) flag=--small; capn=101; capd=100;;
*) echo "unknown mode $mode" >&2; exit 2;;
esac
[ -x "$OUT/lzstat" ] || cc -O2 -o "$OUT/lzstat" "$here/lzstat.c" -lm || exit 1
res=$OUT/results.tsv
[ -s "$res" ] || printf 'datetime\thost\tcommit\tmode\tthreads\tdataset\tgenomes\tctime_s\tload1\tgenomes_per_s\tcmem_kb\tbytes\tb9_bytes\tdelta_b9_pct\tref\tref_bytes\tdelta_ref_pct\tcap\tverify\tdict_resets\n' > "$res"
nfail=0; nna=0; nok=0
for ds in "$@"; do
	case $ds in
	mpneumo) list=mpneumo_01; dir=mycoplasma_pneumoniae__01;;
	spneumo) list=spneumo_13; dir=streptococcus_pneumoniae__13;;
	mtb) list=mtb_13; dir=mycobacterium_tuberculosis__13;;
	salmonella) list=salmonella_46; dir=salmonella_enterica__46;;
	ecoli) list=ecoli_23; dir=escherichia_coli__23;;
	kpneumo) list=kpneumo_04; dir=klebsiella_pneumoniae__04;;
	dustbin) list=dustbin_01; dir=dustbin__01;;
	*) echo "unknown dataset $ds" >&2; nfail=$((nfail + 1)); continue;;
	esac
	ar=$OUT/gxz_${mode}_t${thr}_$ds.tar.xz
	exp=gxz.phylo.$mode.t$thr.$ds.c.$commit
	if [ -n "${S2_UNTIMED:-}" ]; then
		# Sizes and checks only: no timing wrapper, no lock, times NA.
		ar=$OUT/gxz_${mode}_t${thr}_$ds.untimed.tar.xz
		rm -f "$ar"
		when=$(date '+%Y-%m-%d %H:%M:%S'); load1=NA; real=NA; rss=NA
		XZ_OPT= XZ_DEFAULTS= "$bin" phylo $flag -T"$thr" -d "$dir" "benchmarking-files/$list.list" "$ar" 2> "$OUT/last_run.$ds.err"
		rc=$?
	else
		rm -f "$ar"
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "$exp" "$bin" phylo $flag -T"$thr" -d "$dir" "benchmarking-files/$list.list" "$ar" 2> "$OUT/last_run.err"
		rc=$?
		row=$(grep "	$exp	" "$OUT/timings.tsv" | tail -n 1)
		when=$(printf '%s' "$row" | cut -f1); load1=$(printf '%s' "$row" | cut -f2)
		real=$(printf '%s' "$row" | cut -f5); rss=$(printf '%s' "$row" | cut -f10)
	fi
	n=$(grep -c . "benchmarking-files/$list.list")
	if [ $rc -ne 0 ] || [ ! -s "$ar" ]; then
		printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tFAIL(rc=%s)\tNA\n' "$when" "$(hostname -s)" "$commit" "$mode" "$thr" "$ds" "$n" "$load1" "$rc" >> "$res"
		nfail=$((nfail + 1))
		continue
	fi
	if v=$(sh "$here/verify.sh" "$ds" "$ar" 2>&1); then ok=OK; else ok="FAIL($v)"; fi
	dr=$("$OUT/lzstat" "$ar" | head -n 1 | sed -e 's/.* \([0-9]*\) dict resets.*/\1/')
	bytes=$(stat -f%z "$ar" 2>/dev/null || stat -c%s "$ar")
	b9f=benchmarking-files/baseline/baseline_$ds.tar.xz
	b9=$(stat -f%z "$b9f" 2>/dev/null || stat -c%s "$b9f")
	if [ "$mode" = small ]; then ref=BMM; rf=benchmarking-files/baseline-bmm/bmm_$ds.tar.xz; else ref=B9; rf=$b9f; fi
	if [ -s "$rf" ]; then
		rb=$(stat -f%z "$rf" 2>/dev/null || stat -c%s "$rf")
		dref=$(awk -v a="$bytes" -v b="$rb" 'BEGIN{printf "%+.3f", (a / b - 1) * 100}')
		# exact integer test of bytes <= cap * reference
		if [ $((bytes * capd)) -le $((rb * capn)) ]; then cap=pass; else cap=OVER; fi
	else
		rb=NA; dref=NA; cap=NA
	fi
	# Threads: also within 1.01 x the verified -T1 archive of the same
	# commit, preset and dataset (unjudged if there is none).
	if [ "$thr" != 1 ] && [ "$cap" != OVER ]; then
		t1=$(awk -F'\t' -v c="$commit" -v m="$mode" -v d="$ds" '$3 == c && $4 == m && $5 == 1 && $6 == d && $12 ~ /^[1-9][0-9]*$/ && $19 == "OK" && $20 == 1 { v = $12 } END { print v }' "$res")
		if [ -z "$t1" ]; then cap=NA; elif [ $((bytes * 100)) -gt $((t1 * 101)) ]; then cap=OVER; fi
	fi
	db9=$(awk -v a="$bytes" -v b="$b9" 'BEGIN{printf "%+.3f", (a / b - 1) * 100}')
	if [ "$real" = NA ]; then gps=NA; else gps=$(awk -v n="$n" -v t="$real" 'BEGIN{printf "%.1f", n / t}'); fi
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$when" "$(hostname -s)" "$commit" "$mode" "$thr" "$ds" "$n" "$real" "$load1" "$gps" "$rss" "$bytes" "$b9" "$db9" "$ref" "$rb" "$dref" "$cap" "$ok" "$dr" | tee -a "$res"
	# A row fails when the archive does not verify, has other than one
	# dictionary reset or is over its cap; without the reference archive
	# (BMM) the cap is unjudged.
	if [ "$ok" != OK ] || [ "$dr" != 1 ] || [ "$cap" = OVER ]; then
		nfail=$((nfail + 1))
	elif [ "$cap" = NA ]; then
		nna=$((nna + 1))
	else
		nok=$((nok + 1))
	fi
done
echo "s2_run: $mode -T$thr at $commit: $nok passed, $nfail failed, $nna without a reference" >&2
[ "$nfail" -eq 0 ] || exit 1
[ "$nna" -eq 0 ] || exit 3
