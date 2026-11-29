#!/bin/sh
# Run gxz on benchmark collections, time it and verify with stock xz + tar.
# Usage: run_gxz.sh <gxz-binary> <tag> "<gxz options>" [datasets...]
# (run from the xz-bact root). Appends TSV rows to
# benchmarking-files/cf52h/results_<tag>.tsv:
#   dataset  options  bytes  real_s  user_s  sys_s  maxrss_bytes  verify
set -u
bin=$1; tag=$2; opts=$3; shift 3
[ $# -gt 0 ] || set -- mpneumo spneumo mtb salmonella ecoli kpneumo dustbin
out=benchmarking-files/cf52h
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
	ar=$out/${tag}_$ds.tar.xz
	tf=$out/${tag}_$ds.time
	/usr/bin/time -l $bin $opts -d $dir benchmarking-files/$list.list $ar 2> $tf
	real=$(awk '/ real /{print $1}' $tf)
	user=$(awk '/ real /{print $3}' $tf)
	sys=$(awk '/ real /{print $5}' $tf)
	rss=$(awk '/maximum resident set size/{print $1}' $tf)
	if v=$(sh "$(dirname "$0")"/verify.sh $ds $ar 2>&1); then ok=OK; else ok="FAIL($v)"; fi
	bytes=$(stat -f%z $ar 2>/dev/null || stat -c%s $ar)
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$opts" "$bytes" "$real" "$user" "$sys" "$rss" "$ok" >> $out/results_$tag.tsv
done
