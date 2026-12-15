#!/bin/sh
# Stage 2 BMS runs: time `gxz bms` on BMS component sets (s2_timed.sh),
# verify every archive with stock tar, xz and bzip2 (ms_verify.sh) and
# compare the exact size of the superstring member with the stock
# reference B9 (ms_ref.sh). With policy "generic" or "stock" only the
# superstring is coded (--raw), with the Phylo policy of the shared
# encoder or with unmodified liblzma -9, for the three-path comparison of
# AGENTS.md, Section 5.2.
# Usage (from the xz-bact root):
#   ms_run.sh <gxz> <commit> <policy: bms|generic|stock> <dataset> [...]
# One TSV row per run is appended to
# benchmarking-files/stage2-claude-fable-5.2-high/ms_results.tsv.
set -u
A=stage2-claude-fable-5.2-high
OUT=benchmarking-files/$A
D=$OUT/ms
here=$(dirname "$0")
bin=$1; commit=$2; policy=$3; shift 3
mkdir -p "$D/out"
res=$OUT/ms_results.tsv
[ -s "$res" ] || printf 'datetime\thost\tcommit\tpolicy\tpreset\tthreads\tdataset\tsuperstr_bytes\tsuperstr_xz_bytes\tb9_bytes\tdelta_b9_pct\tcap\tsuperstr_s\tsuperstr_MBps\tmask_bz2_bytes\tmask_s\tarchive_bytes\tctime_s\tload1\tcmem_kb\tverify\n' > "$res"
sz() { stat -f%z "$1" 2>/dev/null || stat -c%s "$1"; }
nfail=0; nna=0; nok=0
for ds in "$@"; do
	p=$D/comp/$ds
	[ -s "$p.superstr" ] || { echo "missing $p.superstr" >&2; nfail=$((nfail + 1)); continue; }
	exp=gxz.bms.$policy.fast.t1.$ds.c.$commit
	j=; a=
	[ ! -f "$p.joins" ] || j=$p.joins
	[ ! -f "$p.abundances" ] || a=$p.abundances
	err=$D/out/$ds.$policy.err
	case $policy in
	bms) ar=$D/out/$ds.bms
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "$exp" "$bin" bms --fast -T1 -v ${j:+-j "$j"} ${a:+-a "$a"} "$p.superstr" "$p.mask" "$ar" 2> "$err";;
	generic) ar=$D/out/$ds.generic.superstr.xz
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "$exp" "$bin" phylo --raw --fast -T1 "$p.superstr" "$ar" 2> "$err";;
	stock) ar=$D/out/$ds.stock.superstr.xz
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "$exp" "$bin" bms --raw --stock -T1 "$p.superstr" "$ar" 2> "$err";;
	*) echo "unknown policy $policy" >&2; exit 2;;
	esac
	rc=$?
	row=$(grep "	$exp	" "$OUT/timings.tsv" | tail -n 1)
	when=$(printf '%s' "$row" | cut -f1); load1=$(printf '%s' "$row" | cut -f2)
	real=$(printf '%s' "$row" | cut -f5); rss=$(printf '%s' "$row" | cut -f10)
	sb=$(sz "$p.superstr")
	b9f=$D/ref/b9_$ds.superstr.xz
	if [ $rc -ne 0 ] || [ ! -s "$ar" ]; then
		printf '%s\t%s\t%s\t%s\tfast\t1\t%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t%s\tNA\tFAIL(rc=%s)\n' "$when" "$(hostname -s)" "$commit" "$policy" "$ds" "$sb" "$load1" "$rc" >> "$res"
		nfail=$((nfail + 1))
		continue
	fi
	if [ "$policy" = bms ]; then
		if v=$(sh "$here/ms_verify.sh" "$ar" "$p.superstr" "$p.mask" "$j" $a 2>&1); then ok=OK; else ok="FAIL($v)"; fi
		xb=$(grep "bms	superstring	" "$err" | sed -e 's/.*out=\([0-9]*\).*/\1/')
		xs=$(grep "bms	superstring	" "$err" | sed -e 's/.*time=\([0-9.]*\).*/\1/')
		mb=$(grep "bms	mask	" "$err" | sed -e 's/.*out=\([0-9]*\).*/\1/')
		ms=$(grep "bms	mask	" "$err" | sed -e 's/.*time=\([0-9.]*\).*/\1/')
	else
		if xz-baseline/build/xz -dc "$ar" | cmp -s - "$p.superstr"; then ok=OK; else ok="FAIL(round trip)"; fi
		xb=$(sz "$ar"); xs=$real; mb=NA; ms=NA
	fi
	ab=$(sz "$ar")
	if [ -s "$b9f" ]; then
		b9=$(sz "$b9f")
		d=$(awk -v a="$xb" -v b="$b9" 'BEGIN{printf "%+.3f", (a / b - 1) * 100}')
		# exact integer test of bytes <= 1.10 * reference
		if [ $((xb * 100)) -le $((b9 * 110)) ]; then cap=pass; else cap=OVER; fi
	else
		b9=NA; d=NA; cap=NA
	fi
	mbps=$(awk -v n="$sb" -v t="$xs" 'BEGIN{printf "%.1f", n / 1e6 / t}')
	printf '%s\t%s\t%s\t%s\tfast\t1\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$when" "$(hostname -s)" "$commit" "$policy" "$ds" "$sb" "$xb" "$b9" "$d" "$cap" "$xs" "$mbps" "$mb" "$ms" "$ab" "$real" "$load1" "$rss" "$ok" >> "$res"
	tail -n 1 "$res"
	if [ "$ok" != OK ] || [ "$cap" = OVER ]; then
		nfail=$((nfail + 1))
	elif [ "$cap" = NA ]; then
		nna=$((nna + 1))
	else
		nok=$((nok + 1))
	fi
done
echo "ms_run: $policy at $commit: $nok passed, $nfail failed, $nna without a reference" >&2
[ "$nfail" -eq 0 ] || exit 1
[ "$nna" -eq 0 ] || exit 3
