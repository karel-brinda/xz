#!/bin/sh
# Stage 2 BMS runs: time `gxz bms -T1 -v` on BMS component sets
# (s2_timed.sh, host-wide lock), verify every archive with stock tar, xz
# and bzip2 (ms_verify.sh) and test the exact size of the superstring
# member against its cap: 1.10 x B9 (--fast), 1.01 x B9 (default),
# 1.01 x BMM (--small); references from ms_ref.sh and ms_bmm.sh.
#
# The three paths of AGENTS.md, Section 5.2 run through the same command
# on identical components, so that sizes and times are comparable end to
# end (mask and other members are the same bzip2 streams in all three):
#   bms      the BMS policy of the encoder (no overrides)
#   generic  the shared encoder with the Phylo policy: the rows of
#            mode_policy in gxz_enc.c undone with --tune (check these
#            overrides whenever that table changes)
#   stock    unmodified liblzma -9 for the superstring (--stock)
# Usage (from the xz-bact root):
#   ms_run.sh <gxz> <commit> <bms|generic|stock> <fast|default|small> <dataset> [...]
# One TSV row per run is appended to
# benchmarking-files/stage2-claude-fable-5.2-high/ms_results.tsv.
# Exit status: 0 if every row passed (verified, within the cap), 1 if any
# row failed, 3 if none failed but a cap had no reference archive. The
# caps are requirements of the bms policy; generic and stock rows are
# controls, and their overages are reported without failing the run.
# MS_UNTIMED=1 runs without the timing wrapper and its lock (sizes and
# checks only; several datasets can then run side by side; all times and
# throughputs of such rows are NA). MS_THREADS=<N> runs -T<N> (bms policy
# with the fast preset only); the size is then also tested against
# 1.01 x the -T1 row of the same commit, policy and preset.
set -u
A=stage2-claude-fable-5.2-high
OUT=benchmarking-files/$A
D=$OUT/ms
here=$(dirname "$0")
bin=$1; commit=$2; policy=$3; preset=$4; shift 4
case $preset in
fast) flag=--fast; capn=110; ref=b9; gen=--tune=1:4,18:6,3:2,10:8,16:64,17:256;;
default) flag=; capn=101; ref=b9; gen=--tune=42:0;;
small) flag=--small; capn=101; ref=bmm; gen=--tune=42:0,34:2032;;
*) echo "unknown preset $preset" >&2; exit 2;;
esac
case $policy in
bms) extra=;;
generic) extra=$gen;;
stock) extra=--stock;;
*) echo "unknown policy $policy" >&2; exit 2;;
esac
thr=${MS_THREADS:-1}
mkdir -p "$D/out"
res=$OUT/ms_results.tsv
[ -s "$res" ] || printf 'datetime\thost\tcommit\tpolicy\tpreset\tthreads\tdataset\tsuperstr_bytes\tsuperstr_xz_bytes\tref\tref_bytes\tdelta_ref_pct\tb9_bytes\tdelta_b9_pct\tcap\tsuperstr_s\tsuperstr_MBps\tmask_bz2_bytes\tmask_s\tarchive_bytes\tctime_s\ttotal_MBps\tload1\tcmem_kb\tverify\n' > "$res"
sz() { stat -f%z "$1" 2>/dev/null || stat -c%s "$1"; }
pct() { awk -v a="$1" -v b="$2" 'BEGIN{printf "%+.3f", (a / b - 1) * 100}'; }
nfail=0; nna=0; nok=0
for ds in "$@"; do
	p=$D/comp/$ds
	[ -s "$p.superstr" ] && [ -s "$p.mask" ] || { echo "missing components of $ds" >&2; nfail=$((nfail + 1)); continue; }
	exp=gxz.bms.$policy.$preset.t$thr.$ds.c.$commit
	j=; a=
	[ ! -f "$p.joins" ] || j=$p.joins
	[ ! -f "$p.abundances" ] || a=$p.abundances
	# Untimed runs have their own files: they never replace the archive
	# or the log of a timed run.
	u=
	[ -z "${MS_UNTIMED:-}" ] || u=.untimed
	err=$D/out/$ds.$policy.$preset.t$thr$u.err
	ar=$D/out/$ds.$policy.$preset.t$thr$u.bms
	rm -f "$ar"
	if [ -n "${MS_UNTIMED:-}" ]; then
		when=$(date '+%Y-%m-%d %H:%M:%S'); load1=NA; real=NA; rss=NA
		XZ_OPT= XZ_DEFAULTS= "$bin" bms $flag $extra -T$thr -v ${j:+-j "$j"} ${a:+-a "$a"} "$p.superstr" "$p.mask" "$ar" 2> "$err"
		rc=$?
	else
		XZ_OPT= XZ_DEFAULTS= sh "$here/s2_timed.sh" $A "$exp" "$bin" bms $flag $extra -T$thr -v ${j:+-j "$j"} ${a:+-a "$a"} "$p.superstr" "$p.mask" "$ar" 2> "$err"
		rc=$?
		row=$(grep "	$exp	" "$OUT/timings.tsv" | tail -n 1)
		when=$(printf '%s' "$row" | cut -f1); load1=$(printf '%s' "$row" | cut -f2)
		real=$(printf '%s' "$row" | cut -f5); rss=$(printf '%s' "$row" | cut -f10)
	fi
	sb=$(sz "$p.superstr")
	if [ $rc -ne 0 ] || [ ! -s "$ar" ]; then
		printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t%s\tNA\tFAIL(rc=%s)\n' "$when" "$(hostname -s)" "$commit" "$policy" "$preset" "$thr" "$ds" "$sb" "$load1" "$rc" >> "$res"
		nfail=$((nfail + 1))
		continue
	fi
	if v=$(sh "$here/ms_verify.sh" "$ar" "$p.superstr" "$p.mask" "$j" $a 2>&1); then ok=OK; else ok="FAIL($v)"; fi
	xb=$(grep "bms	superstring	" "$err" | sed -e 's/.*out=\([0-9]*\).*/\1/')
	xs=$(grep "bms	superstring	" "$err" | sed -e 's/.*time=\([0-9.]*\).*/\1/')
	mb=$(grep "bms	mask	" "$err" | sed -e 's/.*out=\([0-9]*\).*/\1/')
	ms=$(grep "bms	mask	" "$err" | sed -e 's/.*time=\([0-9.]*\).*/\1/')
	ab=$(sz "$ar")
	# The size that is judged is that of the member in the archive (tar
	# header); the -v line must agree with it.
	# (Python's tarfile: the columns of `tar -tv` differ between tars.)
	tb=$(python3 -I -c 'import sys, tarfile; print(tarfile.open(sys.argv[1]).getmember(sys.argv[2]).size)' "$ar" "$(basename "$p.superstr").xz" 2> /dev/null)
	if [ -z "$tb" ] || [ "$tb" != "${xb:-none}" ]; then
		ok="FAIL(member size: tar ${tb:-none}, -v ${xb:-none})"
	fi
	xb=${tb:-0}
	# A reference counts only if it decodes to the uppercase superstring
	# (ms_refsum.py: digest sidecars written by ms_ref.sh and ms_bmm.sh).
	b9f=$D/ref/b9_$ds.superstr.xz
	if [ -s "$b9f" ] && python3 -I "$here/ms_refsum.py" check "$b9f" "$p.superstr"; then b9=$(sz "$b9f"); db9=$(pct "$xb" "$b9"); else b9=NA; db9=NA; fi
	rf=$D/ref/${ref}_$ds.superstr.xz
	if [ -s "$rf" ] && python3 -I "$here/ms_refsum.py" check "$rf" "$p.superstr"; then
		rb=$(sz "$rf"); dref=$(pct "$xb" "$rb")
		# exact integer test of bytes <= cap * reference
		if [ $((xb * 100)) -le $((rb * capn)) ]; then cap=pass; else cap=OVER; fi
	else
		rb=NA; dref=NA; cap=NA
	fi
	if [ -n "${MS_UNTIMED:-}" ]; then
		xs=NA; ms=NA; mbps=NA
	else
		mbps=$(awk -v n="$sb" -v t="$xs" 'BEGIN{printf "%.2f", n / 1e6 / t}')
	fi
	# Threads: also within 1.01 x the size at -T1 (the last verified such
	# row; a failed -T1 run is no reference).
	if [ "$thr" != 1 ] && [ "$cap" != OVER ]; then
		t1=$(awk -F'\t' -v c="$commit" -v p="$policy" -v q="$preset" -v d="$ds" '$3 == c && $4 == p && $5 == q && $6 == 1 && $7 == d && $9 ~ /^[1-9][0-9]*$/ && $25 == "OK" { v = $9 } END { print v }' "$res")
		if [ -z "$t1" ]; then cap=NA; elif [ $((xb * 100)) -gt $((t1 * 101)) ]; then cap=OVER; fi
	fi
	# Memory limit of the fast and default presets at -T1: 1 GB = 10^6 kB
	# (decimal, as the timing wrapper reports it); 2 GB with threads.
	# Checked before the row is written, so that the row has the verdict.
	if [ "$rss" != NA ] && [ "$preset" != small ]; then
		lim=1000000
		[ "$thr" = 1 ] || lim=2000000
		[ "$ok" != OK ] || [ "$rss" -le "$lim" ] || ok="FAIL(memory $rss kB > $lim kB)"
	fi
	tin=$sb
	for c in mask joins abundances; do [ ! -f "$p.$c" ] || tin=$((tin + $(sz "$p.$c"))); done
	if [ "$real" = NA ]; then tmbps=NA; else tmbps=$(awk -v n="$tin" -v t="$real" 'BEGIN{printf "%.2f", n / 1e6 / t}'); fi
	REF=$(printf '%s' "$ref" | tr 'a-z' 'A-Z')
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$when" "$(hostname -s)" "$commit" "$policy" "$preset" "$thr" "$ds" "$sb" "$xb" "$REF" "$rb" "$dref" "$b9" "$db9" "$cap" "$xs" "$mbps" "$mb" "$ms" "$ab" "$real" "$tmbps" "$load1" "$rss" "$ok" >> "$res"
	tail -n 1 "$res"
	if [ "$ok" != OK ]; then
		nfail=$((nfail + 1))
	elif [ "$policy" != bms ]; then
		nok=$((nok + 1))
	elif [ "$cap" = OVER ]; then
		nfail=$((nfail + 1))
	elif [ "$cap" = NA ]; then
		nna=$((nna + 1))
	else
		nok=$((nok + 1))
	fi
done
echo "ms_run: $policy $preset at $commit: $nok passed, $nfail failed, $nna without a reference" >&2
[ "$nfail" -eq 0 ] || exit 1
[ "$nna" -eq 0 ] || exit 3
