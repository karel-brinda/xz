#!/bin/sh
# Validation of one gxz build on a quiet host: every run goes through the
# timing wrapper (one at a time, host-wide lock), is verified with stock
# tools and judged against its size cap (s2_run.sh, ms_run.sh). Start it
# when nothing else is running; it takes about two hours.
# Usage (from the xz-bact root): validate_all.sh <gxz> <commit> [phylo|bms|all]
#   VAL_BMS="<dataset> ..."   BMS datasets (default: the five core sets)
#   VAL_B9="<dataset> ..."    BMS datasets whose stock xz -9 is re-timed
#   VAL_GENERIC="fast default" presets of the generic-policy control
# Prints one summary line per step; rows go to results.tsv, ms_results.tsv
# and timings.tsv of benchmarking-files/stage2-claude-fable-5.2-high/.
# Exit status: 1 if any step had a failed row, else 3 if a cap had no
# reference archive, else 0.
set -u
bin=$1; commit=$2; what=${3:-all}
here=$(dirname "$0")
A=stage2-claude-fable-5.2-high
D=benchmarking-files/$A
bms=${VAL_BMS:-ecoli_k15 chm13_k15 hmicro_k31 ecoli_k31 hmicrou_k31}
b9=${VAL_B9:-ecoli_k15 hmicro_k31}
worst=0
step() { # step <label> <command...>
	lab=$1; shift
	t0=$(date +%s)
	"$@" > "$D/validate.last.log" 2>&1
	rc=$?
	# Worst status so far: 1 (a failed row) over 3 (a cap without its
	# reference) over 0.
	if [ "$rc" -ne 0 ] && [ "$worst" -ne 1 ]; then
		if [ "$rc" -eq 3 ]; then worst=3; else worst=1; fi
	fi
	echo "$(date '+%H:%M:%S') rc=$rc $(( $(date +%s) - t0 )) s  $lab: $(tail -n 1 "$D/validate.last.log")"
	cat "$D/validate.last.log" >> "$D/validate.$commit.log"
}
echo "validate_all: $bin $commit $what, load $(uptime | sed 's/.*load average[s]*: *//')"
if [ "$what" = all ] || [ "$what" = phylo ]; then
	for mode in fast default small; do
		step "phylo $mode -T1" sh "$here/s2_run.sh" "$bin" "$commit" $mode 1
	done
	for t in 4 8; do
		step "phylo fast -T$t" sh "$here/s2_run.sh" "$bin" "$commit" fast $t
	done
fi
if [ "$what" = all ] || [ "$what" = bms ]; then
	for preset in fast default small; do
		step "bms $preset -T1" sh "$here/ms_run.sh" "$bin" "$commit" bms $preset $bms
	done
	# Control: the shared encoder with the Phylo policy (VAL_GENERIC lists
	# the presets; default: fast).
	for preset in ${VAL_GENERIC:-fast}; do
		step "bms generic $preset -T1" sh "$here/ms_run.sh" "$bin" "$commit" generic $preset $bms
	done
	for t in 4 8; do
		MS_THREADS=$t step "bms fast -T$t" env MS_THREADS=$t sh "$here/ms_run.sh" "$bin" "$commit" bms fast $bms
	done
	# Stock xz -9 -T1 and bzip2 -9 of the same bytes, timed on the quiet host.
	for ds in $b9; do
		step "xz -9 -T1 $ds" sh "$here/s2_timed.sh" $A "xz.9.t1.bms_$ds.superstr.c.quiet" \
			sh -c "xz-baseline/build/xz -9 -T1 -c '$D/ms/comp/$ds.superstr' > /dev/null"
		step "bzip2 -9 $ds" sh "$here/s2_timed.sh" $A "bzip2.9.bms_$ds.mask.c.quiet" \
			sh -c "bzip2 -9 -c '$D/ms/comp/$ds.mask' > /dev/null"
	done
fi
echo "validate_all: done $(date '+%H:%M:%S'), status $worst"
exit $worst
