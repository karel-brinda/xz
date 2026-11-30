#!/bin/sh
# Untimed checks that complete a validation (AGENTS.md Section 4.3), run
# from the xz-bact root after run_timed.sh has written the archives:
#   1. LZMA2 chunk statistics of every -T<N> archive (bench/lzstat):
#      exactly one dictionary reset (chunk 0), number of state resets;
#   2. --batch-size 0.3M on mpneumo_01 at the given thread counts: naming,
#      Streams/Blocks 1/1 per batch, member prefix, concatenated payload
#      SHA-256, every non-final batch >= the threshold.
# Usage: postcheck.sh <bxz> <lzstat> <mode> <threads ...>
set -u
A=stage1-claude-fable-5.2-high
OUT=benchmarking-files/$A
bin=$1; lzstat=$2; mode=$3; shift 3
case $mode in
fast) flag=--fast;;
small) flag=--small;;
*) flag=;;
esac
XZ=./xz-baseline/build/xz
for t in "$@"; do
	[ "$t" -gt 1 ] || continue
	for ds in mpneumo spneumo mtb salmonella ecoli kpneumo dustbin; do
		ar=$OUT/opt_${mode}_t${t}_$ds.tar.xz
		[ -e "$ar" ] || continue
		echo "chunks -T$t $ds: $($lzstat "$ar" | head -n 1)"
	done
done
sha=d87feac13fcb73401c12c3faea2a172f52f6080c24ce72c967423815f014bd33
for t in "$@"; do
	d=$OUT/batch_t$t
	rm -rf "$d"; mkdir -p "$d"
	$bin $flag -T"$t" --batch-size 0.3M -d mycoplasma_pneumoniae__01 \
		benchmarking-files/mpneumo_01.list "$d/mp.tar.xz" || { echo "batch -T$t: bxz FAILED"; continue; }
	n=$(ls "$d" | wc -l | tr -d ' ')
	ok=OK
	i=0
	for f in $(ls "$d" | sort); do
		i=$((i + 1))
		want=$(printf 'mp__%04d.tar.xz' $i)
		[ "$f" = "$want" ] || ok="FAIL(name $f)"
		sb=$($XZ --list --verbose "$d/$f" | awk '/Streams:/ && s == "" {s=$2} /Blocks:/ && b == "" {b=$2} END{print s "/" b}')
		[ "$sb" = 1/1 ] || ok="FAIL(blocks $f $sb)"
		pfx=$(printf 'mycoplasma_pneumoniae__01__%04d/' $i)
		bad=$($XZ -dc "$d/$f" | tar -tf - | grep -vc "^$pfx")
		[ "$bad" = 0 ] || ok="FAIL(prefix $f)"
		sz=$(stat -f%z "$d/$f" 2>/dev/null || stat -c%s "$d/$f")
		[ $i -eq $n ] || [ "$sz" -ge 300000 ] || ok="FAIL(size $f $sz)"
	done
	got=$(for f in $(ls "$d" | sort); do $XZ -dc "$d/$f"; done > /dev/null 2>&1; for f in $(ls "$d" | sort); do $XZ -dc "$d/$f" | tar -xOf -; done | shasum -a 256 | cut -d' ' -f1)
	[ "$got" = "$sha" ] || ok="FAIL(sha256)"
	echo "batch -T$t: $n archives, $ok"
	rm -rf "$d"
done
