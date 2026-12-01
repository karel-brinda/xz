#!/bin/sh
# Check --batch-size on a full collection (AGENTS.md Sections 2.3, 4.3),
# run from the xz-bact root (untimed):
#   batch_check.sh <bxz> <dataset> <size, e.g. 100M> <mode: fast|small|default> <threads ...>
# For each thread count: archive names <prefix>__0001.tar.xz ..., one
# Stream and one Block each, member prefix <dir>__NNNN/, members of all
# batches in input order, concatenated payload SHA-256 of the collection,
# every batch but the last at least <size>; reports the batch sizes and
# the wall time of the run.
set -u
A=stage1-claude-fable-5.2-high
OUT=benchmarking-files/$A
bin=$1; ds=$2; size=$3; mode=$4; shift 4
case $mode in fast) flag=--fast;; small) flag=--small;; *) flag=;; esac
case $ds in
mpneumo) list=mpneumo_01; dir=mycoplasma_pneumoniae__01; sha=d87feac13fcb73401c12c3faea2a172f52f6080c24ce72c967423815f014bd33;;
spneumo) list=spneumo_13; dir=streptococcus_pneumoniae__13; sha=e13d533706c27de5c25209295d44cf74674e1f92edb9323b9cf1c6d6be17e125;;
mtb) list=mtb_13; dir=mycobacterium_tuberculosis__13; sha=1268ad7255ada55602bc494f050f1e252f1e03fef2e2ab9ceb9c83abbbdb611c;;
salmonella) list=salmonella_46; dir=salmonella_enterica__46; sha=bbfef459f026ea9395f1b6d8c054017c3901b5ffecc49299c180544215de5483;;
ecoli) list=ecoli_23; dir=escherichia_coli__23; sha=4c6dd7eea85a55d605f02801876edd010638c340a3ed93a9b1dee4673a311f65;;
kpneumo) list=kpneumo_04; dir=klebsiella_pneumoniae__04; sha=1ba1f3af6c1c382fceab768a5ec5c30340888bf68f72fef7460aa17722ca4b1e;;
dustbin) list=dustbin_01; dir=dustbin__01; sha=0f7509dafd8f196ca99b32d3da667677baa004aa122a014f941cec90b247a94e;;
*) echo "unknown dataset $ds" >&2; exit 2;;
esac
# threshold in bytes (decimal MB; suffix M or G)
thr=$(echo "$size" | awk '{v=$0; m=1e6; if (v ~ /[Gg]$/) m=1e9; sub(/[MmGg]$/, "", v); printf "%.0f", v*m}')
XZ=./xz-baseline/build/xz
for t in "$@"; do
	d=$OUT/batchchk_${ds}_t$t
	rm -rf "$d"; mkdir -p "$d"
	t0=$(date +%s)
	$bin $flag -T"$t" --batch-size "$size" -d "$dir" benchmarking-files/$list.list "$d/b.tar.xz" \
		|| { echo "$ds $size -T$t: bxz FAILED"; continue; }
	t1=$(date +%s)
	n=$(ls "$d" | wc -l | tr -d ' ')
	ok=OK; i=0; sizes=""; : > "$d.members"
	for f in $(ls "$d" | sort); do
		i=$((i + 1))
		[ "$f" = "$(printf 'b__%04d.tar.xz' $i)" ] || ok="FAIL(name $f)"
		sb=$($XZ --list --verbose "$d/$f" | awk '/Streams:/ && s == "" {s=$2} /Blocks:/ && b == "" {b=$2} END{print s "/" b}')
		[ "$sb" = 1/1 ] || ok="FAIL(blocks $f $sb)"
		pfx=$(printf '%s__%04d/' "$dir" $i)
		$XZ -dc "$d/$f" | tar -tf - > "$d.m1"
		[ "$(grep -vc "^$pfx" "$d.m1")" = 0 ] || ok="FAIL(prefix $f)"
		sed "s|^$pfx||" "$d.m1" >> "$d.members"
		sz=$(stat -f%z "$d/$f" 2>/dev/null || stat -c%s "$d/$f")
		sizes="$sizes $sz"
		[ $i -eq $n ] || [ "$sz" -ge "$thr" ] || ok="FAIL(size $f $sz)"
	done
	sed 's|.*/||' benchmarking-files/$list.list | cmp -s - "$d.members" || ok="FAIL(member order)"
	got=$(for f in $(ls "$d" | sort); do $XZ -dc "$d/$f" | tar -xOf -; done | shasum -a 256 | cut -d' ' -f1)
	[ "$got" = "$sha" ] || ok="FAIL(sha256)"
	echo "$ds --batch-size $size $mode -T$t: $n archives, $ok, $((t1 - t0)) s, bytes:$sizes"
	rm -rf "$d" "$d.members" "$d.m1"
done
