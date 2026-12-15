#!/bin/sh
# Edge cases of `gxz bms` on small synthetic component sets: byte-exact
# round trips through stock tar, xz and bzip2 (ms_verify.sh), and the
# documented rejections. Synthetic data are correctness controls only.
# Usage (from the xz-bact root): ms_edge.sh [<gxz>]
# Prints one line per case and "N/N passed"; exits 1 if any case failed.
set -u
g=${1:-xz-stage2-claude-fable-5.2-high/build/gxz}
here=$(dirname "$0")
t=$(mktemp -d "${TMPDIR:-/tmp}/ms_edge.XXXXXX") || exit 1
trap 'rm -rf "$t"' EXIT
pass=0; total=0; dirp=; preset=--fast

# gen <file> <kind> <bytes>: deterministic test content
gen() {
	python3 -I - "$1" "$2" "$3" <<'EOF'
import random, sys
path, kind, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
r = random.Random(12345 + n)
if kind == "dna":        # one line over ACGT with repeats and point changes
    unit = [r.choice("ACGT") for _ in range(max(1, n // 7))]
    s = []
    while len(s) < n:
        u = list(unit[r.randrange(len(unit)):][:r.randrange(20, 400)])
        if u and r.random() < 0.5:
            u[r.randrange(len(u))] = r.choice("ACGT")
        s += u
    data = ("".join(s[:n]) + "\n").encode()
elif kind == "bits":     # one line over 01 in runs
    s = []
    while len(s) < n:
        s += [r.choice("01")] * r.randrange(1, 60)
    data = ("".join(s[:n]) + "\n").encode()
elif kind == "homo":     # homopolymer
    data = b"A" * n + b"\n"
elif kind == "bin":      # every byte value, NUL and high-bit bytes included
    data = bytes(r.randrange(256) for _ in range(n + 1))
elif kind == "lines":    # short lines (abundances)
    out = []
    while sum(len(x) for x in out) < n + 1:
        out.append(("%d\n" % r.randrange(1, 5000)).encode())
    data = b"".join(out)[:n + 1]
elif kind == "nolf":     # no final line feed
    data = bytes(r.choice(b"ACGT") for _ in range(n + 1))
open(path, "wb").write(data)
EOF
}

ok() { # ok <label> <prefix> [<gxz options>]: must pack and verify
	lab=$1; p=$2; shift 2
	total=$((total + 1))
	j=; a=
	[ ! -f "$p.joins" ] || j=$p.joins
	[ ! -f "$p.abundances" ] || a=$p.abundances
	if "$g" bms $preset "$@" ${j:+-j "$j"} ${a:+--abundances="$a"} "$p.superstr" "$p.mask" "$t/out.bms" 2> "$t/err" \
			&& v=$(DIRP=$dirp sh "$here/ms_verify.sh" "$t/out.bms" "$p.superstr" "$p.mask" "$j" $a 2>&1); then
		pass=$((pass + 1)); echo "ok    $lab"
	else
		echo "FAIL  $lab: ${v:-$(head -n 1 "$t/err")}"
	fi
	rm -f "$t/out.bms"
}

bad() { # bad <label> <args...>: must fail and leave no output
	lab=$1; shift
	total=$((total + 1))
	if "$g" "$@" > "$t/stdout" 2> "$t/err"; then
		echo "FAIL  $lab: accepted"
	elif [ -e "$t/out.bms" ]; then
		echo "FAIL  $lab: output left behind"; rm -f "$t/out.bms"
	else
		pass=$((pass + 1)); echo "ok    $lab (rejected: $(head -n 1 "$t/err" | cut -c1-70))"
	fi
}

# Round trips: sizes around chunk, slice and probe boundaries.
for n in 0 1 2 15 16 17 63 64 65 1000 65535 65536 65537 2097151 2097152 2097153 4194304 4194305 9000000; do
	gen "$t/s$n.superstr" dna "$n"; gen "$t/s$n.mask" bits "$n"
	ok "dna+bits n=$n" "$t/s$n"
done
# All four components; member prefix.
gen "$t/full.superstr" dna 300000; gen "$t/full.mask" bits 300000
# Joins and abundances simulated at random, consistent with the mask: a
# join only inside a run of ones, one abundance per unitig.
sim() { # sim <prefix>: writes <prefix>.joins, .abundances and .units
	python3 -I - "$1" <<'EOF'
import random, sys
p = sys.argv[1]
m = open(p + ".mask").read().rstrip("\n")
r = random.Random(len(m))
j = ["0"] * len(m)
units = 0
for i, c in enumerate(m):
    if c != "1":
        continue
    if i == 0 or m[i - 1] == "0":
        units += 1
    elif r.random() < 0.05:
        j[i] = "1"
        units += 1
open(p + ".joins", "w").write("".join(j) + "\n")
open(p + ".abundances", "w").write("".join("%d\n" % r.randrange(10, 3000) for _ in range(units)))
open(p + ".units", "w").write("%d\n" % units)
EOF
}
sim "$t/full"
ok "four components" "$t/full"
dirp=batch; ok "four components, -d batch" "$t/full" -d batch; dirp=
ok "four components, --stock" "$t/full" --stock
# Abundances without joins: one per run of ones.
gen "$t/runs.superstr" dna 200000; gen "$t/runs.mask" bits 200000
python3 -I -c 'import re,sys; m=open(sys.argv[1]+".mask").read(); open(sys.argv[1]+".abundances","w").write("7\n"*len(re.findall("1+",m)))' "$t/runs"
ok "abundances without joins" "$t/runs"
# Empty set with empty optional components.
: > "$t/e.superstr"; : > "$t/e.mask"; : > "$t/e.joins"; : > "$t/e.abundances"
ok "four empty components" "$t/e"
# Content is not interpreted: any bytes round-trip.
for k in bin homo nolf lines; do
	gen "$t/$k.superstr" "$k" 500000; gen "$t/$k.mask" "$k" 500000
	ok "content kind $k" "$t/$k"
done
gen "$t/mix.superstr" bin 3000000; gen "$t/mix.mask" homo 3000000
ok "binary superstring, constant mask" "$t/mix"
# Lower case, IUPAC codes and N in the superstring.
python3 -I -c 'import random,sys; r=random.Random(7); open(sys.argv[1],"w").write("".join(r.choice("ACGTacgtNRYKMn") for _ in range(400000))+"\n")' "$t/iupac.superstr"
gen "$t/iupac.mask" bits 400000
ok "lower case and IUPAC" "$t/iupac"

# The other presets (default: no flag).
for preset in "" --small; do
	for n in 0 1 17 65536 2097153 9000000; do ok "dna+bits n=$n, preset '$preset'" "$t/s$n"; done
	ok "four components, preset '$preset'" "$t/full"
	for k in bin homo nolf; do ok "content kind $k, preset '$preset'" "$t/$k"; done
	ok "lower case and IUPAC, preset '$preset'" "$t/iupac"
done
preset=--fast

# Rejections.
S=$t/s1000.superstr; M=$t/s1000.mask
gen "$t/a.mask" bits 999
bad "mask shorter than superstring" bms --fast "$S" "$t/a.mask" "$t/out.bms"
bad "mask missing" bms --fast "$S" "$t/nonexistent.mask" "$t/out.bms"
bad "superstring missing" bms --fast "$t/nonexistent.superstr" "$M" "$t/out.bms"
gen "$t/d.joins" bits 7
bad "joins of another length" bms --fast -j "$t/d.joins" "$S" "$M" "$t/out.bms"
bad "joins missing" bms --fast -j "$t/nonexistent.joins" "$S" "$M" "$t/out.bms"
# One abundance too few, one too many, and joins that change the count.
n=$(cat "$t/full.units")
head -n $((n - 1)) "$t/full.abundances" > "$t/few.abundances"
(cat "$t/full.abundances"; echo 5) > "$t/many.abundances"
bad "one abundance too few" bms --fast -j "$t/full.joins" -a "$t/few.abundances" "$t/full.superstr" "$t/full.mask" "$t/out.bms"
bad "one abundance too many" bms --fast -j "$t/full.joins" -a "$t/many.abundances" "$t/full.superstr" "$t/full.mask" "$t/out.bms"
bad "abundances of the joined set without the joins" bms --fast -a "$t/full.abundances" "$t/full.superstr" "$t/full.mask" "$t/out.bms"
bad "abundances with a mask that is not 0/1" bms --fast -a "$t/full.abundances" "$t/bin.superstr" "$t/bin.mask" "$t/out.bms"
bad "--fast --small" bms --fast --small "$S" "$M" "$t/out.bms"
bad "-T2" bms --fast -T2 "$S" "$M" "$t/out.bms"
bad "stdout" bms --fast "$S" "$M" -
bad "output is an input" bms --fast "$S" "$M" "$M"
bad "--batch-size" bms --fast --batch-size 10 "$S" "$M" "$t/out.bms"
bad "two arguments" bms --fast "$S" "$M"
bad "removed flag --ms" --ms --fast "$S" "$M" "$t/out.bms"
bad "--joins outside bms" phylo --fast --joins "$t/full.joins" "$S" "$t/out.bms"
total=$((total + 1))
if cmp -s "$t/s1000.mask" "$t/s1000.mask" && [ "$(wc -c < "$t/s1000.mask")" -eq 1001 ]; then
	pass=$((pass + 1)); echo "ok    input intact after the rejected overwrite"
else
	echo "FAIL  input damaged by the rejected overwrite"
fi

echo "$pass/$total passed"
[ "$pass" -eq "$total" ]
