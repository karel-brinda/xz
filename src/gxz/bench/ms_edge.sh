#!/bin/sh
# Edge cases of gxz bms: uppercase superstring and byte-exact remaining
# components through stock tar, xz and bzip2 (ms_verify.sh), and the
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
        start = r.randrange(len(unit))
        length = r.randrange(20, 400)
        u = unit[start:start + length]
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
    size = 0
    while size < n + 1:
        out.append(("%d\n" % r.randrange(1, 5000)).encode())
        size += len(out[-1])
    data = b"".join(out)[:n + 1]
elif kind == "nolf":     # no final line feed
    data = bytes(r.choice(b"ACGT") for _ in range(n + 1))
open(path, "wb").write(data)
EOF
}

ok() { # ok <label> <prefix> [<gxz options>]: must pack and verify
	lab=$1; p=$2; shift 2
	total=$((total + 1))
	j=; a=; v=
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

acc() { # acc <label> <gxz args...>: must succeed
	lab=$1; shift
	total=$((total + 1))
	if "$g" "$@" > "$t/stdout" 2> "$t/err"; then
		pass=$((pass + 1)); echo "ok    $lab"
	else
		echo "FAIL  $lab: $(head -n 1 "$t/err")"
	fi
	rm -f "$t/out.bms"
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
# Only ASCII lowercase bytes in the superstring change: its content is not
# interpreted. The mask has one digit per position (the bytes of the
# superstring without its final line feed, if any).
maskfor() { # maskfor <prefix> <rand|zeros|ones> <lf|nolf>: writes <prefix>.mask
	python3 -I - "$1" "$2" "$3" <<'EOF'
import random, sys
p, kind, lf = sys.argv[1:4]
d = open(p + ".superstr", "rb").read()
n = len(d) - d.endswith(b"\n")
r = random.Random(n)
m = {"zeros": b"0" * n, "ones": b"1" * n}.get(kind) or bytes(r.choice(b"01") for _ in range(n))
open(p + ".mask", "wb").write(m + (b"\n" if lf == "lf" else b""))
EOF
}
for k in bin homo nolf lines; do
	gen "$t/$k.superstr" "$k" 500000; maskfor "$t/$k" rand lf
	ok "content kind $k" "$t/$k"
done
maskfor "$t/homo" rand nolf; ok "superstring with, mask without final LF" "$t/homo"; maskfor "$t/homo" rand lf
maskfor "$t/nolf" rand nolf; ok "superstring and mask without final LF" "$t/nolf"; maskfor "$t/nolf" rand lf
gen "$t/mix.superstr" bin 3000000; maskfor "$t/mix" zeros lf
ok "binary superstring, constant mask" "$t/mix"
maskfor "$t/mix" ones nolf; ok "binary superstring, mask of ones without LF" "$t/mix"
# Lower case, IUPAC codes and N in the superstring.
python3 -I -c 'import random,sys; r=random.Random(7); open(sys.argv[1],"w").write("".join(r.choice("ACGTacgtNRYKMn") for _ in range(400000))+"\n")' "$t/iupac.superstr"
gen "$t/iupac.mask" bits 400000
ok "lower case and IUPAC" "$t/iupac"
printf 'aCgT\n' > "$t/case.superstr"
printf '1100\n' > "$t/case.mask"
ok "uppercase bases, independent 0/1 mask" "$t/case"
ok "uppercase bases, independent 0/1 mask, --stock" "$t/case" --stock
# Lowercase letters on both sides of the 4 MiB read boundary, no final LF.
python3 -I - "$t/boundary" <<'EOF'
import sys
p = sys.argv[1]
n = (1 << 22) - 1
open(p + ".superstr", "wb").write(b"A" * n + b"ryNacgt")
open(p + ".mask", "wb").write(b"0" * n + b"1010010")
EOF
ok "case across two input buffers, no final LF" "$t/boundary"

# The other presets (default: no flag).
for preset in "" --small; do
	for n in 0 1 17 65536 2097153 9000000; do ok "dna+bits n=$n, preset '$preset'" "$t/s$n"; done
	ok "four components, preset '$preset'" "$t/full"
	for k in bin homo nolf; do ok "content kind $k, preset '$preset'" "$t/$k"; done
	ok "lower case and IUPAC, preset '$preset'" "$t/iupac"
	ok "uppercase bases, independent 0/1 mask, preset '$preset'" "$t/case"
done
preset=--fast
# Threads (--fast only).
for n in 0 1 17 65536 2097153 9000000; do ok "dna+bits n=$n, --fast -T4" "$t/s$n" -T4; done
ok "four components, --fast -T3" "$t/full" -T3
ok "lower case and IUPAC, --fast -T8" "$t/iupac" -T8

# Rejections.
S=$t/s1000.superstr; M=$t/s1000.mask
ssum=$(shasum -a 256 < "$S"); msum=$(shasum -a 256 < "$M")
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
# Mask and joins are digits 0 and 1 with an optional final line feed, with
# or without abundances; a final line feed is not a position.
printf 'ACGT\n' > "$t/p.superstr"; printf 'ACGT' > "$t/q.superstr"
pm() { printf -- "$3" > "$t/p.mask"; "$1" "mask $4 for '$2'" bms --fast "$t/$2.superstr" "$t/p.mask" "$t/out.bms"; }
pm bad p '11000' "of five digits without LF (same bytes, other positions)"
pm bad q '110\n' "of three digits with LF (same bytes, other positions)"
pm bad p '110\n' "one digit short"
pm bad p '11000\n' "one digit long"
pm bad p '1100\n\n' "with two final line feeds"
pm bad p '1100\r\n' "with CR LF"
pm bad p '11\n00' "with a line feed in the middle"
pm bad p '1120\n' "with the digit 2"
pm bad p '11 0\n' "with a space"
pm bad p 'ACGT\n' "of letters"
pm bad p '11\00010\n' "with a NUL byte"
pm bad p '11\2610\n' "with a high-bit byte"
pm bad p '\n' "that is empty"
pm acc p '1100\n' "with LF"
pm acc p '1100' "without LF"
pm acc q '1100\n' "with LF, superstring without"
pm acc q '1100' "without LF, superstring without"
printf '1100\n' > "$t/p.mask"
pj() { printf -- "$2" > "$t/p.joins"; "$1" "joins $3" bms --fast -j "$t/p.joins" "$t/p.superstr" "$t/p.mask" "$t/out.bms"; }
pj bad '0a00\n' "with a letter"
pj bad '000\n' "one digit short"
pj bad '00000' "of five digits without LF"
pj acc '0100' "without LF beside a mask with LF"
pj acc '0100\n' "with LF"
gen "$t/binm.superstr" bin 500000; gen "$t/binm.mask" bin 500000
bad "mask of arbitrary bytes" bms --fast "$t/binm.superstr" "$t/binm.mask" "$t/out.bms"
bad "mask of arbitrary bytes, with abundances" bms --fast -a "$t/full.abundances" "$t/binm.superstr" "$t/binm.mask" "$t/out.bms"
# The first and the last byte of a 4 MiB read buffer, and the last byte.
python3 -I - "$t" <<'EOF'
import sys
t = sys.argv[1]
n = 3 * (1 << 22)
open(t + "/big.superstr", "wb").write(b"A" * n + b"\n")
for name, pos in (("b0", (1 << 22) - 1), ("b1", 1 << 22), ("b2", n - 1), ("b3", 0)):
    m = bytearray(b"0" * n + b"\n")
    m[pos] = ord("x")
    open(t + "/" + name + ".mask", "wb").write(m)
open(t + "/big.mask", "wb").write(b"0" * (n - 1) + b"1\n")
open(t + "/big.abundances", "wb").write(b"5\n")
EOF
for b in b0 b1 b2 b3; do bad "mask with a letter at a buffer boundary ($b)" bms --fast "$t/big.superstr" "$t/$b.mask" "$t/out.bms"; done
ok "mask exactly three read buffers long, with abundances" "$t/big"
bad "--fast --small" bms --fast --small "$S" "$M" "$t/out.bms"
bad "-T2 without --fast" bms -T2 "$S" "$M" "$t/out.bms"
bad "-T2 with --small" bms --small -T2 "$S" "$M" "$t/out.bms"
bad "stdout" bms --fast "$S" "$M" -
bad "output is an input" bms --fast "$S" "$M" "$M"
bad "--batch-size" bms --fast --batch-size 10 "$S" "$M" "$t/out.bms"
bad "two arguments" bms --fast "$S" "$M"
bad "removed flag --ms" --ms --fast "$S" "$M" "$t/out.bms"
bad "--joins outside bms" phylo --fast --joins "$t/full.joins" "$S" "$t/out.bms"
total=$((total + 1))
if [ "$(shasum -a 256 < "$M")" = "$msum" ] && [ "$(shasum -a 256 < "$S")" = "$ssum" ]; then
	pass=$((pass + 1)); echo "ok    inputs unchanged after the rejected runs"
else
	echo "FAIL  an input was changed by a rejected run"
fi

# Abundances are integers separated by white space (the reader of
# `kmercamel bms2unitigs`): counted as tokens, not as lines.
printf 'ACGT\n' > "$t/k.superstr"; printf '1000\n' > "$t/k.mask"; printf '0000\n' > "$t/k.joins"
ab() { printf -- "$2" > "$t/k.abundances"; "$1" "abundances: $3" bms --fast -j "$t/k.joins" -a "$t/k.abundances" "$t/k.superstr" "$t/k.mask" "$t/out.bms"; }
ab bad '10 20\n' "two integers on one line for one unitig"
ab bad '10\n20\n' "two lines for one unitig"
ab bad '' "none for one unitig"
ab bad '\n\n' "blank lines only"
ab bad 'ten\n' "a word"
ab bad '1.5\n' "a decimal fraction"
ab bad '-\n' "a minus sign alone"
ab bad '1234567890123456789\n' "19 digits"
ab bad '10x\n' "digits followed by a letter"
ab acc '10\n' "one integer"
ab acc '\n  10\t\n\n' "one integer among blank lines and spaces"
ab acc '10' "no final line feed"
ab acc '-10\n' "a negative integer"
ab acc '123456789012345678\n' "18 digits"
printf '1100110011\n' > "$t/k2.mask"; printf 'ACGTACGTAC\n' > "$t/k2.superstr"
printf '7 8\n9\n' > "$t/k2.abundances"
acc "abundances: three integers on two lines for three unitigs" bms --fast -a "$t/k2.abundances" "$t/k2.superstr" "$t/k2.mask" "$t/out.bms"

echo "$pass/$total passed"
[ "$pass" -eq "$total" ]
