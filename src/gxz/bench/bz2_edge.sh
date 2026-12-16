#!/bin/sh
# The .bz2 members of `gxz bms --fast -T<N>` (gxz_bz2.c: blocks compressed
# in parallel and spliced) must be byte-identical to `bzip2 -9 -c` of the
# component, whatever the thread count. Inputs are chosen around libbz2's
# block-cutting rule: sizes at which a block is exactly full at the end of
# the input, runs of 254-257 and multiples of 255 equal bytes, long
# constant stretches (one block then covers up to 46 MB of input), random
# bits, and every byte value.
# Usage (from the xz-bact root): bz2_edge.sh [<gxz>]
# Prints failures and "N/N passed"; exits 1 if any case failed.
set -u
g=${1:-xz-stage2-claude-fable-5.2-high/build/gxz}
t=$(mktemp -d "${TMPDIR:-/tmp}/bz2_edge.XXXXXX") || exit 1
trap 'rm -rf "$t"' EXIT
pass=0; total=0

gen() { # gen <kind> <bytes> -> $t/m.mask and a superstring of the same length
	python3 -I - "$t/m" "$1" "$2" <<'EOF'
import random, sys
p, kind, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
r = random.Random(n * 7 + len(kind))
if kind == "rand":      # no long runs: one block byte per input byte
    d = bytes(r.randrange(256) for _ in range(n))
    d = bytes(b if i == 0 or b != d[i - 1] else b ^ 1 for i, b in enumerate(d))
elif kind == "rand01":  # 0/1 in runs of 1..3: one block byte per input byte
    out = bytearray()
    c = 48
    while len(out) < n:
        out += bytes([c]) * r.randrange(1, 4)
        c ^= 1
    d = bytes(out[:n])
elif kind == "runs01":  # 0/1 in runs of 250..260 and multiples of 255
    out = bytearray()
    while len(out) < n:
        out += bytes([r.choice(b"01")]) * r.choice((250, 253, 254, 255, 256, 257, 258, 260, 510, 511, 765, 1, 2, 3, 4, 5))
    d = bytes(out[:n])
elif kind == "bits":    # random 0/1: short runs
    d = bytes(r.choice(b"01") for _ in range(n))
elif kind == "runs":    # runs of 250..260 and multiples of 255 equal bytes
    out = bytearray()
    while len(out) < n:
        out += bytes([r.choice(b"01ACGT")]) * r.choice((250, 253, 254, 255, 256, 257, 258, 260, 510, 511, 765, 1, 2, 3, 4, 5))
    d = bytes(out[:n])
elif kind == "const":   # one byte value
    d = b"0" * n
elif kind == "mix":     # constant stretches between random bits
    out = bytearray()
    while len(out) < n:
        out += b"1" * r.randrange(0, 3000000)
        out += bytes(r.choice(b"01") for _ in range(r.randrange(0, 400000)))
    d = bytes(out[:n])
open(p + ".mask", "wb").write(d)
open(p + ".superstr", "wb").write(b"A" * n)
EOF
}

# gxz bms accepts only digits 0 and 1 in a mask. The kinds rand and runs
# hold other bytes and are packed with the test hook GXZ_TEST_BMS_NOCHECK
# (hook=1): the splicing code must not depend on the alphabet.
hook=
chk() { # chk <label>: all thread counts give the bytes of bzip2 -9
	bzip2 -9 -c "$t/m.mask" > "$t/ref.bz2" || { echo "bzip2 failed"; exit 1; }
	for T in 2 3 4 8; do
		total=$((total + 1))
		if ${hook:+env GXZ_TEST_BMS_NOCHECK=1} "$g" bms --fast -T$T "$t/m.superstr" "$t/m.mask" "$t/o.bms" 2> "$t/err" \
				&& tar -xOf "$t/o.bms" m.mask.bz2 | cmp -s - "$t/ref.bz2"; then
			pass=$((pass + 1))
		else
			echo "FAIL  $1 -T$T: $(head -n 1 "$t/err")"
		fi
	done
}

# One block exactly full at, just before and just after the end of the input.
for n in 899979 899980 899981 899982 899983 899984 899985 899986 1799960 1799962 1799963 1799964 1799966; do
	hook=1; gen rand $n; chk "rand n=$n"; hook=
	gen rand01 $n; chk "rand01 n=$n"
done
for n in 0 1 2 3 4 5 254 255 256 257 510 511 1000 900000 5000000 12345678; do
	gen bits $n; chk "bits n=$n"
	hook=1; gen runs $n; chk "runs n=$n"; hook=
	gen runs01 $n; chk "runs01 n=$n"
done
# A constant input fills a block after ceil(899981 / 5) * 255 = 45,899,235
# bytes: that length and twice it, each +-1 (round boundaries at -T2).
for n in 45899234 45899235 45899236 91798469 91798470 91798471 229495150 229495155 229495160 100000000; do
	gen const $n; chk "const n=$n"
done
gen mix 60000000; chk "mix n=60000000"
# Without the hook, a mask of other bytes is rejected.
total=$((total + 1))
gen rand 1000
if "$g" bms --fast -T4 "$t/m.superstr" "$t/m.mask" "$t/o2.bms" 2> "$t/err" || [ -e "$t/o2.bms" ]; then
	echo "FAIL  mask of arbitrary bytes accepted without the test hook"
else
	pass=$((pass + 1))
fi
hook=1; gen rand 20000000; chk "rand n=20000000"; hook=
gen rand01 20000000; chk "rand01 n=20000000"

# The parallel path must really be taken: -v reports the spliced blocks.
total=$((total + 1))
"$g" bms --fast -T4 -v "$t/m.superstr" "$t/m.mask" "$t/o.bms" 2> "$t/err"
nb=$(grep "bms	mask	" "$t/err" | sed -e 's/.*blocks=\([0-9]*\).*/\1/')
if grep "bms	mask	" "$t/err" | grep -q "(parallel)" && [ "${nb:-0}" -ge 20 ]; then
	pass=$((pass + 1)); echo "ok    parallel path taken: $nb blocks spliced"
else
	echo "FAIL  parallel path not taken: $(grep "bms	mask	" "$t/err")"
fi
# ... and at -T1 it is not.
total=$((total + 1))
"$g" bms --fast -T1 -v "$t/m.superstr" "$t/m.mask" "$t/o.bms" 2> "$t/err"
if grep "bms	mask	" "$t/err" | grep -q "blocks=0 (one stream)"; then
	pass=$((pass + 1)); echo "ok    -T1: one libbz2 stream"
else
	echo "FAIL  -T1: $(grep "bms	mask	" "$t/err")"
fi
# Forced fallback after the first round (test hook): the member is cut
# back and rewritten as one stream, with the same bytes.
total=$((total + 1))
if GXZ_TEST_BZ2_FALLBACK=1 "$g" bms --fast -T4 -v "$t/m.superstr" "$t/m.mask" "$t/o.bms" 2> "$t/err" \
		&& grep "bms	mask	" "$t/err" | grep -q "blocks=0 (one stream)" \
		&& tar -xOf "$t/o.bms" m.mask.bz2 | cmp -s - "$t/ref.bz2" \
		&& tar -tf "$t/o.bms" > /dev/null; then
	pass=$((pass + 1)); echo "ok    forced fallback: one stream, same bytes"
else
	echo "FAIL  forced fallback: $(grep "bms	mask	" "$t/err")"
fi

echo "$pass/$total passed"
[ "$pass" -eq "$total" ]
