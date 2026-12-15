# Contributing to GXZ

GXZ lives in `src/gxz/` of an XZ Utils tree. Read `ARCHITECTURE.md` first; `recipes/add-mode.md` walks through
adding a data mode. The rules below are the ones that keep archives correct and results comparable.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j "$(( $(getconf _NPROCESSORS_ONLN) / 2 ))"     # build/gxz and build/xz
```

Needs a C11 compiler, CMake, zlib (gzip input) and libbz2 (`.bz2` members of `gxz bms`; without it `gxz` is
built without that command). `-DCMAKE_C_FLAGS=-DGXZ_PROFILE` keeps helper functions out of line for sampling
profilers; `-DCMAKE_C_FLAGS=-g` gives line numbers.

`gxz` is also the name of the Go XZ command of some distributions: call the binary by path (`build/gxz`).

## Invariants (a change that breaks one is a bug)

1. Every output is decodable by stock tools: `.xz` by unmodified `xz`, `.bz2` by unmodified `bzip2`, the
   container by `tar`. No format extension, no decoder change.
2. Decoded bytes are exactly the specified ones: the canonical tar stream for `gxz phylo`; for `gxz bms` the
   superstring in upper case (ASCII a–z as A–Z, all else unchanged) and every other component byte for byte.
3. One Stream, one Block, one LZMA2 dictionary reset (at the start).
4. `-T1` creates no thread; `-T<N>` never runs more than N.
5. A match candidate is compared with the bytes it copies before it is used.
6. No output may be one of the inputs; a failed run leaves no partial archive and no damaged file.
7. Phylo `--fast` and default: dictionary 64 MiB, peak memory at most 1 GB at `-T1`.

## Tests (run from the directory that holds `xz-baseline/` and `benchmarking-files/`)

```bash
python3 src/gxz/bench/edge_suite.py build/gxz ../xz-baseline/build/xz "$TMPDIR/edge" 1 4   # Phylo edge cases
sh src/gxz/bench/ms_edge.sh build/gxz        # BMS edge cases and rejections
sh src/gxz/bench/out_edge.sh build/gxz       # outputs that are inputs, links, failed runs, thread counts
sh src/gxz/bench/bz2_edge.sh build/gxz       # parallel .bz2 members = bzip2 -9, byte for byte
sh src/gxz/bench/verify.sh mpneumo out.tar.xz   # one Phylo archive against the canonical tar stream
```

(The scripts name `xz-baseline/build/xz` and the benchmark folders relative to the superproject root; run them
from there with the path of the scripts.) All four suites must pass before a commit that touches the encoder,
an adapter or the output code, and the archive sizes of `mpneumo` for the three Phylo presets must be either
unchanged or explained in the commit message.

## Measuring

- Size caps are tested on exact bytes against a stock reference of the same input bytes: B9 = `xz -9 -T1`,
  BMM = `xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1` (xz-baseline v5.8.4).
- Reported timings go through `bench/s2_timed.sh` (one at a time, host-wide lock) with nothing else running;
  everything else is a development run and is labelled so.
- `bench/s2_run.sh` (Phylo) and `bench/ms_run.sh` (BMS) run, verify and judge whole datasets and exit non-zero
  when a row fails. A result from another commit is not a result for the current one.
- Record negative results too (what was tried, on which data, the numbers).

## Code

- C11, tabs, the style of the surrounding file; comments say why, not what.
- Parameters are set only in `gxz_genome_open` and `mode_policy` (`gxz_enc.c`); a new parameter gets a tuning
  index there and a comment with the measurement that fixed its default.
- SIMD needs a guarded scalar fallback.
- A rejected experiment is removed from the code, not left behind a switch.

## Licensing and provenance

`src/gxz/` is 0BSD like XZ Utils. Everything linked or vendored must be under a licence compatible with MIT
(liblzma 0BSD, zlib, bzip2's BSD-style licence). Copyleft code (GPL, LGPL, AGPL) may be read as a reference
but not linked, vendored or adapted. Programs that are only run as separate processes are not affected. Note
the source of every adopted idea (paper, program, file and function) in the commit message when it is adopted.
