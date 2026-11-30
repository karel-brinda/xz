# gxz-scripts: development and validation scripts of `bxz` (stage1-claude-opus-5.5-extra)

All scripts locate the `xz-bact` checkout from their own path (override with
`XZ_BACT_ROOT`) and write only to `benchmarking-files/stage1-claude-opus-5.5-extra/`
of the host they run on (per-host data, never committed; `AGENTS.md` §3.5).

| Script | Purpose |
|---|---|
| `make_prefixes.sh` | Recreate the prefix lists used in the log (`sp400`, `ec150`, `db60`, `mtb60`, ...) |
| `tbench.sh` | One protocol-compliant timing (`scripts/timed_run.sh`) + SHA-256, member, memory and `Blocks` checks; appends `results.tsv` |
| `full_fast.sh <mode> <T>` | `tbench.sh` over all 7 collections |
| `full_valid.sh` | Full validation: `--fast` at T1/T4/T`J`, `--small` T1, `--batch-size 10M` at T1/T4/T`J` (`J` detected at run time: 8 on the x86_64 development host, 5 on the M1 reference host) |
| `batch_check.sh` | `--batch-size` naming, `Streams/Blocks`, member prefixes and concatenated SHA-256 |
| `edge_suite.py <bxz> <xz> <workdir>` | Synthetic edge-case suite (32 runs) with an independent reference normalizer |
| `results_table.py` | Section 0.2 result rows from `results.tsv` and the shared baselines |
| `ab.sh`, `sweep.sh`, `sweep_min.sh`, `sweep_anchor.sh`, `tdp_ab.sh`, `one_genome.sh` | Untimed development comparisons (not for reported timings) |
| `neon_emu/` | NEON sampling kernel vs. scalar kernel by intrinsic emulation (non-Arm hosts) |
| `run_baseline.sh`, `ref_runs.sh`, `bench.sh`, `datasets.sh` | Earlier baseline/reference helpers (shared baselines are per host) |

Bring-up on a new host (after `make` and the per-host `xz-baseline` baselines):
```sh
J=$(( $(getconf _NPROCESSORS_ONLN) / 2 ))
cmake -S xz-stage1-claude-opus-5.5-extra -B xz-stage1-claude-opus-5.5-extra/build -DCMAKE_BUILD_TYPE=Release
cmake --build xz-stage1-claude-opus-5.5-extra/build -j "$J"
xz-stage1-claude-opus-5.5-extra/gxz-scripts/make_prefixes.sh
python3 xz-stage1-claude-opus-5.5-extra/gxz-scripts/edge_suite.py \
  xz-stage1-claude-opus-5.5-extra/build/bxz xz-baseline/build/xz \
  benchmarking-files/stage1-claude-opus-5.5-extra/edge
```
