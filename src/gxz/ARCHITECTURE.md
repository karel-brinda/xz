# GXZ architecture

GXZ (`gxz`) is a set of domain-specialized LZMA2 encoders inside the XZ Utils source tree. Every `.xz` it writes
is an ordinary stream (one Stream, one Block, LZMA2, CRC64) that unmodified `xz` decodes; there is no decoder
code in `src/gxz/`. Two data modes exist, each a command:

| Command | Input | Output |
|---|---|---|
| `gxz phylo` | ordered list of bacterial genome FASTA files | MiniPhy-style `.tar.xz` (canonical ustar of normalized FASTA) |
| `gxz bms` | components of a BiGreedy Masked Superstring archive | tar of one `.xz` (superstring) and `.bz2` members (mask, joins, abundances) |

The code separates three concerns. A data mode touches the first two and never the third.

```
 inputs ──► input adapter ──► bytes + spans ──► shared encoder core ──► .xz
            (mode-specific)     add / add_raw     (mode-independent)
                                      ▲
                       policy: preset defaults + mode_policy rows
```

## 1. Input adapters (mode-specific)

| File | Role |
|---|---|
| `gxz.c` | Commands and options; the Phylo driver: list reading, duplicate member names, read-ahead loader, batching |
| `gxz_in.c` | Loading (raw or gzip), FASTA normalization (one upper-case line per record, headers kept), ustar headers |
| `gxz_ms.c` | BMS: component roles, consistency checks (lengths, unitig count vs. abundances), codec routing, tar packing |
| `gxz_bz2.c` | `.bz2` members through the unmodified libbz2 (the bytes of `bzip2 -9`), block-parallel with `-T<N>` |
| `gxz_out.c` | Output files: refused if they are an input (device and inode), written to a temporary sibling, renamed on success |

An adapter gives the encoder bytes through the `gxz_archive` interface (`gxz.h`):

- `add(name, data, len)`: one tar member (header, payload, padding); Phylo.
- `add_raw(data, len)`: bytes as they are, in pieces of any size (`opts.raw`); BMS superstrings and `--raw`.
- `finish()`: tar end-of-archive (not for raw streams), end of the `.xz` Stream.
- `emitted(limit)`: compressed bytes so far, for soft batching.

Buffers passed in are only read during the call. The adapter owns normalization: the encoder codes exactly the
bytes it is given, whatever they are.

## 2. Data modes and presets (policy)

- `enum gxz_data` (`GXZ_DATA_PHYLO`, `GXZ_DATA_MS`) and `enum gxz_mode` (default, `--small`, `--fast`) in `gxz.h`.
- All encoder parameters are set in one function, `gxz_genome_open` (`gxz_enc.c`), through `tune(opts, index,
  default)`. The defaults there are the Phylo policy per preset.
- `mode_policy[]` (same file) lists what another data mode changes: rows of (data mode, preset, tuning index,
  value). BMS has nine rows (for `--fast` a denser 16-mer index and diagonals followed through denser
  mismatches; for default and `--small` an occurrence chain of the longest seed).
- `--tune=IDX:VALUE[,...]` overrides both (development and ablations; e.g. `bench/ms_run.sh` undoes the BMS rows
  to measure the generic policy).

Nothing else depends on the data mode: no branch on it exists in the parser, the coder or the serialization.

## 3. Shared encoder core (`gxz_enc.c`, `gxz_crc.c`)

Input is cut into *waves* of one or more *slices* (4 MiB at `-T1`). Bytes carry a span class, text or DNA,
decided line by line (`feed_lines`: lines of 64 or more bytes are DNA); the class only selects the parser.

1. **Index** (`index_piece`, `ix_insert`): sampled 16-mers of raw bytes, hash table with chains over the last
   64 MiB.
2. **DNA parser** (`parse_dna`): seeds from the index, exact extension (`mlen`, SIMD with scalar fallback),
   cost-based choice between diagonals, continuation through mismatches as literal + rep0. Produces tokens.
3. **Text parser** (`dp_block` with text arenas `ta_*`): forward dynamic programming over FASTA and tar headers
   with 3-byte and 6-byte hash chains.
4. **Optimal parse of DNA** (default and `--small`, `-T1`; `resolve_slice`, `dp_block`, `dt_*`): between long
   copies, candidates are the nearest earlier occurrences of the 4-, 11-, 12- and 13-base seeds at a position
   (direct tables of 2-bit packed k-mers), the DNA parser's matches, and, in the BMS policy, earlier occurrences
   of the 13-base seed. Prices come from the coder's live model; the parse includes the two-step moves "literal
   + rep0" and "match + literal + rep0".
5. **Coder** (`enc_*`, `rc_*`, `chunk_*`): LZMA literals, matches and repeated matches, range coding, LZMA2
   chunks, `.xz` Stream header, Block, index and footer through liblzma's public header functions.

`gxz_stock.c` is a second implementation of `gxz_archive` over the unmodified liblzma `-9` encoder (`--stock`):
the reference path for ablations and tests.

## 4. Contracts at the extension points

- **Dictionary and distances.** A match may copy from at most 64 MiB back (`GXZ_DICT_SIZE`), the dictionary of
  `xz -9`. `--small` keeps a longer history (up to 1500 MiB, less for short inputs and small hosts) and declares
  it in the LZMA2 header; beyond 64 MiB only the seed tables supply candidates. A candidate is legal iff its
  distance is at most the retained history and at most the bytes already fed; **every candidate is compared
  byte by byte with the bytes it would copy before it is used**, whatever produced it (hashes, 2-bit codes and
  table entries are hints, never proofs).
- **Lengths.** LZMA match lengths are 2…273; longer copies are split by the coder (`enc_match_run`).
- **Input bounds and look-ahead.** The window buffer has 64 readable bytes after its end; seed tables read 16
  bytes ahead (`DT_LOOK`) and only insert positions that have them.
- **Resets.** One dictionary reset, at the first chunk; none later (also in uncompressed chunks). Coder state is
  reset where a wave of several slices is coded in parallel. `bench/lzstat` counts both.
- **Threads.** `-T1` creates no thread. `-T<N>` uses a pool of N threads including the caller (`pool_*`); the
  Phylo loader runs as a job of that pool. The live optimal parse is serial, so default and `--small` use the
  `--fast`-style wave parser with `-T<N>`, N > 1 (larger output; `gxz bms` rejects that combination).
- **Memory.** `--fast` about 0.5 GB, default about 0.65–0.95 GB (limit 1 GB at `-T1`); `--small` grows with the
  retained history. All large arrays are allocated in `gxz_genome_open` and freed in `finish`.
- **SIMD.** `mlen_long` (SSE2/AVX2 with run-time dispatch, NEON) and CRC64 (PMULL on arm64) have portable C
  fallbacks selected at compile or run time.

## 5. Checking an archive

`bench/verify.sh` (Phylo: `xz -t`, SHA-256 of the whole canonical tar stream, members, payload hash, one Stream
and Block), `bench/ms_verify.sh` (BMS: every member with stock `xz` or `bzip2`, `.bz2` members byte-identical to
`bzip2 -9`), `bench/lzstat` (symbol statistics, dictionary and state resets). Edge suites: `bench/edge_suite.py`
(Phylo), `bench/ms_edge.sh` (BMS), `bench/out_edge.sh` (output safety), `bench/bz2_edge.sh` (parallel bzip2).
