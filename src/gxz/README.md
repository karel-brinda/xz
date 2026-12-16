# GXZ — genomic XZ

`gxz` compresses genomic data into ordinary `.xz` streams, much faster than `xz` at close to the same size, with
encoders specialized for one kind of data each. Everything it writes is read by unmodified `xz`, `tar` and
`bzip2`; there is no GXZ decompressor.

| Command | Data | Output |
|---|---|---|
| `gxz phylo` | phylogenetically ordered bacterial genomes (FASTA, optionally gzip) | MiniPhy-style `.tar.xz` |
| `gxz bms` | components of a BiGreedy Masked Superstring (BMS) archive of a k-mer set | `.bms`: tar of `.xz` and `.bz2` members |

Presets, the same for both commands (sizes are guaranteed targets per dataset, measured against stock `xz` on
the same bytes; see the benchmark tables of the release for what is validated):

| Preset | Size target | Goal |
|---|---|---|
| `--fast` | at most 10% above `xz -9 -T1` | highest throughput |
| *(none)* | at most 1% above `xz -9 -T1` | throughput at the size of `xz -9` |
| `--small` | at most 1% above `xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1` | smallest archive |

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j 4      # build/gxz (and build/xz)
```

Needs zlib and, for `gxz bms`, libbz2. Some systems ship another program called `gxz` (Go XZ): run this one by
path.

## `gxz phylo`

```bash
gxz phylo --fast -d batch genomes.list out.tar.xz        # genomes.list: one FASTA path per line, in order
gxz phylo        -d batch genomes.list out.tar.xz        # default preset
gxz phylo --small -d batch genomes.list out.tar.xz
gxz phylo --fast -T8 -d batch genomes.list out.tar.xz    # 8 threads, still one stream with one dictionary
gxz phylo --fast --batch-size 100 -d batch genomes.list out.tar.xz   # out__0001.tar.xz, ... of about 100 MB
xz -dc out.tar.xz | tar -xf -                             # unpack with stock tools
```

The order of the list is the order in the archive; `gxz` never reorders or reorients sequences. Members are
`<dir>/<file name>` (`-d`, a trailing `.gz` removed) in a deterministic ustar archive. FASTA is normalized: one
upper-case sequence line per record, header lines kept as they are, blank lines and CR removed; every other
character is preserved. `gxz <list> <out.tar.xz>` without a command is `gxz phylo`.

## `gxz bms`

```bash
kmercamel bms -k 31 -A -o x unitigs.fa                    # writes x.superstr, x.mask, x.joins, x.abundances
gxz bms --fast -j x.joins -a x.abundances x.superstr x.mask x.bms
tar -xf x.bms && xz -d x.superstr.xz && bzip2 -d x.mask.bz2 x.joins.bz2 x.abundances.bz2
```

The superstring is coded by the GXZ encoder as `.xz`; mask, joins and abundances are the streams of `bzip2 -9`
(written in-process by the unmodified libbz2, in parallel with `-T<N>`). The superstring is stored in upper case
(with a separate mask, case carries no information); mask, joins and abundances are kept byte for byte. A
case-encoded masked superstring must be split first (`kmercamel ms2mssep`). Before writing, `gxz bms` checks that
mask and joins are digits `0` and `1`, one per position of the superstring (a final line feed is optional and not
counted), and that there are as many abundances as unitigs. `-T<N>` with
N > 1 is available with `--fast`.

## Guarantees

- One `.xz` Stream with one Block and one dictionary; decodes with unmodified `xz`.
- An output is never one of the inputs; a failed run leaves an existing archive untouched and no partial file.
- `-T1` uses one thread; `-T<N>` at most N.
- Memory at `-T1`: about 0.5 GB (`--fast`), below 1 GB (default); `--small` keeps up to 1500 MiB of history
  (less for small inputs and small machines) and needs correspondingly more, as does decompression of its
  archives (like the reference `xz` command above).

## More

`ARCHITECTURE.md` (how it is built), `CONTRIBUTING.md` (invariants, tests, measuring), `recipes/add-mode.md`
(adding a data mode), `bench/` (verification and benchmark scripts). GXZ was developed with AI coding agents
under human supervision; the provenance of every adopted idea is in the project's engineering logs.
