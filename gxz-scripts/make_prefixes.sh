#!/bin/sh
# Recreate the development prefix lists (first N genomes of a collection) in
# this agent's per-host output directory: make_prefixes.sh
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT" || exit 1
D=benchmarking-files/stage1-claude-opus-5.5-extra
mkdir -p "$D"
while read -r name n list; do
  head -n "$n" "benchmarking-files/$list.list" > "$D/$name.list"
done <<'LIST'
mp1 1 mpneumo_01
mp5 5 mpneumo_01
mp20 20 mpneumo_01
sp120 120 spneumo_13
sp400 400 spneumo_13
mtb60 60 mtb_13
sa150 150 salmonella_46
ec40 40 ecoli_23
ec150 150 ecoli_23
kp40 40 kpneumo_04
db60 60 dustbin_01
LIST
ls "$D"/*.list
