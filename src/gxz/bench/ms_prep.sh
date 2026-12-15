#!/bin/sh
# Prepare BMS component sets from the masked superstrings of Zenodo record
# 23767300 (CC BY 4.0; downloaded and MD5-checked beforehand into
# benchmarking-files/stage2-claude-fable-5.2-high/ms/zenodo/): every
# case-encoded masked superstring (FASTA, one record) is split with
# `kmercamel ms2mssep` into <name>.superstr and <name>.mask (0/1).
# Usage (from the xz-bact root): ms_prep.sh [<name> ...]      (default: all)
#   KMERCAMEL=<path to the kmercamel binary> (default: the local dev build)
# Short names: <dataset>_k<k>, with the datasets
#   ecoli   E. coli pangenome, 661k HQ assemblies   (ecoli_pangenome_661k_HQ)
#   chm13   human genome assembly CHM13 v2.0        (human_genome_assembly_chm13.v2.0)
#   hprc    HPRC human assemblies, HQ               (hprc_human_assemblies_HQ)
#   hgi     human genome, Illumina reads            (human_genome_illumina)
#   hmicro  human microbiome, Illumina SRS063932    (human_microbiome_illumina_srs063932)
#   rnaseq  human RNA-seq SRX348811                 (human_rnaseq_srx348811)
set -u
D=benchmarking-files/stage2-claude-fable-5.2-high/ms
K=${KMERCAMEL:-$D/src-kmercamel-dev/kmercamel}
mkdir -p "$D/comp"
table='ecoli_k15 ecoli_pangenome_661k_HQ.S_bigreedyMS_Fromsimplitigs.k_15.z_1
ecoli_k31 ecoli_pangenome_661k_HQ.S_bigreedyMS_Fromsimplitigs.k_31.z_1
ecoli_k63 ecoli_pangenome_661k_HQ.S_bigreedyMS_Fromsimplitigs.k_63.z_1
chm13_k15 human_genome_assembly_chm13.v2.0.S_bigreedyMS_Fromunitigs.k_15.z_1
chm13_k31 human_genome_assembly_chm13.v2.0.S_bigreedyMS_Fromsimplitigs.k_31.z_1
chm13_k63 human_genome_assembly_chm13.v2.0.S_bigreedyMS_Fromsimplitigs.k_63.z_1
chm13_k127 human_genome_assembly_chm13.v2.0.S_bigreedyMS_Fromunitigs.k_127.z_1
hprc_k15 hprc_human_assemblies_HQ.S_bigreedyMS_Fromunitigs.k_15.z_1
hprc_k31 hprc_human_assemblies_HQ.S_bigreedyMS_Fromsimplitigs.k_31.z_1
hprc_k63 hprc_human_assemblies_HQ.S_bigreedyMS_Fromsimplitigs.k_63.z_1
hgi_k15 human_genome_illumina.S_bigreedyMS_Fromunitigs.k_15.z_2
hgi_k31 human_genome_illumina.S_bigreedyMS_Fromsimplitigs.k_31.z_2
hmicro_k31 human_microbiome_illumina_srs063932.S_bigreedyMS_Fromsimplitigs.k_31.z_2
rnaseq_k15 human_rnaseq_srx348811.S_bigreedyMS_Fromunitigs.k_15.z_2
rnaseq_k31 human_rnaseq_srx348811.S_bigreedyMS_Fromsimplitigs.k_31.z_2'
[ $# -gt 0 ] || set -- $(printf '%s\n' "$table" | cut -d' ' -f1)
rc=0
for ds in "$@"; do
	key=$(printf '%s\n' "$table" | awk -v d="$ds" '$1 == d { print $2 }')
	[ -n "$key" ] || { echo "unknown name $ds" >&2; rc=1; continue; }
	f=$D/zenodo/$key.fa.xz
	[ -s "$f" ] || { echo "missing $f" >&2; rc=1; continue; }
	[ ! -s "$D/comp/$ds.superstr" ] || [ ! -s "$D/comp/$ds.mask" ] || { echo "have $ds"; continue; }
	# Both stages of the pipe must succeed (a failed decode still lets
	# ms2mssep write two line feeds), and the pair must be one line of
	# bases and one line of 0/1 of the same length.
	st=$D/comp/$ds.status
	rm -f "$st"
	{ xz-baseline/build/xz -dc "$f" || echo "xz failed" > "$st"; } \
		| "$K" ms2mssep -s "$D/comp/$ds.superstr.tmp" -m "$D/comp/$ds.mask.tmp" - 2> "$D/comp/$ds.prep.log" \
		|| echo "kmercamel failed" >> "$st"
	ns=$(wc -c < "$D/comp/$ds.superstr.tmp" 2> /dev/null || echo 0)
	nm=$(wc -c < "$D/comp/$ds.mask.tmp" 2> /dev/null || echo 0)
	if [ -s "$st" ]; then
		why=$(tr '\n' ' ' < "$st")
	elif [ "$ns" -lt 2 ] || [ "$ns" != "$nm" ]; then
		why="lengths: superstring $ns, mask $nm"
	elif LC_ALL=C tr -d '01\n' < "$D/comp/$ds.mask.tmp" | head -c 1 | grep -q .; then
		why="mask is not 0/1"
	elif [ "$(LC_ALL=C tr -cd '\n' < "$D/comp/$ds.mask.tmp" | wc -c)" -ne 1 ]; then
		why="mask is not one line"
	else
		why=
	fi
	rm -f "$st"
	if [ -z "$why" ] && mv "$D/comp/$ds.superstr.tmp" "$D/comp/$ds.superstr" \
			&& mv "$D/comp/$ds.mask.tmp" "$D/comp/$ds.mask"; then
		echo "$ds $ns bytes"
	else
		echo "FAILED $ds: ${why:-rename}" >&2
		rm -f "$D/comp/$ds.superstr.tmp" "$D/comp/$ds.mask.tmp" "$D/comp/$ds.superstr" "$D/comp/$ds.mask"
		rc=1
	fi
done
exit $rc
