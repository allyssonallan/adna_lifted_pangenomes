#!/usr/bin/env bash
# Build a personalised diploid genome on hs37d5 from one phased 1000 Genomes phase 3 individual.
#   SNVs + sequence-resolved indels/MNPs (symbolic SV alleles excluded); bcftools consensus -H 1 / -H 2;
#   the per-haplotype chain file (-c) is the coordinate map back to hs37d5.
# Usage: 01_build_diploid.sh <sample> <kg_vcf_dir> <hs37d5.fa> <outdir> <chrom>
set -euo pipefail
S=$1; KG=$2; REF=$3; OUT=$4; C=$5
mkdir -p "$OUT"
V=$(ls "$KG"/ALL.chr$C.phase3_*.genotypes.vcf.gz)
# subset to the donor, keep records where the donor carries a non-reference allele, trim unused ALT alleles,
# drop symbolic alleles (<CN0>, <INS:ME:ALU>, ...)
bcftools view --threads 2 -s "$S" -a -c 1 -Ou "$V" | bcftools view -e 'ALT~"<"' -Oz -o "$OUT/$S.chr$C.vcf.gz"
bcftools index -t "$OUT/$S.chr$C.vcf.gz"
for H in 1 2; do
  samtools faidx "$REF" "$C" | bcftools consensus -s "$S" -H $H -c "$OUT/$S.chr$C.h$H.chain" "$OUT/$S.chr$C.vcf.gz" \
     2> "$OUT/$S.chr$C.h$H.consensus.log" | sed "1s/.*/>${C}_h$H/" > "$OUT/$S.chr$C.h$H.fa"
done
bcftools stats "$OUT/$S.chr$C.vcf.gz" | grep ^SN > "$OUT/$S.chr$C.stats.txt"
