#!/usr/bin/env bash
# Damage-aware re-genotyping with ANGSD at the bcftools candidate sites (CN1 v1.0.1 coordinates).
# Inputs : results/adna_qc/<S>/<S>.dedup.bam (MAPQ>=25, duplicates removed; from 16_adna_qc.sh)
#          full/vc/cn1/cn1.raw.vcf.gz candidate sites (biallelic SNVs)
# Groups : Lindo exomes (USER-treated libraries; Lindo et al. 2016 trimmed 5 bp per read end) -> -trim 5
#          Enoque65 (non-UDG; 27-30% terminal C->T/G->A) -> -trim 10
#          Brazil2/Brazil12 (10% subsample of SRA exports) -> -trim 10, pseudo-haploid only
# Calls  : (a) diploid: -GL 2 (GATK model) -doMajorMinor 4 (reference = major) -doPost 2 (uniform prior)
#              -doGeno 5 -postCutoff 0.95 -geno_minDepth 3 (Lindo exomes only; jointly for allele estimation)
#          (b) pseudo-haploid: -doHaploCall 1 (random base) for every library
# Usage: 18_angsd_calls.sh <threads>
set -euo pipefail
cd "$(dirname "$0")/.."
T=${1:-32}
REF=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
O=results/angsd; mkdir -p $O
# site list: biallelic SNVs from the bcftools candidate set (built with the leviosam env's bcftools if absent here)
[ -s $O/sites.txt ] || bcftools view -m2 -M2 -v snps full/vc/cn1/cn1.raw.vcf.gz -Ou | bcftools query -f '%CHROM\t%POS\n' > $O/sites.txt
angsd sites index $O/sites.txt 2> $O/sites_index.log
cut -f1 $O/sites.txt | uniq | sort -u > $O/regions.txt
ls results/adna_qc/Lindo*/Lindo*.dedup.bam > $O/lindo.bamlist
COMMON="-ref $REF -sites $O/sites.txt -rf $O/regions.txt -minMapQ 25 -minQ 30 -uniqueOnly 1 -remove_bads 1 -P $T"
# (a) diploid genotypes, Lindo exomes
angsd -bam $O/lindo.bamlist $COMMON -trim 5 -GL 2 -doMajorMinor 4 -doMaf 1 -doPost 2 -doGeno 5 -postCutoff 0.95 \
  -doCounts 1 -geno_minDepth 3 -out $O/lindo_diploid > $O/lindo_diploid.log 2>&1
# (b) pseudo-haploid, per group
angsd -bam $O/lindo.bamlist $COMMON -trim 5 -doHaploCall 1 -doCounts 1 -doMajorMinor 4 -out $O/lindo_haplo > $O/lindo_haplo.log 2>&1
for S in Enoque65 Brazil2 Brazil12; do
  echo results/adna_qc/$S/$S.dedup.bam > $O/$S.bamlist
  angsd -bam $O/$S.bamlist $COMMON -trim 10 -doHaploCall 1 -doCounts 1 -doMajorMinor 4 -out $O/${S}_haplo > $O/${S}_haplo.log 2>&1
done
echo "angsd done: $(zcat $O/lindo_diploid.geno.gz | wc -l) diploid sites; $(zcat $O/lindo_haplo.haplo.gz | tail -n +2 | wc -l) haplo sites"
