#!/usr/bin/env bash
# Adapt the levioSAM2-experiments chain resources (CHM13v2 -> hg19 / GRCh38) to the references used here.
#  * The hg19 chain uses UCSC names (chr1, chr1_gl000191_random, chrUn_gl000227, chrM). Our GRCh37 target is hs37d5
#    (1, GL000191.1, MT). chr1-22/X/Y and GL contig sequences are identical between hg19 and b37: only names change.
#  * hg19 chrM (NC_001807, 16,571 bp) is NOT rCRS (hs37d5 MT, 16,569 bp), so chrM chains are dropped.
#    mtDNA is analysed against rCRS directly and never lifted.
#  * The GRCh38 chain already matches the NCBI no-alt analysis-set names.
#  * .clft indexes are rebuilt against the target .fai actually used here (not the shipped ones).
set -euo pipefail
cd "$(dirname "$0")/.."
X=repos/levioSAM2-experiments/resources
mkdir -p chains
python3 scripts/rename_hg19_to_b37.py \
  --chain-in  $X/chm13-hg19/chm13v2-hg19.chain \
  --chain-out chains/chm13v2-hs37d5.chain \
  --bed-in    $X/chm13-hg19/chm13v2-hg19-lt0.98-map_reduction_k100_e0.01.bed \
  --bed-out   chains/chm13v2-hs37d5.defer_target.bed
# source-unliftable BED is in CHM13 coordinates -> unchanged
cp $X/chm13-hg19/chm13v2-hg19-source-unliftable-s_5000-winnowmap2-exc_1.bed chains/chm13v2-hs37d5.commit_source.bed
cp $X/chm13-grch38/chm13v2-grch38.chain chains/chm13v2-grch38.chain
cp $X/chm13-grch38/chm13v2-grch38-source-unliftable-s_5000-winnowmap2-exc_1.bed chains/chm13v2-grch38.commit_source.bed
cp $X/chm13-grch38/chm13v2-grch38-lt0.98-map_reduction_k100_e0.01.bed chains/chm13v2-grch38.defer_target.bed
python3 scripts/rename_hg19_to_b37.py --check \
  chains/chm13v2-hs37d5.chain:refs/hs37d5/hs37d5.fa.fai \
  chains/chm13v2-grch38.chain:refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai \
  chains/chm13v2-hs37d5.chain:refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa.fai:source \
  chains/chm13v2-grch38.chain:refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa.fai:source
leviosam2 index -c chains/chm13v2-hs37d5.chain -p chains/chm13v2-hs37d5 -F refs/hs37d5/hs37d5.fa.fai
leviosam2 index -c chains/chm13v2-grch38.chain -p chains/chm13v2-grch38 -F refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai
ls -la chains
