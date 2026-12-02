#!/usr/bin/env bash
# Prepare CN1 (T2T Han Chinese diploid genome, CRGD v1.0.1 'combine') as an alternative levioSAM2 source genome.
#
# Reference: refs/cn1/CN1v1.0.1_maskedY_rCRS.fa  (built in-session from CN1_combine.v1.0.1.fasta.gz)
#   * chrY PARs hard-masked. CN1 publishes no PAR coordinates; they were located by aligning the CHM13v2 chrY PAR
#     sequences (chm13v2.0_PAR.bed) to CN1 chrY with minimap2 asm5 (refs/cn1/par_vs_cn1Y.paf) and set manually:
#       PAR2 chrY:65325839-65662189 - one 333 kb block, MAPQ 60, 97.7% identity (passed a >=10 kb, >=95% filter),
#            extended to the chrY end as in CHM13;
#       PAR1 chrY:0-2404321 - one 2.49 Mb block, MAPQ 60, query 5,647-2,458,309 -> CN1 10,801-2,404,310, but only
#            90.1% gap-inclusive identity (did NOT pass the 95% filter; interval set by hand and extended to the
#            telomere). Treat the PAR1 boundary as approximate (+/- the unaligned query ends).
#     (refs/cn1/CN1_v1.0.1_chrY_PAR.derived.bed)
#   * chrM replaced by rCRS (CN1's own chrM is 16,571 bp; rCRS 16,569 bp)
#
# Chains (source = CN1 v1.0.1):
#   official  : CRGD CN1_combine.v1.0.over.GRCh38.p14.chain, renamed to the no-alt analysis set, ALT/patch targets,
#               chr15 (v1.0 != v1.0.1 length) and chrM removed, + rCRS identity chain
#   selfbuilt : minimap2 -cx asm5 --cs <GRC nuclear> <CN1 nuclear> | transanno minimap2chain; chains rescored by aligned
#               bases (transanno writes a constant score), chainSort | chainNet (CN1 side) | netChainSubset so each CN1
#               base is in at most one top-level chain; + rCRS identity chain.
#               The only route to GRCh37: CRGD has no CN1 -> GRCh37 chain.
# Commit-source BED : CN1 regions with no chain block over >= 5 kb (levioSAM2-experiments rule)
# Defer-target BED  : the levioSAM2-experiments low-mappability target BEDs (target coordinates, reused as-is)
set -euo pipefail
cd "$(dirname "$0")/.."
C=refs/cn1; SC=$C/selfchain; T=scripts/cn1_chain_tools.py
CN1FAI=$C/CN1v1.0.1_maskedY_rCRS.fa.fai
H37FAI=refs/hs37d5/hs37d5.fa.fai
H38FAI=refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai
mkdir -p chains
python3 $T official --chain $C/CN1_combine.v1.0.over.GRCh38.p14.chain --source-fai $CN1FAI --target-fai $H38FAI \
  --out chains/cn1-grch38.official.chain
python3 $T addmt --chain chains/cn1-grch38.official.chain --target-name chrM
cp $SC/CN1v1.0.1_to_hs37d5.net.chain chains/cn1-hs37d5.selfbuilt.chain
python3 $T addmt --chain chains/cn1-hs37d5.selfbuilt.chain --target-name MT
cp $SC/CN1v1.0.1_to_grch38.net.chain chains/cn1-grch38.selfbuilt.chain
python3 $T addmt --chain chains/cn1-grch38.selfbuilt.chain --target-name chrM
python3 $T check chains/cn1-grch38.official.chain:$CN1FAI:$H38FAI \
                 chains/cn1-hs37d5.selfbuilt.chain:$CN1FAI:$H37FAI \
                 chains/cn1-grch38.selfbuilt.chain:$CN1FAI:$H38FAI
for c in cn1-grch38.official cn1-hs37d5.selfbuilt cn1-grch38.selfbuilt; do
  python3 $T unliftable --chain chains/$c.chain --source-fai $CN1FAI --out chains/$c.commit_source.bed
done
cp chains/chm13v2-hs37d5.defer_target.bed chains/cn1-hs37d5.selfbuilt.defer_target.bed
cp chains/chm13v2-grch38.defer_target.bed chains/cn1-grch38.selfbuilt.defer_target.bed
cp chains/chm13v2-grch38.defer_target.bed chains/cn1-grch38.official.defer_target.bed
leviosam2 index -c chains/cn1-hs37d5.selfbuilt.chain -p chains/cn1-hs37d5.selfbuilt -F $H37FAI
leviosam2 index -c chains/cn1-grch38.selfbuilt.chain -p chains/cn1-grch38.selfbuilt -F $H38FAI
leviosam2 index -c chains/cn1-grch38.official.chain  -p chains/cn1-grch38.official  -F $H38FAI
ls -la chains/cn1-*
