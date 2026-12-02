#!/usr/bin/env bash
# Part 2, fix 2: preparation of the PAR-patched chains (leviosam env: samtools 1.21, minimap2 2.28-r1209, leviosam2 0.5.0, bedtools).
# These commands were run interactively on 2 December 2026 and are collected here from the session record; par_fix_chain.py is the script that was run.
set -euo pipefail
R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}
# GIAB v3.6 XY stratification BEDs (chrX/chrY PAR, XTR, ampliconic) used for the chrY categories -> scratch/xy/
mkdir -p scratch/xy
for g in GRCh37 GRCh38 CHM13; do for n in chrX_PAR chrX_XTR chrX_ampliconic chrY_PAR chrY_XTR chrY_ampliconic; do
  u=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/${g}@all/XY/${g}_${n}.bed.gz
  curl -sf -o scratch/xy/${g}_${n}.bed.gz "$u" || rm -f scratch/xy/${g}_${n}.bed.gz     # CHM13 has no ampliconic BEDs
done; done
mkdir -p scratch/fix && cd scratch/fix
samtools faidx $R/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa chrX:1-2394410 > chm13_xpar1.fa
samtools faidx $R/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa chrX:1-2641278 > cn1_xpar1.fa
samtools faidx $R/refs/hs37d5/hs37d5.fa X:1-2699520 > hs37d5_xpar1.fa
samtools faidx $R/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna chrX:1-2781479 > grch38_xpar1.fa
for p in "chm13 grch38" "chm13 hs37d5" "cn1 hs37d5" "cn1 grch38"; do set -- $p
  minimap2 -t 2 -cx asm5 --eqx --secondary=no ${2}_xpar1.fa ${1}_xpar1.fa 2> /dev/null > ${1}_to_${2}.xpar1.paf
done
cd ../..
for p in "chm13 grch38" "chm13 hs37d5" "cn1 hs37d5" "cn1 grch38"; do set -- $p
  python code/par_fix_chain.py $1 $2      # writes <pair>.patched.chain, <pair>.patch_source.bed, <pair>.patched.commit_source.bed (bedtools subtract), <pair>.patch_summary.tsv
done
cd scratch/fix
leviosam2 index -c chm13_to_grch38.patched.chain -p chm13_to_grch38.patched -F $R/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai
leviosam2 index -c cn1_to_hs37d5.patched.chain -p cn1_to_hs37d5.patched -F $R/refs/hs37d5/hs37d5.fa.fai
# then, per library:  bash code/par_fix_lift.sh <library> chm13 grch38 ; bash code/par_fix_lift.sh <library> cn1 hs37d5 ; then python code/par_fix_test.py
