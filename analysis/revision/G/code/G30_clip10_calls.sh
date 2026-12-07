#!/usr/bin/env bash
# Task 3 (variants): 10-bp end clip. The calling BAMs of the three GRCh37 arms (var_12_call_arms.py prep output:
# MAPQ>=25, primary, duplicates removed, 3 bp soft-clipped) are re-clipped with the same tool, `bam trimBam <in> <out>
# 10 --clip` (bamUtil 1.0.15). trimBam counts existing soft clips, so the result is 10 bp soft-clipped at each read end,
# i.e. identical to running prep with 10 instead of 3. Then the unchanged var_12 `call` and `filter` steps.
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G; C=$G/work/clip10
V=/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
PY=/home/test1/.claude-science/conda/envs/python/bin/python
for arm in hs37d5_direct hs37d5_from_chm13 hs37d5_from_cn1; do
  d=$C/vc/$arm/bams; mkdir -p $d
  ls $V/vc/$arm/bams/*.bam | grep -v fifo | while read b; do
    S=$(basename $b .bam); [ -s $d/$S.bam.bai ] && continue
    echo "( bam trimBam $b - 10 --clip 2> $d/$S.trimbam10.log | samtools sort -@2 -m 1G -o $d/$S.bam - && samtools index $d/$S.bam && cp $V/vc/$arm/bams/$S.sex.tsv $d/ )"
  done
done | xargs -P 16 -I{} bash -c "{}"
for arm in hs37d5_direct hs37d5_from_chm13 hs37d5_from_cn1; do
  [ -s $C/vc/$arm/$arm.raw.vcf.gz.tbi ] || nice -n 5 $PY $C/code/var_12_call_arms.py call $arm $C 36
  # restart-safe (5 Dec 2026, second restart): filter writes its table in place; pass_sites.vcf.gz.tbi is its last output
  [ -s $C/vc/$arm/$arm.pass_sites.vcf.gz.tbi ] || $PY $C/code/var_12_call_arms.py filter $arm $C
done
echo CLIP10_CALLS_DONE
