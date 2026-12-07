#!/usr/bin/env bash
# Second restart (5 Dec 2026): finish the clip-10 GRCh37 variant arms (G30, resumes: trimmed BAMs, hs37d5_direct raw
# VCF and finished bcftools chunks are kept) in one I/O slot, then var_20 + var_22 on the clip-10 genotype tables
# (no BAM reading), then reassemble clip_sensitivity.tsv (G23). Launched as systemd unit rt-G-clip10.
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G; C=$G/work/clip10; PY=/home/test1/.claude-science/conda/envs/python/bin/python
echo "=== restart2 $(date -Is)" >> $G/logs/G30_clip10_calls.log
/home/test1/adna_clinical/revision_tracks/io_slot.sh bash $G/scripts/G30_clip10_calls.sh >> $G/logs/G30_clip10_calls.log 2>&1
grep -q CLIP10_CALLS_DONE $G/logs/G30_clip10_calls.log
cd $C; export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH  # bcftools 1.21 / tabix of the pipeline env
[ -s out/hs37d5.arm_pairwise.tsv ] || $PY code/var_20_compare_arms.py hs37d5 out > $G/logs/G34_clip10_var20.log 2>&1
$PY code/var_22_contig_scope.py out out > $G/logs/G34_clip10_var22.log 2>&1
$PY $G/scripts/G23_assemble_clip.py > $G/logs/G23_assemble_clip.log 2>&1
echo CLIP10_CHAIN_DONE
