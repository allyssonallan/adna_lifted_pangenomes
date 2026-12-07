#!/usr/bin/env bash
# Split the existing AdapterRemoval-trimmed Enoque65 FASTQ into 10M-read chunks exactly as run_full.py trim_fn does
# (trimming itself is not repeated: same trimmed reads as the paper run).
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G; L=/home/test1/adna_clinical/leviosam2_experiments
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
cd $G/root/full/chunks/Enoque65
pigz -dc -p 4 $L/full/trim/Enoque65.trim.fq.gz | split -l 40000000 -d -a 3 --additional-suffix=.fq --filter='pigz -p 4 > $FILE.gz' - c
echo "split $(date)" > $G/root/full/done/Enoque65.trim.done
