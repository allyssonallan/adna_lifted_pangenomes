#!/usr/bin/env bash
# Re-map Enoque65 with bwa aln -l 1024 -n 0.01 -o 2 (+samse) to hs37d5, GRCh38 no-alt, CHM13v2.0 maskedY+rCRS and
# CN1 v1.0.1 maskedY+rCRS, then the four levioSAM2 lifts, with the repository's own driver (scripts/run_full.py at
# commit 2220436, unmodified) run from a pipeline root inside G/ (refs and chains symlinked read-only).
# Seed argument = 1024 (paper run used 32). Waits for G01 (chunk split) to finish.
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
while [ ! -e $G/root/full/done/Enoque65.trim.done ]; do sleep 60; done
cd $G/root
nice -n 10 python3 scripts/run_full.py full/samples.tsv full ${CORES:-160} 1024
