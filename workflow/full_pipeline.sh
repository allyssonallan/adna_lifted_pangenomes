#!/usr/bin/env bash
# Full re-run from raw reads, in the order used for the paper. Each stage calls the scripts as they were run; the
# stage functions only supply the documented arguments. Run from the repository root:
#     source config/config.env; bash workflow/full_pipeline.sh <stage ...|all>
# Stages: reads refs chains map qc compare newregions variants coverage simulation variants_arms mhc
#
# STATUS: stages were run one by one during the project (commands and versions in each directory's README.md).
# This driver has been syntax-checked only; it has not been executed end to end as one command.
# Manual prerequisites (not scripted; see workflow/README.md): reference FASTA downloads into refs/, the T2T-CN1
# masked reference (or the Zenodo copy), clones of levioSAM2-experiments under repos/, CHM13 annotation under annot/chm13/.
set -euo pipefail
cd "$(dirname "$0")/.."; source config/config.env
T=${THREADS:-48}
run() { echo "[$(date +%F' '%T)] $*"; "$@"; }
samples() { cut -f1 full/samples.tsv | tail -n +2; }

stage_reads()  { run bash workflow/00_fetch_raw_reads.sh 4; mkdir -p full; RAW_DIR=$RAW_DIR envsubst < config/samples.tsv > full/samples.tsv; }
stage_refs()   { run bash scripts/01_prepare_refs.sh; }
stage_chains() { run bash scripts/02_prepare_chains.sh; run bash scripts/06_prepare_cn1.sh; run bash scripts/09_cn1_chm13_chain.sh 12; }
stage_map()    { run python scripts/run_full.py full/samples.tsv full "$T" "${BWA_SEED:-32}"; run python scripts/trim_summary.py; }
stage_qc()     { run bash scripts/run_qc_chain.sh; run python scripts/19_qc_summary.py results/adna_qc; }
stage_compare() {
  for S in $(samples); do run python scripts/10_full_compare.py "$S" full results/full/"$S" 25; done
  run python scripts/15_pool_compare.py results/full
}
stage_newregions() {
  for R in chm13 cn1; do
    for S in $(samples); do run python scripts/11_new_regions.py extract "$S" "$R" full 25; done
    run python scripts/11_new_regions.py pool "$R" full results/newregions 25
  done
  run python scripts/14_newregion_summary.py results/newregions
}
stage_variants() {
  for R in chm13 cn1; do
    for S in $(samples); do run python scripts/12_call_variants.py prep "$S" "$R" full; done
    run python scripts/12_call_variants.py call "$R" full "$T"; run python scripts/12_call_variants.py filter "$R" full
  done
  run python scripts/13_annotate_variants.py full results/variants "$T"
}
stage_coverage() {      # analysis/coverage/README.md, section "Order of commands"
  cd analysis/coverage
  for B in hs37d5 grch38 chm13 cn1; do run python code/cov_resources.py "$B"; done
  run python code/cov_run_all.py "$T" 16 0
  run python code/cov_stageb.py hs37d5 3; run python code/cov_stageb.py grch38 3; run python code/cov_stageb.py chm13 1; run python code/cov_stageb.py cn1 1
  for A in hs37d5 grch38 chm13 cn1 chm13_to_hs37d5 cn1_to_hs37d5 chm13_to_grch38 cn1_to_grch38; do
    for G in primary24 exome23; do COV_DMAX=8192 run python code/cov_pool.py "$A" "$G"; done; done
  run python code/cov_aggregate.py; run python code/cov_stats.py; run python code/cov_validate_regions.py; run python code/cov_report.py
  cd ../..
}
# The next three stages are not scripted: they were run by hand from their README. Reaching one stops the run, so a
# run that skips them does not look complete; SKIP_MANUAL=1 continues and lists them at the end.
skipped=()
manual() {
  echo "NOT AUTOMATED - $1" >&2
  [ "${SKIP_MANUAL:-0}" = 1 ] || { echo "Run it by hand, then continue with the next stages (or set SKIP_MANUAL=1)." >&2; exit 1; }
  skipped+=("${1%%:*}")
}
stage_simulation()    { manual "Simulation: run analysis/simulation/sim/run_chain.sh as described in analysis/simulation/README.md (RAM-disk based runner)."; }
stage_variants_arms() { manual "Variant arms: follow analysis/variants/README.md (var_12 prep/call per arm, then var_20, var_22, var_27, var_30, var_35, var_40, var_90)."; }
stage_mhc()           { manual "MHC: follow analysis/mhc/README.md (mhc_00a-00e annotation, mhc_01 ... mhc_09, follow-up mhc_11 ... mhc_15)."; }

[ $# -ge 1 ] || { grep '^# ' "$0" | head -12; exit 1; }
stages=("$@"); [ "$1" = all ] && stages=(reads refs chains map qc compare newregions variants coverage simulation variants_arms mhc)
for s in "${stages[@]}"; do "stage_$s"; done
[ ${#skipped[@]} -eq 0 ] || echo "WARNING: stages skipped, not run: ${skipped[*]}" >&2
