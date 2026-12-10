#!/usr/bin/env bash
# Reproduction of the tables and figures.
#   ./run_all.sh            results level: environment -> derive -> figures -> workbook -> checksum check
#   ./run_all.sh full       full level: all environments, then the whole pipeline from raw reads (see workflow/README.md)
set -euo pipefail
cd "$(dirname "$0")"
CONDA=${CONDA:-$(command -v micromamba || command -v mamba || command -v conda || true)}
[ -n "$CONDA" ] || { echo "conda, mamba or micromamba is required (https://conda-forge.org/download/)"; exit 1; }
ENV=${RESULTS_ENV:-l2a-results}
level=${1:-results}
"$CONDA" env list | awk '{print $1}' | grep -Fxq -- "$ENV" || "$CONDA" env create -y -n "$ENV" -f envs/results.yml
if [ "$level" = results ]; then
  "$CONDA" run -n "$ENV" make RUN= results
elif [ "$level" = full ]; then
  source config/config.env
  "$CONDA" run -n "$ENV" make CONDA="$CONDA" envs-full
  bash workflow/full_pipeline.sh all
  "$CONDA" run -n "$ENV" make RUN= results
else
  echo "usage: ./run_all.sh [results|full]"; exit 1
fi
