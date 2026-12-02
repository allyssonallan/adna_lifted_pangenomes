#!/usr/bin/env bash
# One-click reproduction.
#   ./run_all.sh            paper level: environment -> derive -> figures -> workbook -> manuscript -> checksum check
#   ./run_all.sh full       full level: all environments, then the whole pipeline from raw reads (see workflow/README.md)
set -euo pipefail
cd "$(dirname "$0")"
CONDA=${CONDA:-$(command -v micromamba || command -v mamba || command -v conda || true)}
[ -n "$CONDA" ] || { echo "conda, mamba or micromamba is required (https://conda-forge.org/download/)"; exit 1; }
ENV=${PAPER_ENV:-l2a-paper}
level=${1:-paper}
"$CONDA" env list | grep -q "$ENV" || "$CONDA" env create -y -n "$ENV" -f envs/paper.yml
if [ "$level" = paper ]; then
  "$CONDA" run -n "$ENV" make RUN= paper
elif [ "$level" = full ]; then
  source config/config.env
  "$CONDA" run -n "$ENV" make CONDA="$CONDA" envs-full
  bash workflow/full_pipeline.sh all
  "$CONDA" run -n "$ENV" make RUN= paper
else
  echo "usage: ./run_all.sh [paper|full]"; exit 1
fi
