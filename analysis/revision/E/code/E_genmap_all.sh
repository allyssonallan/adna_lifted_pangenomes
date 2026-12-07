#!/usr/bin/env bash
# Index + mappability (k=100, e=1) for one reference. Usage: E_genmap_all.sh <label> <fasta> <threads>
set -euo pipefail
E=/home/test1/adna_clinical/revision_tracks/E
$E/scripts/E_genmap_index.sh $1 $2
$E/scripts/E_genmap_map.sh $1 100 1 $3
echo GENMAP_DONE $1
