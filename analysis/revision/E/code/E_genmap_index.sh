#!/usr/bin/env bash
# GenMap index for one reference, built into <label>.partial and renamed when complete (restart-safe).
# Usage: E_genmap_index.sh <label> <fasta>
set -euo pipefail
L=$1; F=$2; E=/home/test1/adna_clinical/revision_tracks/E
cd $E/defer/genmap_idx
[ -e $L.done ] && { echo "index $L exists"; exit 0; }
rm -rf $L.partial $L
/usr/bin/time -v $E/envs/genmap/bin/genmap index --version-check 0 -F $F -I $L.partial > $L.index.log 2>&1
mv $L.partial $L && date > $L.done
