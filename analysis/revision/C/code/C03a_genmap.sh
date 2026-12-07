#!/usr/bin/env bash
# GenMap K=100 E=1 mappability bedgraph for one reference. Index in C/tmp (pool, no RAM disk), removed afterwards.
# Restart-safe: output written as <G>.genmap.partial.bedgraph and renamed; a finished bedgraph is not recomputed.
set -euo pipefail
A=/home/test1/adna_clinical/revision_tracks/C/envs/annot/bin
R=/home/test1/adna_clinical/leviosam2_experiments/refs
declare -A FA=([hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
G=$1; T=${2:-24}; O=/home/test1/adna_clinical/revision_tracks/C/chains/annot/genmap_$G; I=/home/test1/adna_clinical/revision_tracks/C/tmp/genmap_idx_$G
mkdir -p $O
[ -s $O/$G.genmap.bedgraph ] && { echo "exists $O/$G.genmap.bedgraph"; exit 0; }
rm -rf $I $O/$G.genmap.partial.*
/usr/bin/time -v $A/genmap index -F ${FA[$G]} -I $I > $O/index.log 2>&1
/usr/bin/time -v $A/genmap map -K 100 -E 1 -I $I -O $O/$G.genmap.partial -bg -T $T > $O/map.log 2>&1
mv $O/$G.genmap.partial.bedgraph $O/$G.genmap.bedgraph
rm -rf $I; ls -la $O
