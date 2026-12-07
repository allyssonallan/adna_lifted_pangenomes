#!/usr/bin/env bash
# GenMap mappability (both strands, default) as bedGraph. Usage: E_genmap_map.sh <label> <K> <E> <threads>
set -euo pipefail
L=$1; K=$2; ER=$3; TH=$4; E=/home/test1/adna_clinical/revision_tracks/E; mkdir -p $E/defer/genmap_map
[ -s $E/defer/genmap_map/$L.k$K.e$ER.done ] && exit 0
/usr/bin/time -v $E/envs/genmap/bin/genmap map --version-check 0 -K $K -E $ER -I $E/defer/genmap_idx/$L -O $E/defer/genmap_map/$L.k$K.e$ER.partial -bg -T $TH > $E/defer/genmap_map/$L.k$K.e$ER.log 2>&1
gzip -1 -f $E/defer/genmap_map/$L.k$K.e$ER.partial.bedgraph
mv $E/defer/genmap_map/$L.k$K.e$ER.partial.bedgraph.gz $E/defer/genmap_map/$L.k$K.e$ER.bedgraph.gz && date > $E/defer/genmap_map/$L.k$K.e$ER.done
