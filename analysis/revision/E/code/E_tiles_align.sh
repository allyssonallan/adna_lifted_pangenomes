#!/usr/bin/env bash
# Independent truth: align CN1 2-kb tiles (1-kb step) to a GRC target with minimap2 -x asm5 -c (one best hit per tile).
# Usage: E_tiles_align.sh <label> <target.fa> <threads>
set -euo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
/usr/bin/time -v minimap2 -t $3 -x asm5 -c --secondary=no $2 $E/truth/cn1_tiles_2k.fa 2> $E/truth/tiles_$1.mm2.log | gzip -1 > $E/truth/tiles_$1.paf.gz
echo done
