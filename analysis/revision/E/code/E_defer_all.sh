#!/usr/bin/env bash
# After the four GenMap runs: rebuild the CHM13 defer BEDs (recipe check) and build the CN1-specific ones; compare.
set -euo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; C=/home/test1/adna_clinical/leviosam2_experiments/chains_full; cd $E
for l in chm13 cn1 hs37d5 grch38; do [ -s defer/genmap_map/$l.k100.e1.done ] || { echo "missing GenMap $l"; exit 1; }; done
scripts/E_defer_build.sh chm13 hs37d5 $C/chm13v2-hs37d5.chain 100 1 $E/defer/chm13v2-hs37d5.rebuilt_defer_target.bed
scripts/E_defer_build.sh chm13 grch38 $C/chm13v2-grch38.chain 100 1 $E/defer/chm13v2-grch38.rebuilt_defer_target.bed
scripts/E_defer_build.sh cn1 hs37d5 $C/cn1-hs37d5.selfbuilt.chain 100 1 $E/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed
scripts/E_defer_build.sh cn1 grch38 $C/cn1-grch38.selfbuilt.chain 100 1 $E/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed
scripts/E_defer_build.sh cn1 grch38 $C/cn1-grch38.official.chain 100 1 $E/defer/cn1-grch38.official.cn1_defer_target.bed
/home/test1/.claude-science/conda/envs/leviosam/bin/python3 scripts/E_defer_compare.py
echo DEFER_ALL_DONE
