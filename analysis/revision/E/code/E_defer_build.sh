#!/usr/bin/env bash
# Mappability-reduced (defer-target) BED following levioSAM2 Methods (Chen et al. 2024): GenMap mappability of source and
# target (k-mers, e mismatches, both strands); uniquely mappable source regions (mappability >= 0.98, i.e. = 1) lifted to
# the target through the chain's ungapped blocks; intersected with target regions of mappability < 0.98. Merged.
# Usage: E_defer_build.sh <src_label> <tgt_label> <chain> <K> <E> <out.bed>
set -euo pipefail
[ -s "$6" ] && { echo "exists $6"; exit 0; }
SL=$1; TL=$2; CH=$3; K=$4; ER=$5; OUT=$6
E=/home/test1/adna_clinical/revision_tracks/E; M=$E/defer/genmap_map; B=/home/test1/.claude-science/conda/envs/leviosam/bin
W=$E/defer/work/$(basename $OUT .bed); mkdir -p $W; export LC_ALL=C
zcat $M/$SL.k$K.e$ER.bedgraph.gz | awk -v OFS='\t' '$4>=0.98{print $1,$2,$3}' | sort -k1,1 -k2,2n -S 20G --parallel=8 | $B/bedtools merge > $W/src_unique.bed
python3 $E/scripts/E_chain_blocks.py $CH | sort -k1,1 -k2,2n > $W/blocks.bed
$B/bedtools intersect -a $W/src_unique.bed -b $W/blocks.bed -wa -wb -sorted | awk -v OFS='\t' '{
  a=($2>$5?$2:$5); b=($3<$6?$3:$6); if(b<=a) next; o1=a-$5; o2=b-$5;
  if($10=="+"){s=$8+o1; e=$8+o2} else {s=$9-($8+o2); e=$9-($8+o1)}; print $7,s,e}' | sort -k1,1 -k2,2n | $B/bedtools merge > $W/lifted_unique.bed
zcat $M/$TL.k$K.e$ER.bedgraph.gz | awk -v OFS='\t' '$4<0.98{print $1,$2,$3}' | sort -k1,1 -k2,2n -S 20G --parallel=8 | $B/bedtools merge > $W/tgt_lowmap.bed
$B/bedtools intersect -a $W/lifted_unique.bed -b $W/tgt_lowmap.bed | sort -k1,1 -k2,2n | $B/bedtools merge > $OUT.partial && mv $OUT.partial $OUT
for f in $W/src_unique.bed $W/lifted_unique.bed $W/tgt_lowmap.bed $OUT; do echo -e "$(basename $f)\t$(wc -l < $f)\t$(awk '{s+=$3-$2}END{print s}' $f)"; done
