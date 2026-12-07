#!/usr/bin/env bash
# commit-source (source-unliftable) and defer-target (map-reduction) BEDs for the GRC<->GRC chains, following
# levioSAM2 workflow/gen_genomic_annotations.sh (K=100, E=1, L=0.98, MIN_SEG_SIZE=5000, winnowmap -ak 19, exc_1)
# -- the recipe behind the levioSAM2-experiments CHM13 BEDs used by the project.
# Usage: C03_grc_annotations.sh <src_label> <tgt_label>   (labels: hs37d5 | grch38)
set -euo pipefail
cd /home/test1/adna_clinical/revision_tracks/C/chains
A=/home/test1/adna_clinical/revision_tracks/C/envs/annot/bin; export PATH=$A:$PATH
U=/home/test1/adna_clinical/revision_tracks/C/scripts/upstream_leviosam2
PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python   # envs/annot has no pandas (needed by get_low_identity_regions.py)
R=/home/test1/adna_clinical/leviosam2_experiments/refs
declare -A FA=([hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
SRC=$1; TGT=$2; PFX=${SRC}-${TGT}; CHAIN=$PFX.ucsc.chain
SOURCE_REF=${FA[$SRC]}; TARGET_REF=${FA[$TGT]}
K=100; E=1; L=0.98; KE=k${K}_e${E}; MIN=5000
SBG=annot/genmap_${SRC}/${SRC}.genmap.bedgraph; TBG=annot/genmap_${TGT}/${TGT}.genmap.bedgraph
rm -rf annot/$PFX   # restart: intermediates of an interrupted run are not trusted
mkdir -p annot/$PFX; cd annot/$PFX
ln -sf ../../$CHAIN $CHAIN
# low-identity chain segments (target coordinates)
[ -s $PFX.summary ] || $PY $U/verbosify_chain.py -c $CHAIN -o $PFX.verbose.chain -b $PFX -s $PFX.summary -f1 $SOURCE_REF -f2 $TARGET_REF
[ -s $PFX-identity_lt$L-$TGT.bed ] || $PY $U/get_low_identity_regions.py -s $PFX.summary -l $L -o $PFX-identity_lt$L-$TGT.bed
# mappability
[ -s $SRC-$KE-high.bed ] || $PY $U/get_mappable_regions.py -b ../../$SBG -k $K -o $SRC-$KE-high.bed
[ -s ${SRC}_to_$TGT-$KE-high.bed ] || liftOver $SRC-$KE-high.bed $CHAIN ${SRC}_to_$TGT-$KE-high.bed ${SRC}_to_$TGT-$KE-high.bed.unmapped
[ -s $TGT-$KE-high.bed ] || $PY $U/get_mappable_regions.py -b ../../$TBG -k $K -o $TGT-$KE-high.bed
$PY $U/fai_to_bed.py -f $TARGET_REF.fai -o $TGT.fai.bed
bedtools subtract -a $TGT.fai.bed -b $TGT-$KE-high.bed > $TGT-$KE-low.bed
bedtools intersect -a ${SRC}_to_$TGT-$KE-high.bed -b $TGT-$KE-low.bed > $KE-${SRC}_highmap-${TGT}_lowmap-$TGT.bed
cat $PFX-identity_lt$L-$TGT.bed $KE-${SRC}_highmap-${TGT}_lowmap-$TGT.bed | bedtools intersect -a stdin -b $TGT.fai.bed \
  | bedtools sort -i stdin | bedtools merge -i stdin > $PFX-lt$L-map_reduction_$KE.bed
# source-unliftable
$PY $U/fai_to_bed.py -f $SOURCE_REF.fai -o $SRC.bed
bedtools sort -i $PFX-source.bed | bedtools merge -i stdin | bedtools subtract -a $SRC.bed -b stdin > $PFX-source-unliftable.bed
$PY $U/filter_bed_by_size.py -b $PFX-source-unliftable.bed -o $PFX-source-unliftable-s_$MIN.bed -s $MIN
$PY $U/extract_seq_from_bed.py -f $SOURCE_REF -b $PFX-source-unliftable-s_$MIN.bed -o $PFX-source-unliftable-s_$MIN.fasta
winnowmap -t 32 -ak 19 $TARGET_REF $PFX-source-unliftable-s_$MIN.fasta > $PFX-source-unliftable-s_$MIN-winnowmap2.sam 2> winnowmap.log
$PY $U/sam_qname_to_bed.py -s $PFX-source-unliftable-s_$MIN-winnowmap2.sam -m 1-1 -o $PFX-source-unliftable-s_$MIN-winnowmap2-exc_1.bed
cp $PFX-source-unliftable-s_$MIN-winnowmap2-exc_1.bed ../../$PFX.ucsc.commit_source.bed.partial
cp $PFX-lt$L-map_reduction_$KE.bed ../../$PFX.ucsc.defer_target.bed.partial
mv ../../$PFX.ucsc.commit_source.bed.partial ../../$PFX.ucsc.commit_source.bed; mv ../../$PFX.ucsc.defer_target.bed.partial ../../$PFX.ucsc.defer_target.bed
for b in ../../$PFX.ucsc.commit_source.bed ../../$PFX.ucsc.defer_target.bed; do awk -v f=$b '{s+=$3-$2;n++} END{print f, n, "intervals", s/1e6, "Mb"}' $b; done
