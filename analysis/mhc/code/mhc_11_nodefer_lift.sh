#!/usr/bin/env bash
# MHC follow-up, step 11: re-lift the CHM13 MHC-window reads of one library to one GRC target with levioSAM2, same chain and commit
# rules as scripts/04_leviosam2_adna.sh but WITHOUT the defer-target BED (-D), and assemble the target-coordinate window BAM of each arm.
#
#   input    s1/win/<LIB>.chm13.win.bam   (all primary reads of the CHM13 MHC window +/- 1 Mb, any MAPQ; set W)
#   lift     leviosam2 lift -C <clft> -a <in> -p <P> -O bam -t 2 -m -f <target.fa> -G 0 -S mapq:25 -S hdist:<H> -r <commit_source.bed>
#            configs: nodefer_hd5 (H=5), nodefer_hd15 (H=15), and ctrl_defer_hd5 (H=5 WITH -D <defer_target.bed>; control that must
#            reproduce the standard lifted arm)
#   assemble as in 04_leviosam2_adna.sh: committed records are kept; every deferred read (MAPQ<25, NM>H, or unlifted) takes its record
#            from the direct-GRC BAM (here: the direct window BAM; a deferred read whose direct record lies outside the window is
#            outside the MHC +/- 1 Mb or unmapped and cannot enter any MHC metric). Reads that were NOT in the CHM13 window keep their
#            record of the standard lifted arm. '<cfg>_strict' = identical, except that deferred reads the chain could not lift are
#            left unmapped instead of taking their direct-GRC record.
# Usage: mhc_11_nodefer_lift.sh <LIB> <hs37d5|grch38>
set -euo pipefail
LIB=$1; TGT=$2
R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}
if [ "$TGT" = hs37d5 ]; then CH=chm13v2-hs37d5; TREF=$R/refs/hs37d5/hs37d5.fa; else CH=chm13v2-grch38; TREF=$R/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna; fi
B=nodefer/build/$LIB; mkdir -p $B nodefer/final
IN=s1/win/$LIB.chm13.win.bam
DIRECT=s1/win/$LIB.$TGT.win.bam
STD=s1/win/$LIB.chm13_to_$TGT.win.bam
samtools view $IN | cut -f1 > $B/$TGT.W.names      # one list per target: a list shared by the two targets raced when both ran at once
samtools view -b -N ^$B/$TGT.W.names -o $B/$TGT.nonW.bam $STD
for CFG in nodefer_hd5 nodefer_hd15 ctrl_defer_hd5; do
  P=$B/$TGT.$CFG
  case $CFG in nodefer_hd5) H=5; DOPT="";; nodefer_hd15) H=15; DOPT="";; ctrl_defer_hd5) H=5; DOPT="-D $R/chains_full/$CH.defer_target.bed";; esac
  leviosam2 lift -C $R/chains_full/$CH.clft -a $IN -p $P -O bam -t 2 -m -f $TREF -G 0 -S mapq:25 -S hdist:$H -r $R/chains_full/$CH.commit_source.bed $DOPT > $P.lift.log 2>&1
  samtools sort -@1 -o $P-committed-sorted.bam $P-committed.bam
  # per-read status of the re-lifted set W
  samtools view $P-committed.bam | awk 'BEGIN{OFS="\t"}{nm="NA"; for(i=12;i<=NF;i++) if($i ~ /^NM:i:/) nm=substr($i,6); st=(and($2,4)?"committed_unliftable":"committed_lifted"); print $1,st,$3,$4,$5,nm}' > $P.status.tsv
  samtools view $P-deferred.bam | awk -v h=$H 'BEGIN{OFS="\t"}{nm="NA"; for(i=12;i<=NF;i++) if($i ~ /^NM:i:/) nm=substr($i,6); if(and($2,4)) st="deferred_unlifted"; else if($5<25) st="deferred_lowMAPQ"; else if(nm!="NA" && nm+0>h) st="deferred_hdist"; else st="deferred_bed_or_other"; print $1,st,$3,$4,$5,nm}' >> $P.status.tsv
  samtools view $P-deferred.bam | cut -f1 > $P.deferred.names
  samtools view -F 4 $P-deferred.bam | cut -f1 > $P.deferred_lifted.names
  samtools view -b -N $P.deferred.names -o $P-deferred-direct.bam $DIRECT
  samtools merge -f -o nodefer/final/$LIB.chm13_to_${TGT}_$CFG.bam $P-committed-sorted.bam $P-deferred-direct.bam $B/$TGT.nonW.bam
  samtools index nodefer/final/$LIB.chm13_to_${TGT}_$CFG.bam
  if [ $CFG != ctrl_defer_hd5 ]; then
    samtools view -b -N $P.deferred_lifted.names -o $P-deferred-direct-strict.bam $DIRECT
    samtools merge -f -o nodefer/final/$LIB.chm13_to_${TGT}_${CFG}_strict.bam $P-committed-sorted.bam $P-deferred-direct-strict.bam $B/$TGT.nonW.bam
    samtools index nodefer/final/$LIB.chm13_to_${TGT}_${CFG}_strict.bam
  fi
  rm -f $P-committed.bam $P-unliftable.bam
done
echo "$LIB $TGT done"
