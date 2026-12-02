#!/usr/bin/env bash
# Part 2 fix test: re-lift (no re-mapping) of the reads aligned to the T2T chrX PAR1 with the original and with the PAR-patched chain,
# using the levioSAM2 call of 04_leviosam2_adna.sh (commit rules mapq:25, hdist:5; commit-source and defer-target BEDs).
# Usage: par_fix_lift.sh <library> <src> <tgt>
set -euo pipefail
L=$1; S=$2; T=$3; R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}; F=scratch/fix; P=${S}_to_${T}
case $S in chm13) SPAR=2394410;; cn1) SPAR=2641278;; esac
case $T in hs37d5) TREF=$R/refs/hs37d5/hs37d5.fa;; grch38) TREF=$R/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna;; esac
case $P in chm13_to_grch38) C=chm13v2-grch38;; chm13_to_hs37d5) C=chm13v2-hs37d5;; cn1_to_hs37d5) C=cn1-hs37d5.selfbuilt;; cn1_to_grch38) C=cn1-grch38.selfbuilt;; esac
O=$F/lift/$L.$P; mkdir -p $F/lift
samtools view -b -F 0x900 -o $O.sub.bam $R/full/bams/$L/$L.$S.bam chrX:1-$SPAR
for V in orig patched; do
  if [ $V = orig ]; then CL=$R/chains_full/$C.clft; RB=$R/chains_full/$C.commit_source.bed; else CL=$F/$P.patched.clft; RB=$F/$P.patched.commit_source.bed; fi
  leviosam2 lift -C $CL -a $O.sub.bam -p $O.$V -O bam -t 2 -m -f $TREF -G 0 -S mapq:25 -S hdist:5 -r $RB -D $R/chains_full/$C.defer_target.bed > $O.$V.log 2>&1
  samtools view $O.$V-committed.bam | awk -F'\t' '{lo=""; for(i=12;i<=NF;i++) if(substr($i,1,5)=="LO:Z:") lo=substr($i,6); print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"lo}' > $O.$V.committed.tsv
  samtools view $O.$V-deferred.bam | cut -f1 > $O.$V.deferred.names
  if [ -s $O.$V-unliftable.bam ]; then samtools view $O.$V-unliftable.bam | cut -f1 > $O.$V.unliftable.names; else : > $O.$V.unliftable.names; fi
  rm -f $O.$V-committed.bam $O.$V-deferred.bam $O.$V-unliftable.bam
done
echo "$L $P sub $(samtools view -c $O.sub.bam) orig: committed $(wc -l < $O.orig.committed.tsv) deferred $(wc -l < $O.orig.deferred.names) unliftable $(wc -l < $O.orig.unliftable.names) | patched: committed $(wc -l < $O.patched.committed.tsv) deferred $(wc -l < $O.patched.deferred.names) unliftable $(wc -l < $O.patched.unliftable.names)"
rm -f $O.sub.bam
