#!/usr/bin/env bash
# B1 per-library pipeline. Each BAM/FASTQ-scale step holds one io slot.
#  1 AdapterRemoval exactly as scripts/run_full.py (--trimns --trimqualities --minquality 20 --minlength 30;
#    PE: --collapse, keep collapsed + collapsed.truncated);
#  2 deterministic subsample: seqtk sample -s11 <trimmed> 20000000 (all reads if fewer);
#  3 map to hs37d5 (B_map.sh: bwa aln -l 32 -n 0.01 -o 2 + samse, as the full run);
#  4 reads primary MAPQ>=25 on hs37d5 (-F 0x904 -q 25) -> FASTQ subset, mapped to grch38, chm13, cn1, yao, hg002.
#    (bwa aln/samse treat every read independently, and the divergence set requires MAPQ>=25 in every reference,
#    so this pre-filter leaves the shared read set and every per-read record unchanged.)
# Usage: B1_pipeline.sh <library_id>
set -euo pipefail
L=$1; B=/home/test1/adna_clinical/revision_tracks/B; E=/home/test1/.claude-science/conda/envs/leviosam/bin
# 5 Dec restart: one run per library at a time (two drivers may reach the same library; the second waits, then
# finds every step done and only prints B1_DONE)
mkdir -p $B/work/b1; exec {LK}>$B/work/b1/$L.lock; flock $LK
SLOT=/home/test1/adna_clinical/revision_tracks/io_slot.sh
D=$B/downloads/reads/$L; W=$B/work/b1/$L; BAM=$B/work/bams/$L; mkdir -p $W $BAM
layout=$(awk -F'\t' -v l=$L '$1==l{print $10}' $B/B_manifest.tsv)
mapfile -t F < <(ls $D/*.f*q.gz | sort)
C="--trimns --trimqualities --minquality 20 --minlength 30 --gzip --threads 8"
if [ ! -s $W/$L.sub.fq.gz.done ]; then
  if [ "$layout" = PAIRED ]; then
    $SLOT bash -c "$E/AdapterRemoval --file1 ${F[0]} --file2 ${F[1]} --basename $W/$L --collapse $C > $W/$L.trim.log 2>&1 &&
      cat $W/$L.collapsed.gz $W/$L.collapsed.truncated.gz > $W/$L.trim.fq.gz &&
      $E/seqtk sample -s11 $W/$L.trim.fq.gz 20000000 | $E/pigz -p 8 > $W/$L.sub.fq.gz"
  else
    $SLOT bash -c "$E/AdapterRemoval --file1 ${F[0]} --basename $W/$L $C > $W/$L.trim.log 2>&1 &&
      mv $W/$L.truncated.gz $W/$L.trim.fq.gz &&
      $E/seqtk sample -s11 $W/$L.trim.fq.gz 20000000 | $E/pigz -p 8 > $W/$L.sub.fq.gz"
  fi
  $E/pigz -t $W/$L.sub.fq.gz
  rm -f $W/$L.discarded.gz $W/$L.singleton.truncated.gz $W/$L.pair1.truncated.gz $W/$L.pair2.truncated.gz $W/$L.collapsed.gz $W/$L.collapsed.truncated.gz
  echo "$(( $($E/pigz -dc $W/$L.trim.fq.gz | wc -l) / 4 )) $(( $($E/pigz -dc $W/$L.sub.fq.gz | wc -l) / 4 ))" > $W/$L.sub.fq.gz.done
fi
[ -s $BAM/$L.hs37d5.input ] || $SLOT $B/scripts/B_map.sh $L $W/$L.sub.fq.gz hs37d5 $BAM 10 4
if [ ! -s $W/$L.q25.fq.gz.done ]; then
  $SLOT bash -c "$E/samtools view -@ 4 -F 0x904 -q 25 $BAM/$L.hs37d5.bam | cut -f1 > $W/$L.q25.names &&
    $E/seqtk subseq $W/$L.sub.fq.gz $W/$L.q25.names | $E/pigz -p 8 > $W/$L.q25.fq.gz"
  $E/pigz -t $W/$L.q25.fq.gz; wc -l < $W/$L.q25.names > $W/$L.q25.fq.gz.done
fi
for R in grch38 chm13 cn1 yao hg002; do
  if [ $R = yao ] || [ $R = hg002 ]; then while [ ! -e $B/refs/$R/INDEX_DONE ]; do sleep 120; done; fi
  [ -s $BAM/$L.$R.input ] || $SLOT $B/scripts/B_map.sh $L $W/$L.q25.fq.gz $R $BAM 10 4
done
echo "B1_DONE $L $(date -Is)"
