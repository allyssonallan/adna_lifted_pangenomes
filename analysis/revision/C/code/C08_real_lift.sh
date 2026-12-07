#!/usr/bin/env bash
# GRC<->GRC negative-control lifts on one real library (run under io_slot). Same `leviosam2 lift` call as the project
# wrapper (mapq:25, hdist:5, -G 0, -m -f, commit-source and defer-target BEDs). Outputs go to C/tmp (pool) and are
# reduced at once to hashed read names (C08b): all committed reads and committed reads that are confident
# (MAPQ>=25, primary, mapped to chr1-22/X/Y). Deferred reads take the record of the direct target BAM in the wrapper,
# so the lifted arm's confident set = committed-confident U (direct-target-confident minus all committed); the join is
# done in C09. FULL=1 also runs the complete wrapper (final BAM kept in C/real/) for the equivalence check.
# Usage: C08_real_lift.sh <library> [threads=40]
set -euo pipefail
S=$1; T=${2:-40}
E=/home/test1/.claude-science/conda/envs/leviosam/bin; export PATH=$E:$PATH
C=/home/test1/adna_clinical/revision_tracks/C; R=/home/test1/adna_clinical/leviosam2_experiments/refs
FB=/home/test1/adna_clinical/leviosam2_experiments/full/bams/$S
declare -A FA=([hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
mkdir -p $C/real/hashes $C/real/logs
for d in grch38:hs37d5 hs37d5:grch38; do
  SRC=${d%%:*}; TGT=${d##*:}; P=$C/chains/$SRC-$TGT.ucsc
  O=$C/real/hashes/$S.${SRC}_to_$TGT.npz
  F=$C/real/full/$S/$S.${SRC}_to_$TGT
  full_done(){ [ "${FULL:-0}" != "1" ] || { [ -s $F-final.bam.bai ] && [ -s $F.split_counts.tsv ]; }; }
  [ -s $O ] && full_done && continue
  X=$C/tmp/C_real.$S.${SRC}_to_$TGT
  if [ ! -s $O ]; then
  leviosam2 lift -C $P.clft -a $FB/$S.$SRC.bam -p $X -O bam -t $T -m -f ${FA[$TGT]} -G 0 \
    -S mapq:25 -S hdist:5 -r $P.commit_source.bed -D $P.defer_target.bed > $C/real/logs/$S.${SRC}_to_$TGT.lift.log 2>&1
  echo -e "committed\t$(samtools view -c -@4 $X-committed.bam)\ndeferred\t$(samtools view -c -@4 $X-deferred.bam)" > $C/real/logs/$S.${SRC}_to_$TGT.split_counts.tsv
  python $C/scripts/C08b_hash_committed.py $X-committed.bam $O $T
  fi
  if ! full_done; then
    rm -f $F-final.bam $F-final.bam.bai $F.split_counts.tsv
    mkdir -p $C/real/full/$S; ln -sf $FB/$S.$TGT.bam $C/real/full/$S/$S.$TGT.bam; ln -sf $FB/$S.$TGT.bam.bai $C/real/full/$S/$S.$TGT.bam.bai
    SRC=$SRC $C/../../adna_lifted_pangenomes/scripts/04_leviosam2_adna.sh $S $FB/$S.$SRC.bam $P.clft ${FA[$TGT]} $TGT \
      $P.commit_source.bed $P.defer_target.bed $C/real/full/$S 25 5 $T
  fi
  rm -f $X-committed.bam $X-deferred.bam $X-unliftable.bam
done
echo done $S
