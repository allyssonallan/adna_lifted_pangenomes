#!/usr/bin/env bash
# GenMap for both GRC builds (in parallel; FASTA-scale, not under io_slot), then the commit-source and defer-target
# BEDs for both GRC<->GRC directions. Restart-safe: finished steps are skipped (see C03a/C03).
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C03_driver.log) 2>&1
echo "$(date -Is) start genmap"
scripts/C03a_genmap.sh hs37d5 24 > logs/C03a_genmap.hs37d5.log 2>&1 & p1=$!
scripts/C03a_genmap.sh grch38 24 > logs/C03a_genmap.grch38.log 2>&1 & p2=$!
wait $p1 || { echo "FAILED genmap hs37d5"; exit 1; }
wait $p2 || { echo "FAILED genmap grch38"; exit 1; }
echo "$(date -Is) GENMAP_DONE"
for d in hs37d5:grch38 grch38:hs37d5; do
  s=${d%%:*}; t=${d##*:}
  if [ -s chains/$s-$t.ucsc.defer_target.bed ] && [ -s chains/$s-$t.ucsc.commit_source.bed ]; then echo "exists $s-$t BEDs"; continue; fi
  scripts/C03_grc_annotations.sh $s $t > logs/C03_annot.$s-$t.log 2>&1 && echo "$(date -Is) OK $s-$t" || { echo "FAILED $s-$t"; exit 1; }
done
echo "$(date -Is) ALLDONE"
