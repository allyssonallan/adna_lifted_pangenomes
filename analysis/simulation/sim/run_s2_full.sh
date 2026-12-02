#!/usr/bin/env bash
# S2 for ONE damage level, end-to-end in one cell. Large intermediates on a RAM disk (/dev/shm; the shared pool was
# I/O-saturated); VCFs, tables and logs are copied to the workspace.
#   extract R1 of every pair from the GIAB HG002 Oslo exome BAM -> ancientise -> AdapterRemoval (project settings)
#   -> per batch: map 4 references + levioSAM2 aDNA wrapper (05_map_arms.py) -> keep MAPQ>=25 primary reads per arm
#   -> merge batches -> depth series + project caller + vcfeval (11_s2_variants.py)
# Env: ANC=gargammel (default, primary) | own (cross-check); S2OUT=output root (default s2).
# VARIANT run_s2_full.sh: second half of the read pairs (complement of `-s 13.5`), merged with the first half before calling.
# Usage: run_s2_full.sh <level: none|user|untreated> <threads> <builds: hs37d5,grch38|hs37d5> [read_fraction=1.0] [batch_reads=15000000] [depths]
set -uo pipefail
LVL=$1; TH=$2; BUILDS=$3; FR=${4:-1.0}; BATCH=${5:-15000000}; DEPTHS=${6:-full,20x,10x,5x,2x}
W=$(pwd); S=HG002anc_$LVL; T=/dev/shm/s2_${LVL}B; A=/dev/shm/s2_$LVL/red/bams/$S; O=$W/${S2OUT:-s2full}/$LVL; mkdir -p $T/raw $T/anc $T/trim $T/red/bams/$S $O/maplogs
LIFTSEL=all; [ "$BUILDS" = "hs37d5" ] && LIFTSEL=hs37d5
sim/memgate.sh s2_${LVL}_extract
SUB=""; [ "$FR" != "1.0" ] && SUB="-s 13${FR#0}"
ls $A/$S.hs37d5.bam > /dev/null || { echo "FIRST HALF MISSING: $A"; exit 1; }
# complement of the first run's subsample: -U writes the read-1 records NOT selected by `-s 13.5`
samtools view -u -@4 -f 0x40 -F 0x900 dl/hg002/HG002_oslo_exome.bam | samtools view -@2 -b $SUB -U $T/complement.bam -o /dev/null -
samtools fastq -@4 $T/complement.bam 2> $O/fastq.log | split -l 20000000 -d -a 3 --filter='bgzip -@3 -l 1 > $FILE.fq.gz' - $T/raw/r1_
rm -f $T/complement.bam
i=0; for f in $T/raw/r1_*.fq.gz; do b=$(basename $f .fq.gz); echo "$f $T/anc/$b $((2000+i))"; i=$((i+1)); done > $T/anc/jobs.txt
if [ "${ANC:-gargammel}" = "gargammel" ]; then
  # primary: gargammel fragSim --fq (cut) + deamSim -mapdamage (damage); see 23_garg_ancientise.sh
  cat $T/anc/jobs.txt | xargs -P 12 -L 1 bash -c 'sim/23_garg_ancientise.sh $0 '$LVL' $1.'$LVL'.fq.gz $2 || echo ANCIENTISE_FAILED $0'
  cat $T/anc/r1_*.$LVL.stats.tsv | awk -F'\t' '{s[$1]+=$2} END{for(k in s) print k"\t"s[k]}' > $O/ancientise_stats.tsv
else
  # cross-check: the project's own ancientiser (07_ancientise.py)
  cat $T/anc/jobs.txt | LEVELS=$LVL xargs -P 12 -L 1 bash -c 'python sim/07_ancientise.py $0 s1/profiles $1 $2'
  awk 'FNR==1&&NR>1{next}{print}' $T/anc/r1_*.stats.tsv | awk -F'\t' 'NR==1{print;next}{for(i=2;i<=NF;i++)s[$1,i]+=$i; k[$1]=1} END{for(l in k){printf l; for(i=2;i<=8;i++)printf "\t"s[l,i]; print ""}}' > $O/ancientise_stats.tsv
fi
rm -r $T/raw
sim/memgate.sh s2_${LVL}_trim
ls $T/anc/r1_*.$LVL.fq.gz | xargs -P 6 -I{} bash -c 'b=$(basename {} .fq.gz); AdapterRemoval --file1 {} --basename '$T'/trim/$b --trimns --trimqualities --minquality 20 --minlength 30 --gzip --threads 8 > '$T'/trim/$b.log 2>&1'
cat $T/trim/*.settings | grep -E "Total number of reads|Number of retained reads|Number of retained nucleotides|Number of discarded mate 1" | awk -F': ' '{s[$1]+=$2} END{for(k in s) print k"\t"s[k]}' > $O/adapterremoval_stats.tsv
cat $O/ancientise_stats.tsv $O/adapterremoval_stats.tsv
rm -r $T/anc
# batches
zcat $T/trim/r1_*.truncated.gz | split -l $((BATCH*4)) -d -a 2 --filter='bgzip -@4 -l 1 > $FILE.fq.gz' - $T/batch_
rm -r $T/trim; ls -la $T
for fq in $T/batch_*.fq.gz; do b=$(basename $fq .fq.gz)
  sim/memgate.sh s2_${LVL}_map_$b
  printf "$S\t$fq\n" > $T/sheet.tsv
  python sim/05_map_arms.py $T/sheet.tsv $T/map_$b $TH 2500000 $LIFTSEL 2>&1 | tee -a $O/map_driver.log | tail -2
  B=$T/map_$b/bams/$S
  for f in $B/*.flagstat $B/*.split_counts.tsv; do cp $f $O/maplogs/$b.$(basename $f); done; cp $T/map_$b/logs/progress.tsv $O/maplogs/$b.progress.tsv
  ls $B/$S.hs37d5.bam $B/$S.grch38.bam $B/$S.*-final.bam 2>/dev/null | xargs -P 6 -I{} bash -c 'samtools view -@3 -b -F 0x904 -q 25 -o '$T'/red/'$b'.$(basename {}) {}'
  rm -r $T/map_$b $fq
done
for a in hs37d5 grch38 chm13_to_hs37d5-final cn1_to_hs37d5-final chm13_to_grch38-final cn1_to_grch38-final; do
  ls $T/red/batch_*.$S.$a.bam > /dev/null 2>&1 || continue
  samtools merge -f -@ 8 -o $T/red/bams/$S/$S.$a.bam $T/red/batch_*.$S.$a.bam && samtools index -@ 8 $T/red/bams/$S/$S.$a.bam && rm $T/red/batch_*.$S.$a.bam
done
# merge with the first half (same arms), then drop the first half
for a in hs37d5 grch38 chm13_to_hs37d5-final cn1_to_hs37d5-final chm13_to_grch38-final cn1_to_grch38-final; do
  [ -f $T/red/bams/$S/$S.$a.bam ] || continue
  samtools merge -f -@ 8 -o $T/red/bams/$S/$S.$a.merged.bam $A/$S.$a.bam $T/red/bams/$S/$S.$a.bam && mv $T/red/bams/$S/$S.$a.merged.bam $T/red/bams/$S/$S.$a.bam && samtools index -@ 8 $T/red/bams/$S/$S.$a.bam
  echo -e "$a\t$(samtools view -c $A/$S.$a.bam)\t$(samtools idxstats $T/red/bams/$S/$S.$a.bam | awk '{s+=$3} END{print s}')" >> $O/merge_counts_firsthalf_total.tsv
done
rm -rf /dev/shm/s2_$LVL
ls -la $T/red/bams/$S; df -h /dev/shm | tail -1
python sim/11_s2_variants.py $T/red $T/vc $TH $LVL $BUILDS $DEPTHS 2>&1 | tee $O/variants_driver.log | tail -15
mkdir -p $O/vc; (cd $T/vc && find . \( -name '*.vcf.gz' -o -name '*.vcf.gz.tbi' -o -name '*.tsv' -o -name '*.json' -o -name '*.txt' -o -name '*.log' \) ! -name '*.raw.vcf.gz*' | cpio -pdm $O/vc 2>/dev/null)
sim/memgate.sh s2_${LVL}_done 0; du -sh $O/vc
