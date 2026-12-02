
#!/bin/bash
# bwa aln seed test on a 3.08% random sample of Enoque65 trimmed reads (seqtk -s11): -l 32 vs -l 1024, four references
# Usage: run_seed.sh <threads per job> [fastq]   (eight jobs run in parallel; run inside the leviosam environment)
# Subsample used: seqtk sample -s11 full/trim/Enoque65.trim.fq.gz 0.0308 (10,024,021 reads)
ROOT=${LEVIOSAM2_ADNA_ROOT:-.}
R=$ROOT/refs
declare -A REF=( [hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna [chm13]=$R/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa [cn1]=$R/cn1/CN1v1.0.1_maskedY_rCRS.fa )
FQ=${2:-Enoque65.sub.fq.gz}
T=$1
for ref in hs37d5 grch38 chm13 cn1; do for seed in 32 1024; do
 ( /usr/bin/time -v bwa aln -t $T -l $seed -n 0.01 -o 2 ${REF[$ref]} $FQ > $ref.l$seed.sai 2> $ref.l$seed.aln.log && \
   bwa samse ${REF[$ref]} $ref.l$seed.sai $FQ 2>> $ref.l$seed.aln.log | samtools view -b -F 4 - | samtools sort -@2 -m 2G -o $ref.l$seed.bam - && samtools index $ref.l$seed.bam && rm -f $ref.l$seed.sai && echo "done $ref $seed $(date +%T)" ) &
done; done
wait
echo SEEDDONE
