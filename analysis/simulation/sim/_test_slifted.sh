#!/usr/bin/env bash
# Diagnostic (2 threads): what does the levioSAM2 split rule `-S lifted` change, and where do the reads that the
# wrapper leaves unaligned come from? 200,000 gargammel USER-like reads, CHM13 -> hs37d5.
set -u
W=$(pwd); R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}; T=/dev/shm/slt; mkdir -p $T
C=$R/chains_full/chm13v2-hs37d5
zcat s1/garg/fastq/sim.user.damaged.fq.gz | head -n 800000 | bgzip -c > $T/r.fq.gz
for r in hs37d5:$R/refs/hs37d5/hs37d5.fa chm13:$R/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa; do n=${r%%:*}; f=${r##*:}
  bwa aln -t 2 -l 32 -n 0.01 -o 2 $f $T/r.fq.gz 2>/dev/null > $T/$n.sai
  bwa samse $f $T/$n.sai $T/r.fq.gz 2>/dev/null | samtools sort -o $T/t.$n.bam -; samtools index $T/t.$n.bam
done
for v in base lifted; do X=""; [ $v = lifted ] && X="-S lifted"
  leviosam2 lift -C $C.clft -a $T/t.chm13.bam -p $T/$v -O bam -t 2 -m -f $R/refs/hs37d5/hs37d5.fa -G 0 $X -S mapq:25 -S hdist:5 -r $C.commit_source.bed -D $C.defer_target.bed > $T/$v.log 2>&1
  echo "== $v: committed $(samtools view -c $T/$v-committed.bam) (unmapped among committed: $(samtools view -c -f 4 $T/$v-committed.bam)) deferred $(samtools view -c $T/$v-deferred.bam) unliftable-file $(samtools view -c $T/$v-unliftable.bam 2>/dev/null)"
  grep -i -E "rule|lifted|unlift" $T/$v.log | head -n 8
done
ls $T | tr '\n' ' '; echo
# committed-but-unmapped reads: where were they on CHM13, and are they inside commit_source.bed?
samtools view -f 4 $T/base-committed.bam | cut -f1 > $T/cu.names
samtools view -N $T/cu.names $T/t.chm13.bam | awk '{print $3"\t"$4-1"\t"$4+length($10)"\t"$1"\t"$5}' > $T/cu.bed
echo "committed-unmapped reads: $(wc -l < $T/cu.names); mapped on CHM13 with MAPQ>=25: $(awk '$5>=25' $T/cu.bed | wc -l); unmapped on CHM13: $(awk '$1=="*"' $T/cu.bed | wc -l)"
awk '$1!="*"' $T/cu.bed | sort -k1,1 -k2,2n > $T/cu.s.bed
echo "of those mapped on CHM13, overlapping commit_source.bed (source-only sequence): $(bedtools intersect -u -a $T/cu.s.bed -b $C.commit_source.bed | wc -l) of $(wc -l < $T/cu.s.bed)"
# truth contig class of committed-unmapped reads with CHM13 MAPQ>=25
awk '$5>=25{print $4}' $T/cu.bed > $T/cu25.names
zcat s1/garg/fastq/sim.user.damaged.truth.tsv.gz | head -n 200001 | awk -F'\t' 'NR==FNR{k[$1]=1; next} ($1 in k){c=($4=="hs37d5")?"decoy":(($4 ~ /^GL/)?"GL":"primary"); n[c]++} END{for(x in n) print "  truth contig class of CHM13-MAPQ>=25 committed-unmapped reads:", x, n[x]}' $T/cu25.names -
cmp <(samtools view $T/base-committed.bam | cut -f1-6 | sort) <(samtools view $T/lifted-committed.bam | cut -f1-6 | sort) > /dev/null && echo "committed BAMs identical with and without -S lifted" || echo "committed BAMs DIFFER"
rm -rf $T
