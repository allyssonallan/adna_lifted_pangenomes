#!/usr/bin/env python3
"""One-off: (1) derive sim/run_s2_full.sh from run_s2_chain.sh: maps the COMPLEMENT of the 50% read subsample of the
USER-like level and merges its MAPQ>=25 BAMs with those of the first half (kept on the RAM disk), so that the USER-like
level is finally evaluated on read 1 of ALL pairs; (2) rewrite the not-yet-executed tail of run_chain.sh (bytes before
the current command are left untouched)."""
s = open('sim/run_s2_chain.sh').read()
s = s.replace("T=/dev/shm/s2_$LVL; O=$W/${S2OUT:-s2}/$LVL;", "T=/dev/shm/s2_${LVL}B; A=/dev/shm/s2_$LVL/red/bams/$S; O=$W/${S2OUT:-s2full}/$LVL;")
old_x = '''samtools view -u -@4 -f 0x40 -F 0x900 $SUB dl/hg002/HG002_oslo_exome.bam | samtools fastq -@4 - 2> $O/fastq.log | split'''
new_x = '''ls $A/$S.hs37d5.bam > /dev/null || { echo "FIRST HALF MISSING: $A"; exit 1; }
# complement of the first run's subsample: -U writes the read-1 records NOT selected by `-s 13.5`
samtools view -u -@4 -f 0x40 -F 0x900 dl/hg002/HG002_oslo_exome.bam | samtools view -@2 $SUB -U $T/complement.bam -o /dev/null -
samtools fastq -@4 $T/complement.bam 2> $O/fastq.log | split'''
assert old_x in s; s = s.replace(old_x, new_x)
s = s.replace("i=0; for f in $T/raw/r1_*.fq.gz; do", "rm -f $T/complement.bam\ni=0; for f in $T/raw/r1_*.fq.gz; do")
s = s.replace("echo \"$f $T/anc/$b $((1000+i))\"", "echo \"$f $T/anc/$b $((2000+i))\"")
old_m = "ls -la $T/red/bams/$S; df -h /dev/shm | tail -1"
new_m = '''# merge with the first half (same arms), then drop the first half
for a in hs37d5 grch38 chm13_to_hs37d5-final cn1_to_hs37d5-final chm13_to_grch38-final cn1_to_grch38-final; do
  [ -f $T/red/bams/$S/$S.$a.bam ] || continue
  samtools merge -f -@ 8 -o $T/red/bams/$S/$S.$a.merged.bam $A/$S.$a.bam $T/red/bams/$S/$S.$a.bam && mv $T/red/bams/$S/$S.$a.merged.bam $T/red/bams/$S/$S.$a.bam && samtools index -@ 8 $T/red/bams/$S/$S.$a.bam
  echo -e "$a\\t$(samtools view -c $A/$S.$a.bam)\\t$(samtools idxstats $T/red/bams/$S/$S.$a.bam | awk '{s+=$3} END{print s}')" >> $O/merge_counts_firsthalf_total.tsv
done
rm -rf /dev/shm/s2_$LVL
ls -la $T/red/bams/$S; df -h /dev/shm | tail -1'''
assert old_m in s; s = s.replace(old_m, new_m)
s = s.replace("# Usage: run_s2.sh", "# VARIANT run_s2_full.sh: second half of the read pairs (complement of `-s 13.5`), merged with the first half before calling.\n# Usage: run_s2_full.sh")
open('sim/run_s2_full.sh', 'w').write(s)

c = open('sim/run_chain.sh').read()
i = c.index("rm -rf /dev/shm/s2_user\necho \"== 3.")
tail = '''echo "== 3. S2 user, second half of the pairs, merged with the first half -> all pairs $(date)"
sim/run_s2_full.sh user 54 hs37d5,grch38 0.5 15000000 full,20x,10x,5x,2x 2>&1 | tail -n 40
rm -rf /dev/shm/s2_user /dev/shm/s2_userB
echo "== 4. S2 none + S3 $(date)"
( mkdir -p /dev/shm/s3 s3; zcat s1/garg/fastq/sim.user.damaged.fq.gz | head -n 8000000 | bgzip -@2 -c > /dev/shm/s3/fixed2M.fq.gz
  sim/10_time_cost.sh sim2M /dev/shm/s3/fixed2M.fq.gz /dev/shm/s3/run 16 > s3/s3.log 2>&1
  cp /dev/shm/s3/run/timings.tsv s3/timings_sim2M_t16.tsv; mkdir -p s3/time_raw; cp /dev/shm/s3/run/*.time s3/time_raw/
  cp /dev/shm/s3/run/*.split_counts.tsv /dev/shm/s3/run/*.flagstat s3/time_raw/ 2>/dev/null; rm -rf /dev/shm/s3 ) &
sim/run_s2_chain.sh none 38 hs37d5 0.25 15000000 full,10x,5x,2x 2>&1 | tail -n 30
wait
rm -rf /dev/shm/s2_none
echo "== 5. S2 untreated $(date)"
sim/run_s2_chain.sh untreated 54 hs37d5 0.25 15000000 full,10x,5x,2x 2>&1 | tail -n 30
rm -rf /dev/shm/s2_untreated
echo "== 6. S2 own-ancientiser cross-check $(date)"
ANC=own S2OUT=s2own sim/run_s2_chain.sh user 54 hs37d5 0.25 15000000 full,10x,5x,2x 2>&1 | tail -n 30
rm -rf /dev/shm/s2_user
echo "== chain done $(date)"
'''
open('sim/run_chain.sh', 'w').write(c[:i] + tail)
print("chain prefix bytes kept:", i)
