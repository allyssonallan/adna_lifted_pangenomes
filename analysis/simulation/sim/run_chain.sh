#!/usr/bin/env bash
# Sequential chain of the remaining experiments in ONE background cell (the RAM disk is per cell, and waiting between
# cells cost idle time). Total threads <= 54 at any time.
#   1. S1 primary (gargammel reads already simulated to s1/garg/fastq): map 4 references + lifts + scoring
#   2. S2 USER-like, gargammel ancientisation, R1 of a random 50% of read pairs, hs37d5 + GRCh38 arms
#   3. S2 no-damage control (25% of pairs, hs37d5 arms) in parallel with S3 (cost; 16 threads, 2 M simulated reads)
#   4. S2 untreated (25% of pairs, hs37d5 arms)
#   5. S2 cross-check with the project's own ancientiser (USER-like, 25% of pairs, hs37d5 arms)
set -uo pipefail
W=$(pwd)
echo "== 1. S1 gargammel $(date)"
PRESIM=$W/s1/garg/fastq SKIP=simE_none PERSIST=0 sim/run_s1_garg.sh 6000000 2000000 54 garg 1500000 2>&1 | tail -n 40
rm -rf /dev/shm/s1_garg
echo "== 2. S2 user $(date)"
sim/run_s2_chain.sh user 54 hs37d5,grch38 0.5 15000000 full,20x,10x,5x,2x 2>&1 | tail -n 40
echo "== 3. S2 user, second half of the pairs, merged with the first half -> all pairs $(date)"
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
