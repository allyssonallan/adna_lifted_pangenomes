#!/usr/bin/env bash
# Machine rule (as amended by the user on 1 Dec 2026 for this track): print MemFree and ZFS ARC size at every check;
# launch only if EFFECTIVE memory = MemAvailable + (ARC size - ARC c_min) >= 120 GiB (the ARC is uncapped and pins
# MemFree near arc_sys_free); otherwise wait (poll every 30 s). Processes are started one at a time with pauses.
# Usage: memgate.sh <label> [max_wait_seconds=7200]   (appends to logs/mem_log.tsv)
L=${1:-check}; MAX=${2:-7200}; t=0
mkdir -p logs
while true; do
  mf=$(awk '/^MemFree/{printf "%.1f",$2/2^20}' /proc/meminfo)
  ma=$(awk '/^MemAvailable/{printf "%.1f",$2/2^20}' /proc/meminfo)
  arc=$(awk '$1=="size"{printf "%.1f",$3/2^30}' /proc/spl/kstat/zfs/arcstats)
  cmin=$(awk '$1=="c_min"{printf "%.1f",$3/2^30}' /proc/spl/kstat/zfs/arcstats)
  eff=$(awk -v a=$ma -v b=$arc -v c=$cmin 'BEGIN{printf "%.1f", a+b-c}')
  load=$(cut -d' ' -f1 /proc/loadavg)
  echo -e "$(date +%F_%T)\t$L\tMemFree_GiB=$mf\tMemAvailable_GiB=$ma\tARC_GiB=$arc\teffective_GiB=$eff\tload1=$load" | tee -a logs/mem_log.tsv
  awk -v m=$eff 'BEGIN{exit !(m>=120)}' && exit 0
  [ $t -ge $MAX ] && { echo "memgate: effective memory still < 120 GiB after ${MAX}s" ; exit 1; }
  sleep 30; t=$((t+30))
done
