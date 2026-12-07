#!/usr/bin/env bash
# Download every file of B_manifest.tsv into downloads/reads/<library_id>/, resumable, md5-verified
# (a file whose md5 does not match is removed and fetched again). Waits for the YAO reference fetch so that at most
# 4 downloads run at a time. Usage: B_download_reads.sh [parallel=4]
set -uo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; cd $B; P=${1:-4}
while pgrep -f B_fetch_segmented.sh > /dev/null; do sleep 60; done
fetch_verified() {   # url out expected_bytes expected_md5
  local url="$1" out="$2" exp="$3" emd5="$4" cur obs
  mkdir -p "$(dirname "$out")"
  for attempt in $(seq 1 60); do
    cur=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ "$cur" -ge "$exp" ]; then
      obs=$(md5sum "$out" | cut -d' ' -f1)
      if [ "$obs" = "$emd5" ]; then echo "$(date -Is) VERIFIED $out $obs"; return 0; fi
      echo "$(date -Is) md5 mismatch $out ($obs != $emd5), attempt $attempt: refetch"; rm -f "$out"
    fi
    curl -sS -L -C - --speed-time 180 --speed-limit 1024 --connect-timeout 60 -o "$out" "$url" 2>>"$out.err" || true
    sleep 5
  done
  echo "$(date -Is) FAILED $out"; return 1
}
export -f fetch_verified
awk -F'\t' 'NR>1{n=split($15,u,";"); split($16,b,";"); split($17,m,";"); for(i=1;i<=n;i++){f=u[i]; sub(/.*\//,"",f); print u[i]"\t'$B'/downloads/reads/"$1"/"f"\t"b[i]"\t"m[i]}}' B_manifest.tsv |
  xargs -P "$P" -d '\n' -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r u o b m <<< "{}"; fetch_verified "$u" "$o" "$b" "$m"'
echo "DOWNLOADS_FINISHED $(date -Is)"
