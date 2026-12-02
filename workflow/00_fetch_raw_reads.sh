#!/usr/bin/env bash
# Download the raw read files used in the paper (config/raw_reads_manifest.tsv, rows with used_in_paper != "no ...")
# and verify size and md5. Resumes partial files; a file whose md5 does not match is deleted and fetched again
# (a dropped connection can leave a file of the right size with corrupt blocks).
# Usage: workflow/00_fetch_raw_reads.sh [parallel_downloads=4]
set -euo pipefail
cd "$(dirname "$0")/.."; source config/config.env
P=${1:-4}; mkdir -p "$RAW_DIR"
fetch_verified() {   # url out expected_bytes expected_md5
  local url="$1" out="$2" exp="$3" emd5="$4" cur obs
  mkdir -p "$(dirname "$out")"
  for attempt in $(seq 1 60); do
    cur=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ "$cur" -ge "$exp" ] 2>/dev/null; then
      obs=$(md5sum "$out" | cut -d' ' -f1)
      if [ "$obs" = "$emd5" ]; then echo "VERIFIED $out"; return 0; fi
      echo "md5 mismatch on $(basename "$out") (attempt $attempt): restarting from zero"; rm -f "$out"
    fi
    curl -sS -L -C - --speed-time 180 --speed-limit 512 --connect-timeout 60 -o "$out" "$url" 2>>"$out.err" || true
    sleep 3
  done
  echo "FAILED $out"; return 1
}
export -f fetch_verified
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $c["used_in_paper"] !~ /^no/ {print $c["url"]"\t"ENVIRON["RAW_DIR"]"/"$c["path"]"\t"$c["bytes"]"\t"$c["md5"]}' config/raw_reads_manifest.tsv |
  xargs -P "$P" -d '\n' -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r u o b m <<< "{}"; fetch_verified "$u" "$o" "$b" "$m"'
