#!/usr/bin/env bash
# Resumable download: B_fetch.sh <url> <out> [expected_bytes]
set -uo pipefail
url="$1"; out="$2"; exp="${3:-0}"
mkdir -p "$(dirname "$out")"
for attempt in $(seq 1 40); do
  cur=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ "$exp" -gt 0 ] && [ "$cur" -ge "$exp" ]; then echo "DONE $out $cur"; exit 0; fi
  curl -sS -L -C - --speed-time 180 --speed-limit 512 --connect-timeout 60 -o "$out" "$url" && { [ "$exp" -eq 0 ] && { echo "DONE $out"; exit 0; }; }
  sleep 5
done
echo "FAILED $out"; exit 1
