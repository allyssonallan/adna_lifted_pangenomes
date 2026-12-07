#!/usr/bin/env bash
# Persistent resumable download for a flaky server: B_fetch_persistent.sh <url> <out> <expected_bytes>
set -uo pipefail
url="$1"; out="$2"; exp="$3"
for attempt in $(seq 1 2000); do
  cur=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ "$cur" -ge "$exp" ]; then echo "$(date -Is) DONE $out $cur"; exit 0; fi
  timeout 1800 curl -sS -L -C - --speed-time 120 --speed-limit 1024 --connect-timeout 60 -o "$out" "$url" 2>&1 | tail -1
  echo "$(date -Is) attempt $attempt size $(stat -c %s "$out" 2>/dev/null)"
  sleep 30
done
echo FAILED; exit 1
