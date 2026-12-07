#!/usr/bin/env bash
# Segmented, resumable HTTP download (at most 4 connections) for a server that resets long connections.
# Usage: B_fetch_segmented.sh <url> <out> <total_bytes> <n_segments<=4> [offset_file]
set -uo pipefail
url="$1"; out="$2"; tot="$3"; n="$4"; [ "$n" -gt 4 ] && n=4
d="$out.parts"; mkdir -p "$d"
seg=$(( (tot + n - 1) / n ))
fetch_part() {
  local i=$1 s=$(( $1 * seg )) e=$(( ($1 + 1) * seg - 1 )); [ $e -ge $tot ] && e=$((tot - 1))
  local f="$d/p$i" want=$(( e - s + 1 ))
  for a in $(seq 1 5000); do
    local cur=$(stat -c %s "$f" 2>/dev/null || echo 0)
    [ "$cur" -ge "$want" ] && return 0
    timeout 900 curl -sS -L --connect-timeout 30 --speed-time 60 --speed-limit 1024 -r "$((s + cur))-$e" "$url" >> "$f" 2>/dev/null
    sleep 5
  done
}
export -f fetch_part; export url d seg tot
seq 0 $((n - 1)) | xargs -P "$n" -I{} bash -c 'fetch_part {}'
cat $(for i in $(seq 0 $((n - 1))); do echo "$d/p$i"; done) > "$out" && echo "$(date -Is) assembled $(stat -c %s "$out")"
