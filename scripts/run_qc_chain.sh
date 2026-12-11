#!/usr/bin/env bash
# Resumable aDNA QC chain: 16_adna_qc (unfinished libraries) -> 16b damage fix-up -> 17 mtDNA contamination -> 18 ANGSD
set -euo pipefail
cd "$(dirname "$0")/.."
Q=results/adna_qc
mkdir -p "$Q"
todo=$(for S in $(cut -f1 full/samples.tsv | tail -n +2); do [ -s "$Q/$S/$S.qc_done.tsv" ] || echo "$S"; done)
echo "QC to run: $(echo "$todo" | wc -w)"
if [ -n "$todo" ]; then
  printf '%s\n' "$todo" | xargs -r -P 12 -I{} bash -c 'rm -rf "$1/$2"; scripts/16_adna_qc.sh "$2" "$1" 8 > "$1/$2.run.log" 2>&1' _ "$Q" {}
fi
# Recheck outputs even for historical fixup markers; the retry script is idempotent.
cut -f1 full/samples.tsv | tail -n +2 | xargs -r -P 12 -I{} bash -c 'scripts/16b_damage_fixup.sh "$2" "$1" > "$1/$2/fixup.log" 2>&1 && touch "$1/$2/.fixup_done"' _ "$Q" {}
echo "QC and damage fixup stages finished"
python3 scripts/17_mt_contamination.py $Q $Q/mt_contamination.tsv 10 > $Q/mt_contamination.log 2>&1
bash scripts/18_angsd_calls.sh 48 > results/angsd.log 2>&1
echo "chain finished"; tail -1 results/angsd.log
