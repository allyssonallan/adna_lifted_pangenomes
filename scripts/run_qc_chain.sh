#!/usr/bin/env bash
# Resumable aDNA QC chain: 16_adna_qc (unfinished libraries) -> 16b damage fix-up -> 17 mtDNA contamination -> 18 ANGSD
cd "$(dirname "$0")/.."
Q=results/adna_qc
todo=$(for S in $(cut -f1 full/samples.tsv | tail -n +2); do [ -s $Q/$S/$S.qc_done.tsv ] || echo $S; done)
echo "QC to run: $(echo $todo | wc -w)"
echo $todo | tr ' ' '\n' | grep . | xargs -P 12 -I{} bash -c "rm -rf $Q/{}; scripts/16_adna_qc.sh {} $Q 8 > $Q/{}.run.log 2>&1 || echo FAIL {}"
for S in $(cut -f1 full/samples.tsv | tail -n +2); do [ -e $Q/$S/.fixup_done ] || echo $S; done | \
  xargs -P 12 -I{} bash -c "scripts/16b_damage_fixup.sh {} $Q > $Q/{}/fixup.log 2>&1 && touch $Q/{}/.fixup_done"
echo "QC done $(ls $Q/*/*.qc_done.tsv | wc -l); fixup done $(ls $Q/*/.fixup_done | wc -l)"
python3 scripts/17_mt_contamination.py $Q $Q/mt_contamination.tsv 10 > $Q/mt_contamination.log 2>&1
bash scripts/18_angsd_calls.sh 48 > results/angsd.log 2>&1
echo "chain finished"; tail -1 results/angsd.log
