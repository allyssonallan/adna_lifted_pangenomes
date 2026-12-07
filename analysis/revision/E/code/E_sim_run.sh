#!/usr/bin/env bash
# Simulate CN1-origin ancient-like reads (gargammel) for one profile, 8 slices, on disk (E/sim/work; the RAM disk
# was wiped at the first session exit). Run under io_slot. Output: E/sim/fastq/cn1sim.<profile>.{fq.gz,truth.tsv.gz}
# Usage: E_sim_run.sh <profile: user|untreated>
set -euo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; cd $E
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
prof=$1; NGW=${NGW:-4000000}; NEX=${NEX:-1500000}; K=8
case $prof in user) lib=Lindo300; lenf=len_freq_user.tsv;; untreated) lib=Enoque65; lenf=len_freq_untreated.tsv;; esac
[ -s sim/fastq/cn1sim.$prof.done ] && { echo already; exit 0; }
T=$E/sim/work/$prof; rm -rf $T; mkdir -p $T sim/fastq sim/logs
for j in $(seq 0 $((K-1))); do echo "$prof $j $((NGW/K)) $((NEX/K)) $E/sim/genome/cn1_nuclear.fa $E/sim/genome/cn1_exome_windows.fa $E/sim/inputs/$lenf $E/sim/inputs/misincorporation.$lib.txt $T 20261204"; done > $T/jobs.txt
xargs -P 8 -L 1 scripts/E_garg_chain_cn1.sh < $T/jobs.txt
tag=$([ $prof = user ] && echo CL300 || echo CE65)
python3 scripts/E_truth_cn1.py $T $prof sim/fastq/cn1sim.$prof $tag > sim/logs/truth_$prof.log 2>&1
cat $T/$prof.j*.damaged.ar.settings | grep -E "Total number of reads|Number of retained reads" | awk -F': ' -v k=$prof '{s[$1]+=$2} END{for(x in s) print k"\t"x"\t"s[x]}' > sim/logs/adapterremoval_totals.$prof.tsv
cp $T/$prof.j0.*.log sim/logs/ 2>/dev/null || true
gzip -t sim/fastq/cn1sim.$prof.fq.gz && gzip -t sim/fastq/cn1sim.$prof.truth.tsv.gz
rm -rf $T; date > sim/fastq/cn1sim.$prof.done; echo SIM_DONE $prof
