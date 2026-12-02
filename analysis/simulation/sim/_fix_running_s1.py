#!/usr/bin/env python3
"""One-off: the own-simulator S1 job was started from an earlier version of run_s1.sh, which was then edited while the
job was still inside its mapping step. bash re-reads a script from the byte offset of the last command it parsed, so
this rewrites sim/run_s1.sh as: filler up to that offset, a wide band of blank lines around it, then the remaining
steps (identical to the tail of the final script, with the truth-file variables of the own simulator defined).
The final script is kept as sim/run_s1_garg.sh and copied back over sim/run_s1.sh once the job has finished."""
old_prefix = r'''#!/usr/bin/env bash
# S1 end-to-end in one cell. All large intermediates live on a RAM disk (/dev/shm) because the shared ZFS pool
# was I/O-saturated (6-17 MB/s) during this run; only tables, logs and (at the end) the FASTQs/truth go to the workspace.
# Usage: run_s1.sh <n_gw> <n_exome> <threads> <tag> [chunk_reads]
set -uo pipefail
NGW=$1; NEX=$2; TH=$3; TAGX=$4; CHUNK=${5:-1500000}
W=$(pwd); R=${LEVIOSAM2_ADNA_ROOT}; P=$W/packdir/pack
T=/dev/shm/s1_$TAGX; mkdir -p $T $W/s1/$TAGX/score $W/s1/$TAGX/maplogs
sim/memgate.sh s1_${TAGX}_simulate
/usr/bin/time -v -o $W/s1/$TAGX/simulate.time python sim/03_adna_sim.py s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa s1/profiles user,untreated $NGW $NEX \
    $P/hs37d5/strata/cds.bed $T/sim L300,E65 20261201 > $W/s1/$TAGX/simulate.log 2>&1 || { echo SIM_FAILED; tail -5 $W/s1/$TAGX/simulate.log; exit 1; }
tail -2 $W/s1/$TAGX/simulate.log; ls -la $T
printf "simL_none\t$T/sim.user.none.fq.gz\nsimL_user\t$T/sim.user.damaged.fq.gz\nsimE_none\t$T/sim.untreated.none.fq.gz\nsimE_untreated\t$T/sim.untreated.damaged.fq.gz\n" > $T/sheet.tsv
sim/memgate.sh s1_${TAGX}_map
python sim/05_map_arms.py $T/sheet.tsv $T/map $TH $CHUNK all 2>&1 | tee $W/s1/$TAGX/map_driver.log | tail -8
'''
N = len(old_prefix.encode())
new = open('sim/run_s1_garg.sh').read()
tail = new[new.index("cp $T/map/logs/progress.tsv"):]
PAD = 400
filler = ("# filler (see _fix_running_s1.py)\n" * 200)[:N - PAD]
filler = filler[:-1] + "\n"
body = filler + "\n" * (2 * PAD) + "TN_U=$T/sim.user.truth.tsv.gz; TD_U=$TN_U; TN_E=$T/sim.untreated.truth.tsv.gz; TD_E=$TN_E\n" + tail
open('sim/run_s1.sh', 'w').write(body)
print("offset N =", N, "; blank band", N - PAD, "-", N + PAD, "; continuation starts at byte", len(filler) + 2 * PAD)
