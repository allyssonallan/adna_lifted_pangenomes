#!/usr/bin/env python3
"""One-off patch: add the gargammel switches to run_s1.sh / run_s2.sh and flag_* strata to the scorer."""
s = open('sim/run_s2.sh').read()
old = s[s.index("cat $T/anc/jobs.txt | LEVELS=$LVL"):s.index("rm -r $T/raw")]
new = '''if [ "${ANC:-gargammel}" = "gargammel" ]; then
  # primary: gargammel fragSim --fq (cut) + deamSim -mapdamage (damage); see 23_garg_ancientise.sh
  cat $T/anc/jobs.txt | xargs -P 12 -L 1 bash -c 'sim/23_garg_ancientise.sh $0 '$LVL' $1.'$LVL'.fq.gz $2 || echo ANCIENTISE_FAILED $0'
  cat $T/anc/r1_*.$LVL.stats.tsv | awk -F'\\t' '{s[$1]+=$2} END{for(k in s) print k"\\t"s[k]}' > $O/ancientise_stats.tsv
else
  # cross-check: the project's own ancientiser (07_ancientise.py)
  cat $T/anc/jobs.txt | LEVELS=$LVL xargs -P 12 -L 1 bash -c 'python sim/07_ancientise.py $0 s1/profiles $1 $2'
  awk 'FNR==1&&NR>1{next}{print}' $T/anc/r1_*.stats.tsv | awk -F'\\t' 'NR==1{print;next}{for(i=2;i<=NF;i++)s[$1,i]+=$i; k[$1]=1} END{for(l in k){printf l; for(i=2;i<=8;i++)printf "\\t"s[l,i]; print ""}}' > $O/ancientise_stats.tsv
fi
'''
s = s.replace(old, new)
s = s.replace("S=HG002anc_$LVL; T=/dev/shm/s2_$LVL; O=$W/s2/$LVL;", "S=HG002anc_$LVL; T=/dev/shm/s2_$LVL; O=$W/${S2OUT:-s2}/$LVL;")
s = s.replace("# Usage: run_s2.sh", "# Env: ANC=gargammel (default, primary) | own (cross-check); S2OUT=output root (default s2).\n# Usage: run_s2.sh")
assert 'ANC:-gargammel' in s and 'S2OUT' in s
open('sim/run_s2.sh', 'w').write(s)

s = open('sim/run_s1.sh').read()
a = s.index("sim/memgate.sh s1_${TAGX}_simulate"); b = s.index("sim/memgate.sh s1_${TAGX}_map")
sim_block = '''sim/memgate.sh s1_${TAGX}_simulate
if [ "${SIMULATOR:-gargammel}" = "gargammel" ]; then
  # PRIMARY simulator: gargammel (fragSim -> deamSim -> adptSim -> ART) + AdapterRemoval; 8 parallel slices per profile
  K=8
  for PR in user:Lindo300:len_freq_user.tsv untreated:Enoque65:len_freq_untreated.tsv; do IFS=: read prof lib lenf <<< "$PR"
    for j in $(seq 0 $((K-1))); do echo "$prof $j $((NGW/K)) $((NEX/K)) $W/s1/genome/HG01566.diploid.fa $W/s1/genome/HG01566.exome_windows.fa $W/s1/profiles/$lenf $W/s1/mapdamage/$lib/misincorporation.txt $T/garg 20261201"; done
  done > $T/garg_jobs.txt
  xargs -P 16 -L 1 sim/21_gargammel_chain.sh < $T/garg_jobs.txt || { echo GARGAMMEL_CHAIN_FAILED; exit 1; }
  python sim/22_garg_truth.py $T/garg user s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa.fai none,damaged $T/sim.user GL300 > $W/s1/$TAGX/truth_user.log 2>&1 &
  python sim/22_garg_truth.py $T/garg untreated s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa.fai none,damaged $T/sim.untreated GE65 > $W/s1/$TAGX/truth_untreated.log 2>&1 &
  wait
  cat $W/s1/$TAGX/truth_user.log $W/s1/$TAGX/truth_untreated.log
  mkdir -p $W/s1/$TAGX/garglogs
  for pb in user.none user.damaged untreated.none untreated.damaged; do
    cat $T/garg/${pb%%.*}.j*.${pb##*.}.ar.settings | grep -E "Total number of reads|Number of retained reads|Number of well aligned reads|Number of discarded mate 1|Number of retained nucleotides" | awk -F': ' -v k=$pb '{s[$1]+=$2} END{for(x in s) print k"\\t"x"\\t"s[x]}'
  done > $W/s1/$TAGX/garglogs/adapterremoval_totals.tsv
  cp $T/garg/user.j0.*.log $T/garg/user.j0.none.ar.settings $W/s1/$TAGX/garglogs/ 2>/dev/null
  rm -rf $T/garg
  TN_U=$T/sim.user.none.truth.tsv.gz; TD_U=$T/sim.user.damaged.truth.tsv.gz; TN_E=$T/sim.untreated.none.truth.tsv.gz; TD_E=$T/sim.untreated.damaged.truth.tsv.gz
else
  # CROSS-CHECK simulator: the project's own simulator (03_adna_sim.py); reads are emitted already trimmed
  /usr/bin/time -v -o $W/s1/$TAGX/simulate.time python sim/03_adna_sim.py s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa s1/profiles user,untreated $NGW $NEX \\
      $P/hs37d5/strata/cds.bed $T/sim L300,E65 20261201 > $W/s1/$TAGX/simulate.log 2>&1 || { echo SIM_FAILED; tail -n 5 $W/s1/$TAGX/simulate.log; exit 1; }
  tail -n 2 $W/s1/$TAGX/simulate.log
  TN_U=$T/sim.user.truth.tsv.gz; TD_U=$TN_U; TN_E=$T/sim.untreated.truth.tsv.gz; TD_E=$TN_E
fi
ls -la $T
printf "simL_none\\t$T/sim.user.none.fq.gz\\nsimL_user\\t$T/sim.user.damaged.fq.gz\\nsimE_none\\t$T/sim.untreated.none.fq.gz\\nsimE_untreated\\t$T/sim.untreated.damaged.fq.gz\\n" > $T/sheet.tsv
'''
s = s[:a] + sim_block + s[b:]
a = s.index("sim/memgate.sh s1_${TAGX}_score"); b = s.index("# persist FASTQs")
score_block = '''sim/memgate.sh s1_${TAGX}_score
for SP in simL_none:Lindo300:none:$TN_U simL_user:Lindo300:user:$TD_U simE_none:Enoque65:none:$TN_E simE_untreated:Enoque65:untreated:$TD_E; do IFS=: read S lib d truth <<< "$SP"
  ( B=$T/map/bams/$S
    sim/06a_truth_to_grch38.sh $truth $W/ref_aux/b37_to_GRCh38.ensembl.chain $T/truth38.$S.tsv
    { echo -e "length_profile\\tdamage_level\\tarm\\tcoord\\tbam"
      echo -e "$lib\\t$d\\tdirect_hs37d5\\ths37d5\\t$B/$S.hs37d5.bam"; echo -e "$lib\\t$d\\tchm13_to_hs37d5\\ths37d5\\t$B/$S.chm13_to_hs37d5-final.bam"; echo -e "$lib\\t$d\\tcn1_to_hs37d5\\ths37d5\\t$B/$S.cn1_to_hs37d5-final.bam"
      echo -e "$lib\\t$d\\tchm13_to_hs37d5_Slifted\\ths37d5\\t$B/$S.chm13_to_hs37d5.Slifted-final.bam"; echo -e "$lib\\t$d\\tcn1_to_hs37d5_Slifted\\ths37d5\\t$B/$S.cn1_to_hs37d5.Slifted-final.bam"
      echo -e "$lib\\t$d\\tdirect_grch38\\tgrch38\\t$B/$S.grch38.bam"; echo -e "$lib\\t$d\\tchm13_to_grch38\\tgrch38\\t$B/$S.chm13_to_grch38-final.bam"; echo -e "$lib\\t$d\\tcn1_to_grch38\\tgrch38\\t$B/$S.cn1_to_grch38-final.bam"; } > $T/arms.$S.tsv
    python sim/06_score_mapping.py $truth $T/truth38.$S.tsv $T/strata.tsv $T/arms.$S.tsv $W/s1/$TAGX/score/$lib.$d > $W/s1/$TAGX/score/$lib.$d.log 2>&1 || echo SCORE_FAILED $S ) &
done; wait
for f in $W/s1/$TAGX/score/*.log; do tail -n 2 $f; done; ls -la $W/s1/$TAGX/score
'''
s = s[:a] + score_block + s[b:]
s = s.replace("cp $T/sim.*.fq.gz $T/sim.*.truth.tsv.gz $T/truth38.*.tsv $W/s1/$TAGX/fastq/", "cp $T/sim.*.fq.gz $T/sim.*.truth.tsv.gz $W/s1/$TAGX/fastq/")
s = s.replace("# Usage: run_s1.sh", "# Env: SIMULATOR=gargammel (default, primary) | own (cross-check); PERSIST=1 copies FASTQs+truth to the workspace.\n# Usage: run_s1.sh")
open('sim/run_s1.sh', 'w').write(s)

s = open('sim/06_score_mapping.py').read()
if "flag_" not in s:
    s = s.replace('''strata["read_start_in_donor_insertion"] = tr.in_insertion.values.astype(bool)''', '''strata["read_start_in_donor_insertion"] = tr.in_insertion.values.astype(bool)
for c in tr.columns:                      # optional flag_* columns of the truth table become strata (gargammel truth)
    if c.startswith("flag_"): strata["read_" + c[5:]] = tr[c].values.astype(bool)''')
    open('sim/06_score_mapping.py', 'w').write(s)
print("patched")
