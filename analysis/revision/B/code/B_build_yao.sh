#!/usr/bin/env bash
# T2T-YAO hp v1.1 (GWHDQZI00000000) -> chr1-22,X,Y + rCRS chrM; chrY PARs located by minimap2 asm5 alignment of the
# CHM13v2.0 chrY PAR sequences (as done for CN1 and HG002), hard-masked; faidx; bwa index.
set -euo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; cd $B/refs; E=/home/test1/.claude-science/conda/envs/leviosam/bin
M=$(python3 -c "print(','.join([f'GWHDQZI{i:08d}=chr{i}' for i in range(1,23)]+['GWHDQZI00000023=chrX','GWHDQZI00000024=chrY']))")
$E/python -I ../scripts/B_build_ref.py ../downloads/refs_raw/yao/GWHDQZI00000000.genome.fasta.gz yao/yao_unmasked_rCRS.fa "$M" 2> yao/build_unmasked.log
$E/samtools faidx yao/yao_unmasked_rCRS.fa
$E/samtools faidx yao/yao_unmasked_rCRS.fa chrY > par/yao_chrY.fa
$E/minimap2 -x asm5 -t 16 par/yao_chrY.fa par/chm13v2_chrY_PARs.fa > par/par_vs_yaoY.paf 2> /dev/null
python3 - <<'PY' > yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed
best = {}
for l in open("par/par_vs_yaoY.paf"):
    p = l.split("\t"); q, ql, qs, qe, st, t, tl, ts, te, nm, bl = p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10])
    if st == "+" and (q not in best or bl > best[q][-1]): best[q] = (ql, qs, qe, tl, ts, te, nm, bl)
for q, (ql, qs, qe, tl, ts, te, nm, bl) in best.items():
    if "PAR1" in q: print(f"chrY\t0\t{min(tl, te + (ql - qe))}\tPAR1_q{qs}-{qe}_t{ts}-{te}_id{nm/bl:.3f}_extended_to_telomere")
    else: print(f"chrY\t{max(0, ts - qs)}\t{tl}\tPAR2_q{qs}-{qe}_t{ts}-{te}_id{nm/bl:.3f}_extended_to_end")
PY
sort -k2,2n -o yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed
$E/python -I ../scripts/B_build_ref.py ../downloads/refs_raw/yao/GWHDQZI00000000.genome.fasta.gz yao/T2T-YAO-hp.v1.1_maskedY_rCRS.fa "$M" yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed 2> yao/build_masked.log
$E/samtools faidx yao/T2T-YAO-hp.v1.1_maskedY_rCRS.fa
rm -f yao/yao_unmasked_rCRS.fa yao/yao_unmasked_rCRS.fa.fai
cd yao && $E/bwa index T2T-YAO-hp.v1.1_maskedY_rCRS.fa > bwa_index.log 2>&1
touch $B/refs/yao/INDEX_DONE
echo "BUILD_YAO_DONE $(date -Is)"
