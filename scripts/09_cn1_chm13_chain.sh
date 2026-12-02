#!/usr/bin/env bash
# Self-built CN1 v1.0.1 -> CHM13 v2.0 chain (same recipe as the CN1 -> GRC chains in 06_prepare_cn1.sh):
# minimap2 -cx asm5 --cs | transanno minimap2chain | rescore by aligned bases | chainSort | chainNet -minSpace=1 | netChainSubset
# Outputs: chains/cn1-chm13.selfbuilt.chain, chains/cn1-chm13.selfbuilt.commit_source.bed (CN1 sequence with no CHM13
# chain block over >=5 kb = "CN1-specific"), and, with the same rule, CHM13-vs-GRC unliftable sets from the CHM13 chains
# (chains/chm13v2-{hs37d5,grch38}.chaingaps.bed) so CN1 and CHM13 'new sequence' are defined identically.
set -euo pipefail
cd "$(dirname "$0")/.."
SC=refs/cn1/selfchain; T=${1:-12}
samtools faidx refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa $(for i in $(seq 1 22) X Y; do echo chr$i; done) > $SC/chm13.nuclear.fa
samtools faidx $SC/chm13.nuclear.fa; cut -f1,2 $SC/chm13.nuclear.fa.fai > $SC/chm13.sizes
minimap2 -cx asm5 --cs -t $T $SC/chm13.nuclear.fa $SC/CN1v1.0.1.nuclear.fa > $SC/CN1v1.0.1_to_chm13.asm5.paf 2> logs/minimap2_cn1_chm13.log
transanno minimap2chain $SC/CN1v1.0.1_to_chm13.asm5.paf --output $SC/CN1v1.0.1_to_chm13.chain
python3 - $SC/CN1v1.0.1_to_chm13.chain $SC/CN1v1.0.1_to_chm13.rescored.chain <<'E'
import sys
fin,fout=sys.argv[1:3]; head=None; body=[]
def flush(o):
    if head:
        sc=sum(int(l.split()[0]) for l in body if l.strip()); h=head[:]; h[1]=str(sc)
        o.write(" ".join(h)+"\n"+"".join(body)+"\n")
with open(fout,"w") as o:
    for l in open(fin):
        if l.startswith("chain"): flush(o); head=l.split(); body=[]
        elif l.strip(): body.append(l)
    flush(o)
E
chainSort $SC/CN1v1.0.1_to_chm13.rescored.chain stdout > $SC/tmp.c13.sorted.chain
chainNet -minSpace=1 $SC/tmp.c13.sorted.chain $SC/cn1.sizes $SC/chm13.sizes $SC/cn1_vs_chm13.net /dev/null 2>/dev/null
netChainSubset $SC/cn1_vs_chm13.net $SC/tmp.c13.sorted.chain chains/cn1-chm13.selfbuilt.chain
rm $SC/tmp.c13.sorted.chain
python3 scripts/cn1_chain_tools.py addmt --chain chains/cn1-chm13.selfbuilt.chain --target-name chrM
CN1FAI=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa.fai; C13FAI=refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa.fai
python3 scripts/cn1_chain_tools.py unliftable --chain chains/cn1-chm13.selfbuilt.chain --source-fai $CN1FAI --out chains/cn1-chm13.selfbuilt.commit_source.bed
for t in hs37d5 grch38; do
  python3 scripts/cn1_chain_tools.py unliftable --chain chains/chm13v2-$t.chain --source-fai $C13FAI --out chains/chm13v2-$t.chaingaps.bed
done
leviosam2 index -c chains/cn1-chm13.selfbuilt.chain -p chains/cn1-chm13.selfbuilt -F $C13FAI
for b in chains/cn1-chm13.selfbuilt.commit_source.bed chains/chm13v2-*.chaingaps.bed chains/cn1-*.selfbuilt.commit_source.bed chains/chm13v2-*.commit_source.bed; do
  awk -v f=$b '{s+=$3-$2}END{printf "%s\t%d regions\t%.1f Mb\n",f,NR,s/1e6}' $b; done
echo "netted chains: $(grep -c '^chain' chains/cn1-chm13.selfbuilt.chain); aligned bp: $(awk '!/^chain/ && NF{s+=$1}END{print s}' chains/cn1-chm13.selfbuilt.chain)"
