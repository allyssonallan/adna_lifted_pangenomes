#!/usr/bin/env bash
# Which HLA-DRB / C4 paralogues does each reference carry? RefSeq mRNAs aligned (minimap2 -x splice) to the MHC +/-1 Mb window.
set -euo pipefail
cd annot; mkdir -p paralog; cd paralog
if [ ! -s refseq_mrna.fa ]; then
  for id in NM_002124 NM_022555 NM_021983 NM_002125 NM_007293 NM_001002029; do
    curl -s -m 60 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$id&rettype=fasta&retmode=text"; sleep 1
  done > refseq_mrna.fa
fi
grep ">" refseq_mrna.fa
: > mrna_hits.tsv
for b in hs37d5 grch38 chm13 cn1; do
  read -r c s e < ../../pack/$b/strata/MHC.bed
  s=$((s-1000000)); e=$((e+1000000))
  samtools faidx ../$b.chr6.fa "$c:$s-$e" | sed "s/^>.*/>$b/" > $b.win.fa
  minimap2 -x splice -N 20 -p 0.5 -c -t 4 $b.win.fa refseq_mrna.fa 2>/dev/null > $b.paf
  python3 - "$b" "$s" <<'PY' >> mrna_hits.tsv
import sys
b, off = sys.argv[1], int(sys.argv[2])
for l in open(f"{b}.paf"):
    f = l.rstrip().split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    # s is 1-based start of the extracted window, PAF target coords are 0-based within it
    print(b, f[0], f[1], f[2], f[3], f[4], int(f[7]) + off - 1, int(f[8]) + off - 1, f[9], f[10], tags.get("NM"), tags.get("tp"), f[11], sep="\t")
PY
done
