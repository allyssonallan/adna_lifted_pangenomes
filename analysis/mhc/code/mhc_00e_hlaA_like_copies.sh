#!/usr/bin/env bash
# Where does the GRCh38 HLA-A gene sequence (chr6:29941260-29945884) align in each MHC window? (minimap2 -x asm20, up to 20 hits)
# Also lists the levioSAM2 commit-source (T2T sequence without GRC counterpart) intervals inside the T2T MHC intervals.
set -euo pipefail
R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}
out=tables/mhc_hlaA_like_copies.tsv
samtools faidx annot/grch38.chr6.fa chr6:29941260-29945884 | sed 's/^>.*/>HLA-A_GRCh38_gene/' > annot/paralog/hlaA.fa
printf "build\tchrom\tstart0\tend\tquery_cov\tblock_identity\taln_type\n" > $out
for b in grch38 chm13 cn1; do
  read -r c s e < pack/$b/strata/MHC.bed
  off=$((s - 1000000 - 1))
  minimap2 -x asm20 -N 20 -p 0.3 -c annot/paralog/$b.win.fa annot/paralog/hlaA.fa 2>/dev/null > annot/paralog/hlaA.$b.paf
  awk -v b=$b -v o=$off 'BEGIN{OFS="\t"}{tp="NA"; for(i=13;i<=NF;i++) if($i ~ /^tp:A:/) tp=substr($i,6); printf "%s\tchr6\t%d\t%d\t%.3f\t%.4f\t%s\n", b, $8+o, $9+o, ($4-$3)/$2, $10/$11, tp}' annot/paralog/hlaA.$b.paf | sort -k3,3n >> $out
done
cat $out
echo "CN1 commit_source intervals in MHC (cn1->grch38 chain):"
awk '$1=="chr6" && $3>28553374 && $2<33539683 {print $1":"$2"-"$3, $3-$2}' $R/chains_full/cn1-grch38.selfbuilt.commit_source.bed
echo "CHM13 commit_source intervals in MHC (chm13->grch38 chain):"
awk '$1=="chr6" && $3>28381448 && $2<33301940 {print $1":"$2"-"$3, $3-$2}' $R/chains_full/chm13v2-grch38.commit_source.bed
