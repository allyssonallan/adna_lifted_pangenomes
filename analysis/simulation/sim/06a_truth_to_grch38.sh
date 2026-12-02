#!/usr/bin/env bash
# Lift the true hs37d5 origin of every simulated read to GRCh38 (Ensembl GRCh37->GRCh38 assembly-mapping chain,
# CrossMap), so that GRCh38 arms can be scored. Leftmost and rightmost base are lifted separately; a read is
# evaluable on GRCh38 if both lift to the same contig and the lifted span differs from the read span by <= 20 bp.
# CrossMap writes contig names in the style of its input (b37), so 'chr' is added here (MT -> chrM).
# Usage: 06a_truth_to_grch38.sh <truth.tsv.gz> <chain> <out.tsv>
set -euo pipefail
T=$1; CH=$2; O=$3
zcat "$T" | awk -F'\t' 'NR>1{i=NR-2; print $4"\t"$5"\t"$5+1"\t"i"\ts\n"$4"\t"$6-1"\t"$6"\t"i"\te"}' > "$O.in.bed"
CrossMap bed "$CH" "$O.in.bed" "$O.out.bed" > "$O.crossmap.log" 2>&1
awk -F'\t' 'BEGIN{OFS="\t"; print "idx","contig38","start38","end38"}
  $5=="s"{c[$4]=$1; s[$4]=$2} $5=="e"{ec[$4]=$1; e[$4]=$2}
  END{for(i in c) if((i in ec) && c[i]==ec[i]){a=(s[i]<e[i])?s[i]:e[i]; b=((s[i]>e[i])?s[i]:e[i])+1; n=(c[i]=="MT")?"chrM":"chr"c[i]; print i,n,a,b}}' "$O.out.bed" > "$O.tmp"
# span check needs the read length: join with truth
zcat "$T" | awk -F'\t' 'NR>1{print NR-2"\t"$6-$5}' > "$O.len"
awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR{L[$1]=$2; next} FNR==1{print; next} {d=($4-$3)-L[$1]; if(d<0)d=-d; if(d<=20) print}' "$O.len" "$O.tmp" > "$O"
rm -f "$O.in.bed" "$O.out.bed" "$O.out.bed.unmap" "$O.tmp" "$O.len"
