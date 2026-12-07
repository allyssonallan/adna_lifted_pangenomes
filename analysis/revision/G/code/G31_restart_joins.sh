#!/usr/bin/env bash
# Restart: clip-divergence joins for the libraries without a complete output (CPU only; reads G/work/arr_old .npz).
G=/home/test1/adna_clinical/revision_tracks/G; P=/home/test1/.claude-science/conda/envs/leviosam/bin/python; cd $G
for s in $(ls work/arr_old | cut -d. -f1 | sort -u); do f=work/clipdiv_old/$s.tsv; [ -s $f ] && [ $(wc -l < $f) -eq 49 ] || echo $s; done | \
  xargs -P 10 -I{} sh -c "$P scripts/G22_join_clip.py work/arr_old {} work/clipdiv_old/{}.tsv.tmp && mv work/clipdiv_old/{}.tsv.tmp work/clipdiv_old/{}.tsv"
echo JOINS_DONE $(ls work/clipdiv_old/*.tsv | wc -l)
