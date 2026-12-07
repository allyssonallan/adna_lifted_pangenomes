#!/usr/bin/env python3
"""Aggregate lift survival of reference-private paralogue artefacts from the site-level screen (counts only).
In:  revision_tracks/F/paralogue_screen.tsv   Out: analysis/revision/F/tables/paralogue_artefact_lift_survival.tsv"""
import pandas as pd
S = pd.read_csv('/home/test1/adna_clinical/revision_tracks/F/paralogue_screen.tsv', sep='\t', low_memory=False)
OUT = '/home/test1/adna_clinical/adna_lifted_pangenomes/analysis/revision/F/tables/paralogue_artefact_lift_survival.tsv'
rows = []
for ref, lifts in (('T2T-CHM13', ('lift_chm13_to_grch37', 'lift_chm13_to_grch38')), ('T2T-CN1', ('lift_cn1_to_grch37', 'lift_cn1_to_grch38'))):
    a = S[(S.calling_reference == ref) & (S.screen_verdict == 'paralogue_artefact')]
    for l in lifts:
        vc = a[l].value_counts()
        r = dict(calling_reference=ref, lift=l.replace('lift_', ''), n_artefacts=len(a))
        for k, v in vc.items(): r['n_' + str(k)] = int(v)
        imaged = len(a) - r.get('n_no_image', 0)
        r['n_imaged'] = imaged; r['pct_survives_of_imaged'] = round(100 * r.get('n_survives', 0) / imaged, 1)
        rows.append(r)
D = pd.DataFrame(rows).fillna(0)
for c in D.columns:
    if c.startswith('n_'): D[c] = D[c].astype(int)
D.to_csv(OUT, sep='\t', index=False); print(D.to_string(index=False))
