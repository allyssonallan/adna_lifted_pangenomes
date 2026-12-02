#!/usr/bin/env python
"""Fetch CrossRef records for the cited references (numbers/crossref_meta.json).
The file shipped in numbers/ is the copy fetched on 2 December 2026; CrossRef records can change, so re-running this
script may alter reference formatting. Needs network access to api.crossref.org."""
import requests, time, re
import json, pandas as pd
rd = lambda f: pd.read_csv(f, sep='\t')
rf = rd('tables/pipe/pipe_references.tsv').set_index('ref_key')
cite_keys = ['Mallick2024','Rohland2022','FellowsYates2021','Schubert2014','Gunther2019','Martiniano2020','Oliva2021','Koptekin2025','Church2011','Schneider2017GRCh38','Nurk2022','Aganezov2022','Rhie2023','Yang2023CN1','Chen2024levioSAM2','Mun2021levioSAM','Liang2025','Lindo2016','Lindo2017','Raghavan2015','CampeloDosSantos2022','MorenoMayar2018','Briggs2007','Rohland2015','Li2009bwa','Schubert2016','Danecek2021','Korneliussen2014','Jonsson2013','Neukamm2021','Wagner2022GIAB','Wagner2022CMRG','Dwarshuis2024','Clemente2014','Greenberg2009','Collins2010','Carroll2020CARE','AlpaslanRoodenberg2021','Tsosie2021','Fleskes2022','Hudson2020','Liao2023HPRC','Garrison2018vg','Skoglund2014','Zhao2014CrossMap','Peltzer2016','Neuenschwander2023','Kutschera2022','Vollger2022','Prufer2018snpAD','Wagner2020','Claw2018']
extra = {'Renaud2017gargammel':'10.1093/bioinformatics/btw670','Cleary2015vcfeval':'10.1101/023754','Landrum2018ClinVar':'10.1093/nar/gkx1153','Auton2015':'10.1038/nature15393','McLaren2016VEP':'10.1186/s13059-016-0974-4','Hughes2006CFHR':'10.1038/ng1890','Quinlan2010bedtools':'10.1093/bioinformatics/btq033','Huang2012ART':'10.1093/bioinformatics/btr708','Li2018minimap2':'10.1093/bioinformatics/bty191'}
dois = {k: rf.loc[k,'doi'] for k in cite_keys}; dois.update(extra)
meta = {}
for k, d in dois.items():
    if not isinstance(d, str) or d=='nan': print('NO DOI', k); continue
    for attempt in range(3):
        try:
            r = requests.get(f'https://api.crossref.org/works/{d}', timeout=30)
            if r.status_code==200: meta[k]=r.json()['message']; break
            else: print(k, d, r.status_code); break
        except Exception as e: time.sleep(2); err=e
    time.sleep(0.15)
print(len(meta), 'of', len(dois))
json.dump(meta, open('numbers/crossref_meta.json','w'))
for k in extra:
    m = meta.get(k); 
    if m: print(k, '|', (m.get('title') or [''])[0][:90], '|', (m.get('container-title') or m.get('institution',[{}])[0].get('name','') if not m.get('container-title') else m['container-title'][0]), '|', m.get('issued',{}).get('date-parts'), '| type', m.get('type'), '| updates', [u.get('type') for u in m.get('update-to',[])] if m.get('update-to') else '', [x for x in m.get('relation',{}).keys()])