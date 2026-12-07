#!/usr/bin/env python
"""Fetch CrossRef records for the cited references (numbers/crossref_meta.json).
The file shipped in numbers/ is the copy fetched on 2 December 2026; CrossRef records can change, so re-running this
script may alter reference formatting. Needs network access to api.crossref.org."""
import requests, time, re
import json, pandas as pd
rd = lambda f: pd.read_csv(f, sep='\t')
rf = rd('analysis/pipeline_survey/pipe_references.tsv').set_index('ref_key')
cite_keys = ['Mallick2024','Rohland2022','FellowsYates2021','Schubert2014','Gunther2019','Martiniano2020','Oliva2021','Koptekin2025','Church2011','Schneider2017GRCh38','Nurk2022','Aganezov2022','Rhie2023','Yang2023CN1','Chen2024levioSAM2','Mun2021levioSAM','Liang2025','Lindo2016','Lindo2017','Raghavan2015','CampeloDosSantos2022','MorenoMayar2018','Briggs2007','Rohland2015','Li2009bwa','Schubert2016','Danecek2021','Korneliussen2014','Jonsson2013','Neukamm2021','Wagner2022GIAB','Wagner2022CMRG','Dwarshuis2024','Carroll2020CARE','AlpaslanRoodenberg2021','Tsosie2021','Fleskes2022','Hudson2020','Liao2023HPRC','Garrison2018vg','Skoglund2014','Zhao2014CrossMap','Peltzer2016','Neuenschwander2023','Kutschera2022','Vollger2022','Prufer2018snpAD','Wagner2020','Claw2018']
extra = {'Renaud2017gargammel':'10.1093/bioinformatics/btw670','Cleary2015vcfeval':'10.1101/023754','Auton2015':'10.1038/nature15393','McLaren2016VEP':'10.1186/s13059-016-0974-4','Hughes2006CFHR':'10.1038/ng1890','Quinlan2010bedtools':'10.1093/bioinformatics/btq033','Huang2012ART':'10.1093/bioinformatics/btr708','Li2018minimap2':'10.1093/bioinformatics/bty191',
         # referee revision, track B (ancient control and T2T-YAO); fetched 7 December 2026
         'He2023YAO':'10.1016/j.gpb.2023.08.001','Rasmussen2014':'10.1038/nature13025','Cassidy2016':'10.1073/pnas.1518445113','Martiniano2017':'10.1371/journal.pgen.1006852','Brunel2020':'10.1073/pnas.1918034117','GallegoLlorente2015':'10.1126/science.aad2879','Drosou2018':'10.1016/j.jasrep.2017.12.025','Cooke2021':'10.1126/sciadv.abh2419','Gelabert2022':'10.1016/j.cub.2022.06.004','Lee2025':'10.1038/s41467-025-63789-1',
         'Pockrandt2020GenMap':'10.1093/bioinformatics/btaa222',
         # reference-bias literature (Cerca et al. 2026 perspective); fetched 7 December 2026 and merged into the existing file
         'Cerca2026':'10.1093/molbev/msag282','Dolenz2024':'10.1093/bioinformatics/btae436','Gunther2025':'10.1093/g3journal/jkaf172',
         'Chen2021refflow':'10.1186/s13059-020-02229-3','Lin2024biastools':'10.1186/s13059-024-03240-8','Prasad2022':'10.1111/1755-0998.13457'}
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