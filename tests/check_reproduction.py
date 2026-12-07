#!/usr/bin/env python
# Compare the outputs of the paper level with the checksums of the submitted versions (tests/expected_checksums.tsv).
import hashlib, os, sys
exp = [l.rstrip('\n').split('\t') for l in open('tests/expected_checksums.tsv') if l.strip() and not l.startswith('#')]
bad = 0
for sha, path in exp:
    if not os.path.exists(path): print('MISSING  ', path); bad += 1; continue
    if hashlib.sha256(open(path, 'rb').read()).hexdigest() != sha: print('DIFFERENT', path); bad += 1
ok = len(exp) - bad
built = [f'fig/{f}.{e}' for f in ('Figure1', 'Figure2', 'Figure3', 'Figure4', 'SuppFig11_HLA_DQA1_nine_sites', 'SuppFig12_pipeline_survey',
                                         'SuppFig13_ancient_control', 'SuppFig14_lift_controls', 'SuppFig15_cn1_chain_validation',
                                         'SuppFig16_reference_bias', 'SuppFig17_paralogue_screen') for e in ('pdf', 'png')] + ['leviosam2_aDNA_results_workbook.xlsx', 'ms/Manuscript.md', 'ms/Supplementary_Information.md']
if '--data-only' not in sys.argv:
    for p in built:
        if not os.path.exists(p): print('NOT BUILT', p); bad += 1
print(f'{ok} of {len(exp)} checksummed files identical; {bad} problem(s)')
sys.exit(1 if bad else 0)
