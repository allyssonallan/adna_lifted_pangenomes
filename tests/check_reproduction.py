#!/usr/bin/env python
# Compare the outputs of the results level with the stored checksums: data files (tests/expected_checksums.tsv) and,
# unless --data-only is given, the PNG figures (tests/expected_figure_checksums.tsv).
import hashlib, os, sys


def load(path):
    return [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]


def compare(entries):
    bad = 0
    for sha, path in entries:
        if not os.path.exists(path): print('MISSING  ', path); bad += 1; continue
        if hashlib.sha256(open(path, 'rb').read()).hexdigest() != sha: print('DIFFERENT', path); bad += 1
    return bad


exp = load('tests/expected_checksums.tsv')
bad = compare(exp)
print(f'{len(exp) - bad} of {len(exp)} checksummed data files identical')
if '--data-only' not in sys.argv:
    figs = load('tests/expected_figure_checksums.tsv')
    fbad = compare(figs)
    print(f'{len(figs) - fbad} of {len(figs)} PNG figures identical'
          + (' (a missing Liberation Sans font changes every figure; see R/theme_adna.R)' if fbad else ''))
    bad += fbad
    for p in ['leviosam2_aDNA_results_workbook.xlsx']:
        if not os.path.exists(p): print('NOT BUILT', p); bad += 1
print(f'{bad} problem(s)')
sys.exit(1 if bad else 0)
