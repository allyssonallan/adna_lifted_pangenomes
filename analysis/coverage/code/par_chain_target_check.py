#!/usr/bin/env python
"""Light check (chain files only): how much of the target chrX PAR1 is reached by chain blocks from the T2T chrX, from the T2T chrY PAR1 (hard-masked in the project references), by both, or by neither.
Chain header: chain score sName sSize sStrand sStart sEnd dName dSize dStrand dStart dEnd id  (source = T2T, destination = GRC build)."""
import numpy as np, pandas as pd
R = __import__('os').path.join(__import__('os').environ.get('LEVIOSAM2_ADNA_ROOT', '.'), 'chains_full')
PAIRS = {'chm13_to_grch38': ('chm13v2-grch38', 'chrX', 10000, 2781479, 2458320), 'chm13_to_hs37d5': ('chm13v2-hs37d5', 'X', 60000, 2699520, 2458320),
         'cn1_to_hs37d5': ('cn1-hs37d5.selfbuilt', 'X', 60000, 2699520, 2404321), 'cn1_to_grch38': ('cn1-grch38.selfbuilt', 'chrX', 10000, 2781479, 2404321)}
rows = []
for pair, (cf, tx, t0, t1, ypar) in PAIRS.items():
    fromX = np.zeros(t1, bool); fromY = np.zeros(t1, bool); fromO = np.zeros(t1, bool); use = False
    for l in open(f'{R}/{cf}.chain'):
        p = l.split()
        if not p: continue
        if p[0] == 'chain':
            sn, ss, dn, dsize, dstr, ds, de = p[2], int(p[5]), p[7], int(p[8]), p[9], int(p[10]), int(p[11])
            use = dn == tx and p[4] == '+'
            if use:
                s = ss; d = ds
                # destination interval in forward coordinates must touch the PAR1
                lo, hi = (ds, de) if dstr == '+' else (dsize - de, dsize - ds)
                use = lo < t1
            continue
        if not use: continue
        n = int(p[0])
        a, b = (d, d + n) if dstr == '+' else (dsize - d - n, dsize - d)
        if a < t1:
            arr = fromX if sn == 'chrX' else (fromY if (sn == 'chrY' and s < ypar) else fromO)
            arr[max(a, 0):min(b, t1)] = True
        s += n + (int(p[1]) if len(p) == 3 else 0); d += n + (int(p[2]) if len(p) == 3 else 0)
    w = slice(t0, t1)
    X, Y, O = fromX[w], fromY[w], fromO[w]
    rows.append(dict(pair=pair, target_chrX_PAR1_bp=t1 - t0, from_T2T_chrX=int(X.sum()), from_T2T_chrY_PAR1=int(Y.sum()), from_both=int((X & Y).sum()), only_from_T2T_chrY_PAR1=int((Y & ~X).sum()),
                     only_from_T2T_chrX=int((X & ~Y).sum()), from_other_T2T_sequence_only=int((O & ~X & ~Y).sum()), from_none=int((~X & ~Y & ~O).sum())))
d = pd.DataFrame(rows); d.to_csv('out/cov_par_chain_target_side.tsv', sep='\t', index=False); print(d.to_string(index=False))
