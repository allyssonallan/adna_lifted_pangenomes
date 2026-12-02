#!/usr/bin/env python
"""Part 2 fix F2: PAR-aware chain. Adds chain blocks for the stretches of the T2T chrX PAR1 that the lift-over chain leaves without a
target (they are in the commit-source = source-unliftable BED), taken from a minimap2 asm5 alignment of the T2T chrX PAR1 to the
target chrX PAR1 (forward-strand alignments with MAPQ >= 20; only source bases not already inside a chain block are added, so the
source stays single-valued). Writes scratch/fix/<pair>.patched.chain, .patched.commit_source.bed, and a summary TSV.
Usage: par_fix_chain.py <src> <tgt>"""
import sys, os, re, subprocess, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
src, tgt = sys.argv[1:3]
CHN = {('chm13', 'grch38'): 'chm13v2-grch38', ('chm13', 'hs37d5'): 'chm13v2-hs37d5', ('cn1', 'hs37d5'): 'cn1-hs37d5.selfbuilt', ('cn1', 'grch38'): 'cn1-grch38.selfbuilt'}[(src, tgt)]
SPAR = {'chm13': 2394410, 'cn1': 2641278}[src]; TPAR = {'hs37d5': 2699520, 'grch38': 2781479}[tgt]
F = f'{W}/scratch/fix'; pair = f'{src}_to_{tgt}'
# ---- source chrX PAR1 bases already inside chain blocks
cov = np.zeros(SPAR, dtype=bool); maxid = 0; tsize = None
with open(f'{R}/chains_full/{CHN}.chain') as f:
    for l in f:
        p = l.split()
        if not p: continue
        if p[0] == 'chain':
            sc = p[2]; s = int(p[5]); maxid = max(maxid, int(p[12])); ssize = int(p[3]) if sc == 'chrX' else None
            if sc == 'chrX': xsize = int(p[3])
            if p[7] == XN[tgt]: tsize = int(p[8])
        else:
            n = int(p[0])
            if sc == 'chrX' and s < SPAR: cov[s:min(SPAR, s + n)] = True
            s += n + (int(p[1]) if len(p) == 3 else 0)
before = int(cov.sum())
# ---- minimap2 alignment blocks (source = query, target = reference), forward strand
chains = []; added = np.zeros(SPAR, dtype=bool)
paf = [l.rstrip('\n').split('\t') for l in open(f'{F}/{pair}.xpar1.paf')]
paf = sorted([x for x in paf if x[4] == '+' and int(x[11]) >= 20], key=lambda x: -(int(x[3]) - int(x[2])))
for x in paf:
    q = int(x[2]); t = int(x[7]); cg = [y for y in x[12:] if y.startswith('cg:Z:')][0][5:]; blocks = []
    for n, op in re.findall(r'(\d+)([=XMID])', cg):
        n = int(n)
        if op in '=XM':
            if blocks and blocks[-1][0] + blocks[-1][2] == q and blocks[-1][1] + blocks[-1][2] == t: blocks[-1][2] += n
            else: blocks.append([q, t, n])
            q += n; t += n
        elif op == 'I': q += n
        else: t += n
    sub = []
    for q0, t0, n in blocks:                      # keep only source bases not yet in any chain block
        free = ~(cov[q0:q0 + n] | added[q0:q0 + n]); idx = np.flatnonzero(np.diff(np.r_[0, free.astype(np.int8), 0]))
        for a, b in zip(idx[::2], idx[1::2]):
            if b - a >= 20: sub.append((q0 + a, t0 + a, b - a))
    if not sub: continue
    for a, b_, n in sub: added[a:a + n] = True
    chains.append(sub)
maxid += 1; lines = []; nb = 0
for sub in chains:
    score = sum(n for _, _, n in sub)
    lines.append(f"chain {score} chrX {xsize} + {sub[0][0]} {sub[-1][0] + sub[-1][2]} {XN[tgt]} {tsize} + {sub[0][1]} {sub[-1][1] + sub[-1][2]} {maxid}"); maxid += 1
    for i, (a, b_, n) in enumerate(sub):
        if i + 1 < len(sub): lines.append(f"{n}\t{sub[i + 1][0] - a - n}\t{sub[i + 1][1] - b_ - n}")
        else: lines.append(str(n))
        nb += 1
    lines.append('')
orig = open(f'{R}/chains_full/{CHN}.chain').read()
open(f'{F}/{pair}.patched.chain', 'w').write(orig.rstrip('\n') + '\n\n' + '\n'.join(lines) + '\n')
idx = np.flatnonzero(np.diff(np.r_[0, added.astype(np.int8), 0]))
open(f'{F}/{pair}.patch_source.bed', 'w').write(''.join(f'chrX\t{a}\t{b}\n' for a, b in zip(idx[::2], idx[1::2])))
subprocess.run(f"bedtools subtract -a {R}/chains_full/{CHN}.commit_source.bed -b {F}/{pair}.patch_source.bed > {F}/{pair}.patched.commit_source.bed", shell=True, check=True)
pd.DataFrame([dict(pair=pair, chain=CHN, source_chrX_PAR1_bp=SPAR, bp_in_chain_blocks_before=before, bp_added_by_patch=int(added.sum()), bp_in_chain_blocks_after=before + int(added.sum()),
                   n_chains_added=len(chains), n_blocks_added=nb, minimap2_alignments_used=len(paf))]).to_csv(f'{F}/{pair}.patch_summary.tsv', sep='\t', index=False)
print(pair, 'source PAR1 bp in chain before', before, 'added', int(added.sum()), 'chains', len(chains), 'blocks', nb)
