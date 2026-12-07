#!/usr/bin/env python3
"""Step 3. Reference-private calls in a common coordinate system.

For every high-tier site (>=2 of 24 primary libraries) of each direct/native call set (GRCh37 = hs37d5 direct,
GRCh38 direct, CHM13 native, CN1 native), the position is projected onto each of the other three references through
the pairwise chain blocks of step 2 (all images kept). On each other reference O the site is:
  called_high    O has a high-tier site at the image with the same alternate allele (strand-aware), or with the
                 alleles swapped (O's reference carries the called allele and O calls the other one); indels: any
                 high-tier indel of O within +-10 bp of the image (lenient, so that representation differences do
                 not create private sites)
  called_single  same match, but the O site passes in 1 library only
  ref_allele     O's reference carries the called allele at the image (SNV: base, strand-aware; indel: the alternate
                 haplotype with 20-bp flanks occurs in O's sequence within +-60 bp of the image and the reference
                 haplotype does not)
  no_image       no chain image on O
  not_called     none of the above
Private = called_high on none of the other three references. Strict private = also no called_single.
Lift survival: the private site's position in the lift's target build (native if the site is on that build, else the
chain image) matched with the same rule against the high-tier sites of the lifted arm (CHM13->GRCh37, CHM13->GRCh38,
CN1->GRCh37, CN1->GRCh38). Output: work/private_sites.tsv.gz (alleles kept in work only)."""
import sys, os, io, subprocess
import pandas as pd, numpy as np, pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

CH = f'{WORK}/chains'
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
rc = lambda s: s.translate(COMP)[::-1]


def chain_bed(a, b):
    if (a, b) in CHAINSRC:
        return f'{CH}/{a}__{b}.by_source.bed'
    return f'{CH}/{b}__{a}.by_target.bed'


def lift(df, bed):
    tmp = f'{WORK}/tmp.q{os.getpid()}.bed'
    q = pd.DataFrame({'c': df.chrom.astype(str).values, 's': df.pos.values - 1, 'e': df.pos.values, 'i': df.index.values})
    q.sort_values(['c', 's']).to_csv(tmp, sep='\t', header=False, index=False)
    out = sh(f'bedtools intersect -a {tmp} -b {bed} -wa -wb')
    os.remove(tmp)
    if not out:
        return pd.DataFrame(columns=['idx', 'o_chrom', 'o_pos', 'sign', 'score'])
    h = pd.read_csv(io.StringIO(out), sep='\t', header=None, dtype={0: str, 7: str},
                    names=['c', 's', 'e', 'idx', 'bc', 'bs', 'be', 'o_chrom', 'anchor', 'sign', 'cid', 'score'])
    h['o_pos'] = h.anchor + h.sign * (h.s - h.bs) + 1
    return h[['idx', 'o_chrom', 'o_pos', 'sign', 'score']]


def load_sites(name):
    s = pd.read_csv(f'{WORK}/sites/{name}.sites.tsv.gz', sep='\t', dtype={'chrom': str, 'ref': str, 'alt': str})
    s['snv'] = (s.ref.str.len() == 1) & (s.alt.str.len() == 1)
    return s


class Matcher:
    """Index of one call set for allele matching at projected positions."""
    def __init__(self, s):
        sn = s[s.snv]
        self.snv = {(c, p): [] for c, p in zip(sn.chrom, sn.pos)}
        for c, p, r, a, t in zip(sn.chrom, sn.pos, sn.ref, sn.alt, sn.tier):
            self.snv[(c, p)].append((r, a, t))
        ind = s[~s.snv]
        self.ind = {}
        for c, g in ind.groupby('chrom'):
            o = np.argsort(g.pos.values)
            self.ind[c] = (g.pos.values[o], g.tier.values[o])

    def match(self, c, p, sign, ref, alt):
        """-> 'high', 'single' or None"""
        best = None
        if len(ref) == 1 and len(alt) == 1:
            a2, r2 = (alt, ref) if sign == 1 else (alt.translate(COMP), ref.translate(COMP))
            for orf, oalt, t in self.snv.get((c, p), []):
                if oalt == a2 or (orf == a2 and oalt == r2):
                    if t == 'high':
                        return 'high'
                    best = 'single'
            return best
        if c in self.ind:
            pos, tier = self.ind[c]
            i0, i1 = np.searchsorted(pos, p - 10), np.searchsorted(pos, p + 11)
            if i1 > i0:
                return 'high' if (tier[i0:i1] == 'high').any() else 'single'
        return None


FAS = {}
def fa(r):
    if r not in FAS:
        FAS[r] = pysam.FastaFile(FA[r])
    return FAS[r]


def ref_allele(R, O, c, p, ref, alt, oc, op, sign):
    """True if O's reference carries R's called allele at the image."""
    try:
        if len(ref) == 1 and len(alt) == 1:
            b = fa(O).fetch(oc, op - 1, op).upper()
            return (b if sign == 1 else b.translate(COMP)) == alt.upper()
        L = 20
        left = fa(R).fetch(c, p - 1 - L, p - 1).upper(); right = fa(R).fetch(c, p - 1 + len(ref), p - 1 + len(ref) + L).upper()
        ha, hr = left + alt.upper() + right, left + ref.upper() + right
        if sign == -1:
            ha, hr = rc(ha), rc(hr)
        w = fa(O).fetch(oc, max(0, op - 1 - 60 - len(ha)), op - 1 + 60 + len(ha)).upper()
        return (ha in w) and (hr not in w)
    except (ValueError, KeyError):
        return False


if __name__ == '__main__':
    S = {n: load_sites(n) for n in GT}
    M = {n: Matcher(S[n]) for n in GT}
    rows = []
    for R in REFS:
        hi = S[R][S[R].tier == 'high'].reset_index(drop=True)
        res = pd.DataFrame({'calling_reference': R, 'key': hi.key, 'chrom': hi.chrom, 'pos': hi.pos, 'ref': hi.ref,
                            'alt': hi.alt, 'npass': hi.npass, 'nhet': hi.nhet, 'snv': hi.snv})
        images, igroups = {}, {}
        for O in REFS:
            if O == R:
                continue
            h = lift(hi, chain_bed(R, O))
            images[O] = h
            igroups[O] = {i: g for i, g in h.groupby('idx')}
            st, img, nimg = [], [], []
            hg = {i: g for i, g in h.groupby('idx')}
            for i, r in hi.iterrows():
                g = hg.get(i)
                if g is None:
                    st.append('no_image'); img.append(''); nimg.append(0); continue
                g = g.sort_values('score', ascending=False)
                nimg.append(len(g))
                img.append(f'{g.o_chrom.iloc[0]}:{g.o_pos.iloc[0]}:{g.sign.iloc[0]}')
                m = [M[O].match(oc, op, sg, r.ref, r.alt) for oc, op, sg in zip(g.o_chrom, g.o_pos, g.sign)]
                if 'high' in m:
                    st.append('called_high'); continue
                if any(ref_allele(R, O, r.chrom, r.pos, r.ref, r.alt, oc, op, sg) for oc, op, sg in zip(g.o_chrom, g.o_pos, g.sign)):
                    st.append('ref_allele'); continue
                st.append('called_single' if 'single' in m else 'not_called')
            res[f'status_{O}'] = st; res[f'image_{O}'] = img; res[f'n_images_{O}'] = nimg
            print(R, O, pd.Series(st).value_counts().to_dict(), flush=True)
        oth = [O for O in REFS if O != R]
        stc = res[[f'status_{O}' for O in oth]]
        res['private'] = ~(stc == 'called_high').any(axis=1)
        res['private_strict'] = res.private & ~(stc == 'called_single').any(axis=1)
        res['ref_allele_any'] = (stc == 'ref_allele').any(axis=1)
        # lift survival
        for lf in LIFTS:
            B = LIFT_BUILD[lf]
            out = []
            for i, r in res.iterrows():
                if not r.private:
                    out.append(''); continue
                if R == B:
                    cands = [(r.chrom, r.pos, 1)]
                else:
                    g = igroups[B].get(i)
                    cands = [] if g is None else list(zip(g.o_chrom, g.o_pos, g.sign))
                if not cands:
                    out.append('no_image'); continue
                m = [M[lf].match(oc, op, sg, r.ref, r.alt) for oc, op, sg in cands]
                out.append('survives' if 'high' in m else ('single_library' if 'single' in m else 'lost'))
            res[f'lift_{lf}'] = out
        rows.append(res)
        print(R, 'high', len(res), 'private', int(res.private.sum()), 'strict', int(res.private_strict.sum()),
              'ref_allele_any', int((res.private & res.ref_allele_any).sum()), flush=True)
    P = pd.concat(rows, ignore_index=True)
    P.to_csv(f'{WORK}/all_high_sites_status.tsv.gz', sep='\t', index=False)
    P[P.private].to_csv(f'{WORK}/private_sites.tsv.gz', sep='\t', index=False)
