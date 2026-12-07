#!/usr/bin/env python3
"""Score CN1-origin simulated reads after direct GRC mapping and CN1 -> GRC lifts against the true homologous GRC
position (definitions in E_truth_project.py). Correct = primary record on the true contig with POS within 10 bp of the
leftmost base of the projected true interval (T10 / levioSAM2 definition); MAPQ >= 25 = confident.
Usage: E_score.py <profile_label> <truth.tsv.gz> <workdir with truth_*.npz and arm_*.npz> <out_prefix>"""
import sys, os, glob, numpy as np, pandas as pd
LAB, TR, W, OUT = sys.argv[1:5]
E = "/home/test1/adna_clinical/revision_tracks/E"; PK = f"{E}/sim/pack_ro"; C = "/home/test1/adna_clinical/leviosam2_experiments/chains_full"
t = pd.read_csv(TR, sep="\t", usecols=["read", "set", "contig", "start0", "end", "length"])
N = len(t)
def loadbed(p):
    d = {}
    for l in open(p):
        x = l.split("\t")
        if len(x) < 3 or l[0] == "#": continue
        d.setdefault(x[0], []).append((int(x[1]), int(x[2])))
    out = {}
    for c, v in d.items():
        v.sort(); s = []; e = []
        for a, b in v:
            if s and a <= e[-1]: e[-1] = max(e[-1], b)
            else: s.append(a); e.append(b)
        out[c] = (np.array(s), np.array(e))
    return out
def overlap(B, ctgnames, ci, a, b):
    r = np.zeros(len(ci), bool)
    for k in np.unique(ci[ci >= 0]):
        c = ctgnames[k]
        if c not in B: continue
        m = ci == k; s, e = B[c]
        i = np.searchsorted(s, b[m], "left") - 1
        ok = i >= 0; rr = np.zeros(m.sum(), bool); rr[ok] = e[i[ok]] > a[m][ok]; r[m] = rr
    return r
# CN1-side strata
cn1names = list(pd.unique(t.contig)); cmap = {c: i for i, c in enumerate(cn1names)}
cci = t.contig.map(cmap).to_numpy(); ca = t.start0.to_numpy(); cb = t.end.to_numpy()
cn1strata = {"cn1_cds": f"{PK}/cn1/strata/cds.bed", "cn1_MHC": f"{PK}/cn1/strata/MHC.bed",
             "cn1_absent_from_hs37d5(commit_source)": f"{C}/cn1-hs37d5.selfbuilt.commit_source.bed",
             "cn1_absent_from_grch38(commit_source)": f"{C}/cn1-grch38.selfbuilt.commit_source.bed",
             "cn1_absent_from_grch38_official(commit_source)": f"{C}/cn1-grch38.official.commit_source.bed"}
CS = {k: overlap(loadbed(v), cn1names, cci, ca, cb) for k, v in cn1strata.items()}
CS["set_genomewide"] = (t.set == "gw").to_numpy(); CS["set_capture_like"] = (t.set == "exome").to_numpy()
L = t.length.to_numpy(); 
for lo, hi in ((30, 40), (40, 50), (50, 60), (60, 80), (80, 100), (100, 1000)):
    CS[f"readlen_{lo}_{hi-1 if hi < 1000 else 'plus'}"] = (L >= lo) & (L < hi)
rows = []; pair = []
def arm_load(p):
    z = np.load(p, allow_pickle=True); return z["ctg"], z["pos"], z["mq"], list(z["names"])
# native CN1 vs CN1 truth
nat = f"{W}/arm_cn1.npz"
if os.path.exists(nat):
    ac, ap, am, an = arm_load(nat)
    tn = np.array([an.index(c) if c in an else -2 for c in cn1names])[cci]
    conf = am >= 25; cor = (ac == tn) & (np.abs(ap - ca) <= 10)
    for sname, sm in [("all", np.ones(N, bool))] + list(CS.items()):
        rows.append(dict(profile=LAB, coord="cn1", truth_def="source", arm="native_cn1", stratum=sname, n_reads=int(sm.sum()), n_truth=int(sm.sum()),
                         conf=int((sm & conf).sum()), conf_correct=int((sm & conf & cor).sum()), conf_incorrect=int((sm & conf & ~cor).sum()), conf_no_truth=0))
for coord in ("hs37d5", "grch38"):
    defs = {d: np.load(f"{W}/truth_{coord}_{d}.npz", allow_pickle=True) for d in ("ind", "self", "official") if os.path.exists(f"{W}/truth_{coord}_{d}.npz")}
    arms = {os.path.basename(p)[4:-4]: arm_load(p) for p in sorted(glob.glob(f"{W}/arm_*{coord}.npz"))}
    # reference truth for stratum assignment: ind if defined, else self
    ti, ts = defs["ind"], defs["self"]
    tin = list(ti["names"]); tsn = list(ts["names"])
    allnames = sorted(set(tin) | set(tsn)); g = {c: i for i, c in enumerate(allnames)}
    def recode(z, nm): 
        c = z["ctg"].copy(); m = c >= 0; c[m] = np.array([g[nm[k]] for k in c[m]]); return c
    ci_i = recode(ti, tin); ci_s = recode(ts, tsn)
    use_i = ci_i >= 0
    rc_ = np.where(use_i, ci_i, ci_s); ra = np.where(use_i, ti["start0"], ts["start0"]); rb = np.where(use_i, ti["end"], ts["end"])
    TS = {}
    for p in sorted(glob.glob(f"{PK}/{coord}/strata/*.bed")):
        TS[os.path.basename(p)[:-4]] = overlap(loadbed(p), allnames, rc_, ra, rb)
    TS["in_current_defer_bed(CHM13-derived)"] = overlap(loadbed(f"{C}/cn1-{coord}.selfbuilt.defer_target.bed"), allnames, rc_, ra, rb)
    for p in sorted(glob.glob(f"{E}/defer/cn1-{coord}.*.cn1_defer_target.bed")):
        TS["in_" + os.path.basename(p).replace(".bed", "")] = overlap(loadbed(p), allnames, rc_, ra, rb)
    agree = (ci_i >= 0) & (ci_i == ci_s) & (np.abs(ti["start0"] - ts["start0"]) <= 10)
    TC = {"truth_ind_defined": ci_i >= 0, "truth_self_defined": ci_s >= 0, "truth_ind_and_self_agree": agree,
          "truth_ind_and_self_disagree": (ci_i >= 0) & (ci_s >= 0) & ~agree, "truth_ind_only": (ci_i >= 0) & (ci_s < 0),
          "truth_self_only": (ci_i < 0) & (ci_s >= 0), "no_truth(no_homologue)": (ci_i < 0) & (ci_s < 0)}
    if "official" in defs:
        to = defs["official"]; ci_o = recode(to, list(to["names"]))
        TC["truth_official_defined"] = ci_o >= 0
        TC["truth_self_and_official_disagree"] = (ci_s >= 0) & (ci_o >= 0) & ~((ci_s == ci_o) & (np.abs(ts["start0"] - to["start0"]) <= 10))
    strata = [("all", np.ones(N, bool))] + list(TS.items()) + list(TC.items()) + list(CS.items())
    for d, z in defs.items():
        zc = recode(z, list(z["names"])); z0 = z["start0"]; defined = zc >= 0
        res = {}
        for arm, (ac, ap, am, an) in arms.items():
            amap = np.array([g.get(x, -9) for x in an]); acg = np.where(ac >= 0, amap[np.maximum(ac, 0)], -1)
            conf = am >= 25; cor = defined & (acg == zc) & (np.abs(ap - z0) <= 10)
            res[arm] = (conf, cor)
            for sname, sm in strata:
                rows.append(dict(profile=LAB, coord=coord, truth_def=d, arm=arm, stratum=sname, n_reads=int(sm.sum()), n_truth=int((sm & defined).sum()),
                    conf=int((sm & conf).sum()), conf_correct=int((sm & conf & cor).sum()), conf_incorrect=int((sm & conf & defined & ~cor).sum()),
                    conf_no_truth=int((sm & conf & ~defined).sum())))
        dname = f"direct_{coord}"
        if dname not in res: continue
        dc, dk = res[dname]
        for arm in res:
            if arm == dname: continue
            lc, lk = res[arm]; gain = lc & ~dc; lost = dc & ~lc
            for sname, sm in strata:
                pair.append(dict(profile=LAB, coord=coord, truth_def=d, arm=arm, stratum=sname, n_reads=int(sm.sum()),
                    correct_direct=int((sm & dc & dk).sum()), correct_lifted=int((sm & lc & lk).sum()),
                    incorrect_direct=int((sm & dc & defined & ~dk).sum()), incorrect_lifted=int((sm & lc & defined & ~lk).sum()),
                    notruth_conf_direct=int((sm & dc & ~defined).sum()), notruth_conf_lifted=int((sm & lc & ~defined).sum()),
                    gained_conf=int((sm & gain).sum()), gained_correct=int((sm & gain & lk).sum()), gained_incorrect=int((sm & gain & defined & ~lk).sum()),
                    gained_no_truth=int((sm & gain & ~defined).sum()), lost_conf=int((sm & lost).sum()), lost_correct=int((sm & lost & dk).sum())))
R = pd.DataFrame(rows)
R["error_rate_pct"] = (100 * R.conf_incorrect / (R.conf_correct + R.conf_incorrect)).round(4)
R["sensitivity_pct"] = (100 * R.conf_correct / R.n_truth.where(R.n_truth > 0)).round(4)
R.to_csv(OUT + ".by_stratum.tsv", sep="\t", index=False)
P = pd.DataFrame(pair)
if len(P):
    P["d_correct"] = P.correct_lifted - P.correct_direct; P["d_incorrect"] = P.incorrect_lifted - P.incorrect_direct
    P["gained_pct_incorrect"] = (100 * P.gained_incorrect / (P.gained_correct + P.gained_incorrect)).round(2)
    P.to_csv(OUT + ".paired.tsv", sep="\t", index=False)
print("done", LAB, len(R), len(P))
