#!/usr/bin/env python3
"""MHC follow-up, step 13: tables for the no-defer re-lift experiment.
 mhc_nodefer_region_gene.tsv   library x arm x unit (regions and requested-gene CDS): reads, breadth, depth, mismatch counts and rates
 mhc_nodefer_lift_status.tsv   library x target x config: what levioSAM2 did with the confident CHM13 MHC reads (committed-lifted,
                               committed-unliftable, deferred for hdist, deferred unlifted) and what direct GRC does with the unlifted
 mhc_nodefer_read_moves.tsv    pooled: confident deduplicated MHC reads of each no-defer arm vs direct GRC (gained / retained / lost),
                               by fate in the other arm, provenance of the record and gene, with mismatch sums and rates
 mhc_nodefer_paired_stats.tsv  per-library paired statistics (same definitions as mhc_05)
 mhc_nodefer_dqa1_table4.tsv   pooled (23 Lindo libraries) ancestral/derived read counts at the nine Table 4 SNPs; aggregate only
Usage: mhc_13_nodefer_tables.py <stage1_dir> <scan_dir> <tables_dir> <workers>"""
import collections, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam
from scipy.stats import wilcoxon
s1, sc, T, nw = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
REQ = "HLA-A HLA-B HLA-C HLA-E HLA-F HLA-G HLA-DRA HLA-DRB1 HLA-DRB3 HLA-DRB4 HLA-DRB5 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB HLA-DOA HLA-DOB MICA MICB TAP1 TAP2 C4A C4B CYP21A2 TNXB C2 CFB TNF LTA".split()
SIX = ["HLA-DQA1", "HLA-DQB1", "HLA-C", "HLA-A", "HLA-B", "HLA-DRB1"]
CFG = ["nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict"]
TG = ("hs37d5", "grch38")
libs = [l.strip() for l in open("nodefer/libs.txt")] if len(sys.argv) < 6 else sys.argv[5:]
SENS = {"Brazil2", "Brazil12"}
def lset(l): return "sensitivity_10pct_subsample" if l in SENS else "primary"
ARMS = {}                                           # arm -> (target_build, arm_label)
for t in TG:
    ARMS[t] = (t, "direct"); ARMS[f"chm13_to_{t}"] = (t, "standard_lift")
    for c in CFG: ARMS[f"chm13_to_{t}_{c}"] = (t, c)
ARMS["chm13"] = ("chm13", "native_chm13")

# ---------------------------------------------------------------- 1 region / gene long table
rows = []
for l in libs:
    for a, (b, lab) in ARMS.items():
        r = pd.read_csv(f"{s1}/{l}/{a}.region.tsv", sep="\t"); r["unit_type"] = "region"; r = r.rename(columns={"region": "unit", "region_bp": "unit_bp"})
        g = pd.read_csv(f"{s1}/{l}/{a}.gene.tsv", sep="\t"); g = g[(g.feature == "cds") & g.gene.isin(REQ)].copy(); g["unit_type"] = "gene_cds"
        g = g.rename(columns={"gene": "unit", "region_bp": "unit_bp"})
        x = pd.concat([r, g[r.columns]], ignore_index=True); x["arm_label"] = lab; x["coordinate_build"] = b; x["library_set"] = lset(l)
        rows.append(x)
rg = pd.concat(rows, ignore_index=True)
rg["frac_reads_mapq_lt25_raw"] = rg.reads_mapq_lt25_raw / rg.reads_mapped_raw.where(rg.reads_mapped_raw > 0)
rg["mm_other_per_aligned_base"] = rg.mm_other / rg.aligned_bases.where(rg.aligned_bases > 0)
rg["mm_deam_per_aligned_base"] = rg.mm_deam / rg.aligned_bases.where(rg.aligned_bases > 0)
rg["indel_events_per_aligned_base"] = rg.indel_events / rg.aligned_bases.where(rg.aligned_bases > 0)
cols = ["library", "library_set", "arm", "arm_label", "coordinate_build", "unit_type", "unit", "unit_bp", "reads_mapped_raw", "reads_mapq_lt25_raw", "frac_reads_mapq_lt25_raw",
        "reads_conf_raw", "reads_conf_dedup", "bases_ge1x", "bases_ge3x", "mean_depth", "aligned_bases", "mm_other", "mm_deam", "indel_events",
        "mm_other_per_aligned_base", "mm_deam_per_aligned_base", "indel_events_per_aligned_base"]
rg[cols].to_csv(f"{T}/mhc_nodefer_region_gene.tsv", sep="\t", index=False, float_format="%.6g")
# control: the hybrid reconstruction WITH the defer BED must equal the standard lifted arm
ctl = []
for l in libs:
    for t in TG:
        a = pd.read_csv(f"{s1}/{l}/chm13_to_{t}.region.tsv", sep="\t").set_index("region"); c = pd.read_csv(f"{s1}/{l}/chm13_to_{t}_ctrl_defer_hd5.region.tsv", sep="\t").set_index("region")
        for u in ("MHC", "MHC_CDS"):
            ctl.append(dict(library=l, target=t, region=u, standard_reads_conf_raw=a.loc[u, "reads_conf_raw"], control_reads_conf_raw=c.loc[u, "reads_conf_raw"],
                            standard_reads_conf_dedup=a.loc[u, "reads_conf_dedup"], control_reads_conf_dedup=c.loc[u, "reads_conf_dedup"],
                            standard_bases_ge1x=a.loc[u, "bases_ge1x"], control_bases_ge1x=c.loc[u, "bases_ge1x"], standard_mm_other=a.loc[u, "mm_other"], control_mm_other=c.loc[u, "mm_other"]))
ctl = pd.DataFrame(ctl); ctl.to_csv(f"{T}/mhc_nodefer_control_check.tsv", sep="\t", index=False)
print("control == standard (rows identical on all compared columns):", int(((ctl.standard_reads_conf_raw == ctl.control_reads_conf_raw) & (ctl.standard_reads_conf_dedup == ctl.control_reads_conf_dedup) &
      (ctl.standard_bases_ge1x == ctl.control_bases_ge1x) & (ctl.standard_mm_other == ctl.control_mm_other)).sum()), "of", len(ctl))

# ---------------------------------------------------------------- 2/3 per-library read-level work
PRIMCHR = {str(i) for i in range(1, 23)} | {"X", "Y"}; PRIMCHR |= {"chr" + c for c in PRIMCHR}
def per_lib(l):
    chm = pd.read_parquet(f"{s1}/{l}/chm13.reads.parquet", columns=["name", "mapq", "in_mhc", "kept", "gene", "feature"])
    cconf = chm[(chm.mapq >= 25) & chm.in_mhc].drop_duplicates("name").set_index("name")
    chm_gene = chm.drop_duplicates("name").set_index("name"); chm_gene = pd.Series(np.where(chm_gene.feature.astype(str) == "intergenic", "intergenic", chm_gene.gene.astype(str)), index=chm_gene.index)
    out_status, out_moves, out_cw = [], [], []
    for t in TG:
        D = pd.read_parquet(f"{s1}/{l}/{t}.reads.parquet", columns=["name", "start", "mapq", "in_mhc", "kept", "gene", "feature", "aligned", "mm_other", "mm_deam", "indel_ev"])
        Dix = D.drop_duplicates("name").set_index("name")
        f = f"{sc}/{l}/{t}.scan.tsv"
        scan = pd.read_csv(f, sep="\t", header=None, names=["name", "flag", "chrom", "pos", "mapq", "cigar"], dtype={"chrom": str}, quoting=3).drop_duplicates("name").set_index("name") if os.path.getsize(f) else pd.DataFrame(columns=["flag", "chrom", "pos", "mapq", "cigar"])
        def direct_fate(names, starts):
            d = Dix.reindex(names); s = scan.reindex(names)
            inwin = d.mapq.notna().values; conf = (d.mapq.values >= 25) & inwin; inm = d.in_mhc.fillna(False).values.astype(bool)
            same = conf & inm & (np.abs(d.start.values - starts) <= 10)
            sc_un = (~inwin) & s.flag.notna().values & ((s.flag.fillna(0).values.astype(int) & 4) > 0)
            sc_low = (~inwin) & s.flag.notna().values & ~sc_un & (s.mapq.fillna(0).values < 25)
            sc_conf = (~inwin) & s.flag.notna().values & ~sc_un & ~sc_low
            return np.select([same, conf & inm, conf & ~inm, inwin & ~conf, sc_un, sc_low, sc_conf],
                             ["retained_same_locus", "direct_confident_other_MHC_locus", "direct_confident_outside_MHC", "direct_MAPQlt25", "direct_unmapped", "direct_MAPQlt25", "direct_confident_outside_MHC"],
                             "not_in_direct_window_not_scanned"), d.gene.astype(str).values
        for cfg in ("nodefer_hd5", "nodefer_hd15"):
            st = pd.read_csv(f"nodefer/build/{l}/{t}.{cfg}.status.tsv", sep="\t", header=None, names=["name", "status", "chrom", "pos", "mapq", "nm"], dtype={"chrom": str}, quoting=3).drop_duplicates("name").set_index("name")
            # ---- status of confident CHM13 MHC reads
            x = cconf.join(st[["status", "nm"]], how="left"); fate, _ = direct_fate(x.index.values, np.full(len(x), -10**9))
            x["direct"] = np.where(fate == "direct_confident_other_MHC_locus", "direct_confident_in_MHC", fate)
            for (s_, dd), n in x.groupby(["status", "direct"]).size().items():
                out_status.append(dict(library=l, target=t, config=cfg, status_of_confident_CHM13_MHC_read=s_, direct_GRC_placement=dd, n_reads=int(n), n_reads_dedup_in_CHM13=int(x[(x.status == s_) & (x.direct == dd)].kept.sum())))
            for strict in ("", "_strict"):
                arm = f"chm13_to_{t}_{cfg}{strict}"
                X = pd.read_parquet(f"{s1}/{l}/{arm}.reads.parquet", columns=["name", "start", "mapq", "in_mhc", "kept", "gene", "feature", "aligned", "mm_other", "mm_deam", "indel_ev"])
                # gains / retained: confident dedup MHC reads of the no-defer arm, fate in direct
                src = X[X.kept & X.in_mhc]; fate, dgene = direct_fate(src.name.values, src.start.values)
                prov = pd.Series(st.status.reindex(src.name.values).fillna("not_in_CHM13_window(standard-lift record)").to_numpy(dtype=object)).astype(str)
                prov = prov.where(~prov.str.startswith("deferred"), "direct_record(" + prov + ")").to_numpy(dtype=object)
                g = np.where(src.gene.astype(str).isin(REQ), src.gene.astype(str), np.where(src.feature.astype(str) == "intergenic", "intergenic", "other_gene"))
                og = np.where(fate == "direct_confident_other_MHC_locus", dgene, "")
                tt = pd.DataFrame({"gene": g, "on_cds": (src.feature.astype(str) == "cds").values, "fate": fate, "provenance": prov, "other_gene": og, "n_reads": 1,
                                   "n_reads_ge3_other_mm": (src.mm_other.values >= 3).astype(int), "aligned_bases": src.aligned.values.astype(np.int64),
                                   "mm_other": src.mm_other.values.astype(np.int64), "mm_deam": src.mm_deam.values.astype(np.int64), "indel_events": src.indel_ev.values.astype(np.int64)})
                tt = tt.groupby(["gene", "on_cds", "fate", "provenance", "other_gene"]).sum().reset_index()
                tt.insert(0, "library", l); tt.insert(1, "arm", arm); tt.insert(2, "baseline", t); tt.insert(3, "source", "nodefer_arm"); out_moves.append(tt)
                if strict == "":      # gene on CHM13 (where the read was mapped) vs gene on the target after the lift, for committed-lifted records
                    lifted = (prov == "committed_lifted")
                    cg = chm_gene.reindex(src.name.values[lifted]).fillna("not_in_CHM13_window").values
                    tg = np.where(src.feature.astype(str).values[lifted] == "intergenic", "intergenic", src.gene.astype(str).values[lifted])
                    cw = pd.DataFrame({"chm13_gene": cg, "target_gene": tg, "n_reads": 1, "aligned_bases": src.aligned.values[lifted].astype(np.int64), "mm_other": src.mm_other.values[lifted].astype(np.int64)})
                    cw = cw.groupby(["chm13_gene", "target_gene"]).sum().reset_index(); cw.insert(0, "library", l); cw.insert(1, "arm", arm); out_cw.append(cw)
                # losses: confident dedup MHC reads of direct, fate in the no-defer arm
                srd = D[D.kept & D.in_mhc]; Xix = X.drop_duplicates("name").set_index("name").reindex(srd.name.values)
                inwin = Xix.mapq.notna().values; conf = (Xix.mapq.values >= 25) & inwin; inm = Xix.in_mhc.fillna(False).values.astype(bool)
                same = conf & inm & (np.abs(Xix.start.values - srd.start.values) <= 10)
                stt = ("absent_from_arm_window:" + pd.Series(st.status.reindex(srd.name.values).fillna("not_in_CHM13_window").to_numpy(dtype=object)).astype(str)).to_numpy(dtype=object)
                fate2 = np.select([same, conf & inm, conf & ~inm, inwin & ~conf], ["retained_same_locus", "arm_confident_other_MHC_locus", "arm_confident_outside_MHC", "arm_MAPQlt25"], "absent_from_arm_window:").astype(object)
                fate2 = np.where(fate2 == "absent_from_arm_window:", stt, fate2)
                g = np.where(srd.gene.astype(str).isin(REQ), srd.gene.astype(str), np.where(srd.feature.astype(str) == "intergenic", "intergenic", "other_gene"))
                tt = pd.DataFrame({"gene": g, "on_cds": (srd.feature.astype(str) == "cds").values, "fate": fate2, "provenance": "direct_GRC_record", "other_gene": np.where(fate2 == "arm_confident_other_MHC_locus", Xix.gene.astype(str).values, ""),
                                   "n_reads": 1, "n_reads_ge3_other_mm": (srd.mm_other.values >= 3).astype(int), "aligned_bases": srd.aligned.values.astype(np.int64),
                                   "mm_other": srd.mm_other.values.astype(np.int64), "mm_deam": srd.mm_deam.values.astype(np.int64), "indel_events": srd.indel_ev.values.astype(np.int64)})
                tt = tt.groupby(["gene", "on_cds", "fate", "provenance", "other_gene"]).sum().reset_index()
                tt.insert(0, "library", l); tt.insert(1, "arm", arm); tt.insert(2, "baseline", t); tt.insert(3, "source", "direct_arm"); out_moves.append(tt)
    return pd.DataFrame(out_status), pd.concat(out_moves, ignore_index=True), pd.concat(out_cw, ignore_index=True)
if nw == 1: res = [per_lib(l) for l in libs]
else:
    with Pool(nw) as p: res = p.map(per_lib, libs, chunksize=1)
cw = pd.concat([r[2] for r in res], ignore_index=True); cw.insert(1, "library_set", cw.library.map(lset))
cw = cw.groupby(["arm", "library_set", "chm13_gene", "target_gene"]).agg(n_reads=("n_reads", "sum"), n_libraries=("library", "nunique"), aligned_bases=("aligned_bases", "sum"), mm_other=("mm_other", "sum")).reset_index()
cw["same_gene_name"] = cw.chm13_gene == cw.target_gene; cw["mm_other_per_aligned_base"] = cw.mm_other / cw.aligned_bases.where(cw.aligned_bases > 0)
cw.to_csv(f"{T}/mhc_nodefer_gene_crosswalk.tsv", sep="\t", index=False, float_format="%.6g")
stt = pd.concat([r[0] for r in res], ignore_index=True); stt.insert(1, "library_set", stt.library.map(lset))
stt.to_csv(f"{T}/mhc_nodefer_lift_status.tsv", sep="\t", index=False)
mvl = pd.concat([r[1] for r in res], ignore_index=True); mvl.insert(1, "library_set", mvl.library.map(lset))
mvl["direction"] = np.where(mvl.fate == "retained_same_locus", "retained", np.where(mvl.source == "nodefer_arm", "gain_in_nodefer_arm", "loss_from_direct"))
mvl.to_parquet("nodefer/read_moves_by_library.parquet", index=False)
key = ["arm", "baseline", "library_set", "source", "direction", "gene", "fate", "provenance", "other_gene"]
mvl["n_cds"] = mvl.n_reads * mvl.on_cds
mv = mvl.groupby(key).agg(n_reads=("n_reads", "sum"), n_reads_on_cds=("n_cds", "sum"), n_libraries=("library", "nunique"),
                          n_reads_ge3_other_mm=("n_reads_ge3_other_mm", "sum"), aligned_bases=("aligned_bases", "sum"), mm_other=("mm_other", "sum"), mm_deam=("mm_deam", "sum"), indel_events=("indel_events", "sum")).reset_index()
mv["mm_other_per_aligned_base"] = mv.mm_other / mv.aligned_bases.where(mv.aligned_bases > 0)
mv = mv.rename(columns={"gene": "gene_in_source_arm", "fate": "fate_in_other_arm", "other_gene": "gene_in_other_arm"})
mv.to_csv(f"{T}/mhc_nodefer_read_moves.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 4 paired stats
rng = np.random.default_rng(20261202); NB = 10000
obs = []
for mcol, hb in [("reads_conf_dedup", 1), ("bases_ge1x", 1), ("bases_ge3x", 1), ("mean_depth", 1), ("frac_reads_mapq_lt25_raw", 0), ("mm_other_per_aligned_base", 0), ("indel_events_per_aligned_base", 0)]:
    x = rg[["library", "arm", "unit_type", "unit", mcol]].rename(columns={mcol: "value"}); x["unit"] = np.where(x.unit_type == "gene_cds", "gene_cds:" + x.unit, x.unit)
    x["metric"] = mcol; x["hb"] = hb; obs.append(x[["library", "arm", "unit", "metric", "value", "hb"]])
# gained vs retained reads within the same no-defer arm (whole MHC): non-damage mismatch rate per aligned base, per library
gl = mvl[mvl.source == "nodefer_arm"].assign(cls=lambda d: np.where(d.direction == "retained", "retained", "gained")).groupby(["library", "arm", "cls"])[["aligned_bases", "mm_other", "n_reads"]].sum().reset_index()
gl["value"] = gl.mm_other / gl.aligned_bases.where(gl.aligned_bases > 0)
x = gl.assign(arm=gl.arm + ":" + gl.cls + "_reads", unit="MHC", metric="mm_other_per_aligned_base[reads_by_gain_status]", hb=0)[["library", "arm", "unit", "metric", "value", "hb"]]; obs.append(x)
obs = pd.concat(obs, ignore_index=True)
COMP = []
for t in TG:
    for c in CFG:
        a = f"chm13_to_{t}_{c}"; COMP += [(a, t), (a, f"chm13_to_{t}"), (a, "chm13"), (a + ":gained_reads", a + ":retained_reads")]
    COMP += [(f"chm13_to_{t}", t), ("chm13", t), (f"chm13_to_{t}_nodefer_hd15", f"chm13_to_{t}_nodefer_hd5")]
SETS = {"primary24": lambda l: l not in SENS, "lindo23_exomes": lambda l: l.startswith("Lindo")}
rows = []
for (unit, metric), d in obs.groupby(["unit", "metric"], sort=False):
    hb = int(d.hb.iloc[0]); w = d.pivot(index="library", columns="arm", values="value")
    for arm, base in COMP:
        if arm not in w or base not in w: continue
        for sname, f in SETS.items():
            x = w.loc[[l for l in w.index if f(l)], [arm, base]].dropna()
            if len(x) == 0: continue
            a, b = x[arm].values.astype(float), x[base].values.astype(float); dif = a - b; ok = b > 0; rel = 100 * dif[ok] / b[ok]
            med = np.median(rel) if ok.any() else np.nan
            if ok.sum() >= 2: bs = np.median(rel[rng.integers(0, len(rel), (NB, len(rel)))], axis=1); lo, hi = np.percentile(bs, [2.5, 97.5])
            else: lo = hi = np.nan
            try: pv = wilcoxon(dif).pvalue if np.any(dif != 0) and len(dif) >= 6 else np.nan
            except ValueError: pv = np.nan
            better = dif > 0 if hb else dif < 0; worse = dif < 0 if hb else dif > 0
            rows.append(dict(unit=unit, metric=metric, arm=arm, baseline=base, library_set=sname, n_libraries=len(x), n_with_baseline_gt0=int(ok.sum()), median_arm=np.median(a), median_baseline=np.median(b),
                             median_abs_diff=np.median(dif), median_rel_diff_pct=med, boot95_low_pct=lo, boot95_high_pct=hi, wilcoxon_p=pv, n_improved=int(better.sum()), n_worse=int(worse.sum()),
                             n_tied=int((dif == 0).sum()), higher_is_better=hb, sum_arm=a.sum(), sum_baseline=b.sum(), pooled_rel_diff_pct=100 * (a.sum() - b.sum()) / b.sum() if b.sum() > 0 else np.nan))
ps = pd.DataFrame(rows); ps["bh_q"] = np.nan
for s, i in ps[ps.wilcoxon_p.notna()].groupby("library_set").groups.items():
    p_ = ps.loc[i, "wilcoxon_p"].values; o = np.argsort(p_); q = p_[o] * len(p_) / (np.arange(len(p_)) + 1); q = np.minimum.accumulate(q[::-1])[::-1]; qq = np.empty(len(p_)); qq[o] = np.minimum(q, 1); ps.loc[i, "bh_q"] = qq
ps.to_csv(f"{T}/mhc_nodefer_paired_stats.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 5 DQA1 Table 4 (pooled over the 23 Lindo libraries; nothing per library is written)
rep = pd.read_csv(f"{R}/results/lit_validation/hla_dqa1_table4_replication.tsv", sep="\t").set_index("rsid")
sites = {}
for b in TG:
    for ln in open(f"dqa1/sites.{b}.bed"): c, s, e, rs = ln.split(); sites[(b, rs)] = (c, int(s))
for r in pd.read_csv("dqa1/sites.t2t.tsv", sep="\t").itertuples(): sites[(r.build, r.rsid)] = (r.chrom, int(r.pos0))
FILT = ["replication_MAPQ30_BQ20_dups_kept", "track_MAPQ25_BQ20_dedup", "excluded_MAPQlt25_BQ20_dups_kept", "all_MAPQ_BQ20_dups_kept"]
def dq_lib(l):
    c = collections.defaultdict(collections.Counter)
    for arm, (b, lab) in ARMS.items():
        kept = set(pd.read_parquet(f"{s1}/{l}/{arm}.reads.parquet", columns=["name", "kept"]).query("kept").name)
        with pysam.AlignmentFile(f"{s1}/win/{l}.{arm}.win.bam") as f:
            for rs in rep.index:
                ch, p = sites[(b, rs)]
                for r in f.fetch(ch, p, p + 1):
                    if r.is_unmapped: continue
                    qp = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == p), None)
                    if qp is None or r.query_qualities[qp] < 20: continue
                    base = r.query_sequence[qp].upper(); mq = r.mapping_quality
                    for filt, ok in zip(FILT, (mq >= 30, mq >= 25 and r.query_name in kept, mq < 25, True)):
                        if ok: c[(arm, rs, filt)][base] += 1
    return l, c
lindo = [l for l in libs if l.startswith("Lindo")]; assert len(lindo) == 23
cnt = collections.defaultdict(collections.Counter); nal = collections.defaultdict(set); ncov = collections.defaultdict(set)
with Pool(nw) as p:
    for l, c in p.imap_unordered(dq_lib, lindo):
        for k, v in c.items():
            cnt[k].update(v); ncov[k].add(l)
            for base in v: nal[k + (base,)].add(l)
rows = []
for arm, (b, lab) in ARMS.items():
    for rs in rep.index:
        anc, der = rep.loc[rs, "anc"], rep.loc[rs, "der"]
        for filt in FILT:
            c = cnt[(arm, rs, filt)]; a, d_ = c[anc], c[der]
            rows.append(dict(arm=arm, arm_label=lab, coordinate_build=b, rsid=rs, chrom=sites[(b, rs)][0], pos_1based=sites[(b, rs)][1] + 1, ancestral_allele=anc, derived_allele=der,
                             paper_PRH_derived_freq=rep.loc[rs, "paper_PRH"], filter=filt, n_libraries_pooled=len(lindo), n_libraries_with_reads=len(ncov[(arm, rs, filt)]),
                             n_libraries_with_ancestral_reads=len(nal[(arm, rs, filt, anc)]), n_libraries_with_derived_reads=len(nal[(arm, rs, filt, der)]),
                             reads_ancestral=a, reads_derived=d_, reads_other=sum(c.values()) - a - d_, pooled_read_derived_fraction=round(d_ / (a + d_), 4) if a + d_ else None))
pd.DataFrame(rows).to_csv(f"{T}/mhc_nodefer_dqa1_table4.tsv", sep="\t", index=False)
print(rg.shape, stt.shape, mv.shape, ps.shape, len(rows))
