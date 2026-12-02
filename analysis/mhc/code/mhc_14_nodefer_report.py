#!/usr/bin/env python3
"""MHC follow-up, step 14: append the no-defer re-lift section to mhc_RESULTS.md (new version) and write handoff/mhc_nodefer_submit.json.
Every number is read from the tables. Usage: mhc_14_nodefer_report.py <tables_dir> <results_md_in> <results_md_out>"""
import json, sys
import numpy as np, pandas as pd
T, RIN, ROUT = sys.argv[1:4]
rg = pd.read_csv(f"{T}/mhc_nodefer_region_gene.tsv", sep="\t"); ps = pd.read_csv(f"{T}/mhc_nodefer_paired_stats.tsv", sep="\t")
mv = pd.read_csv(f"{T}/mhc_nodefer_read_moves.tsv", sep="\t", keep_default_na=False); ls = pd.read_csv(f"{T}/mhc_nodefer_lift_status.tsv", sep="\t")
cw = pd.read_csv(f"{T}/mhc_nodefer_gene_crosswalk.tsv", sep="\t"); dq = pd.read_csv(f"{T}/mhc_nodefer_dqa1_table4.tsv", sep="\t"); ctl = pd.read_csv(f"{T}/mhc_nodefer_control_check.tsv", sep="\t")
for c in ("n_reads", "aligned_bases", "mm_other", "n_reads_ge3_other_mm"): mv[c] = mv[c].astype(float)
P = ps[ps.library_set == "primary24"]; prim = rg[rg.library_set == "primary"]; mvp = mv[mv.library_set == "primary"]; lsp = ls[ls.library_set == "primary"]; cwp = cw[cw.library_set == "primary"]
SIX = ["HLA-DQA1", "HLA-DQB1", "HLA-C", "HLA-A", "HLA-B", "HLA-DRB1"]; TG = ("hs37d5", "grch38")
LAB = ["direct", "standard_lift", "nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict"]
def md(df): return df.to_markdown(index=False)
def pv(p): return "n/a" if pd.isna(p) else (f"{p:.1e}" if p < 0.001 else f"{p:.3f}")
def row(u, m, a, b): 
    r = P[(P.unit == u) & (P.metric == m) & (P.arm == a) & (P.baseline == b)]; assert len(r) == 1, (u, m, a, b); return r.iloc[0]
def cell(u, m, a, b, d=2):
    r = row(u, m, a, b); return f"{r.median_rel_diff_pct:+.{d}f}% [{r.boot95_low_pct:+.{d}f}, {r.boot95_high_pct:+.{d}f}]; p={pv(r.wilcoxon_p)}; {r.n_improved}/{r.n_worse}/{r.n_tied}"
def pool(t, lab, unit, col="reads_conf_dedup"):
    x = prim[(prim.coordinate_build == t) & (prim.arm_label == lab) & (prim.unit == unit)]; return int(x[col].sum())
def native(unit): return int(prim[(prim.arm == "chm13") & (prim.unit == unit)].reads_conf_dedup.sum())
def arm(t, cfg): return f"chm13_to_{t}_{cfg}"
L = []; W = L.append
W("## 10. Follow-up experiment: re-lift of the CHM13 MHC reads without the defer-target BED\n")
W("Question from the lead: can the native CHM13 gain be carried into GRC coordinates if the levioSAM2 defer-target BED is removed, and at what cost? "
  "levioSAM2 0.5.0 runs this configuration as such (`-D` simply omitted); no other tool was substituted. "
  "For every library the reads of the CHM13 MHC window ± 1 Mb were re-lifted to hs37d5 and to GRCh38 with the same chains, `-G 0`, the same commit-source BED and the same commit rules "
  "(`mapq:25`, `hdist:5`), and separately with the edit-distance rule relaxed to **`hdist:15`** (the largest post-lift NM of any MAPQ ≥ 25 lifted read was 14 in the test library; "
  f"at hdist:15, {int(ls[(ls.config == 'nodefer_hd15') & (ls.status_of_confident_CHM13_MHC_read == 'deferred_hdist')].n_reads.sum())} confident CHM13 MHC reads were deferred for edit distance in the 26 libraries, against {int(ls[(ls.config == 'nodefer_hd5') & (ls.status_of_confident_CHM13_MHC_read == 'deferred_hdist') & (ls.target == 'grch38')].n_reads.sum()):,} at hdist:5 on GRCh38). "
  "As in `04_leviosam2_adna.sh`, committed records are kept where the chain puts them and deferred reads (source MAPQ < 25, post-lift NM above the cut-off, or not liftable) take their direct-GRC record. "
  "`*_strict` arms are identical except that reads the chain could not lift are left unmapped instead of taking the direct-GRC record. Reads outside the CHM13 window keep their standard-lift record. "
  "Filters, duplicate removal, gene models and statistics are those of §2–§6 (24 primary libraries; Brazil2/Brazil12 flagged and excluded).\n")
ok = int(((ctl.standard_reads_conf_raw == ctl.control_reads_conf_raw) & (ctl.standard_reads_conf_dedup == ctl.control_reads_conf_dedup) & (ctl.standard_bases_ge1x == ctl.control_bases_ge1x)).sum())
dmm = (ctl.control_mm_other - ctl.standard_mm_other)
W(f"**Control.** The same procedure run *with* the defer BED reproduces the standard lifted arm: confident reads, deduplicated reads and bases ≥1× are identical in {ok} of {len(ctl)} library × target × region rows "
  f"(MHC and MHC CDS, 26 libraries); the non-damage mismatch count differs by {int(dmm.abs().max())} in {int((dmm != 0).sum())} rows (a different, equally scored duplicate representative).\n")

# ---- 10.1 yield
W("### 10.1 Confident deduplicated reads (sum over 24 primary libraries)\n")
rows = []
for t in TG:
    for u in ["MHC", "MHC_CDS"] + SIX:
        r = {"coordinates": t, "unit": u if u.startswith("MHC") else u + " CDS"}
        for lab in LAB: r[lab] = f"{pool(t, lab, u):,}"
        r["native CHM13"] = f"{native(u):,}"
        d0 = native(u) - pool(t, "direct", u)
        for lab in ("nodefer_hd5", "nodefer_hd15"):
            r[f"{lab}: gain vs direct"] = f"{pool(t, lab, u) - pool(t, 'direct', u):+,d}"
        r["native gain vs direct"] = f"{d0:+,d}"
        rows.append(r)
W(md(pd.DataFrame(rows)) + "\n")
W("Paired per-library statistics (median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries higher/lower/tied):\n")
rows = []
for t in TG:
    for u in ["MHC", "MHC_CDS", "classI", "classIII", "classII"] + ["gene_cds:" + g for g in SIX]:
        r = {"coordinates": t, "unit": u.replace("gene_cds:", "") + (" CDS" if u.startswith("gene") else "")}
        r["standard lift vs direct"] = cell(u, "reads_conf_dedup", f"chm13_to_{t}", t)
        for cfg in ("nodefer_hd5", "nodefer_hd15"):
            r[f"{cfg} vs direct"] = cell(u, "reads_conf_dedup", arm(t, cfg), t); r[f"{cfg} vs standard lift"] = cell(u, "reads_conf_dedup", arm(t, cfg), f"chm13_to_{t}")
        r["native CHM13 vs direct"] = cell(u, "reads_conf_dedup", "chm13", t)
        rows.append(r)
W(md(pd.DataFrame(rows)) + "\n")
rows = []
for t in TG:
    for u, lab in [("MHC", "bases ≥1×"), ("MHC_CDS", "bases ≥1×")]:
        r = {"coordinates": t, "unit": u, "metric": lab}
        for cfg in ("nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict"): r[f"{cfg} vs direct"] = cell(u, "bases_ge1x", arm(t, cfg), t)
        rows.append(r)
    r = {"coordinates": t, "unit": "MHC", "metric": "confident dedup reads"}
    for cfg in ("nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict"): r[f"{cfg} vs direct"] = cell("MHC", "reads_conf_dedup", arm(t, cfg), t)
    rows.append(r)
W("Breadth, and the strict variants:\n"); W(md(pd.DataFrame(rows)) + "\n")
def tf(t, cfg, g):
    d0 = native(g) - pool(t, "direct", g); return (pool(t, cfg, g) - pool(t, "direct", g)) / d0 if d0 > 0 else np.nan
W("Share of the native CHM13 gain (native CHM13 minus direct GRC, pooled CDS reads) that reaches GRC coordinates: " + "; ".join(
    f"{g} {100*tf('grch38','nodefer_hd5',g):.0f}% (hd5) / {100*tf('grch38','nodefer_hd15',g):.0f}% (hd15)" for g in ["HLA-DQA1", "HLA-DQB1", "HLA-C", "HLA-A"]) +
  f" on GRCh38 (hs37d5: " + "; ".join(f"{g} {100*tf('hs37d5','nodefer_hd5',g):.0f}% / {100*tf('hs37d5','nodefer_hd15',g):.0f}%" for g in ["HLA-DQA1", "HLA-DQB1", "HLA-C", "HLA-A"]) + "). "
  f"Values above 100% and the gains at HLA-B and HLA-DRB1 (where native CHM13 has {native('HLA-B'):,} and {native('HLA-DRB1'):,} reads against {pool('grch38','direct','HLA-B'):,} and {pool('grch38','direct','HLA-DRB1'):,} direct) arise because a no-defer arm is a union: "
  "it keeps the direct-GRC record of every read CHM13 could not place or lift, and adds the reads only CHM13 places.\n")

# ---- 10.2 unlifted
W("### 10.2 Reads the chain cannot lift\n")
rows = []
for t in TG:
    x = lsp[(lsp.target == t) & (lsp.config == "nodefer_hd5")]
    tot = int(x.n_reads_dedup_in_CHM13.sum())
    for s_ in ["committed_lifted", "deferred_hdist", "deferred_unlifted", "committed_unliftable"]:
        y = x[x.status_of_confident_CHM13_MHC_read == s_]; g = y.groupby("direct_GRC_placement").n_reads_dedup_in_CHM13.sum()
        rows.append({"coordinates": t, "levioSAM2 outcome (hdist:5)": s_, "confident dedup CHM13 MHC reads": f"{int(y.n_reads_dedup_in_CHM13.sum()):,}", "% of all": f"{100*y.n_reads_dedup_in_CHM13.sum()/tot:.2f}",
                     "direct GRC: confident in MHC": f"{int(g.get('direct_confident_in_MHC', 0)):,}", "direct GRC: MAPQ<25": f"{int(g.get('direct_MAPQlt25', 0)):,}",
                     "direct GRC: unmapped": f"{int(g.get('direct_unmapped', 0)):,}", "direct GRC: confident outside MHC": f"{int(g.get('direct_confident_outside_MHC', 0)):,}"})
W("Fate in levioSAM2 of the reads CHM13 places confidently in its MHC (deduplicated on CHM13, pooled), and what direct GRC mapping does with the same reads:\n"); W(md(pd.DataFrame(rows)) + "\n")
def nst(t, s_, d=None, cfg="nodefer_hd5"):
    x = lsp[(lsp.target == t) & (lsp.config == cfg) & (lsp.status_of_confident_CHM13_MHC_read == s_)]
    if d: x = x[x.direct_GRC_placement == d]
    return int(x.n_reads_dedup_in_CHM13.sum())
W(f"`deferred_unlifted` = the chain has no block for the read, or lifting would change its CIGAR (`-G 0`); `committed_unliftable` = the read lies in the commit-source BED (CHM13 sequence without GRC counterpart). "
  f"Together {nst('grch38','deferred_unlifted') + nst('grch38','committed_unliftable'):,} (GRCh38) and {nst('hs37d5','deferred_unlifted') + nst('hs37d5','committed_unliftable'):,} (hs37d5) confident CHM13 MHC reads cannot be lifted. "
  f"Most are not lost in the standard workflow because direct GRC places them confidently ({nst('grch38','deferred_unlifted','direct_confident_in_MHC'):,} of the {nst('grch38','deferred_unlifted'):,} deferred-unlifted on GRCh38), "
  f"but {nst('grch38','deferred_unlifted','direct_unmapped') + nst('grch38','committed_unliftable','direct_unmapped'):,} (GRCh38) / {nst('hs37d5','deferred_unlifted','direct_unmapped') + nst('hs37d5','committed_unliftable','direct_unmapped'):,} (hs37d5) are placed by CHM13 only and can reach GRC coordinates by neither route. "
  f"With `hdist:5`, a further {nst('grch38','deferred_hdist','direct_unmapped'):,} reads lift but are deferred for edit distance and are unmapped on direct GRC; `hdist:15` commits them.\n")

# ---- 10.3 cost
W("### 10.3 Cost: mismatches and conflicting placements\n")
MM = "mm_other_per_aligned_base"; GS = "mm_other_per_aligned_base[reads_by_gain_status]"
rows = []
for t in TG:
    for cfg in ("nodefer_hd5", "nodefer_hd15"):
        a = arm(t, cfg); x = mvp[(mvp.arm == a) & (mvp.source == "nodefer_arm")]
        def rate(sel): return 100 * sel.mm_other.sum() / sel.aligned_bases.sum()
        gn = x[x.direction == "gain_in_nodefer_arm"]; rt = x[x.direction == "retained"]
        rows.append({"arm": a, "MHC non-damage mismatch rate vs direct (all reads)": cell("MHC", MM, a, t), "MHC CDS": cell("MHC_CDS", MM, a, t),
                     "gained reads (pooled)": f"{int(gn.n_reads.sum()):,}", "mismatch % gained / retained (pooled)": f"{rate(gn):.2f} / {rate(rt):.2f}",
                     "gained vs retained, per library": cell("MHC", GS, a + ":gained_reads", a + ":retained_reads", 0),
                     "gained reads with ≥3 non-damage mismatches": f"{100*gn.n_reads_ge3_other_mm.sum()/gn.n_reads.sum():.0f}% (retained {100*rt.n_reads_ge3_other_mm.sum()/rt.n_reads.sum():.1f}%)"})
W(md(pd.DataFrame(rows)) + "\n")
rows = []
for t in TG:
    for cfg in ("nodefer_hd5", "nodefer_hd15"):
        a = arm(t, cfg); x = mvp[mvp.arm == a]
        g = x[x.source == "nodefer_arm"].groupby("fate_in_other_arm")[["n_reads", "aligned_bases", "mm_other"]].sum(); l_ = x[x.source == "direct_arm"].groupby("fate_in_other_arm").n_reads.sum()
        def f(k): return f"{int(g.n_reads.get(k, 0)):,} ({100*g.mm_other.get(k, 0)/max(1, g.aligned_bases.get(k, 0)):.2f}%)"
        rows.append({"arm": a, "gained: direct MAPQ<25": f("direct_MAPQlt25"), "gained: direct unmapped": f("direct_unmapped"), "gained: direct confident at another MHC locus": f("direct_confident_other_MHC_locus"),
                     "gained: direct confident outside MHC": f("direct_confident_outside_MHC"), "lost: moved to another MHC locus": f"{int(l_.get('arm_confident_other_MHC_locus', 0)):,}",
                     "lost: unliftable (commit-source)": f"{int(l_.get('absent_from_arm_window:committed_unliftable', 0)):,}", "lost: other": f"{int(l_.sum() - l_.get('retained_same_locus', 0) - l_.get('arm_confident_other_MHC_locus', 0) - l_.get('absent_from_arm_window:committed_unliftable', 0)):,}",
                     "net vs direct": f"{pool(t, cfg, 'MHC') - pool(t, 'direct', 'MHC'):+,d}"})
W("Where the gained reads were on direct GRC (reads; mismatch rate of those reads against the GRC target in brackets), and what is lost:\n"); W(md(pd.DataFrame(rows)) + "\n")
a15 = arm("grch38", "nodefer_hd15"); a5 = arm("grch38", "nodefer_hd5")
rows = []
for g in SIX + ["HLA-DRB5", "CYP21A2", "TNXB", "intergenic", "other_gene"]:
    r = {"gene (CDS + introns) on GRCh38": g}
    for a, lab in ((a5, "hd5"), (a15, "hd15")):
        x = mvp[(mvp.arm == a) & (mvp.source == "nodefer_arm") & (mvp.gene_in_source_arm == g)]; gn = x[x.direction == "gain_in_nodefer_arm"]; rt = x[x.direction == "retained"]
        r[f"{lab}: gained reads"] = f"{int(gn.n_reads.sum()):,}"; r[f"{lab}: mismatch % gained"] = f"{100*gn.mm_other.sum()/max(1, gn.aligned_bases.sum()):.2f}"; r[f"{lab}: mismatch % retained"] = f"{100*rt.mm_other.sum()/max(1, rt.aligned_bases.sum()):.2f}"
        r[f"{lab}: gained that conflict with a confident direct placement"] = f"{int(gn[gn.fate_in_other_arm == 'direct_confident_other_MHC_locus'].n_reads.sum()):,}"
    rows.append(r)
W("Gained reads by gene (GRCh38 coordinates; hs37d5 is within a few reads of this, `mhc_nodefer_read_moves.tsv`):\n"); W(md(pd.DataFrame(rows)) + "\n")
cf = mvp[(mvp.arm == a15) & (mvp.source == "nodefer_arm") & (mvp.fate_in_other_arm == "direct_confident_other_MHC_locus")].groupby(["gene_in_source_arm", "gene_in_other_arm"]).n_reads.sum().sort_values(ascending=False)
cf = cf[[i for i in cf.index if i[0] not in ("other_gene", "intergenic")]].head(8)
x5 = mvp[(mvp.arm == a5) & (mvp.source == "nodefer_arm")]; x15 = mvp[(mvp.arm == a15) & (mvp.source == "nodefer_arm")]
n5 = int(x5[x5.fate_in_other_arm == "direct_confident_other_MHC_locus"].n_reads.sum()); n15 = int(x15[x15.fate_in_other_arm == "direct_confident_other_MHC_locus"].n_reads.sum())
W(f"**Conflicting placements.** {n5:,} (hd5) and {n15:,} (hd15) of the gained reads are reads that direct GRCh38 also places confidently, but at a different MHC locus — one of the two placements is wrong. "
  "Largest pairs at hd15 (no-defer locus ← direct locus): " + "; ".join(f"{a_} ← {b_} {int(n)}" for (a_, b_), n in cf.items()) + ". "
  "These are the paralogue pairs of §6 (HLA-C/HLA-B, CYP21A2/CYP21A1P, DQB1/DQB2, DRB1/DRB5, DQA1/DQA2): the no-defer lift imports CHM13's choice between paralogues.\n")
def cwn(a, cg, tg): 
    x = cwp[(cwp.arm == a) & (cwp.chm13_gene == cg) & (cwp.target_gene == tg)]; return (int(x.n_reads.sum()), 100 * x.mm_other.sum() / max(1, x.aligned_bases.sum()))
d5 = cwn(a5, "HLA-DRB3", "HLA-DRB5"); d15 = cwn(a15, "HLA-DRB3", "HLA-DRB5"); e5 = cwn(a5, "HLA-DRB6(partial_liftover)", "HLA-DRB6"); e15 = cwn(a15, "HLA-DRB6(partial_liftover)", "HLA-DRB6")
tl5 = cwp[cwp.arm == a5]; tl15 = cwp[cwp.arm == a15]
W(f"**Reads lifted onto a differently named gene.** Of {int(tl5.n_reads.sum()):,} (hd5) / {int(tl15.n_reads.sum()):,} (hd15) committed-lifted confident reads in the GRCh38 MHC, {int(tl5[~tl5.same_gene_name].n_reads.sum()):,} / {int(tl15[~tl15.same_gene_name].n_reads.sum()):,} land on a gene whose name differs from the CHM13 gene they were mapped to "
  f"(most are annotation differences between builds, `mhc_nodefer_gene_crosswalk.tsv`). The clear misplacements are CHM13 **HLA-DRB3 reads lifted onto GRC HLA-DRB5**: {d5[0]:,} reads at {d5[1]:.1f}% non-damage mismatch (hd5) and {d15[0]:,} at {d15[1]:.1f}% (hd15), "
  f"and reads from the CHM13 pseudogene at the HLA-DRB6 position lifted onto GRC HLA-DRB6 ({e5[0]:,} at {e5[1]:.1f}% / {e15[0]:,} at {e15[1]:.1f}%). The chain maps the DR52 haplotype segment of CHM13 onto the DR51 segment of GRC, so reads of one paralogue are written onto another.\n")

# ---- 10.4 DQA1
W("### 10.4 Lindo 2016 Table 4 HLA-DQA1 SNPs on the no-defer arms (pooled over the 23 Lindo libraries; aggregate only)\n")
order = ["rs9272426", "rs3207966", "rs3187964", "rs1047985", "rs1047989", "rs1047993", "rs10093", "rs1129765", "rs1142323"]
AR = ["hs37d5", "chm13_to_hs37d5", "chm13_to_hs37d5_nodefer_hd5", "chm13_to_hs37d5_nodefer_hd15", "grch38", "chm13_to_grch38", "chm13_to_grch38_nodefer_hd5", "chm13_to_grch38_nodefer_hd15", "chm13"]
def dtab(filt):
    rows = []
    for rs in order:
        r0 = dq[(dq.rsid == rs) & (dq.arm == "hs37d5") & (dq["filter"] == filt)].iloc[0]; r = {"SNP": rs, "anc>der": f"{r0.ancestral_allele}>{r0.derived_allele}", "paper PRH": r0.paper_PRH_derived_freq}
        for a in AR:
            y = dq[(dq.rsid == rs) & (dq.arm == a) & (dq["filter"] == filt)].iloc[0]
            r[a.replace("chm13_to_", "→").replace("_nodefer_", " no-defer ")] = f"{y.reads_ancestral}/{y.reads_derived}" + ("" if pd.isna(y.pooled_read_derived_fraction) else f" ({y.pooled_read_derived_fraction:.2f})")
        rows.append(r)
    return md(pd.DataFrame(rows))
TR = "track_MAPQ25_BQ20_dedup"; RP = "replication_MAPQ30_BQ20_dups_kept"
W("Ancestral/derived reads (derived fraction); MAPQ ≥ 25, BQ ≥ 20, duplicates removed. `→hs37d5` = standard lift; `chm13` = native CHM13:\n"); W(dtab(TR) + "\n")
W("Same with the earlier replication filter (MAPQ ≥ 30, BQ ≥ 20, duplicates kept):\n"); W(dtab(RP) + "\n")
def df_(a, rs, col="pooled_read_derived_fraction", filt=TR): return dq[(dq.arm == a) & (dq.rsid == rs) & (dq["filter"] == filt)].iloc[0][col]
same_strict = all(df_(f"chm13_to_{t}_{c}_strict", rs, col) == df_(f"chm13_to_{t}_{c}", rs, col) for t in TG for c in ("nodefer_hd5", "nodefer_hd15") for rs in order for col in ("reads_ancestral", "reads_derived"))
same_tg = all(df_(arm("hs37d5", c), rs, col) == df_(arm("grch38", c), rs, col) for c in ("nodefer_hd5", "nodefer_hd15") for rs in order for col in ("reads_ancestral", "reads_derived"))
W(f"At the two 5′UTR SNPs that did not replicate on direct GRC (rs3207966, rs1047985) the pooled derived-read fraction moves from {df_('hs37d5','rs3207966'):.2f}/{df_('hs37d5','rs1047985'):.2f} (direct and standard lift) to "
  f"{df_(arm('hs37d5','nodefer_hd5'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd5'),'rs1047985'):.2f} without the defer BED at hdist:5 and {df_(arm('hs37d5','nodefer_hd15'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd15'),'rs1047985'):.2f} at hdist:15 "
  f"(native CHM13 {df_('chm13','rs3207966'):.2f}/{df_('chm13','rs1047985'):.2f}; paper 1.0). The derived-allele reads are the ones transferred "
  f"(rs1047985: {df_('hs37d5','rs1047985','reads_derived')} → {df_(arm('hs37d5','nodefer_hd5'),'rs1047985','reads_derived')} → {df_(arm('hs37d5','nodefer_hd15'),'rs1047985','reads_derived')}; native {df_('chm13','rs1047985','reads_derived')}), "
  f"while the ancestral-allele reads of the direct-GRC records stay ({df_('hs37d5','rs1047985','reads_ancestral')} → {df_(arm('hs37d5','nodefer_hd5'),'rs1047985','reads_ancestral')} → {df_(arm('hs37d5','nodefer_hd15'),'rs1047985','reads_ancestral')}; native CHM13 keeps only {df_('chm13','rs1047985','reads_ancestral')}). "
  f"The no-defer arm therefore holds both DQA1 lineages, which neither single reference does. "
  f"Counts on hs37d5 and GRCh38 coordinates are {'identical' if same_tg else 'not identical'} at all nine sites, and the strict variants give {'the same counts' if same_strict else 'different counts'}.\n")

# ---- 10.5 sensitivity
s = rg[(rg.library_set != "primary") & (rg.unit == "MHC")]
W("### 10.5 Sensitivity arm (Brazil2, Brazil12; 10% subsample of pre-aligned exports; provisional, not in any statistic)\n")
W(md(s[s.coordinate_build.isin(TG)].pivot_table(index=["library", "coordinate_build"], columns="arm_label", values="reads_conf_dedup")[LAB].astype(int).reset_index()) + "\n")

# ---- 10.6 answer
r5 = row("MHC", "reads_conf_dedup", a5, "grch38"); r15 = row("MHC", "reads_conf_dedup", a15, "grch38"); h5 = row("MHC", "reads_conf_dedup", arm("hs37d5", "nodefer_hd5"), "hs37d5"); h15 = row("MHC", "reads_conf_dedup", arm("hs37d5", "nodefer_hd15"), "hs37d5")
m5 = row("MHC", MM, a5, "grch38"); m15 = row("MHC", MM, a15, "grch38"); nat = row("MHC", "reads_conf_dedup", "chm13", "grch38")
g5 = row("MHC", GS, a5 + ":gained_reads", a5 + ":retained_reads"); g15 = row("MHC", GS, a15 + ":gained_reads", a15 + ":retained_reads")
gn5 = x5[x5.direction == "gain_in_nodefer_arm"]; gn15 = x15[x15.direction == "gain_in_nodefer_arm"]
W("### 10.6 Answer\n")
W(f"1. **Yes, removing the defer rule transfers the gain.** Without the defer-target BED and with unchanged commit rules, confident deduplicated MHC reads rise by {r5.median_rel_diff_pct:+.2f}% over direct GRCh38 ({r5.n_improved}/24 libraries; {h5.median_rel_diff_pct:+.2f}% on hs37d5), "
  f"the size of the native CHM13 gain ({nat.median_rel_diff_pct:+.2f}%); with hdist:15 the rise is {r15.median_rel_diff_pct:+.2f}% ({r15.n_improved}/24; {h15.median_rel_diff_pct:+.2f}% on hs37d5). "
  f"HLA-DQA1 CDS reads go from {pool('grch38','direct','HLA-DQA1')} to {pool('grch38','nodefer_hd5','HLA-DQA1')} (hd5) and {pool('grch38','nodefer_hd15','HLA-DQA1')} (hd15) against {native('HLA-DQA1')} natively; HLA-DQB1 {pool('grch38','direct','HLA-DQB1')} → {pool('grch38','nodefer_hd5','HLA-DQB1'):,} / {pool('grch38','nodefer_hd15','HLA-DQB1'):,} (native {native('HLA-DQB1'):,}); "
  f"HLA-C {pool('grch38','direct','HLA-C'):,} → {pool('grch38','nodefer_hd5','HLA-C'):,} / {pool('grch38','nodefer_hd15','HLA-C'):,} (native {native('HLA-C'):,}). The standard lift transfers none of this on hs37d5.")
W(f"2. **The edit-distance rule matters as much as the BED for the divergent genes.** At hdist:5 only {100*tf('grch38','nodefer_hd5','HLA-DQA1'):.0f}% of the native HLA-DQA1 gain and {100*tf('grch38','nodefer_hd5','HLA-DQB1'):.0f}% of the HLA-DQB1 gain arrive; hdist:15 brings {100*tf('grch38','nodefer_hd15','HLA-DQA1'):.0f}% and {100*tf('grch38','nodefer_hd15','HLA-DQB1'):.0f}%.")
W(f"3. **Cost in mismatches.** The gained reads are placed on a GRC haplotype they do not match: their non-damage mismatch rate against GRCh38 is {100*gn5.mm_other.sum()/gn5.aligned_bases.sum():.1f}% (hd5) and {100*gn15.mm_other.sum()/gn15.aligned_bases.sum():.1f}% (hd15) against "
  f"{100*x5[x5.direction=='retained'].mm_other.sum()/x5[x5.direction=='retained'].aligned_bases.sum():.2f}% for retained reads (per-library median ratio {1 + g5.median_rel_diff_pct/100:.1f}× and {1 + g15.median_rel_diff_pct/100:.1f}×, worse in {g5.n_worse} and {g15.n_worse} libraries), "
  f"and {100*gn5.n_reads_ge3_other_mm.sum()/gn5.n_reads.sum():.0f}% / {100*gn15.n_reads_ge3_other_mm.sum()/gn15.n_reads.sum():.0f}% of them carry three or more non-damage mismatches. "
  f"The whole-MHC rate rises by {m5.median_rel_diff_pct:+.1f}% (hd5; {m5.n_worse}/24 libraries) and {m15.median_rel_diff_pct:+.1f}% (hd15; {m15.n_worse}/24). In GRC coordinates these reads will appear as dense clusters of non-reference alleles at HLA-DQA1, -DQB1, -C, -B and -DRB1.")
W(f"4. **Cost in placement.** {n5:,} (hd5) / {n15:,} (hd15) gained reads contradict a confident direct-GRC placement at another MHC locus, {int(mvp[(mvp.arm==a5)&(mvp.source=='direct_arm')&(mvp.fate_in_other_arm=='arm_confident_other_MHC_locus')].n_reads.sum()):,} / {int(mvp[(mvp.arm==a15)&(mvp.source=='direct_arm')&(mvp.fate_in_other_arm=='arm_confident_other_MHC_locus')].n_reads.sum()):,} direct-GRC reads are moved to another locus, "
  f"{int(mvp[(mvp.arm==a5)&(mvp.source=='direct_arm')&(mvp.fate_in_other_arm=='absent_from_arm_window:committed_unliftable')].n_reads.sum()):,} direct-GRCh38 reads are lost as unliftable, and {d5[0]:,} / {d15[0]:,} HLA-DRB3 reads are written onto HLA-DRB5. "
  "Which of two conflicting placements is right cannot be decided without typing each library.")
W(f"5. **HLA-DQA1 Table 4.** In GRC coordinates the no-defer lift moves the two discordant 5′UTR SNPs most of the way to the native CHM13 result ({df_(arm('hs37d5','nodefer_hd5'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd5'),'rs1047985'):.2f} at hd5, {df_(arm('hs37d5','nodefer_hd15'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd15'),'rs1047985'):.2f} at hd15, native {df_('chm13','rs3207966'):.2f}/{df_('chm13','rs1047985'):.2f}) while keeping the ancestral-allele reads that native CHM13 filters out.")
W("6. **Not tested:** `-G` > 0 (lifting reads across chain gaps), other hdist values, a defer BED with only the HLA genes removed, and any variant calling on the no-defer arms. The experiment covers reads of the CHM13 MHC window only; it says nothing about removing the defer BED genome-wide.\n")
W("Files of this section: `mhc_nodefer_region_gene.tsv`, `mhc_nodefer_paired_stats.tsv`, `mhc_nodefer_dqa1_table4.tsv`, `mhc_nodefer_read_moves.tsv`, `mhc_nodefer_lift_status.tsv`, `mhc_nodefer_gene_crosswalk.tsv`, `mhc_nodefer_control_check.tsv`; code `mhc_11_nodefer_lift.sh`, `mhc_12_nodefer_metrics.py`, `mhc_13_nodefer_tables.py`, `mhc_14_nodefer_report.py`.\n")

base = open(RIN).read(); MARK = "\n## 10. Follow-up experiment"
if MARK in base: base = base[:base.index(MARK)]
V6 = (f"6. **Follow-up (§10): the gain can be carried into GRC coordinates by removing the defer-target BED, at a cost.** Re-lifting the CHM13 MHC reads without the BED raises confident reads by {r5.median_rel_diff_pct:+.2f}% (hdist:5) and {r15.median_rel_diff_pct:+.2f}% (hdist:15) over direct GRCh38 "
      f"and HLA-DQA1 CDS reads from {pool('grch38','direct','HLA-DQA1')} to {pool('grch38','nodefer_hd5','HLA-DQA1')} / {pool('grch38','nodefer_hd15','HLA-DQA1')} (native CHM13 {native('HLA-DQA1')}); the gained reads carry {100*gn5.mm_other.sum()/gn5.aligned_bases.sum():.1f}% / {100*gn15.mm_other.sum()/gn15.aligned_bases.sum():.1f}% non-damage mismatches against GRC "
      f"(retained reads {100*x5[x5.direction=='retained'].mm_other.sum()/x5[x5.direction=='retained'].aligned_bases.sum():.2f}%) and {n5:,} / {n15:,} of them conflict with a confident direct-GRC placement.\n")
lines = base.split("\n"); out = []
for ln in lines:
    if ln.startswith("6. **Follow-up (§10)"): continue
    out.append(ln)
    if ln.startswith("5. **Reference choice changes the HLA-DQA1 Table 4 conclusion"): out.append(V6.rstrip("\n"))
base = "\n".join(out)
open(ROUT, "w").write(base.rstrip("\n") + "\n\n" + "\n".join(L) + "\n")

kn = []
def K(m_, v, s_): kn.append({"metric": m_, "value": v, "source_table": s_})
for t in TG:
    K(f"MHC confident dedup reads, standard lift vs direct {t}", cell("MHC", "reads_conf_dedup", f"chm13_to_{t}", t, 3), "mhc_nodefer_paired_stats.tsv")
    for cfg in ("nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict"):
        K(f"MHC confident dedup reads, {arm(t,cfg)} vs direct {t}", cell("MHC", "reads_conf_dedup", arm(t, cfg), t, 3) + f"; pooled {pool(t, cfg, 'MHC'):,} vs {pool(t, 'direct', 'MHC'):,}", "mhc_nodefer_paired_stats.tsv; mhc_nodefer_region_gene.tsv")
    for cfg in ("nodefer_hd5", "nodefer_hd15"):
        K(f"MHC non-damage mismatch rate (all reads), {arm(t,cfg)} vs direct {t}", cell("MHC", MM, arm(t, cfg), t), "mhc_nodefer_paired_stats.tsv")
        K(f"non-damage mismatch rate, gained vs retained reads within {arm(t,cfg)} (per-library)", cell("MHC", GS, arm(t, cfg) + ":gained_reads", arm(t, cfg) + ":retained_reads", 0), "mhc_nodefer_paired_stats.tsv")
for g in SIX:
    K(f"{g} CDS confident dedup reads pooled, GRCh38 coordinates: direct / standard lift / no-defer hd5 / no-defer hd15 / native CHM13", " / ".join(f"{pool('grch38', lab, g):,}" for lab in LAB[:4]) + f" / {native(g):,}", "mhc_nodefer_region_gene.tsv")
    K(f"{g} CDS reads, no-defer hd5 and hd15 vs direct GRCh38 (paired)", cell("gene_cds:" + g, "reads_conf_dedup", a5, "grch38", 0) + " || " + cell("gene_cds:" + g, "reads_conf_dedup", a15, "grch38", 0), "mhc_nodefer_paired_stats.tsv")
K("gained reads on GRCh38 (hd5 / hd15): pooled n; mismatch % gained; mismatch % retained", f"{int(gn5.n_reads.sum()):,} / {int(gn15.n_reads.sum()):,}; {100*gn5.mm_other.sum()/gn5.aligned_bases.sum():.2f} / {100*gn15.mm_other.sum()/gn15.aligned_bases.sum():.2f}; {100*x5[x5.direction=='retained'].mm_other.sum()/x5[x5.direction=='retained'].aligned_bases.sum():.2f}", "mhc_nodefer_read_moves.tsv")
K("gained reads conflicting with a confident direct-GRCh38 placement at another MHC locus (hd5 / hd15)", f"{n5:,} / {n15:,}", "mhc_nodefer_read_moves.tsv")
K("CHM13 HLA-DRB3 reads lifted onto GRCh38 HLA-DRB5 (hd5 / hd15): n; mismatch %", f"{d5[0]:,} / {d15[0]:,}; {d5[1]:.1f} / {d15[1]:.1f}", "mhc_nodefer_gene_crosswalk.tsv")
K("confident dedup CHM13 MHC reads the chain cannot lift (deferred-unlifted + commit-source): GRCh38 / hs37d5", f"{nst('grch38','deferred_unlifted') + nst('grch38','committed_unliftable'):,} / {nst('hs37d5','deferred_unlifted') + nst('hs37d5','committed_unliftable'):,}", "mhc_nodefer_lift_status.tsv")
for rs in ("rs3207966", "rs1047985"):
    K(f"HLA-DQA1 {rs} pooled anc/der reads (MAPQ>=25 dedup): direct hs37d5 | standard lift | no-defer hd5 | no-defer hd15 | native CHM13", " | ".join(f"{df_(a, rs, 'reads_ancestral')}/{df_(a, rs, 'reads_derived')} ({df_(a, rs):.2f})" for a in ["hs37d5", "chm13_to_hs37d5", arm("hs37d5", "nodefer_hd5"), arm("hs37d5", "nodefer_hd15"), "chm13"]), "mhc_nodefer_dqa1_table4.tsv")
headline = (f"Removing the defer-target BED does transfer the native CHM13 MHC gain into GRC coordinates, at a measurable cost (24 primary libraries; same filters). levioSAM2 0.5.0 ran the configuration as such. "
 f"With unchanged commit rules (mapq:25, hdist:5) confident deduplicated MHC reads are {r5.median_rel_diff_pct:+.2f}% vs direct GRCh38 ({r5.n_improved}/24 libraries) and {h5.median_rel_diff_pct:+.2f}% vs direct hs37d5, against {row('MHC','reads_conf_dedup','chm13_to_grch38','grch38').median_rel_diff_pct:+.2f}% and {row('MHC','reads_conf_dedup','chm13_to_hs37d5','hs37d5').median_rel_diff_pct:+.2f}% for the standard lift and {nat.median_rel_diff_pct:+.2f}% for native CHM13; with hdist relaxed to 15 they are {r15.median_rel_diff_pct:+.2f}% and {h15.median_rel_diff_pct:+.2f}% ({r15.n_improved}/24). "
 f"Pooled CDS reads, direct GRCh38 -> no-defer hd5 / hd15 (native CHM13): HLA-DQA1 {pool('grch38','direct','HLA-DQA1')} -> {pool('grch38','nodefer_hd5','HLA-DQA1')} / {pool('grch38','nodefer_hd15','HLA-DQA1')} ({native('HLA-DQA1')}); HLA-DQB1 {pool('grch38','direct','HLA-DQB1')} -> {pool('grch38','nodefer_hd5','HLA-DQB1')} / {pool('grch38','nodefer_hd15','HLA-DQB1')} ({native('HLA-DQB1')}); HLA-C {pool('grch38','direct','HLA-C')} -> {pool('grch38','nodefer_hd5','HLA-C')} / {pool('grch38','nodefer_hd15','HLA-C')} ({native('HLA-C')}); HLA-A {pool('grch38','direct','HLA-A')} -> {pool('grch38','nodefer_hd5','HLA-A')} / {pool('grch38','nodefer_hd15','HLA-A')} ({native('HLA-A')}); HLA-B {pool('grch38','direct','HLA-B')} -> {pool('grch38','nodefer_hd5','HLA-B')} / {pool('grch38','nodefer_hd15','HLA-B')} ({native('HLA-B')}); HLA-DRB1 {pool('grch38','direct','HLA-DRB1')} -> {pool('grch38','nodefer_hd5','HLA-DRB1')} / {pool('grch38','nodefer_hd15','HLA-DRB1')} ({native('HLA-DRB1')}). "
 f"Cost: the {int(gn5.n_reads.sum()):,} (hd5) / {int(gn15.n_reads.sum()):,} (hd15) gained reads carry {100*gn5.mm_other.sum()/gn5.aligned_bases.sum():.1f}% / {100*gn15.mm_other.sum()/gn15.aligned_bases.sum():.1f}% non-damage mismatches against GRCh38 versus {100*x5[x5.direction=='retained'].mm_other.sum()/x5[x5.direction=='retained'].aligned_bases.sum():.2f}% for retained reads, raising the whole-MHC rate by {m5.median_rel_diff_pct:+.1f}% / {m15.median_rel_diff_pct:+.1f}% ({m5.n_worse}/24 and {m15.n_worse}/24 libraries worse); {n5:,} / {n15:,} gained reads contradict a confident direct-GRC placement at another MHC locus (HLA-C vs HLA-B, CYP21A2 vs CYP21A1P, DQB1 vs DQB2, DRB1 vs DRB5) and {d5[0]} / {d15[0]} CHM13 HLA-DRB3 reads are written onto GRC HLA-DRB5. "
 f"At the two discordant Table 4 HLA-DQA1 5'UTR SNPs (rs3207966, rs1047985) the pooled derived-read fraction on hs37d5 coordinates goes from {df_('hs37d5','rs3207966'):.2f}/{df_('hs37d5','rs1047985'):.2f} (direct and standard lift) to {df_(arm('hs37d5','nodefer_hd5'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd5'),'rs1047985'):.2f} (hd5) and {df_(arm('hs37d5','nodefer_hd15'),'rs3207966'):.2f}/{df_(arm('hs37d5','nodefer_hd15'),'rs1047985'):.2f} (hd15), native CHM13 {df_('chm13','rs3207966'):.2f}/{df_('chm13','rs1047985'):.2f}.")
json.dump(dict(headline=headline, key_numbers=kn), open("handoff/mhc_nodefer_submit.json", "w"), indent=1)
print("written", ROUT, len(L), "blocks;", len(kn), "key numbers"); print(headline)
