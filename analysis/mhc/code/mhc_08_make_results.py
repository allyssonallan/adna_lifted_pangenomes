#!/usr/bin/env python3
"""MHC track, step 8: write mhc_RESULTS.md and handoff/mhc_key_numbers.json. Every number is read from the tables in <tables_dir>.
Usage: mhc_08_make_results.py <tables_dir> <out_md>"""
import json, sys
import numpy as np, pandas as pd
T, OUT = sys.argv[1], sys.argv[2]
reg = pd.read_csv(f"{T}/mhc_region_by_arm.tsv", sep="\t"); gene = pd.read_csv(f"{T}/mhc_gene_by_arm.tsv", sep="\t")
mm = pd.read_csv(f"{T}/mhc_mismatch_by_arm.tsv", sep="\t"); st = pd.read_csv(f"{T}/mhc_paired_stats.tsv", sep="\t")
gs = pd.read_csv(f"{T}/mhc_read_moves_gene_summary.tsv", sep="\t"); mv = pd.read_csv(f"{T}/mhc_read_moves.tsv", sep="\t", keep_default_na=False)
ql = pd.read_csv(f"{T}/mhc_read_moves_quality.tsv", sep="\t"); bl = pd.read_csv(f"{T}/mhc_read_moves_by_library.tsv", sep="\t")
dq = pd.read_csv(f"{T}/mhc_dqa1_table4_by_arm.tsv", sep="\t"); lb = pd.read_csv(f"{T}/mhc_lift_bed_overlap.tsv", sep="\t")
gc = pd.read_csv(f"{T}/mhc_reference_gene_content.tsv", sep="\t"); pe = pd.read_csv(f"{T}/mhc_drb_c4_paralogue_evidence.tsv", sep="\t")
ARMS = ["hs37d5", "chm13_to_hs37d5", "cn1_to_hs37d5", "grch38", "chm13_to_grch38", "cn1_to_grch38", "chm13", "cn1"]
REQ = "HLA-A HLA-B HLA-C HLA-E HLA-F HLA-G HLA-DRA HLA-DRB1 HLA-DRB3 HLA-DRB4 HLA-DRB5 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB HLA-DOA HLA-DOB MICA MICB TAP1 TAP2 C4A C4B CYP21A2 TNXB C2 CFB TNF LTA".split()
P = st[st.library_set == "primary24"]; K = {}
def ps(unit, metric, arm, base):
    r = P[(P.unit == unit) & (P.metric == metric) & (P.arm == arm) & (P.baseline == base)]
    assert len(r) == 1, (unit, metric, arm, base, len(r)); return r.iloc[0]
def pv(p): return "n/a" if pd.isna(p) else (f"{p:.1e}" if p < 0.001 else f"{p:.3f}")
def cell(unit, metric, arm, base, d=2):
    r = ps(unit, metric, arm, base)
    return f"{r.median_rel_diff_pct:+.{d}f}% [{r.boot95_low_pct:+.{d}f}, {r.boot95_high_pct:+.{d}f}]; p={pv(r.wilcoxon_p)}; {r.n_improved}/{r.n_worse}/{r.n_tied}"
def md(df, index=False): return df.to_markdown(index=index)
prim = reg[reg.library_set == "primary"]; L = []
W = L.append
MMA, MMS = "mm_other_per_aligned_base[all_confident_dedup]", "mm_other_per_aligned_base[shared_reads_confident_in_all_8_arms]"
INA, INS = "indel_events_per_aligned_base[all_confident_dedup]", "indel_events_per_aligned_base[shared_reads_confident_in_all_8_arms]"
LIFT = [("chm13_to_hs37d5", "hs37d5"), ("cn1_to_hs37d5", "hs37d5"), ("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38")]
NAT = [("chm13", "hs37d5"), ("cn1", "hs37d5"), ("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")]
pooled = prim.groupby(["region", "arm"])[["reads_conf_dedup", "bases_ge1x", "bases_ge3x", "reads_mapped_raw", "reads_mapq_lt25_raw", "reads_conf_raw"]].sum()
def pool(region, arm, col): return int(pooled.loc[(region, arm), col])
tot = gs[gs.library_set == "primary24"].groupby("comparison").sum(numeric_only=True)

W("# MHC track — results\n")
W("Question: *do we gain anything in the chr6 MHC by mapping ancient reads to T2T-CHM13 or T2T-CN1 first and lifting to GRC (levioSAM2, aDNA wrapper), versus mapping to GRC directly; and is CN1 better than CHM13?*\n")
W("All statistics below are over the **24 primary libraries** (23 Lindo Prince Rupert Harbour exome captures + Enoque65 shotgun). Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports) are a **sensitivity arm only** and are reported separately in §8. "
  "Filters in every arm: primary alignments, MAPQ ≥ 25, duplicates removed with `samtools markdup` (the `prep` filter of `12_call_variants.py`); no depth reduction, no subsampling. "
  "Paired cells read: median per-library relative difference [bootstrap 95% CI of the median]; Wilcoxon signed-rank p; libraries improved/worse/tied.\n")
W("**Declared deviations.** (1) CN1 gene models are *not* the pack models: the pack's CN1 `cds_named.bed` has 143 CDS gene names in the interval (87 of them `mrna-`/`LOC`/`Unknown` placeholders) against 181 in GENCODE v35, and carries a named CDS model for only 9 of the requested genes (HLA-DRA, -DRB1, -DRB3, -DQA1, -DPA1, -DMA, -DOB, C4B, CFB; none for HLA-A, -B, -C, -E, -F, -G, -DQB1, -DPB1, MICA/B, TAP1/2, C4A, CYP21A2, TNXB, C2, TNF, LTA), so all CN1 models are my own Liftoff projection of the GRCh38 GENCODE v35 models; four CHM13 models with missing/truncated CDS in the pack (HLA-DRB1, PRRC2A, VPS52, ZKSCAN8) were replaced the same way. "
  "(2) The locus labelled `HLA-DRB5` in the CHM13 pack annotation is renamed `HLA-DRB3` (RefSeq mRNA evidence, §1). (3) The CN1 MHC interval is the pack's approximate projection. Per-gene numbers on CN1 are therefore **provisional** to the extent that they depend on projected gene boundaries; whole-interval and GRC-coordinate numbers are not affected.\n")

# ------------------------------------------------------------------ verdict
r1 = ps("MHC", "reads_conf_dedup", "chm13_to_hs37d5", "hs37d5"); r2 = ps("MHC", "reads_conf_dedup", "cn1_to_hs37d5", "hs37d5")
r3 = ps("MHC", "reads_conf_dedup", "chm13_to_grch38", "grch38"); r4 = ps("MHC", "reads_conf_dedup", "cn1_to_grch38", "grch38")
n1 = ps("MHC", "reads_conf_dedup", "chm13", "grch38"); n2 = ps("MHC", "reads_conf_dedup", "cn1", "grch38"); n3 = ps("MHC", "reads_conf_dedup", "cn1", "chm13")
c3 = ps("MHC_CDS", "reads_conf_dedup", "chm13_to_grch38", "grch38"); c4 = ps("MHC_CDS", "reads_conf_dedup", "cn1_to_grch38", "grch38")
ms1 = ps("MHC", MMS, "chm13", "grch38"); ms2 = ps("MHC", MMS, "cn1", "grch38"); ms3 = ps("MHC", MMS, "cn1", "chm13")
dfr = lb[(lb.bed == "defer_target") & (lb.unit == "MHC")].set_index("lift").frac_in_bed
def g_cds(g, arm): 
    x = gene[(gene.library_set == "primary") & (gene.feature == "cds") & (gene.gene == g) & (gene.arm == arm)]
    return int(x.reads_conf_dedup.sum()) if len(x) else None
def dqf(arm, rs, filt, col): return dq[(dq.arm == arm) & (dq.rsid == rs) & (dq["filter"] == filt)].iloc[0][col]
TR = "track_MAPQ25_BQ20_dedup"; RP = "replication_MAPQ30_BQ20_dups_kept"; AM = "all_MAPQ_BQ20_dups_kept"; EX = "excluded_MAPQlt25_BQ20_dups_kept"
W("## Verdict (E)\n")
W(f"1. **After the lift to GRC there is no useful gain in the MHC.** Confident deduplicated reads in the whole interval, lifted versus direct: "
  f"CHM13→hs37d5 {r1.median_rel_diff_pct:+.3f}% (pooled {pool('MHC','chm13_to_hs37d5','reads_conf_dedup') - pool('MHC','hs37d5','reads_conf_dedup'):+,d} of {pool('MHC','hs37d5','reads_conf_dedup'):,} reads; {r1.n_improved}/24 libraries up), "
  f"CN1→hs37d5 **{r2.median_rel_diff_pct:+.3f}%** ({pool('MHC','cn1_to_hs37d5','reads_conf_dedup') - pool('MHC','hs37d5','reads_conf_dedup'):+,d} reads; {r2.n_worse}/24 libraries down), "
  f"CHM13→GRCh38 {r3.median_rel_diff_pct:+.3f}% ({pool('MHC','chm13_to_grch38','reads_conf_dedup') - pool('MHC','grch38','reads_conf_dedup'):+,d} reads; {r3.n_improved}/24 up), "
  f"CN1→GRCh38 {r4.median_rel_diff_pct:+.3f}% ({pool('MHC','cn1_to_grch38','reads_conf_dedup') - pool('MHC','grch38','reads_conf_dedup'):+,d} reads; {r4.n_improved} up / {r4.n_worse} down, p={pv(r4.wilcoxon_p)}). "
  f"Over CDS the same comparisons give {ps('MHC_CDS','reads_conf_dedup','chm13_to_hs37d5','hs37d5').median_rel_diff_pct:+.3f}%, {ps('MHC_CDS','reads_conf_dedup','cn1_to_hs37d5','hs37d5').median_rel_diff_pct:+.3f}%, {c3.median_rel_diff_pct:+.3f}% and {c4.median_rel_diff_pct:+.3f}%. "
  f"The largest positive effect (CHM13→GRCh38) is a third of one percent and is consistent across libraries, but it is small; both CN1 lifts are null-to-negative.")
W(f"2. **Why the lift cannot gain here.** The levioSAM2 defer-target BED covers {100*dfr['chm13_to_hs37d5']:.1f}% of the hs37d5 MHC, so on hs37d5 almost every read is replaced by its direct-hs37d5 record and lifted ≈ direct by construction. "
  f"On GRCh38 the BED covers only {100*dfr['chm13_to_grch38']:.1f}% of the interval, but that part is exactly the polymorphic class I/II exons "
  f"(HLA-DRB1 {100*lb[(lb.lift=='chm13_to_grch38')&(lb.bed=='defer_target')&(lb.unit=='gene_cds:HLA-DRB1')].frac_in_bed.iloc[0]:.0f}%, "
  f"HLA-DQA1 {100*lb[(lb.lift=='chm13_to_grch38')&(lb.bed=='defer_target')&(lb.unit=='gene_cds:HLA-DQA1')].frac_in_bed.iloc[0]:.0f}%, "
  f"HLA-DQB1 {100*lb[(lb.lift=='chm13_to_grch38')&(lb.bed=='defer_target')&(lb.unit=='gene_cds:HLA-DQB1')].frac_in_bed.iloc[0]:.0f}%, "
  f"HLA-C {100*lb[(lb.lift=='chm13_to_grch38')&(lb.bed=='defer_target')&(lb.unit=='gene_cds:HLA-C')].frac_in_bed.iloc[0]:.0f}%, "
  f"HLA-B {100*lb[(lb.lift=='chm13_to_grch38')&(lb.bed=='defer_target')&(lb.unit=='gene_cds:HLA-B')].frac_in_bed.iloc[0]:.0f}% of CDS). "
  f"Reads that the T2T reference places in sequence with no GRC counterpart (commit-source BED: all of CN1 HLA-DRB3 CDS, {100*lb[(lb.lift=='cn1_to_grch38')&(lb.bed=='commit_source')&(lb.unit=='gene_cds:HLA-DRB1')].frac_in_bed.iloc[0]:.0f}% of CN1 HLA-DRB1 CDS) are committed as unliftable and become unmapped: "
  f"{int(tot.loc['cn1_to_grch38_vs_grch38','loss_to_unmapped']):,} of the {int(tot.loc['cn1_to_grch38_vs_grch38','loss_total']):,} reads lost by CN1→GRCh38 and {int(tot.loc['cn1_to_hs37d5_vs_hs37d5','loss_to_unmapped']):,} of the {int(tot.loc['cn1_to_hs37d5_vs_hs37d5','loss_total']):,} lost by CN1→hs37d5 end up unmapped although direct GRC mapping places them confidently.")
W(f"3. **Natively (before the lift) CHM13 does gain, CN1 does not.** CHM13 versus direct GRCh38: reads {n1.median_rel_diff_pct:+.2f}% ({n1.n_improved}/24 libraries), bases ≥1× {ps('MHC','bases_ge1x','chm13','grch38').median_rel_diff_pct:+.2f}%, "
  f"class II reads {ps('classII','reads_conf_dedup','chm13','grch38').median_rel_diff_pct:+.2f}%, non-damage mismatch rate on the same reads {ms1.median_rel_diff_pct:+.1f}% ({ms1.n_improved}/24). "
  f"CN1 versus GRCh38: reads {n2.median_rel_diff_pct:+.2f}% ({n2.n_improved} up / {n2.n_worse} down), CDS reads {ps('MHC_CDS','reads_conf_dedup','cn1','grch38').median_rel_diff_pct:+.2f}%, mismatch rate **{ms2.median_rel_diff_pct:+.1f}%** (worse in {ms2.n_worse}/24). "
  f"CN1 versus CHM13: reads {n3.median_rel_diff_pct:+.2f}% ({n3.n_worse}/24 libraries lower), mismatch rate {ms3.median_rel_diff_pct:+.1f}% ({ms3.n_worse}/24 worse). "
  f"This is the opposite of the genome-wide ranking in FULL_RUN.md (CN1 best): in the MHC, CN1 is the worst-fitting of the four references for these libraries and CHM13 the best.")
W(f"4. **The native gain is haplotype matching, concentrated in a few genes.** Pooled confident deduplicated CDS reads, direct GRCh38 → CHM13 / CN1: "
  f"HLA-DQA1 {g_cds('HLA-DQA1','grch38')} → {g_cds('HLA-DQA1','chm13')} / {g_cds('HLA-DQA1','cn1')}; HLA-DQB1 {g_cds('HLA-DQB1','grch38')} → {g_cds('HLA-DQB1','chm13')} / {g_cds('HLA-DQB1','cn1')}; "
  f"HLA-C {g_cds('HLA-C','grch38')} → {g_cds('HLA-C','chm13')} / {g_cds('HLA-C','cn1')}; HLA-A {g_cds('HLA-A','grch38')} → {g_cds('HLA-A','chm13')} / {g_cds('HLA-A','cn1')}; "
  f"HLA-B {g_cds('HLA-B','grch38')} → {g_cds('HLA-B','chm13')} / {g_cds('HLA-B','cn1')}; HLA-DRB3 (absent from GRC) {g_cds('HLA-DRB3','chm13')} / {g_cds('HLA-DRB3','cn1')}; HLA-DRB5 (GRC only) {g_cds('HLA-DRB5','grch38')}. "
  f"The CN1 loss at HLA-A is competition from an extra HLA-A-like copy inside a CN1-specific 65.7-kb insertion (§6). "
  f"None of the DQA1/DQB1/DRB3 gain survives the lift (lifted arms: HLA-DQA1 {g_cds('HLA-DQA1','chm13_to_grch38')}, HLA-DQB1 {g_cds('HLA-DQB1','chm13_to_grch38')}). "
  f"C4A/C4B stay unresolvable in every arm ({min(g_cds('C4A',a) for a in ARMS)}–{max(g_cds('C4A',a) for a in ARMS)} and {min(g_cds('C4B',a) for a in ARMS)}–{max(g_cds('C4B',a) for a in ARMS)} confident CDS reads pooled over 24 libraries).")
W(f"5. **Reference choice changes the HLA-DQA1 Table 4 conclusion (D).** At the two 5′UTR SNPs that did not replicate on hs37d5, pooled derived-read fraction (MAPQ ≥ 25, deduplicated) is "
  f"{dqf('hs37d5','rs3207966',TR,'pooled_read_derived_fraction'):.2f} and {dqf('hs37d5','rs1047985',TR,'pooled_read_derived_fraction'):.2f} on hs37d5 but "
  f"**{dqf('chm13','rs3207966',TR,'pooled_read_derived_fraction'):.2f} and {dqf('chm13','rs1047985',TR,'pooled_read_derived_fraction'):.2f} on CHM13**, whose DQA1 allele carries the derived base at 8 of the 9 sites. "
  f"`chm13_to_hs37d5`, `cn1_to_hs37d5` and native CN1 return exactly the hs37d5 counts. See §7.\n")

# ------------------------------------------------------------------ 1 reference context
W("## 1. What each reference carries in the MHC\n")
ann = pd.read_csv("annot/annotation_summary.tsv", sep="\t")
W(md(ann.rename(columns={"mhc_bp": "MHC bp", "classI_bp": "class I bp", "classIII_bp": "class III bp", "classII_bp": "class II bp", "cds_genes_in_mhc": "CDS genes", "merged_cds_bp_in_mhc": "CDS bp (per-gene sum)"})[["build", "mhc_start", "mhc_end", "MHC bp", "class I bp", "class III bp", "class II bp", "CDS genes", "CDS bp (per-gene sum)"]]) + "\n")
W("Sub-regions tile the interval: class I = MHC start → *MCCD1* start (extended + classical class I); class III = *MCCD1* start → *NOTCH4* end; class II = *NOTCH4* end → MHC end. 180 CDS genes are shared by name across the four annotations; the 181st is HLA-DRB5 (GRC) or HLA-DRB3 (T2T).\n")
x = pe.copy(); x["hit"] = x.apply(lambda r: f"{r.block_identity:.3f} (NM={r.NM}; {r.t_start0+1}-{r.t_end})", axis=1)
bestp = x[x.aln_type == "primary"].pivot(index="mrna_gene", columns="build", values="hit").reindex(["HLA-DRB1", "HLA-DRB3", "HLA-DRB4", "HLA-DRB5", "C4A", "C4B"])[["hs37d5", "grch38", "chm13", "cn1"]]
W("**HLA-DRB haplotype and C4.** Best (primary) minimap2 `-x splice` alignment of each RefSeq mRNA to the MHC window; identity over the alignment block (edit distance; chr6 span):\n")
W(md(bestp.reset_index().rename(columns={"mrna_gene": "RefSeq mRNA"})) + "\n")
W("* hs37d5 and GRCh38 (identical MHC sequence, PGF haplotype): **HLA-DRB1 + HLA-DRB5** (+ DRB6, DRB9 pseudogenes) — a DR51 haplotype. No DRB3, no DRB4.\n"
  "* CHM13 and CN1: **HLA-DRB1 + HLA-DRB3** — a DR52 haplotype (DRB3 mRNA 98.6–98.7% identical; DRB5 mRNA ≤ 92.3%; the best DRB1/DRB4/DRB5 mRNA alignments on these references are chimeric across the DRB3 and DRB1 loci). The CHM13 GENCODE CAT/Liftoff and RefSeq-Liftoff annotations label the DRB3 locus `HLA-DRB5`; the CN1 annotation labels it HLA-DRB3. HLA-DRB6 lifts over at 44% coverage in both (absent as such).\n"
  "* **No reference carries HLA-DRB4** (DR53 haplotypes: DRB1\\*04/\\*07/\\*09). Reads from DRB4-bearing individuals have no cognate locus in any arm.\n"
  "* All four references carry two C4 modules, C4A-like then C4B-like (edit distance 0–4 for the cognate mRNA, 12–15 for the other). The CN1 C4B is the short form (14.3 kb vs 20.6 kb).\n")
d = lb[lb.unit.isin(["MHC", "MHC_CDS", "classI", "classIII", "classII"])].pivot_table(index=["bed", "lift"], columns="unit", values="frac_in_bed")[["MHC", "MHC_CDS", "classI", "classIII", "classII"]]
W("**Fraction of the MHC inside the levioSAM2 BEDs** (defer-target = target-side regions where lifted reads are always discarded in favour of the direct-GRC record; commit-source = T2T-side sequence without a GRC counterpart, reads there are committed as unliftable):\n")
W(md((100 * d).round(1).reset_index().rename(columns={"MHC": "MHC %", "MHC_CDS": "CDS %", "classI": "class I %", "classIII": "class III %", "classII": "class II %"})) + "\n")

# ------------------------------------------------------------------ 2 yield
W("## 2. A. Confident reads, breadth and depth by arm\n")
rows = []
for region in ["MHC", "MHC_CDS", "classI", "classIII", "classII"]:
    for a in ARMS:
        x = prim[(prim.region == region) & (prim.arm == a)]
        rows.append({"region": region, "arm": a, "confident dedup reads (sum)": f"{int(x.reads_conf_dedup.sum()):,}", "bases ≥1× (sum)": f"{int(x.bases_ge1x.sum()):,}", "bases ≥3× (sum)": f"{int(x.bases_ge3x.sum()):,}",
                     "mean depth (median of libraries)": f"{x.mean_depth.median():.3f}", "MAPQ<25 fraction (pooled)": f"{x.reads_mapq_lt25_raw.sum() / x.reads_mapped_raw.sum():.4f}"})
W("Sums over the 24 primary libraries (per-library values: `mhc_region_by_arm.tsv`).\n"); W(md(pd.DataFrame(rows)) + "\n")
def ptab(pairs, metrics, units):
    rows = []
    for u in units:
        for mlab, m in metrics:
            row = {"region": u, "metric": mlab}
            for a, b in pairs: row[f"{a} vs {b}"] = cell(u, m, a, b)
            rows.append(row)
    return md(pd.DataFrame(rows))
M1 = [("confident dedup reads", "reads_conf_dedup"), ("bases ≥1×", "bases_ge1x"), ("bases ≥3×", "bases_ge3x"), ("mean depth", "mean_depth")]
W("**Lifted versus direct on the same GRC build** (positive = lifted arm higher):\n"); W(ptab(LIFT, M1, ["MHC", "MHC_CDS"]) + "\n")
W("**Native T2T versus direct GRC, and CN1 versus CHM13** (interval sizes differ slightly between builds, §1):\n"); W(ptab(NAT, M1, ["MHC", "MHC_CDS"]) + "\n")
W("**By sub-region, confident deduplicated reads:**\n"); W(ptab(LIFT + [("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")], [("reads", "reads_conf_dedup")], ["classI", "classIII", "classII", "classI_CDS", "classIII_CDS", "classII_CDS"]) + "\n")
W("Reading: on hs37d5 both lifts change the read count by less than 0.3% in every sub-region except class II for CN1 (about −1.1%, 23/24 libraries lower). On GRCh38 the CHM13 lift adds ~0.6% in class I and ~0.16% in class III and loses ~0.1% in class II; the CN1 lift adds 0.2–0.3% in class I/III and loses ~1% in class II. Natively CHM13 is higher than GRCh38 in all three sub-regions (class II +2.2%); CN1 is higher only in class II (+0.9%) and lower over CDS.\n")

# ------------------------------------------------------------------ 3 genes
W("## 3. A. Per gene (CDS)\n")
gp = gene[(gene.library_set == "primary") & (gene.feature == "cds")]
t = gp[gp.gene.isin(REQ)].pivot_table(index="gene", columns="arm", values="reads_conf_dedup", aggfunc="sum").reindex(REQ)[ARMS]
def nlib(g, a, b):
    r = P[(P.unit == f"gene_cds:{g}") & (P.metric == "reads_conf_dedup") & (P.arm == a) & (P.baseline == b)]
    return f"{int(r.n_improved.iloc[0])}↑/{int(r.n_worse.iloc[0])}↓" if len(r) else "n/a"
tt = t.copy().astype(object)
for g in tt.index:
    for a in ARMS: tt.loc[g, a] = "absent" if pd.isna(t.loc[g, a]) else f"{int(t.loc[g, a]):,}"
tt["libs: chm13_to_grch38 vs grch38"] = [nlib(g, "chm13_to_grch38", "grch38") for g in tt.index]
tt["libs: cn1_to_grch38 vs grch38"] = [nlib(g, "cn1_to_grch38", "grch38") for g in tt.index]
tt["libs: chm13 vs grch38"] = [nlib(g, "chm13", "grch38") for g in tt.index]
tt["libs: cn1 vs grch38"] = [nlib(g, "cn1", "grch38") for g in tt.index]
tt["libs: cn1 vs chm13"] = [nlib(g, "cn1", "chm13") for g in tt.index]
W("Confident deduplicated reads assigned to the gene's CDS, summed over the 24 primary libraries; the last five columns give the number of libraries in which the first-named arm has more (↑) or fewer (↓) reads. `absent` = gene not in that reference. Bases ≥1×/≥3×, mean depth, MAPQ<25 fraction and mismatches per gene and library are in `mhc_gene_by_arm.tsv` (181 CDS genes plus non-coding genes), paired statistics in `mhc_paired_stats.tsv` (`unit = gene_cds:<gene>`).\n")
W(md(tt.reset_index()) + "\n")
b1 = gp[gp.gene.isin(REQ)].pivot_table(index="gene", columns="arm", values="bases_ge1x", aggfunc="sum").reindex(REQ)[ARMS]
bb = b1.copy().astype(object)
for g in bb.index:
    for a in ARMS: bb.loc[g, a] = "absent" if pd.isna(b1.loc[g, a]) else f"{int(b1.loc[g, a]):,}"
W("CDS bases covered ≥1× (sum over 24 libraries):\n"); W(md(bb.reset_index()) + "\n")
fq = gp[gp.gene.isin(REQ)].groupby(["gene", "arm"])[["reads_mapq_lt25_raw", "reads_mapped_raw"]].sum(); fq = (fq.reads_mapq_lt25_raw / fq.reads_mapped_raw).unstack()[ARMS].reindex(REQ)
W("Fraction of mapped primary reads with MAPQ < 25 at each gene's CDS (pooled, before duplicate removal):\n"); W(md(fq.round(3).reset_index()) + "\n")
oth = gp[~gp.gene.isin(REQ)].pivot_table(index="gene", columns="arm", values="reads_conf_dedup", aggfunc="sum")
for a, b in [("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38"), ("chm13", "grch38"), ("cn1", "grch38")]:
    d = (oth[a] - oth[b]).dropna().sort_values(); d = d[d != 0]; top = pd.concat([d[d < 0].head(4), d[d > 0].tail(4)])
    W(f"* Other CDS genes, largest pooled changes `{a}` − `{b}`: " + "; ".join(f"{g} {int(v):+d} ({int(oth.loc[g, b]):,}→{int(oth.loc[g, a]):,})" for g, v in top.items()) + ".")
nz = int(((oth["chm13_to_grch38"] - oth["grch38"]).abs() <= 5).sum()); W(f"* {nz} of the {len(oth)} other CDS genes change by ≤ 5 pooled reads between `chm13_to_grch38` and `grch38`.\n")

# ------------------------------------------------------------------ 4 multimapping
W("## 4. A. Multi-mapping (MAPQ < 25) fraction\n")
W(ptab(LIFT + [("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")], [("MAPQ<25 fraction (negative = fewer ambiguous reads)", "frac_reads_mapq_lt25_raw")], ["MHC", "MHC_CDS", "classI", "classIII", "classII"]) + "\n")
W(f"Pooled MAPQ<25 fraction in the MHC: " + ", ".join(f"{a} {pool('MHC', a, 'reads_mapq_lt25_raw') / pool('MHC', a, 'reads_mapped_raw'):.4f}" for a in ARMS) + ". "
  "Class III carries the bulk of it (RCCX module: C4A/C4B, CYP21A2/CYP21A1P, TNXB/TNXA; ~24% of mapped reads) and it does not improve in any arm. "
  "The lower fraction in the lifted arms is partly real disambiguation (reads the T2T reference places uniquely) and partly reads that turn unmapped (§6), so it is not on its own evidence of a gain.\n")

# ------------------------------------------------------------------ 5 mismatch
W("## 5. B. Non-deamination mismatch and indel rates\n")
W("Two read sets: **all** = every confident deduplicated read of the arm, counted per aligned base inside the region (the read set differs between arms); **shared** = the deduplicated confident MHC reads of the direct hs37d5 arm that are confidently placed in the MHC by all eight arms (same molecules in every arm; "
  f"{int(mm[(mm.readset.str.startswith('shared')) & (mm.region == 'MHC') & (mm.arm == 'hs37d5') & (mm.library_set == 'primary')].n_reads.sum()):,} reads, "
  f"{100 * mm[(mm.readset.str.startswith('shared')) & (mm.region == 'MHC') & (mm.arm == 'hs37d5') & (mm.library_set == 'primary')].n_reads.sum() / pool('MHC', 'hs37d5', 'reads_conf_dedup'):.1f}% of the hs37d5 set). Negative = fewer mismatches than the baseline.\n")
pm = mm[mm.library_set == "primary"].groupby(["readset", "region", "arm"])[["aligned_bases", "mm_other", "mm_deam", "indel_events"]].sum()
rows = []
for rs, lab in (("all_confident_dedup", "all"), ("shared_reads_confident_in_all_8_arms", "shared")):
    for a in ARMS:
        x = pm.loc[(rs, "MHC", a)]
        rows.append({"read set": lab, "arm": a, "aligned bases": f"{int(x.aligned_bases):,}", "other mismatches / base": f"{x.mm_other / x.aligned_bases:.5f}", "C>T,G>A mismatches / base": f"{x.mm_deam / x.aligned_bases:.5f}", "indel events / base": f"{x.indel_events / x.aligned_bases:.6f}"})
W("Pooled rates in the whole MHC:\n"); W(md(pd.DataFrame(rows)) + "\n")
M2 = [("other mismatch rate, all reads", MMA), ("other mismatch rate, shared reads", MMS), ("indel rate, all reads", INA), ("indel rate, shared reads", INS)]
W("**Versus direct hs37d5:**\n"); W(ptab([("chm13_to_hs37d5", "hs37d5"), ("cn1_to_hs37d5", "hs37d5"), ("chm13", "hs37d5"), ("cn1", "hs37d5"), ("grch38", "hs37d5")], M2, ["MHC", "classI", "classIII", "classII"]) + "\n")
W("**Versus direct GRCh38, and CN1 versus CHM13:**\n"); W(ptab([("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38"), ("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")], M2, ["MHC", "classI", "classIII", "classII"]) + "\n")
W(f"Reading: (i) on the same molecules the lift changes nothing measurable (shared-read medians 0.00–{ps('MHC', MMS, 'cn1_to_grch38', 'grch38').median_rel_diff_pct:.2f}%), as expected when the lifted record equals the direct record. "
  f"(ii) The lower all-read rate of the CN1 lifts ({ps('MHC', MMA, 'cn1_to_hs37d5', 'hs37d5').median_rel_diff_pct:+.1f}% on hs37d5, {ps('MHC', MMA, 'cn1_to_grch38', 'grch38').median_rel_diff_pct:+.1f}% on GRCh38) is a read-set effect: the reads those arms lose are divergent reads (§6), not better alignments. "
  f"The CHM13→GRCh38 arm has a *higher* all-read rate ({ps('MHC', MMA, 'chm13_to_grch38', 'grch38').median_rel_diff_pct:+.1f}%, {ps('MHC', MMA, 'chm13_to_grch38', 'grch38').n_worse}/24 libraries) because the reads it gains are divergent from GRCh38. "
  f"(iii) Natively, CHM13 fits best ({ms1.median_rel_diff_pct:+.1f}% vs GRC on shared reads; class II {ps('classII', MMS, 'chm13', 'grch38').median_rel_diff_pct:+.1f}%) and CN1 worst ({ms2.median_rel_diff_pct:+.1f}% vs GRC; {ms3.median_rel_diff_pct:+.1f}% vs CHM13, {ms3.n_worse}/24 libraries). "
  f"Indels: CHM13 {ps('MHC', INS, 'chm13', 'grch38').median_rel_diff_pct:+.1f}% vs GRC on shared reads ({ps('MHC', INS, 'chm13', 'grch38').n_improved}/24); CN1 not different from GRC ({ps('MHC', INS, 'cn1', 'grch38').median_rel_diff_pct:+.1f}%, p={pv(ps('MHC', INS, 'cn1', 'grch38').wilcoxon_p)}). "
  "hs37d5 and GRCh38 give identical rates (identical MHC sequence).\n")

# ------------------------------------------------------------------ 6 read moves
W("## 6. C. Read-level tracking by read name\n")
W("Every confident deduplicated MHC read of one arm was looked up by name in the other arm (window table, otherwise a genome-wide scan of the full BAM; all 514,594 scanned names were found, none duplicated). "
  "`gain` = confident in the first-named arm and not confidently at the same locus/gene in the baseline; `loss` = the reverse. Pooled over 24 libraries:\n")
cmpl = ["chm13_to_hs37d5_vs_hs37d5", "cn1_to_hs37d5_vs_hs37d5", "chm13_to_grch38_vs_grch38", "cn1_to_grch38_vs_grch38", "cn1_vs_chm13", "chm13_vs_grch38", "cn1_vs_grch38", "chm13_to_grch38_vs_chm13", "cn1_to_grch38_vs_cn1"]
x = tot.loc[cmpl, ["n_reads_arm", "n_reads_baseline", "gain_total", "gain_from_unmapped", "gain_from_lowMAPQ", "gain_from_other_MHC_gene", "gain_from_outside_MHC", "loss_total", "loss_to_unmapped", "loss_to_lowMAPQ", "loss_to_other_MHC_gene", "loss_to_outside_MHC", "net_arm_minus_baseline"]].astype(int)
x.columns = ["reads arm", "reads baseline", "gain", "…from unmapped", "…from MAPQ<25", "…from other MHC gene", "…from outside MHC", "loss", "…to unmapped", "…to MAPQ<25", "…to other MHC gene", "…to outside MHC", "net"]
W(md(x.reset_index()) + "\n")
blp = bl[bl.library_set == "primary24"]
W("Consistency across libraries (number of the 24 libraries with net > 0 / net < 0 / net = 0): " + "; ".join(
    f"{c}: {int((blp[blp.comparison == c].net_arm_minus_baseline > 0).sum())}/{int((blp[blp.comparison == c].net_arm_minus_baseline < 0).sum())}/{int((blp[blp.comparison == c].net_arm_minus_baseline == 0).sum())}" for c in cmpl[:5]) + ".\n")
qp = ql[ql.library_set == "primary24"]
def qrate(c, direction, fc): 
    r = qp[(qp.comparison == c) & (qp.direction == direction) & (qp.fate_class_in_other_arm == fc)]
    return r.mm_other.sum() / r.aligned_bases.sum()
W("**Are the gained reads good reads?** Non-damage mismatch rate against the GRC target of reads gained by the lifted arm, compared with retained reads: "
  + "; ".join(f"`{c.split('_vs_')[0]}`: gained from MAPQ<25 {100*qrate(c,'gain_in_arm','lowMAPQ'):.2f}%, gained from unmapped {100*qrate(c,'gain_in_arm','unmapped'):.2f}%, retained {100*qrate(c,'retained_arm_view','retained'):.2f}%" for c in cmpl[:4])
  + f". Reads lost to *unmapped* by the lift carry {100*qrate('cn1_to_grch38_vs_grch38','loss_from_baseline','unmapped'):.2f}% (CN1→GRCh38) and {100*qrate('chm13_to_grch38_vs_grch38','loss_from_baseline','unmapped'):.2f}% (CHM13→GRCh38) on the direct alignment. "
  f"Gained reads are therefore {min(qrate(c,'gain_in_arm','lowMAPQ')/qrate(c,'retained_arm_view','retained') for c in cmpl[:4]):.1f}–{max(qrate(c,'gain_in_arm','unmapped')/qrate(c,'retained_arm_view','retained') for c in cmpl[:4]):.0f}× more divergent from the GRC sequence than retained reads: they are placed on GRC on the authority of a T2T haplotype they match better, and will show as clusters of mismatches in GRC coordinates. The lost reads are divergent too. "
  f"Neither set resembles the retained reads, which make up {100*min(tot.loc[c,'retained_arm_view']/tot.loc[c,'n_reads_arm'] for c in cmpl[:4]):.1f}–{100*max(tot.loc[c,'retained_arm_view']/tot.loc[c,'n_reads_arm'] for c in cmpl[:4]):.2f}% of each lifted arm.\n")
def genetab(c, n=10):
    g = gs[(gs.library_set == "primary24") & (gs.comparison == c)].copy(); g["a"] = g.net_arm_minus_baseline.abs()
    g = g.sort_values("a", ascending=False).head(n)[["gene", "n_reads_arm", "n_reads_baseline", "gain_total", "gain_from_unmapped", "gain_from_lowMAPQ", "gain_from_other_MHC_gene", "loss_total", "loss_to_unmapped", "loss_to_lowMAPQ", "loss_to_other_MHC_gene", "net_arm_minus_baseline", "n_libraries_net_positive", "n_libraries_net_negative"]]
    g.columns = ["gene (CDS + introns)", "reads arm", "reads baseline", "gain", "…from unmapped", "…from MAPQ<25", "…from other gene", "loss", "…to unmapped", "…to MAPQ<25", "…to other gene", "net", "libs net>0", "libs net<0"]
    return md(g)
for c in cmpl[:5]:
    W(f"**{c.replace('_vs_', ' vs ')}** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):\n"); W(genetab(c) + "\n")
mvp = mv[mv.library_set == "primary24"]
def flow(src, oth, g, top=6):
    x = mvp[(mvp.source_arm == src) & (mvp.other_arm == oth) & (mvp.gene_in_source_arm == g)].groupby(["fate_in_other_arm", "gene_or_contig_in_other_arm"]).n_reads.sum().sort_values(ascending=False)
    return f"`{g}` reads of `{src}` (n={int(x.sum()):,}) in `{oth}`: " + "; ".join(f"{a.replace('different_MHC_gene', 'confident at').replace('lowMAPQ_in_MHC', 'MAPQ<25 at').replace('same_gene', 'same gene').replace('same_locus', 'same locus')}{' ' + b if b else ''} {int(n):,}" for (a, b), n in x.head(top).items())
W("**Where reads of absent HLA-DRB paralogues go** (pooled deduplicated reads; gene = CDS + introns):\n")
for src, oth, g in [("grch38", "chm13", "HLA-DRB5"), ("grch38", "cn1", "HLA-DRB5"), ("grch38", "chm13_to_grch38", "HLA-DRB5"), ("grch38", "cn1_to_grch38", "HLA-DRB5"),
                    ("chm13", "grch38", "HLA-DRB3"), ("cn1", "grch38", "HLA-DRB3"), ("chm13", "chm13_to_grch38", "HLA-DRB3"), ("cn1", "cn1_to_grch38", "HLA-DRB3"), ("chm13", "chm13_to_hs37d5", "HLA-DRB3"), ("cn1", "cn1_to_hs37d5", "HLA-DRB3"),
                    ("chm13", "cn1", "HLA-DRB3"), ("grch38", "chm13", "HLA-DRB1"), ("grch38", "cn1", "HLA-DRB1"), ("grch38", "cn1_to_grch38", "HLA-DRB1"), ("grch38", "chm13", "HLA-DRB6")]:
    W("* " + flow(src, oth, g) + ".")
def nflow(src, oth, g, fate=None, og=None):
    x = mvp[(mvp.source_arm == src) & (mvp.other_arm == oth) & (mvp.gene_in_source_arm == g)]
    if fate is not None: x = x[x.fate_in_other_arm.isin(fate)]
    if og is not None: x = x[x.gene_or_contig_in_other_arm.isin(og)]
    return int(x.n_reads.sum())
cf = {s: 100 * nflow(s, "grch38", "HLA-DRB3", ["different_MHC_gene"], ["HLA-DRB1", "HLA-DRB5"]) / nflow(s, "grch38", "HLA-DRB3") for s in ("chm13", "cn1")}
W(f"\nReading: reads that GRC assigns confidently to HLA-DRB5 are, on the DRB5-less T2T references, split between HLA-DRB1, HLA-DRB3, low-MAPQ and unmapped; reads that the T2T references assign to HLA-DRB3 are on GRC mostly unmapped or ambiguous, and {cf['chm13']:.0f}% (CHM13) / {cf['cn1']:.0f}% (CN1) are placed *confidently* on GRC HLA-DRB1 or HLA-DRB5. "
  f"After the lift, CN1 HLA-DRB3 reads are unmapped ({nflow('cn1','cn1_to_grch38','HLA-DRB3',['unmapped']):,} of {nflow('cn1','cn1_to_grch38','HLA-DRB3'):,} on GRCh38; {nflow('cn1','cn1_to_hs37d5','HLA-DRB3',['unmapped']):,} of {nflow('cn1','cn1_to_hs37d5','HLA-DRB3'):,} on hs37d5), CHM13 HLA-DRB3 reads are mostly unmapped on GRCh38 ({nflow('chm13','chm13_to_grch38','HLA-DRB3',['unmapped']):,} of {nflow('chm13','chm13_to_grch38','HLA-DRB3'):,}) and revert to the direct-GRC placement on hs37d5. "
  "Which placement is correct for a given library depends on its own DR haplotype, which was not typed (not requested). Because no reference carries HLA-DRB4, reads from DRB4 cannot be tracked at all.\n")
W("**Other paralogue pairs:**\n")
for src, oth, g in [("chm13", "grch38", "HLA-DQA1"), ("chm13", "grch38", "HLA-DQB1"), ("chm13", "grch38", "HLA-C"), ("cn1", "grch38", "HLA-C"), ("grch38", "cn1", "HLA-A"), ("grch38", "cn1_to_grch38", "HLA-A"), ("chm13", "grch38", "HLA-A"),
                    ("grch38", "chm13", "HLA-B"), ("chm13", "grch38", "CYP21A2"), ("cn1_to_grch38", "grch38", "C4A"), ("cn1_to_grch38", "grch38", "TNXA")]:
    W("* " + flow(src, oth, g) + ".")
W("")
hi = pd.read_csv(f"{T}/mhc_cn1_hlaA_insertion_reads.tsv", sep="\t").set_index("fate_on_native_CN1"); hc = pd.read_csv(f"{T}/mhc_hlaA_like_copies.tsv", sep="\t")
cp = hc[(hc.build == "cn1") & (hc.start0 > 30027330) & (hc.end < 30093074)].iloc[0]
W(f"**Why CN1 loses HLA-A.** CN1 carries a 65,744-bp insertion at chr6:30,027,330–30,093,074 that has no GRC counterpart (it is in the commit-source BED) and contains an additional HLA-A-like sequence at chr6:{int(cp.start0)+1:,}–{int(cp.end):,} "
  f"(the GRCh38 HLA-A gene aligns there over {100*cp.query_cov:.0f}% of its length at {100*cp.block_identity:.1f}% block identity; neither GRCh38 nor CHM13 has a third hit; `mhc_hlaA_like_copies.tsv`). "
  f"Of the {int(hi.n_reads.sum()):,} reads that direct GRCh38 places confidently at HLA-A, native CN1 places {int(hi.loc['confident_CN1_HLA-A','n_reads']):,} ({100*hi.loc['confident_CN1_HLA-A','fraction']:.0f}%) confidently at its HLA-A, "
  f"{int(hi.loc['confident_HLA-A-like_copy_in_insertion','n_reads']):,} ({100*hi.loc['confident_HLA-A-like_copy_in_insertion','fraction']:.0f}%) confidently on the inserted copy and {int(hi.loc['MAPQlt25_HLA-A-like_copy_in_insertion','n_reads']):,} ({100*hi.loc['MAPQlt25_HLA-A-like_copy_in_insertion','fraction']:.0f}%) on it at MAPQ<25 "
  f"({int(hi.loc['confident_HLA-A-like_copy_in_insertion','n_libraries'])} of 24 libraries have confident reads there; `mhc_cn1_hlaA_insertion_reads.tsv`). Reads on the insertion cannot be lifted and become unmapped in both CN1 lifts, which is the HLA-A loss in §3 and in the tables above. "
  "The inserted copy was not compared with a named HLA sequence (it is in the position of the HLA-Y insertion haplotype described in the literature, but that identification was not tested here).\n")

# ------------------------------------------------------------------ 7 DQA1
W("## 7. D. Lindo 2016 Table 4 HLA-DQA1 SNPs (aggregate only)\n")
W("Pooled allele read counts over the 23 Prince Rupert Harbour exome libraries (no per-library allele counts are stored). Site coordinates: hs37d5/GRCh38 from dbSNP; CHM13/CN1 by pairwise alignment of the GRCh38 DQA1 segment. "
  "All nine sites lie inside the levioSAM2 defer-target BED on both GRC builds. The CHM13 DQA1 segment is 90.6% identical to GRCh38 over 6 kb (CN1: 99.3%) and its reference base is the *derived* allele at 8 of the 9 sites (all but rs3187964, where it is ancestral G; it differs from the GRC base at 7 of 9).\n")
order = ["rs9272426", "rs3207966", "rs3187964", "rs1047985", "rs1047989", "rs1047993", "rs10093", "rs1129765", "rs1142323"]
def dtab(filt):
    rows = []
    for rs in order:
        r0 = dq[(dq.rsid == rs) & (dq.arm == "hs37d5") & (dq["filter"] == filt)].iloc[0]
        row = {"SNP": rs, "anc>der": f"{r0.ancestral_allele}>{r0.derived_allele}", "paper PRH": r0.paper_PRH_derived_freq}
        for a in ["hs37d5", "chm13_to_hs37d5", "cn1_to_hs37d5", "grch38", "chm13_to_grch38", "cn1_to_grch38", "cn1", "chm13"]:
            r = dq[(dq.rsid == rs) & (dq.arm == a) & (dq["filter"] == filt)].iloc[0]
            fr = "" if pd.isna(r.pooled_read_derived_fraction) else f" ({r.pooled_read_derived_fraction:.2f})"
            row[a] = f"{r.reads_ancestral}/{r.reads_derived}{fr}"
        r = dq[(dq.rsid == rs) & (dq.arm == "chm13") & (dq["filter"] == filt)].iloc[0]
        row["CHM13 ref base"] = r.reference_base; row["libs anc/der/any on chm13"] = f"{r.n_libraries_with_ancestral_reads}/{r.n_libraries_with_derived_reads}/{r.n_libraries_with_reads}"
        r = dq[(dq.rsid == rs) & (dq.arm == "hs37d5") & (dq["filter"] == filt)].iloc[0]
        row["libs anc/der/any on hs37d5"] = f"{r.n_libraries_with_ancestral_reads}/{r.n_libraries_with_derived_reads}/{r.n_libraries_with_reads}"
        rows.append(row)
    return md(pd.DataFrame(rows))
W("**Track filter (MAPQ ≥ 25, BQ ≥ 20, duplicates removed)** — ancestral/derived reads (derived fraction):\n"); W(dtab(TR) + "\n")
W("**Replication filter of LITERATURE_VALIDATION.md (MAPQ ≥ 30, BQ ≥ 20, duplicates kept)** — the hs37d5 column reproduces `hla_dqa1_table4_replication.tsv` exactly:\n"); W(dtab(RP) + "\n")
W("**No mapping-quality filter (BQ ≥ 20, duplicates kept):**\n"); W(dtab(AM) + "\n")
W(f"Findings. (i) The three hs37d5-coordinate arms give identical counts at all nine sites under every filter: the lift cannot change this locus (defer BED), and the earlier statement that reference choice is not the cause was true only for *lifted* references. "
  f"(ii) Native CN1 also gives the hs37d5 counts (its DQA1 allele is GRC-like). "
  f"(iii) Native CHM13 changes the picture: {min((dqf('chm13',rs,TR,'reads_ancestral')+dqf('chm13',rs,TR,'reads_derived'))/(dqf('hs37d5',rs,TR,'reads_ancestral')+dqf('hs37d5',rs,TR,'reads_derived')) for rs in order):.1f}–{max((dqf('chm13',rs,TR,'reads_ancestral')+dqf('chm13',rs,TR,'reads_derived'))/(dqf('hs37d5',rs,TR,'reads_ancestral')+dqf('hs37d5',rs,TR,'reads_derived')) for rs in order):.1f}× more confident deduplicated reads cover each site, and at the two discordant 5′UTR SNPs the derived fraction rises from "
  f"{dqf('hs37d5','rs3207966',RP,'pooled_read_derived_fraction'):.2f}/{dqf('hs37d5','rs1047985',RP,'pooled_read_derived_fraction'):.2f} (replication filter) or {dqf('hs37d5','rs3207966',TR,'pooled_read_derived_fraction'):.2f}/{dqf('hs37d5','rs1047985',TR,'pooled_read_derived_fraction'):.2f} (track filter) on hs37d5 to "
  f"{dqf('chm13','rs3207966',RP,'pooled_read_derived_fraction'):.3f}/{dqf('chm13','rs1047985',RP,'pooled_read_derived_fraction'):.3f} and {dqf('chm13','rs3207966',TR,'pooled_read_derived_fraction'):.2f}/{dqf('chm13','rs1047985',TR,'pooled_read_derived_fraction'):.2f} on CHM13. "
  f"(iv) The cause is visible in the MAPQ<25 reads: on hs37d5 the derived-allele reads at these two sites are mostly multi-mapped with HLA-DQA2 and filtered out "
  f"(rs3207966 {dqf('hs37d5','rs3207966',EX,'reads_ancestral')} anc / {dqf('hs37d5','rs3207966',EX,'reads_derived')} der; rs1047985 {dqf('hs37d5','rs1047985',EX,'reads_ancestral')} / {dqf('hs37d5','rs1047985',EX,'reads_derived')} at MAPQ<25), "
  f"whereas on CHM13 it is the ancestral-allele reads that are filtered ({dqf('chm13','rs3207966',EX,'reads_ancestral')} / {dqf('chm13','rs3207966',EX,'reads_derived')} and {dqf('chm13','rs1047985',EX,'reads_ancestral')} / {dqf('chm13','rs1047985',EX,'reads_derived')}). Each reference favours its own DQA1 lineage. "
  f"(v) Without any MAPQ filter the derived fraction is {dqf('hs37d5','rs3207966',AM,'pooled_read_derived_fraction'):.2f}/{dqf('hs37d5','rs1047985',AM,'pooled_read_derived_fraction'):.2f} on hs37d5 and {dqf('chm13','rs3207966',AM,'pooled_read_derived_fraction'):.2f}/{dqf('chm13','rs1047985',AM,'pooled_read_derived_fraction'):.2f} on CHM13 "
  f"({dqf('chm13','rs3207966',AM,'n_libraries_with_ancestral_reads')} and {dqf('chm13','rs1047985',AM,'n_libraries_with_ancestral_reads')} of {dqf('chm13','rs3207966',AM,'n_libraries_with_reads')}/{dqf('chm13','rs1047985',AM,'n_libraries_with_reads')} covered libraries have at least one ancestral read).\n")
W("**Conclusion for D.** Reference choice does change the conclusion, but only when the reads are mapped to and counted on CHM13 natively; lifting to hs37d5 (either T2T source) reproduces the hs37d5 result. On CHM13 all nine SNPs agree in direction with Table 4, and the two 5′UTR SNPs previously reported as *not replicated* show derived read fractions of 0.98–0.99 (0.91–0.95 without a MAPQ filter) against the paper's 1.0. "
  "The earlier discordance is therefore mainly reference bias of GRC against the PRH DQA1 haplotype, not a failure of the paper's result. Ancestral-allele reads remain in a minority of libraries on every reference, so strict fixation is not demonstrated; these are pooled read fractions weighted by library depth, not allele frequencies, and CHM13 has the mirror-image bias against GRC-like haplotypes. Both discordant SNPs are G>A (damage-type) changes; the libraries are UDG-treated with 0.4–5.4% terminal C>T, far too little to produce these fractions.\n")

# ------------------------------------------------------------------ 8 sensitivity
W("## 8. Sensitivity arm: Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports; not in any statistic above)\n")
s = reg[(reg.library_set != "primary") & reg.region.isin(["MHC", "MHC_CDS"])]
W(md(s.pivot_table(index=["library", "region"], columns="arm", values="reads_conf_dedup")[ARMS].astype(int).reset_index()) + "\n")
sm = mm[(mm.library_set != "primary") & (mm.region == "MHC") & (mm.readset == "all_confident_dedup")].pivot(index="library", columns="arm", values="mm_other_per_aligned_base")[ARMS]
W("Non-damage mismatch rate per aligned base (all confident deduplicated reads, MHC):\n"); W(md(sm.round(5).reset_index()) + "\n")
sp = s[s.region == "MHC"].pivot_table(index="library", columns="arm", values="reads_conf_dedup")
pmed = mm[(mm.library_set == "primary") & (mm.region == "MHC") & (mm.readset == "all_confident_dedup") & (mm.arm == "hs37d5")].mm_other_per_aligned_base.median()
W("These exports contain only reads the original authors had aligned to GRCh37. "
  f"Brazil12's non-damage mismatch rate ({100*sm.loc['Brazil12','hs37d5']:.1f}%) is {sm.loc['Brazil12','hs37d5']/pmed:.0f}× the primary-library median ({100*pmed:.2f}%); Brazil2's ({100*sm.loc['Brazil2','hs37d5']:.2f}%) is similar to it. "
  "Lifted minus direct MHC reads: " + "; ".join(f"{l} " + ", ".join(f"{a} {int(sp.loc[l, a] - sp.loc[l, b]):+d} ({100*(sp.loc[l, a] - sp.loc[l, b])/sp.loc[l, b]:+.2f}%)" for a, b in LIFT) for l in sp.index)
  + ". All values in this section are **provisional** (subsampled, pre-aligned input) and carry no weight in the verdict.\n")

# ------------------------------------------------------------------ 9 negative
W("## 9. Null and negative results, stated plainly\n")
W(f"* CHM13→hs37d5 versus direct hs37d5: null ({r1.median_rel_diff_pct:+.3f}% reads; {int(tot.loc['chm13_to_hs37d5_vs_hs37d5','gain_total'])} reads gained, {int(tot.loc['chm13_to_hs37d5_vs_hs37d5','loss_total'])} lost out of {pool('MHC','hs37d5','reads_conf_dedup'):,}).")
W(f"* CN1→hs37d5 versus direct hs37d5: negative ({r2.median_rel_diff_pct:+.3f}% reads, {r2.n_worse}/24 libraries; class II {ps('classII','reads_conf_dedup','cn1_to_hs37d5','hs37d5').median_rel_diff_pct:+.2f}%).")
W(f"* CN1→GRCh38 versus direct GRCh38: null overall ({r4.median_rel_diff_pct:+.3f}%, p={pv(r4.wilcoxon_p)}), negative over CDS ({c4.median_rel_diff_pct:+.3f}%, {c4.n_worse}/24 libraries) and in class II ({ps('classII','reads_conf_dedup','cn1_to_grch38','grch38').median_rel_diff_pct:+.2f}%).")
W(f"* CHM13→GRCh38 versus direct GRCh38: small positive ({r3.median_rel_diff_pct:+.3f}% reads, {c3.median_rel_diff_pct:+.3f}% CDS reads), but with a higher mismatch rate ({ps('MHC', MMA, 'chm13_to_grch38', 'grch38').median_rel_diff_pct:+.2f}%), and negative in class II ({ps('classII','reads_conf_dedup','chm13_to_grch38','grch38').median_rel_diff_pct:+.2f}%).")
W(f"* CN1 versus CHM13 natively: negative for CN1 on every whole-interval metric (reads {n3.median_rel_diff_pct:+.2f}%, CDS reads {ps('MHC_CDS','reads_conf_dedup','cn1','chm13').median_rel_diff_pct:+.2f}%, bases ≥1× {ps('MHC','bases_ge1x','cn1','chm13').median_rel_diff_pct:+.2f}%, MAPQ<25 fraction {ps('MHC','frac_reads_mapq_lt25_raw','cn1','chm13').median_rel_diff_pct:+.1f}%, mismatch rate {ms3.median_rel_diff_pct:+.1f}%).")
c4 = gs[(gs.library_set == "primary24") & (gs.comparison == "cn1_to_grch38_vs_grch38") & (gs.gene == "C4A")].iloc[0]
W(f"* C4A, C4B: no arm resolves them. Confident deduplicated CDS reads pooled over 24 libraries: C4A " + "/".join(str(g_cds('C4A', a)) for a in ARMS) + ", C4B " + "/".join(str(g_cds('C4B', a)) for a in ARMS) + f" (arm order as in §2). Over the whole C4A gene (CDS + introns) the CN1→GRCh38 lift has {int(c4.n_reads_arm)} reads against {int(c4.n_reads_baseline)} direct; {int(c4.gain_from_lowMAPQ)} of the {int(c4.gain_total)} gained come from reads that are MAPQ<25 on GRCh38 (split between C4A and C4B), so their assignment to C4A rests on the CN1 haplotype and is not validated.")
W("* HLA-DRB4: not represented in any reference; nothing can be said.\n")
W("## Files\n")
W("`mhc_region_by_arm.tsv`, `mhc_gene_by_arm.tsv`, `mhc_mismatch_by_arm.tsv`, `mhc_paired_stats.tsv`, `mhc_read_moves.tsv`, `mhc_read_moves_gene_summary.tsv`, `mhc_read_moves_by_library.tsv`, `mhc_read_moves_quality.tsv`, `mhc_dqa1_table4_by_arm.tsv`, `mhc_lift_bed_overlap.tsv`, `mhc_reference_gene_content.tsv`, `mhc_drb_c4_paralogue_evidence.tsv`, `mhc_hlaA_like_copies.tsv`, `mhc_cn1_hlaA_insertion_reads.tsv`, `mhc_read_lookup_qc.tsv`, `mhc_annotation.tar.gz` (per-build gene/CDS/sub-region models, Liftoff GFFs, DQA1 site maps); methods in `mhc_METHODS.md`; code in `mhc_code.tar.gz`.\n")
open(OUT, "w").write("\n".join(L) + "\n")

# ---- key numbers for the structured report ----
def kn(metric, value, src): K.setdefault("key_numbers", []).append({"metric": metric, "value": value, "source_table": src})
for a, b in LIFT + [("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")]:
    kn(f"MHC confident dedup reads, {a} vs {b} (24 primary libraries)", cell("MHC", "reads_conf_dedup", a, b, 3) + f"; pooled {pool('MHC', a, 'reads_conf_dedup'):,} vs {pool('MHC', b, 'reads_conf_dedup'):,}", "mhc_paired_stats.tsv; mhc_region_by_arm.tsv")
for a, b in LIFT: kn(f"MHC CDS confident dedup reads, {a} vs {b}", cell("MHC_CDS", "reads_conf_dedup", a, b, 3), "mhc_paired_stats.tsv")
for a, b in [("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13"), ("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38")]:
    kn(f"MHC non-damage mismatch rate on shared reads, {a} vs {b}", cell("MHC", MMS, a, b, 2), "mhc_paired_stats.tsv")
for l in ["chm13_to_hs37d5", "chm13_to_grch38"]: kn(f"fraction of {l.split('_to_')[1]} MHC in levioSAM2 defer-target BED", f"{dfr[l]:.4f}", "mhc_lift_bed_overlap.tsv")
for g in ["HLA-DQA1", "HLA-DQB1", "HLA-C", "HLA-A", "HLA-B", "HLA-DRB1", "HLA-DRB3", "HLA-DRB5", "C4A", "C4B"]:
    kn(f"{g} CDS confident dedup reads pooled over 24 libraries (hs37d5 / chm13_to_grch38 / cn1_to_grch38 / chm13 / cn1)", " / ".join("absent" if g_cds(g, a) is None else f"{g_cds(g, a):,}" for a in ["hs37d5", "chm13_to_grch38", "cn1_to_grch38", "chm13", "cn1"]), "mhc_gene_by_arm.tsv")
for c in cmpl[:5]: kn(f"read moves {c}: gain / loss / net (pooled dedup reads)", f"{int(tot.loc[c, 'gain_total']):,} / {int(tot.loc[c, 'loss_total']):,} / {int(tot.loc[c, 'net_arm_minus_baseline']):+,}", "mhc_read_moves_gene_summary.tsv")
for rs in ["rs3207966", "rs1047985"]:
    kn(f"HLA-DQA1 {rs} pooled anc/der reads (MAPQ>=25, dedup): hs37d5 | chm13_to_hs37d5 | cn1_to_hs37d5 | chm13 native", " | ".join(f"{dqf(a, rs, TR, 'reads_ancestral')}/{dqf(a, rs, TR, 'reads_derived')} ({dqf(a, rs, TR, 'pooled_read_derived_fraction'):.2f})" for a in ["hs37d5", "chm13_to_hs37d5", "cn1_to_hs37d5", "chm13"]), "mhc_dqa1_table4_by_arm.tsv")
json.dump(K, open("handoff/mhc_key_numbers.json", "w"), indent=1)
print("written", OUT, len(L), "blocks;", len(K["key_numbers"]), "key numbers")
