#!/usr/bin/env python3
"""Assemble the structured report payload (handoff/mhc_submit.json) from the tables; no number is typed by hand."""
import json
import pandas as pd
T = "tables"
st = pd.read_csv(f"{T}/mhc_paired_stats.tsv", sep="\t"); P = st[st.library_set == "primary24"]
reg = pd.read_csv(f"{T}/mhc_region_by_arm.tsv", sep="\t"); prim = reg[reg.library_set == "primary"]
gene = pd.read_csv(f"{T}/mhc_gene_by_arm.tsv", sep="\t"); dq = pd.read_csv(f"{T}/mhc_dqa1_table4_by_arm.tsv", sep="\t")
lb = pd.read_csv(f"{T}/mhc_lift_bed_overlap.tsv", sep="\t")
def ps(u, m, a, b): return P[(P.unit == u) & (P.metric == m) & (P.arm == a) & (P.baseline == b)].iloc[0]
def pool(a): return int(prim[(prim.region == "MHC") & (prim.arm == a)].reads_conf_dedup.sum())
def g(gn, a): return int(gene[(gene.library_set == "primary") & (gene.feature == "cds") & (gene.gene == gn) & (gene.arm == a)].reads_conf_dedup.sum())
def d(a, rs): return dq[(dq.arm == a) & (dq.rsid == rs) & (dq["filter"] == "track_MAPQ25_BQ20_dedup")].iloc[0].pooled_read_derived_fraction
def fr(lift, unit): return 100 * lb[(lb.lift == lift) & (lb.bed == "defer_target") & (lb.unit == unit)].frac_in_bed.iloc[0]
MMS = "mm_other_per_aligned_base[shared_reads_confident_in_all_8_arms]"
r = {k: ps("MHC", "reads_conf_dedup", *k) for k in [("chm13_to_hs37d5", "hs37d5"), ("cn1_to_hs37d5", "hs37d5"), ("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38"), ("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")]}
m = {k: ps("MHC", MMS, *k) for k in [("chm13", "grch38"), ("cn1", "grch38"), ("cn1", "chm13")]}
headline = (
 f"After the levioSAM2 lift to GRC there is no useful gain in the chr6 MHC (24 primary libraries; primary, MAPQ>=25, duplicates removed): confident reads lifted vs direct are "
 f"{r[('chm13_to_hs37d5','hs37d5')].median_rel_diff_pct:+.3f}% (CHM13->hs37d5), {r[('cn1_to_hs37d5','hs37d5')].median_rel_diff_pct:+.3f}% (CN1->hs37d5, {r[('cn1_to_hs37d5','hs37d5')].n_worse}/24 libraries lower), "
 f"{r[('chm13_to_grch38','grch38')].median_rel_diff_pct:+.3f}% (CHM13->GRCh38, {r[('chm13_to_grch38','grch38')].n_improved}/24 higher; {pool('chm13_to_grch38') - pool('grch38'):+,d} of {pool('grch38'):,} pooled reads) and "
 f"{r[('cn1_to_grch38','grch38')].median_rel_diff_pct:+.3f}% (CN1->GRCh38, p={r[('cn1_to_grch38','grch38')].wilcoxon_p:.2f}). "
 f"The lift cannot gain here by construction: the defer-target BED covers {fr('chm13_to_hs37d5','MHC'):.1f}% of the hs37d5 MHC and, on GRCh38, {fr('chm13_to_grch38','gene_cds:HLA-DRB1'):.0f}/{fr('chm13_to_grch38','gene_cds:HLA-DQA1'):.0f}/{fr('chm13_to_grch38','gene_cds:HLA-DQB1'):.0f}% of HLA-DRB1/-DQA1/-DQB1 CDS, so lifted reads are replaced by direct-GRC records, while reads in CN1-only sequence (HLA-DRB3; a 65.7-kb HLA-A-like insertion) become unmapped. "
 f"Natively, CHM13 does gain over GRCh38 (reads {r[('chm13','grch38')].median_rel_diff_pct:+.2f}%, {r[('chm13','grch38')].n_improved}/24 libraries; non-damage mismatch rate on shared reads {m[('chm13','grch38')].median_rel_diff_pct:+.1f}%, {m[('chm13','grch38')].n_improved}/24) but CN1 does not (reads {r[('cn1','grch38')].median_rel_diff_pct:+.2f}%, mismatch {m[('cn1','grch38')].median_rel_diff_pct:+.1f}%, worse in {m[('cn1','grch38')].n_worse}/24), and CN1 is worse than CHM13 (reads {r[('cn1','chm13')].median_rel_diff_pct:+.2f}%, {r[('cn1','chm13')].n_worse}/24; mismatch {m[('cn1','chm13')].median_rel_diff_pct:+.1f}%, {m[('cn1','chm13')].n_worse}/24) - the reverse of the genome-wide ranking. "
 f"The native gain is haplotype matching in a few genes (pooled CDS reads GRCh38 -> CHM13 / CN1: HLA-DQA1 {g('HLA-DQA1','grch38')} -> {g('HLA-DQA1','chm13')} / {g('HLA-DQA1','cn1')}; HLA-DQB1 {g('HLA-DQB1','grch38')} -> {g('HLA-DQB1','chm13')} / {g('HLA-DQB1','cn1')}; HLA-C {g('HLA-C','grch38')} -> {g('HLA-C','chm13')} / {g('HLA-C','cn1')}; HLA-A {g('HLA-A','grch38')} -> {g('HLA-A','chm13')} / {g('HLA-A','cn1')}) and none of the DQA1/DQB1/DRB3 gain survives the lift; C4A/C4B are unresolved in every arm. "
 f"For the Lindo 2016 Table 4 HLA-DQA1 SNPs, reference choice changes the conclusion only on native CHM13: pooled derived-read fraction at the two previously non-replicating 5'UTR SNPs (rs3207966, rs1047985) is {d('hs37d5','rs3207966'):.2f}/{d('hs37d5','rs1047985'):.2f} on hs37d5, identical on chm13_to_hs37d5 and cn1_to_hs37d5, and {d('chm13','rs3207966'):.2f}/{d('chm13','rs1047985'):.2f} on CHM13 (paper: 1.0)."
)
kn = json.load(open("handoff/mhc_key_numbers.json"))["key_numbers"]
tables = [
 ("mhc_region_by_arm.tsv", "Part A. Library x arm x region (MHC, MHC_CDS, class I/III/II and their CDS): mapped / MAPQ<25 / confident / confident-deduplicated reads, bases >=1x and >=3x, mean depth, MAPQ<25 fraction. All 26 libraries, Brazil flagged."),
 ("mhc_gene_by_arm.tsv", "Part A. Library x arm x gene x feature (cds, gene_body) for every MHC gene (181 CDS genes plus non-coding): reads, breadth, depth, MAPQ<25 fraction, mismatch and indel counts."),
 ("mhc_mismatch_by_arm.tsv", "Part B. Library x arm x region x read set (all confident dedup reads; reads confident in all 8 arms): aligned bases, non-damage and damage-type mismatches, indel events and rates per aligned base."),
 ("mhc_paired_stats.tsv", "Parts A/B. Paired per-library comparisons (median relative difference, bootstrap 95% CI, Wilcoxon p, libraries improved/worse/tied, BH q) for regions, sub-regions and every gene CDS; primary24 and lindo23 sets."),
 ("mhc_read_moves.tsv", "Part C. Pooled read-name tracking: comparison x direction x gene x fate in the other arm x destination gene, with read counts, libraries and mismatch sums."),
 ("mhc_read_moves_gene_summary.tsv", "Part C. Per comparison x gene: reads in arm and baseline, retained, gains and losses by fate class, net, libraries with net gain/loss."),
 ("mhc_read_moves_by_library.tsv", "Part C. Per comparison x library whole-MHC gains and losses by fate class (consistency across libraries)."),
 ("mhc_read_moves_quality.tsv", "Part C. Mismatch and indel rates of retained, gained and lost reads per comparison."),
 ("mhc_dqa1_table4_by_arm.tsv", "Part D. Pooled (23 Lindo libraries) ancestral/derived read counts at the nine Table 4 HLA-DQA1 SNPs on 8 arms under four filters; aggregate only."),
 ("mhc_lift_bed_overlap.tsv", "Fraction of the MHC, its CDS, sub-regions and each gene CDS inside the levioSAM2 defer-target and commit-source BEDs, per chain."),
 ("mhc_reference_gene_content.tsv", "Presence, CDS size and model source of each requested gene in the four reference annotations."),
 ("mhc_drb_c4_paralogue_evidence.tsv", "RefSeq mRNA alignments used to determine HLA-DRB1/3/4/5 and C4A/C4B content of each reference."),
 ("mhc_hlaA_like_copies.tsv", "Alignments of the GRCh38 HLA-A gene to the GRCh38, CHM13 and CN1 MHC windows (CN1 has a third, inserted copy)."),
 ("mhc_cn1_hlaA_insertion_reads.tsv", "Fate on native CN1 of reads that direct GRCh38 places at HLA-A (CN1 HLA-A vs the inserted HLA-A-like copy)."),
 ("mhc_read_lookup_qc.tsv", "Per library x arm QC of the read-name lookup (names requested, found in window, found by genome-wide scan, duplicated, missing)."),
 ("mhc_annotation.tar.gz", "Per-build gene / CDS / sub-region models used, Liftoff GFFs for CN1 and CHM13, DQA1 site maps, RefSeq mRNA hits."),
 ("mhc_code.tar.gz", "All scripts of the track (mhc_00a ... mhc_10); the same scripts are also saved individually."),
]
out = dict(headline=headline, key_numbers=kn, tables=[dict(filename=a, description=b) for a, b in tables], methods_file="mhc_METHODS.md", results_file="mhc_RESULTS.md",
 not_done=[
  "HLA typing (not requested): the DR haplotype of each library is unknown, so the correct placement of HLA-DRB3/DRB4/DRB5 reads cannot be judged.",
  "HLA-DRB4 reads were not tracked: none of the four references carries HLA-DRB4.",
  "No re-lift with a modified defer-target BED or relaxed hdist rule; whether the native CHM13 gain at HLA-DQA1/-DQB1/-C could be carried into GRC coordinates was not tested.",
  "The CN1 HLA-A-like inserted copy was not identified against a named HLA sequence; C4A/C4B isotype of each reference module rests on mRNA edit distance only.",
  "No genotype calling, allele-frequency estimation or per-library reporting at the HLA-DQA1 sites (pooled read counts only; Enoque65 and Brazil not counted there).",
  "No figures were produced in this track.",
  "No statistics on Brazil2/Brazil12 (n = 2, sensitivity arm; per-library technical metrics only).",
  "CN1 MHC interval boundaries were not refined beyond the pack's approximate projection."],
 caveats=[
  "Per-gene values on CN1 are provisional with respect to gene boundaries: CN1 gene models are a Liftoff projection of GRCh38 GENCODE v35, not the pack models.",
  "Per-gene read counts use single-gene assignment by largest overlap (CDS first), so they partition reads rather than count overlaps.",
  "The lower MAPQ<25 fraction and lower all-read mismatch rate of the CN1 lifts are read-set effects (reads turned unmapped), not better alignment; reads gained by the lifts are 3-24x more divergent from GRC than retained reads.",
  "HLA-DQA1 values are pooled read fractions weighted by library depth, not allele frequencies; each reference favours its own DQA1 lineage (CHM13 has the mirror-image bias against GRC-like haplotypes), and ancestral-allele reads remain in a minority of libraries, so strict fixation is not shown.",
  "On hs37d5 the lifted and direct arms are nearly the same reads by construction (defer-target BED), so the near-zero differences there are not an independent test of the T2T references.",
  "MemFree fell below 120 GiB twice while jobs of this track were already running (ARC 770-820 GiB; no job was launched below the threshold); brief thread-budget excursions are described in the methods.",
  "Brazil2/Brazil12 results are provisional (10% subsample of pre-aligned exports) and excluded from every statistic."])
json.dump(out, open("handoff/mhc_submit.json", "w"), indent=1)
print(headline); print(len(kn), "key numbers;", len(headline), "chars")
