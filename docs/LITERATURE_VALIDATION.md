# Validation of the hs37d5 results against the source publications


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Sources (copies in `docs/`): Lindo et al. 2016 *Nat Commun* 7:13175 (main text + Supplementary Information, MOESM669 = Europe PMC s1) and Raghavan et al. 2015 *Science* 349:aab3884 Supplementary Materials (`raghavan-sm.pdf`). All our values come from the hs37d5 BAMs of this run (`full/bams/<S>/<S>.hs37d5.bam`). Lindo 516 and 939 are not in our run (SRA uploads are GRCh37-sorted exports, not raw reads), so 23 of the 25 PRH Ancients are compared.

## 1. Lindo et al. 2016 — sample identity and data quality (Supplementary Tables 1–3)

| Check | Paper | Ours | Verdict |
|---|---|---|---|
| Sequence-based sex (13 of our 23 assigned) | 9 XX, 4 XY | 11/13 identical; 406 and 413 ambiguous by our Y ratio (paper XX) | consistent |
| Sex, 10 "not assigned" by the paper | osteology 9 M, 1 F | all 10 genetically male (Y ratio 0.041–0.087); Lindo412 osteology F | new information |
| mtDNA haplogroup | Suppl. Table 1 | 16 assessable: 15 consistent incl. exact A2aq (168) and D1 (300); 412 A vs A2ao; 0 discordant; 7 too little mt coverage | consistent |
| Mean exome depth | Suppl. Table 2 | dedup MAPQ≥25 reads, Spearman ρ = 0.95 (p = 5e-12) | consistent |
| On-target fraction | Suppl. Table 2 | ρ = 0.91 with our read yield | consistent |
| Average read length | 71.9 bp (mean) | 70.6 bp (mean); per-library ρ = −0.21 | level agrees, per-library ranking does not |
| Post-mortem damage in all 25 | yes (Suppl. Fig. 2) | all 23 show 5′ C→T / 3′ G→A | consistent |
| Library protocol | NEBNext Ultra (E7370S; its USER step opens the hairpin adaptor, no uracil removal of inserts described) except 406 and 507 (Copenhagen) | 406 and 507 have the highest 5′ C→T (5.4%, 4.6%; other libraries 0.4–1.8%, except Lindo525 3.0% whose damage is 3′-dominant, 33% G→A; cause not established) | consistent |
| Contamination (ContEst) | 0.4–1.4%; 163 = 5.8% | chrX ANGSD (males): 0–3.3% except Lindo167 5.9% ± 2.4%; 163 uninformative (9 sites) | consistent where testable |

**Correction (Lindo413).** The paper types Lindo413 as XX with ContEst 0.7%. The ANGSD chrX test is valid only for males: run identically on the seven libraries the paper calls XX it returns 4.9–21.1% (`chrX_test_female_baseline.tsv`). Lindo413's 9.9% lies inside that female baseline, so it is **not** evidence of contamination, and our earlier "exclude Lindo413" recommendation is withdrawn. One anomaly remains: its Y-read ratio (0.0144) is 13–48× that of the other females (0.0003–0.0011) — some male-derived or mis-mapped reads are present; keep it flagged as "uncertain", not excluded. The Lindo413-excluded sensitivity analysis (FULL_RUN.md §4) showed it changes little either way.

## 2. Lindo et al. 2016 — HLA-DQA1 allele frequencies (Table 4, the paper's top selection signal)

Derived-allele frequencies at the nine Table 4 SNPs, from reads (MAPQ ≥ 30, BQ ≥ 20; `hla_dqa1_table4_replication.tsv`):

| SNP | Paper PRH | Ours, pooled reads | Ours, diploid (depth ≥ 6) | Verdict |
|---|---|---|---|---|
| rs9272426 (UTR5) | 1 | 1.00 (0/15) | 1.00 (n=1) | replicated |
| rs3207966 (UTR5) | 1 | 0.37 (12 anc/7 der) | 0.00 (n=1) | **not replicated** |
| rs3187964 (UTR5) | 0 | 0.00 (36/0) | 0.00 (n=2) | replicated |
| rs1047985 (UTR5) | 1 | 0.46 (53/45) | 0.40 (n=5) | **not replicated** |
| rs1047989 (exon) | 1 | 0.98 | 0.95 (n=10) | replicated |
| rs1047993 (exon) | 1 | 0.78 | 0.85 (n=10) | approximately |
| rs10093 (exon) | 0.89 | 1.00 | 1.00 (n=11) | higher than paper |
| rs1129765 (exon) | 0.84 | 0.98 | 1.00 (n=11) | higher than paper |
| rs1142323 (exon) | 0.77 | 0.97 | 0.95 (n=11) | higher than paper |

* Individuals clearly homozygous for the **ancestral** allele exist at the two discordant UTR5 SNPs, e.g. Lindo181: 32 ancestral / 0 derived reads at rs1047985 and 8 / 0 at rs3207966; Lindo357 6/0 and Lindo413 4/0 at rs1047985 (hs37d5 BAMs; the lifted BAMs contain the same reads).
* Allele polarity is not the cause: 1000 Genomes CHB frequencies (rs3207966 A 0.17, rs1047985 A 0.17) match the paper's CHB column (0.16, 0.11).
* Reference choice is not the cause: the read sets and counts are identical on hs37d5, CHM13→hs37d5 and CN1→hs37d5 BAMs (85 reads in the window for Lindo470, all MAPQ 37 on the CHM13 DQA1 copy).
* Sample mix-up is not supported (§1: sex, haplogroups and depth all match).
* We cannot test the paper's genotype set. Plausible, unverified explanations: per-site calling restricted to alternate-allele sites with homozygous-reference individuals left missing (the paper notes "the SNPs are all called for the alternative allele to the reference"), Beagle 4.1 phasing/imputation, or a different read set. **Our data reproduce the direction of the PRH–Tsimshian difference at the exonic SNPs but not the fixation of the UTR5 derived alleles.** This concerns the paper's selection inference.

## 3. Raghavan et al. 2015 — Enoque65 (Tables S5–S6)

| Metric | Raghavan 2015 | Ours (hs37d5) | Verdict |
|---|---|---|---|
| Sex (R_y) | XY (0.0862) | XY (0.0759) | consistent |
| 5′ C→T at first base | ~25% | 27.2% (3′ G→A 29.4%) | consistent |
| Average depth | 0.1× | 0.07× (MAPQ ≥ 30) | consistent |
| mtDNA contamination | 2.65% (1.15–4.93) | 1.26% (0.43–3.62) | consistent (CIs overlap) |
| mtDNA haplogroup | A2e | A2 (A2e not in the top 5 HaploGrep hits) | consistent at A2 |

Raghavan et al. also report PRH 939 (XX, D4h3a7, 0.4×), the shotgun genome whose SRA upload we excluded.

## Files
`results/lit_validation/`: lindo2016_per_library_comparison.tsv, hla_dqa1_table4_replication.tsv, chrX_test_female_baseline.tsv, enoque65_vs_raghavan2015.tsv, mt/hg.txt (HaploGrep 2.4.0), dqa1.pileup*.tsv.
