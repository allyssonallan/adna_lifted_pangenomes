# Full run (Nov 30 – Dec 1 2026): CN1 vs CHM13 vs GRCh38 vs GRCh37 on the raw American aDNA libraries

## Inputs — only raw reads from `adna_clinical/raw`
All 238 FASTQs in `raw/` were audited (`results/audit/raw_fastq_audit.tsv`: hs37d5 placement of the first reads,
coordinate order, unmapped fraction; `raw_fastq_duplicates.tsv`: read-set overlap).
* **Primary set (raw reads, 24 libraries, 2.19 billion trimmed reads):** 23 PRJNA288803 Lindo 2016 ancient exomes
  (Prince Rupert Harbour; 300 = SRR5031485, the raw run — its duplicate SRR6973855 is a sorted export) and
  PRJEB9733 Enoque65 (3 runs, submitted as FASTQ).
* **Sensitivity arm:** PRJNA883375 Brazil-2 / Brazil-12 `_1/_2` are SRA exports in GRCh37 alignment order with no
  unaligned block (authors' aligned reads only); a random 10% of the collapsed reads was used.
* **Excluded:** every PRJEB20398, PRJEB29074, PRJEB28961, PRJEB51863 and PRJEB88222 file and Lindo 939 / 516 —
  ENA/SRA conversions of coordinate-sorted GRCh37 BAMs (cannot contain GRCh37-missing sequence).
  Exact duplicates found: PRJEB51863 JBT001.A ERR11769655 == JBT002.A ERR11769656; SRR5436317 == SRR5031471.
* **Correction to the pilot:** the pilot's "Lindo302WG" (SRR5436317) is the 939 exome (SRR5031471), a sorted export.

## Pipeline (`scripts/run_full.py`, 1,214 tasks, 0 failures)
AdapterRemoval (--trimns --trimqualities --minquality 20 --minlength 30; PE collapsed) → 10 M-read chunks →
`bwa aln -l 32 -n 0.01 -o 2` + samse to hs37d5, GRCh38 no-alt, CHM13v2.0 maskedY+rCRS, CN1 v1.0.1 maskedY+rCRS →
merge → levioSAM2 lift CHM13→hs37d5/GRCh38 and CN1→hs37d5/GRCh38 (`scripts/04_leviosam2_adna.sh`, MAPQ≥25 + NM≤5
commit rules).
* Seeding (`-l 32`) instead of `-l 1024`: ~5× faster; MAPQ≥25 yield changes −0.41 to +0.37% and identically
  (±0.03 pp) for every reference (`results/seed_validation/seed_l32_vs_l1024.tsv`).
* Deferred reads take their record from the direct target BAM (same reads, same aligner and parameters) instead of
  re-alignment: identical MAPQ≥25 output on the pilot (1,937,715 vs 1,937,715 reads;
  `results/lift_equiv/deferred_direct_vs_realign.tsv`); cut lift time from 4.2 h to ~20 min.

## 1. Which reference fits these ancient Americans best (`results/full/summary_*.tsv`, figure `full_run_summary.png`)
Per-read non-deamination mismatches on reads placed at MAPQ≥25 by all four references (300k reads per library):

| vs hs37d5 (median of 24 libraries) | other mismatches | indels | libraries with 95% CI < 0 |
|---|---|---|---|
| GRCh38 no-alt | −0.32% | −3.5% | 22 / 24 |
| CHM13v2.0 | −1.62% | −8.2% | 20 / 24 |
| CN1 v1.0.1 | −2.87% | −9.6% | 24 / 24 |
| CN1 vs CHM13 | −0.98% | −1.2% | 19 / 24 (0 with CI > 0; Enoque65 +0.68%, n.s.) |

MAPQ≥25 yield is nearly identical across references (median 62.4–62.7% of reads); CN1 lifted to GRC gives more
confident GRC reads than mapping to GRC directly (CN1→hs37d5 +0.16 pp, 24/24; CN1→GRCh38 +0.14 pp, 23/24), while
CHM13 lifts are neutral. In GRCh38 coordinates (3 M-read subsample per library) a median 7,815 reads are confidently
placed only via CN1 vs 2,879 only via CHM13.
**Recommendation (updated):** map raw aDNA reads to CN1 (closest for these Indigenous American genomes), keep the
T2T BAM as primary record, and lift to GRCh37/38 with levioSAM2 for ClinVar/GRC resources; CHM13 for the
annotation-rich analyses (all CHM13 resources apply).

## 2. Where the new reads are (`results/newregions/`)
0.10–0.34% of confident reads in the exomes and 0.96% in shotgun Enoque65 fall in CHM13 sequence absent from hs37d5
(chain gaps ≥5 kb, 254.6 Mb); CN1 sequence absent from hs37d5 (177.4 Mb): 0.08–0.27% (exomes), 0.52% (Enoque65). Pooled across 26 libraries: CHM13 13,360 loci / 823 k deduplicated
reads; CN1 10,802 loci / 610 k reads. What GRC does with the same reads:

| status | CHM13 | CN1 |
|---|---|---|
| unplaceable in GRCh37 and GRCh38 | 17.1% | 17.8% |
| unplaceable in GRCh37 only | 10.3% | 11.0% |
| unplaceable in GRCh38 only | 22.3% | 24.5% |
| placed on the hs37d5 decoy | 26.1% | 23.7% |
| placed on a GRC chromosome (paralogue / region-definition artefact, e.g. PAR1) | 24.3% | 23.0% |

60% of the CHM13 new-sequence reads are centromeric/satellite (ct, bsat, HSat3, monomeric/HOR α-satellite). 140 CHM13 and 180 CN1 gene loci
with ≥20 reads in ≥3 libraries are genuinely gained (`*_gained_gene_loci.tsv`), e.g. MUC6, NBPF1, WASH6P, HLA-DRB5
(both GRC), PARG/TIMM23B, PRAMEF31P, HMCN2, SPATC1 (GRCh37), MUC16, GSTT4, FCGBP, TTC34 (GRCh38).
**Authenticity:** reads in new sequence carry the same terminal damage and length as each library genome-wide
(e.g. Enoque65 29% 5′C→T / 29% 3′G→A vs 27% / 30% genome-wide); Brazil exports show damage on the 3′ end only
(read orientation flipped in the export).
**CN1-specific sequence** (42.0 Mb absent from CHM13): 332 supported loci; their reads are mostly confidently placed in
GRC (e.g. P2RY8, MAGEA11, ORM2, ZDHHC11B) — haplotypes shared by CN1 and GRC but absent from CHM13. CHM13-specific
sequence (121.5 Mb absent from CN1) is ~85% satellite arrays.

## 3. Variants (`results/variants/`; aggregate reporting only)
Joint calling on CHM13 and CN1 (bcftools; MAPQ≥25, BQ≥30, duplicates removed, 3 bp soft-clipped at read ends);
per-genotype QC: ≥3 alt reads on both strands, AF≥0.25, het binomial p≥0.01, depth 0.5–2× the sample median at
covered sites, no het-X in males (Y/autosome ≥0.03; 2 libraries ambiguous). Annotation: VEP 116 with CHM13 GENCODE
v35 CAT/Liftoff GFF, ClinVar 2022 (CHM13 lift), 1000 Genomes T2T-recall AF.
* Sites passing in a single library are mostly artefacts (71% absent from 1000G); **high-confidence tier = ≥2
  libraries**: CHM13 61,360 sites (7.1% novel), CN1 58,998.
* CN1 vs CHM13: 24,558 high-confidence CN1 sites are positions where CHM13 already carries the called allele and
  29,904 CHM13 sites are variant only vs CHM13 — differences reflect which reference carries the minor allele.
* ClinVar P/LP with ≥2 QC-passing carriers (6 sites): CPT1A p.Pro479Leu (the CPT1A "Arctic variant"; 5 homozygous,
  1 heterozygous among the Northwest Coast exomes); CFH p.Ser1191Leu / p.Val1197Ala (CFH–CFHR1 gene-conversion
  region, likely paralogue artefacts); IL4R p.Ile75Val and KRT14 p.Arg388Cys (common in 1000G); BCS1L p.Arg119Ter
  (2 het, C>T at CpG-type codon = damage-type, unconfirmed).
* Governance: the Lindo exomes are covered by an agreement with the Metlakatla and Lax Kw'alaams First Nations.
  Population-level health-relevant findings (e.g. CPT1A) should be discussed with the communities before any
  dissemination.

## 4. Ancient-DNA authentication and QC (`results/adna_qc/adna_qc_summary.tsv`, `results/angsd/`)
Run on the CN1 BAMs after the main analysis (`scripts/16_adna_qc.sh`, `16b_damage_fixup.sh`, `17_mt_contamination.py`,
`18_angsd_calls.sh`, `19_qc_summary.py`): duplicate removal (samtools markdup for SE data; DeDup for the collapsed
Brazil reads), preseq complexity, DamageProfiler v1.1 curves and length distributions, mapDamage 2.2.3 Bayesian
damage parameters, ANGSD chrX contamination for males (HapMap chrX resource, b37 coordinates on the hs37d5 BAMs),
mtDNA contamination at haplogroup-diagnostic sites, and damage-aware re-genotyping with ANGSD.
* **Library treatment.** Lindo et al. 2016 trimmed 5 bp per read end; their 2017 follow-up on the same site built
  libraries with the NEB USER enzyme. Observed damage agrees: Lindo exomes 0.4–5.4% 5′ C→T (mapDamage δS 0.04–0.16).
  Enoque65 is untreated (27% 5′ C→T, 29% 3′ G→A, δS ≈1.0, median fragment 41 bp). Lindo525 (33% 3′ G→A, 3% 5′ C→T)
  and the Brazil exports show damage only on the 3′ end (orientation flipped relative to the molecule).
* **Duplication.** The exome captures are sequenced far beyond complexity (duplicate rate 33–98%, median ≈85%); six
  libraries have <1 M deduplicated MAPQ≥25 reads (Lindo125, 163, 167, 318, 386, 412).
* **Contamination.** chrX (19 male/ambiguous libraries): mostly 0–3%; Lindo413 9.9% ± 1.6% — **not interpretable**: Lindo 2016 types it XX
  (ContEst 0.7%) and known-XX libraries score 4.9–21% on this test (see LITERATURE_VALIDATION.md); kept, flagged 'uncertain'; Lindo167 5.9% ± 2.4% (low complexity). mtDNA (8 libraries
  with ≥7 diagnostic sites): 0–1.3%, upper 95% CI ≤ 6.03% (maximum: Lindo532). The exomes carry very few mtDNA reads, so most libraries
  have no mtDNA estimate. Lindo et al. 2016 reported ContEst <1% for all but Lindo163 (too few chrX sites here: 9).
* **Damage-aware re-genotyping (ANGSD, 5 bp clip Lindo / 10 bp clip Enoque65 & Brazil, posterior ≥ 0.95, depth ≥ 3).**
  At high-confidence sites (≥2 libraries) ANGSD agrees with the bcftools genotypes for 99.5% (other SNVs) and 99.7%
  (C>T/G>A) of the genotypes it calls; ANGSD calls homozygous-reference for only 0.01–0.02% (11–13% no-calls under the
  stricter settings). Pseudo-haploid calls at high-confidence sites show balanced transitions (C>T/G>A : T>C/A>G =
  0.77–0.95 in every group, including untreated Enoque65), whereas raw single-library candidates are damage-inflated
  in Lindo (5.5), Enoque65 (3.2) and Brazil2 (9.6); Brazil12's raw candidates are not (0.81: 77% of called alleles
  non-reference, only 29% of them C>T/G>A), consistent with noise other than deamination in that low-coverage library. The high-confidence tier is therefore not driven by post-mortem damage.
* **ClinVar sites re-genotyped with ANGSD:** CPT1A p.Pro479Leu (Arctic variant) 8 homozygous / 1 heterozygous /
  1 homozygous-reference called — confirmed; CFH (both sites: 15 het / 0 hom) and KRT14 p.Arg388Cys (16 het / 0 hom)
  show the all-heterozygous paralogue signature — artefacts; IL4R p.Ile75Val 3/9/2 — common polymorphism;
  BCS1L p.Arg119Ter 2 het / 7 hom-ref — damage-type, unconfirmed.
* **Sensitivity: excluding Lindo413 (chrX statistic 9.9%, later shown to be within the XX baseline).** The high-confidence tier shrinks from 61,360 to 59,760 sites (CHM13) and from 58,998 to 57,458 (CN1); the 1,600 CHM13 sites that reach ≥2 libraries only because of Lindo413 are more often novel vs 1000G-T2T (12.5% vs 7.0%) and in segdups/satellites. All six ClinVar P/LP high-tier sites stay in the tier (CPT1A p.Pro479Leu carriers 6→5, CFH p.Val1197Ala 4→3, IL4R 6→5; the others unchanged). See results/variants/sensitivity_ex_Lindo413.tsv and clinvar_plp_high_ex_Lindo413.tsv.

## Files
`full/` trimmed FASTQs, sample sheet; `results/full/` per-library and pooled comparison tables; `results/newregions/`
loci, classes and gene lists; `results/variants/` annotated sites, tiers, concordance, ClinVar aggregate.
Scripts: run_full.py, 04_leviosam2_adna.sh (v3), 09_cn1_chm13_chain.sh, 10_full_compare.py, 11_new_regions.py,
12_call_variants.py, 13_annotate_variants.py, 14_newregion_summary.py, 15_pool_compare.py.

Validation against the source publications (Lindo 2016, Raghavan 2015): docs/LITERATURE_VALIDATION.md.
