# Variants track — results (`var_RESULTS.md`)

All numbers are read from the tables named in brackets. Unless stated otherwise: 24 primary libraries, high tier (site passes the per-genotype QC in ≥ 2 libraries). Brazil2/Brazil12 are a sensitivity arm and are not in any headline number. There is no truth set: "known" = allele present in the 1000 Genomes site list for that build, "novel" = absent; nothing is called true or error.

## 0. What was run

* Six further arms were called with the caller, filters and per-genotype QC of `12_call_variants.py` on all 26 libraries (156 library-arm calling BAMs; port validated md5-identical on the existing CHM13 data). Sites passing in ≥ 1 of 26 libraries: hs37d5 direct 202,397, CHM13→hs37d5 201,079, CN1→hs37d5 205,732, GRCh38 direct 202,118, CHM13→GRCh38 200,904, CN1→GRCh38 204,314 [`var_arm_site_summary.tsv`].
* The two tiers behave as in the earlier run: single-library sites are mostly novel and damage-type (hs37d5 direct: 46.4% known, Ts/Tv 4.73, 67.6% C>T/G>A) against 93.0% known, Ts/Tv 2.54, 38.1% C>T/G>A in the high tier. The damage-type fraction of the high tier does not differ between direct and lifted arms (per-library paired difference CHM13-lift -0.041 pp (95% CI -0.072 to +0.128; 11 up / 13 down of 24; p = 0.97)).

## 1. Does T2T-first mapping + lift change small-variant calls on GRC? (Part B)

**Answer: yes, but only at the margin (2–7% of high-tier sites), almost entirely in segmental duplications, low-mappability sequence and non-chromosomal contigs; genotypes at shared sites are unchanged.**

### 1.1 Site sets (GRCh37 coordinates)

| arm | high-tier sites (all contigs) | % known | on chr1–22,X,Y | % known | Ts/Tv | EXHET % (≥5 libs) | % in segdups | % in CDS |
|---|---|---|---|---|---|---|---|---|
| hs37d5 direct | 65,826 | 93.05 | 64,165 | 95.45 | 2.574 | 12.88 | 15.19 | 31.63 |
| CHM13 → hs37d5 | 65,343 | 94.81 | 65,060 | 95.22 | 2.572 | 12.86 | 15.93 | 31.58 |
| CN1 → hs37d5 | 68,643 | 90.85 | 68,129 | 91.54 | 2.523 | 13.51 | 19.57 | 30.53 |

(Ts/Tv to % CDS columns: primary chromosomes.) [`var_arm_site_summary_by_contig_scope.tsv`]

* **Direct vs CHM13-lifted:** 63,840 sites shared (97.0% of direct, 97.7% of lifted; Jaccard 0.948); 1,986 only in direct ("removed by lift"), 1,503 only in the lifted arm ("added"). Genotype concordance where a library passes QC in both arms: 99.90% of 298,113 genotypes [`var_arm_pairwise.tsv`].
* **Direct vs CN1-lifted:** 64,197 sites shared (97.5% of direct, 93.5% of lifted; Jaccard 0.914); 1,629 only in direct ("removed by lift"), 4,446 only in the lifted arm ("added"). Genotype concordance where a library passes QC in both arms: 99.89% of 299,127 genotypes [`var_arm_pairwise.tsv`].
* Three-way: 63,432 sites in all three arms; 1,221 direct only; 727 in both lifted arms but not direct; 776 CHM13-lift only; 3,719 CN1-lift only.

### 1.2 What is removed, added, moved

| set (GRCh37) | n | on chr1–22,X,Y | % known (chr) | Ts/Tv (chr) | EXHET % (chr) | % segdups (chr) | % CDS (chr) | on decoy contig | on unplaced contigs |
|---|---|---|---|---|---|---|---|---|---|
| removed by CHM13-lift | 1,986 | 558 | 31.7 | 1.91 | 68.4 | 76.9 | 15.4 | 1,211 | 217 |
| added by CHM13-lift | 1,503 | 1,453 | 60.6 | 2.24 | 24.8 | 72.0 | 23.4 | 0 | 50 |
| removed by CN1-lift | 1,629 | 468 | 49.8 | 1.84 | 44.1 | 72.9 | 22.4 | 933 | 228 |
| added by CN1-lift | 4,446 | 4,432 | 30.4 | 1.88 | 26.3 | 88.6 | 13.8 | 13 | 1 |
| shared (direct ∩ CHM13-lift), all contigs | 63,840 | – | 95.7 | 2.58 | 12.7 | 14.6 | 31.7 | – | – |

[`var_private_sites_by_contig_class.tsv`, `var_private_site_proxies.tsv`]

* **Removed.** 61% of the sites removed by CHM13-lifting (57% for CN1) are calls on the hs37d5 decoy contig and 11% (14%) on unplaced contigs — positions where no known site can exist and which are not used downstream. On the chromosomes the lift removes 558 (CHM13) / 468 (CN1) sites that are mostly novel (31.7% / 49.8% known), in segdups (77% / 73%) and carry the excess-heterozygosity signature (68% / 44% vs 12.7% at shared sites).
  Read tracing: at 92.9% (CHM13) / 86.8% (CN1) of removed sites the supporting reads are unmapped in the lifted BAM; on the T2T reference 93.6% / 89.5% of all traced reads lie in T2T sequence that has no GRCh37 counterpart (37.7% / 41.2% with MAPQ ≥ 25 there). These calls come from reads of sequence missing in GRCh37 that direct mapping places on a GRCh37 paralogue or the decoy [`var_private_site_read_trace.tsv`, `var_removed_site_reads_on_T2T.tsv`].
* **Added.** CHM13-lifting adds 1,453 chromosomal sites, 60.6% known, 72% in segdups, EXHET 24.8%. By read fate: reads were at the same position with MAPQ < 25 in direct mapping for 25.1% of sites (86% known), at the same position with MAPQ ≥ 25 for 27.9% (74% known; the direct genotype failed QC or passed in one library), confidently elsewhere for 30.1% (25% known) and elsewhere with MAPQ < 25 for 16.4% (51% known). The sites gained by MAPQ rescue look like ordinary polymorphisms; the sites built from relocated reads are mostly novel.
  CN1-lifting adds 4,432 chromosomal sites of which only 30.4% are known and 89% are in segdups; 73% of them are built from reads that direct mapping places elsewhere (10% / 19% known for the MAPQ ≥ 25 / < 25 groups), and 42% of the relocated reads come from the hs37d5 decoy contig [`var_moved_read_locations.tsv`]. Sites private to both lifted arms (727) are 73.2% known with Ts/Tv 2.51; sites private to the CN1 lift (3,719) are 22.0% known, 92% in segdups and 79% in low-mappability sequence.
* **Moved.** Few calls are merely relocated: 47 of the 1,503 CHM13-added sites and 224 of the 4,446 CN1-added sites are built from reads that supported a removed site in direct mapping. Removal and addition are largely independent events.

### 1.3 Library-level paired statistics (lifted − direct, n = 24)

| metric | CHM13 → hs37d5 | CN1 → hs37d5 |
|---|---|---|
| QC-passing genotypes per library, all sites, all contigs | +29 (95% CI -76 to +66; 15 up / 9 down of 24; p = 0.79) | +497 (95% CI +316 to +971; 22 up / 2 down of 24; p = 1.2e-06) |
| QC-passing genotypes at high-tier sites, all contigs | +34 (95% CI -7 to +80; 15 up / 9 down of 24; p = 0.12) | +478 (95% CI +318 to +946; 22 up / 2 down of 24; p = 8.3e-07) |
| % known among high-tier passing genotypes, all contigs | +1.37 pp (95% CI +1.07 to +2.00; 24 up / 0 down of 24; p = 1.2e-07) | -2.51 pp (95% CI -2.76 to -1.85; 2 up / 22 down of 24; p = 1.5e-04) |
| QC-passing genotypes at high-tier sites, chr1–22,X,Y | +220 (95% CI +132 to +334; 22 up / 2 down of 24; p = 2.7e-05) | +579 (95% CI +364 to +1226; 23 up / 1 down of 24; p = 2.4e-07) |
| % known among high-tier passing genotypes, chr1–22,X,Y | -0.11 pp (95% CI -0.19 to +0.17; 10 up / 14 down of 24; p = 0.58) | -3.86 pp (95% CI -4.15 to -3.29; 1 up / 23 down of 24; p = 9.1e-05) |
| Ts/Tv of high-tier passing genotypes, all contigs | +0.019 (95% CI +0.013 to +0.049; 21 up / 3 down of 24; p = 2.3e-04) | -0.044 (95% CI -0.061 to -0.018; 5 up / 19 down of 24; p = 0.0053) |
| % heterozygous among passing genotypes | -0.68 pp (95% CI -0.76 to -0.42; 2 up / 22 down of 24; p = 5.1e-06) | -0.92 pp (95% CI -1.09 to -0.77; 1 up / 23 down of 24; p = 1.7e-06) |
| % of passing genotypes in segdups | +1.11 pp (95% CI +1.00 to +1.23; 23 up / 1 down of 24; p = 8.3e-07) | +4.35 pp (95% CI +3.96 to +4.70; 24 up / 0 down of 24; p = 1.2e-07) |

Median paired difference with the distribution-free 95% CI of the Hodges–Lehmann shift, libraries up/down, Wilcoxon signed-rank p (descriptive, uncorrected) [`var_library_paired_stats.tsv`, `var_library_paired_stats_primary_chromosomes.tsv`].

* The higher known fraction of the CHM13-lifted arm over all contigs (93.05% → 94.81%) is produced by the loss of decoy/unplaced-contig calls (1,661 → 283 sites). **On the chromosomes the known fraction does not change with CHM13-lifting** (95.45% → 95.22% of sites; per-library difference not distinguishable from zero), while the number of passing genotypes rises. **CN1-lifting lowers it** (91.54% of sites).
* Sensitivity arm (Brazil2, Brazil12; n = 2, no test; flagged, not in any headline): QC-passing genotypes per library change by a median +89 (CHM13-lift) and +133 (CN1-lift) from a median of 30,772; see `var_library_paired_stats.tsv` (`library_subset = sensitivity_Brazil_n2`).
* Tier definition on all 26 libraries (as in FULL_RUN.md): high-tier sites 65,954 / 65,394 / 68,709 (direct / CHM13-lift / CN1-lift), known 92.90% / 94.78% / 90.81% — the same picture; the two Brazil libraries add 61,130 single-library sites to the direct arm.

### 1.4 GRCh38 coordinates

| arm | high-tier sites (all contigs) | on chr1–22,X,Y | % known (chr; 2019 GRCh38 recall) | % in segdups | % in collapsed-duplication stratum (all contigs) |
|---|---|---|---|---|---|
| GRCh38 direct | 65,369 | 64,673 | 88.52 | 15.57 | 1.03 |
| CHM13 → GRCh38 | 64,970 | 64,772 | 88.86 | 16.00 | 0.36 |
| CN1 → GRCh38 | 67,210 | 67,018 | 86.28 | 18.55 | 1.39 |

Same pattern: 97.2% / 97.6% of direct sites shared with the CHM13 / CN1 lift, genotype concordance 99.90% / 99.88%; removed 1,838 / 1,538 (chromosomal: 1,301 / 1,023, 23.2% / 21.3% known); added 1,439 / 3,379 (chromosomal: 43.6% / 23.6% known). Removed sites: reads unmapped after lift at 91.7% / 86.2% of sites; 92.4% / 89.8% of traced reads in T2T sequence absent from GRCh38. Per library on chromosomes: % known +0.02 pp (95% CI -0.09 to +0.53; 14 up / 10 down of 24; p = 0.23) for CHM13-lift and -2.80 pp (95% CI -3.05 to -2.26; 2 up / 22 down of 24; p = 1.1e-04) for CN1-lift. 71% of the sites removed by CHM13-lifting are chromosomal on GRCh38 (no decoy in this reference) and 26% of them lie in the GIAB collapsed-duplication stratum.

### 1.5 Remove, add or move? (explicit statement)

* **CHM13-first + lift removes** a set of calls with the paralogue signature (novel, excess heterozygosity, segdups, decoy) whose reads belong to sequence absent from GRC; it **adds** a larger set of chromosomal calls of mixed quality (about three in five known on GRCh37) and it **moves** very few. Net effect on chromosomes: more passing genotypes, unchanged known fraction, slightly more calls in segdups.
* **CN1-first + lift removes** a similar set and **adds** about three times as many calls, mostly novel, in segdups/low-mappability sequence, built from relocated reads. With the self-built CN1 chains this arm adds suspect calls; whether the chain or the reference content is responsible was not separated.
* Outside those regions the call sets and genotypes are the same in all three arms.

## 2. CHM13-native calls against direct hs37d5 calls (Part C)

CHM13 high tier: 61,309 sites (FULL_RUN.md reported 61,360 with the 26-library tier; 61,360 reproduced here). hs37d5 direct high tier: 65,826. CrossMap lifted 158,940 of the 194,934 CHM13 pass sites, dropped 34,157 because GRCh37 carries the called allele and 1,837 as unmappable [`var_chm13_vs_hs37d5_classes.tsv`].

| class | CHM13 sites | % | % known | EXHET % | HIGH / MODERATE impact | ClinVar P/LP | hs37d5 sites | % | % known | EXHET % | HIGH / MODERATE impact | ClinVar P/LP |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shared | 47,208 | 77.0 | 95.9 | 17.7 | 125 / 6,391 | 3 | 47,208 | 71.7 | 97.0 | 17.8 | 128 / 6,391 | 2 |
| reference-allele flip | 11,188 | 18.2 | 93.0 | 1.3 | 35 / 1,333 | 0 | 14,776 | 22.4 | 97.4 | 0.9 | 98 / 1,696 | 0 |
| paralogue / segdup | 1,165 | 1.9 | 49.8 | 60.0 | 10 / 155 | 3 | 1,606 | 2.4 | 27.5 | 58.1 | 17 / 123 | 0 |
| sequence absent from the other assembly | 607 | 1.0 | 76.0 | 32.9 | 2 / 7 | 0 | 1,499 | 2.3 | 9.3 | 42.5 | 2 / 23 | 0 |
| not liftable | 184 | 0.3 | 55.4 | 12.7 | 1 / 26 | 0 | 0 | – | – | – | – | – |
| other | 957 | 1.6 | 16.1 | 20.7 | 8 / 67 | 0 | 737 | 1.1 | 65.1 | 29.1 | 10 / 54 | 0 |

(% known: 1000 Genomes T2T recall for CHM13 sites, phase 3 for hs37d5 sites. Impact: VEP `--pick`, CAT/Liftoff GENCODE v35 on CHM13, GENCODE v35lift37 on hs37d5. ClinVar: 2022-03-13 CHM13 lift vs 2026-11-29 GRCh37 release — compare within a column group only.)

* **Shared:** 47,208 sites (77.0% of CHM13, 71.7% of hs37d5): 33,496 with the same alleles and 13,712 where the two references carry different alleles and both alleles occur among the libraries (each reference reports the other allele).
* **Reference-allele flip is the main cause of difference in both directions:** 11,188 CHM13 sites (18.2%) are positions where GRCh37 already carries the called allele, and 14,776 hs37d5 sites (22.4%) are positions where CHM13 does. These sites are known polymorphisms (93.0% / 97.4% known, EXHET 1.3% / 0.9%): a difference of reference, not of evidence. The hs37d5-only flips include 98 HIGH-impact and 1,696 MODERATE-impact annotations against 35 and 1,333 for the CHM13-only flips (different gene models; indicative only).
* **Paralogue/segdup:** 1,165 CHM13-only and 1,606 hs37d5-only sites, about half or less known (49.8% / 27.5%) with EXHET 60% / 58%. Each reference has its own set of suspect paralogue calls; the three ClinVar P/LP sites in the CHM13 class are CFH p.Ser1191Leu, CFH p.Val1197Ala and KRT14 p.Arg388Cys (§3).
* **Sequence absent from the other assembly:** 607 CHM13 sites lie in CHM13 sequence without GRCh37 counterpart (76.0% known in the T2T recall, 85% in segdups, 2.8% in CDS; 2 HIGH and 7 MODERATE impact, no ClinVar record). 1,499 hs37d5 sites have no CHM13 image: 1,269 on the decoy contig, 20 on unplaced contigs and 210 on chromosomes.
* **Not liftable / other:** 184 + 957 CHM13 and 737 hs37d5 sites (1.6% / 1.1%), mainly indel representation, a different allele at the position, or a call that passes in one library or fails QC on the other reference (subclasses in the table).
* **ClinVar status by class:** of the 9,400 CHM13 high-tier sites with a ClinVar record, 9,199 are benign/likely benign, 73 VUS, 49 conflicting and 6 P/LP (3 shared: BCS1L, CPT1A, IL4R; 3 paralogue class). hs37d5: 11,419 B/LB, 131 VUS, 66 conflicting, 2 P/LP (BCS1L, CPT1A; IL4R p.Ile75Val is Uncertain significance in the 2026 release). No P/LP record falls in a flip, absent-sequence or not-liftable class.

## 3. ClinVar 2-star P/LP panel and earlier findings (Part D)

### 3.1 Panel by arm (aggregate)

| arm | panel positions with coordinates | covered ≥3 reads in ≥1 library | % | median positions ≥3 reads per library | variants with non-ref genotype before QC | variants with QC-passing carrier | carrier genotypes (het / hom) | variants with ≥2 carriers |
|---|---|---|---|---|---|---|---|---|
| hs37d5_direct | 61,594 | 57,971 | 94.12 | 19,262.5 | 2,283 | 170 | 176 (168 / 8) | 2 |
| hs37d5_from_chm13 | 61,594 | 57,978 | 94.13 | 19,271.5 | 2,281 | 171 | 182 (172 / 10) | 3 |
| hs37d5_from_cn1 | 61,594 | 57,985 | 94.14 | 19,275.0 | 2,279 | 170 | 176 (168 / 8) | 2 |
| chm13_native | 61,587 | 57,976 | 94.14 | 19,285.0 | 2,277 | 171 | 187 (177 / 10) | 4 |
| grch38_direct | 61,594 | 57,874 | 93.96 | 19,222.5 | 2,282 | 170 | 176 (168 / 8) | 2 |
| grch38_from_chm13 | 61,594 | 57,878 | 93.97 | 19,228.0 | 2,279 | 171 | 182 (172 / 10) | 3 |
| grch38_from_cn1 | 61,594 | 57,888 | 93.98 | 19,230.5 | 2,278 | 170 | 176 (168 / 8) | 2 |

[`var_clinvar_by_arm.tsv`]

* **Coverage of the panel is the same in every arm.** Per library the lifted arms cover a median of +7.0 (CHM13-lift; 95% CI +5.0 to +10.0) and +8.5 (CN1-lift; +5.5 to +12.5) more panel positions at ≥ 3 reads than direct hs37d5 mapping, out of a median 19,262.5; CHM13-native +12.0 (+6.5 to +16.5). The differences are consistent in sign (p < 0.001) and negligible in size (< 0.1%) [`var_clinvar_panel_coverage_paired_stats.tsv`].
* **Carriers are the same in every arm except at three variants.** 172 panel variants have ≥ 1 QC-passing carrier in ≥ 1 arm; 3 differ between arms: BCKDHA, CFH, KRT14. On hs37d5 direct, 168 of the 170 variants have a single carrier; all 170 are C>T/G>A changes and 98% of the single carriers are heterozygous — the single-library, damage-type class that the project treats as unconfirmed. Before QC, 2,283 variants have a non-reference genotype (99.0% damage-type); the QC removes the same ones in all arms (most frequent reasons: fewer than 3 alternate reads, one strand, QUAL < 30).
* No panel variant has CHM13 carrying the P/LP allele as its reference base (0 of 67,336 lifted variants), so no carrier is hidden by a reference flip on CHM13.

### 3.2 Earlier findings by arm

Aggregate over 24 primary libraries: QC-passing carriers (het/hom); pooled reads reference-type / variant allele; libraries with ≥ 3 reads [`var_prior_findings.tsv`].

| finding | hs37d5 direct | CHM13 → hs37d5 | CN1 → hs37d5 | CHM13 native | effect of T2T-first mapping |
|---|---|---|---|---|---|
| CPT1A p.Pro479Leu | 6 (1/5); 28/199; 12 | 6 (1/5); 28/199; 12 | 6 (1/5); 28/199; 12 | 6 (1/5); 28/199; 12 | **keeps** — identical evidence in every arm; confirmed finding stands |
| IL4R p.Ile75Val | 6 (4/2); 103/132; 14 | 6 (4/2); 103/132; 14 | 6 (4/2); 103/132; 14 | 6 (4/2); 103/132; 14 | **keeps** — identical in every arm (common polymorphism) |
| BCS1L p.Arg119Ter | 2 (2/0); 159/7; 10 | 2 (2/0); 159/7; 10 | 2 (2/0); 159/7; 10 | 2 (2/0); 159/7; 10 | **keeps** — identical in every arm; still two heterozygous damage-type calls, unconfirmed |
| CFH p.Ser1191Leu | 0 (0/0); 141/0; 12 | 0 (0/0); 141/0; 12 | 0 (0/0); 141/0; 12 | 6 (6/0); 150/159; 16 | artefact exists **only on CHM13-native**; absent in direct GRC and in both lifted arms (lift **does not import** it) |
| CFH p.Val1197Ala | 0 (0/0); 142/0; 11 | 0 (0/0); 142/0; 11 | 0 (0/0); 142/0; 11 | 4 (4/0); 187/184; 16 | as above — CHM13-native only; lifted arms identical to direct |
| KRT14 p.Arg388Cys | 0 (0/0); 301/2; 13 | 6 (4/2); 307/211; 19 | 0 (0/0); 301/2; 13 | 6 (4/2); 302/220; 19 | **worsens with CHM13-first** (the CHM13 artefact is lifted into GRC coordinates); **unchanged with CN1-first** |
| PRSS1 rs111033566 | 0 (0/0); 62/0; 8 | 0 (0/0); 165/0; 14 | 0 (0/0); 165/0; 14 | 0 (0/0); 166/0; 14 | not testable — no alternate read in any arm; lifted arms restore coverage that direct hs37d5 mapping loses |
| ABCD1 rs201774661 | 0 (0/0); 237/0; 13 | 0 (0/0); 237/0; 13 | 0 (0/0); 237/0; 13 | 0 (0/0); 244/0; 13 | not testable — no alternate read in any arm; coverage unchanged |

GRCh38 arms give the same picture (identical counts to the corresponding hs37d5 arms except PRSS1 coverage, which is already complete in direct GRCh38 mapping).

* **CFH p.Ser1191Leu / p.Val1197Ala are artefacts of the CHM13 reference, not of GRC.** On CHM13 the two sites show 159 and 184 variant reads against 150 and 187 reference reads, with every library at depth ≥ 6 in the heterozygous range (0/11/0 and 0/14/0 hom-ref/het/hom-alt). Direct hs37d5 and GRCh38 mapping have 0 variant reads at both sites. The variant-carrying reads align to **CFHR1** on hs37d5 (167 reads, 99% of the variant reads at p.Ser1191Leu; 197 reads, 100% at p.Val1197Ala) [`var_prior_site_read_origin.tsv`]. CHM13 has no CFHR1 or CFHR3 gene model and the hs37d5 CFHR1 and CFHR3 loci have no chain image on CHM13 (0 of 201 and 0 of 202 sampled positions): this is consistent with CHM13 carrying the common CFHR3–CFHR1 deletion, so that CFHR1 reads align to CFH. The lifted arms do not carry the artefact (0 variant reads). p.Val1197Ala lies in the levioSAM2 defer-target BED [`var_prior_sites_in_defer_target.tsv`], which is consistent with reads over this exon taking their direct GRC record instead of the lifted one; the per-read route was not traced.
* **KRT14 p.Arg388Cys is also a CHM13 artefact, and the CHM13 lift imports it.** Direct hs37d5: 2 variant reads of 303, no carrier. CHM13 native and CHM13 → hs37d5: 220 and 211 variant reads, 6 QC-passing carriers (4 het / 2 hom), and 14 of the 15 libraries with depth ≥ 6 in the heterozygous read-fraction range (1/14/0 hom-ref/het/hom-alt). The variant reads align to the pseudogene **KRT16P6** on hs37d5 (227 reads, 99%); only 52 of 209 sampled positions of the hs37d5 KRT16P6 locus have a chain image on CHM13. CN1 → hs37d5 is identical to direct (no carrier). The earlier statement that this variant is "common in 1000G" rests on the 1000 Genomes recall on CHM13, which shares the reference.
* **CPT1A p.Pro479Leu, IL4R p.Ile75Val, BCS1L p.Arg119Ter:** read counts and carriers are identical in all seven arms (CPT1A 199 variant / 28 reference reads, 6 carriers, 5 homozygous; BCS1L 7 variant reads of 166). Reference choice neither strengthens nor weakens them. In the 2026-11-29 ClinVar release CFH p.Val1197Ala is "conflicting" and IL4R p.Ile75Val "uncertain significance".
* **PRSS1 rs111033566 / ABCD1 rs201774661** (false positives of the earlier archaic-genome screen): no library has a variant read in any arm, so these artefacts do not occur in this data set and the effect of T2T-first mapping on them could not be tested. Coverage at the PRSS1 site: 62 reads / 8 libraries (≥ 3 reads) in direct hs37d5 against 165 / 14 in both lifted arms and 166 in direct GRCh38.
* **Lindo 2016 HLA-DQA1 Table 4:**

| SNP | paper PRH derived freq. | hs37d5 direct = both lifted arms: derived fraction (reads), libs ≥3 | CHM13 native: derived fraction (reads), libs ≥3 | CHM13 reference base |
|---|---|---|---|---|
| rs9272426 | 1.0 | 1.00 (12/12), 2 | 1.00 (119/119), 10 | derived |
| rs3207966 | 1.0 | 0.58 (11/19), 1 | 0.99 (142/144), 11 | derived |
| rs3187964 | 0.0 | 0.00 (0/27), 4 | 0.00 (0/176), 11 | ancestral |
| rs1047985 | 1.0 | 0.65 (24/37), 6 | 0.98 (181/185), 11 | derived |
| rs1047989 | 1.0 | 0.99 (81/82), 9 | 1.00 (162/162), 10 | derived |
| rs1047993 | 1.0 | 0.87 (67/77), 10 | 0.94 (114/121), 10 | derived |
| rs10093 | 0.89 | 0.99 (85/86), 8 | 0.99 (175/176), 10 | derived |
| rs1129765 | 0.84 | 0.96 (85/89), 8 | 0.97 (197/203), 11 | derived |
| rs1142323 | 0.77 | 0.96 (66/69), 8 | 0.97 (180/186), 11 | derived |

  The lifted arms keep exactly the direct hs37d5 read counts at all nine SNPs (all nine positions lie in the levioSAM2 defer-target BED). On CHM13-native coordinates the two 5′UTR SNPs that did not replicate on hs37d5 (rs3207966, rs1047985) are at derived fractions 0.99 and 0.98 with 5–8 times more reads, in agreement with the published fixation; CHM13 carries the derived base at eight of the nine sites (hs37d5 at three). The hs37d5 fractions differ from the earlier re-count (0.37 / 0.46 at MAPQ ≥ 30 without duplicate removal) because the calling BAMs are deduplicated, MAPQ ≥ 25, base quality ≥ 30. T2T-first mapping resolves this discrepancy only when the calls are read on CHM13 itself; lifting does not.

## 4. Answers

1. *Does aligning to T2T and lifting to GRC change small-variant calls compared with direct GRC mapping?* For 97–98% of high-tier sites no, and genotypes at shared sites agree at 99.9%. The lift removes calls made from reads of sequence missing in GRC (decoy and paralogue placements) and adds calls in segdups. With the CHM13 chain the chromosomal call set grows by 895 sites (1.4%) at an unchanged known fraction; with the self-built CN1 chains it grows by 3,964 sites (6.2%) and the known fraction falls by 3.9 points. No clinically relevant conclusion of the project depends on the lifted arms, and one P/LP artefact (KRT14) is introduced by the CHM13 lift.
2. *What do the CHM13 calls and annotations tell us against what was found before, and ClinVar?* CHM13 and hs37d5 agree on 47,208 high-tier sites; most of the remainder (11,188 and 14,776 sites) is the reference carrying the other allele. CHM13 contributes 607 sites in sequence absent from GRCh37, none with a ClinVar record. The ClinVar panel is covered equally by every arm and gives the same carriers, with the exceptions that matter: the CFH and KRT14 P/LP calls reported earlier as paralogue artefacts (CFH: every QC-passing carrier heterozygous; KRT14: 4 heterozygous and 2 homozygous carriers here, 16 heterozygous / 0 homozygous in the earlier ANGSD re-genotyping) are produced by the CHM13 reference itself (no CFHR1/CFHR3 sequence; KRT16P6 largely without counterpart) and are absent when the same reads are mapped to GRCh37 or GRCh38. CPT1A p.Pro479Leu is unaffected by the reference. The HLA-DQA1 discrepancy with Lindo 2016 is resolved on CHM13-native coordinates.

## 5. Null and negative results, stated plainly

* CHM13-first + lift does not raise the known-site fraction on chromosomes; the apparent gain over all contigs is the disappearance of decoy-contig calls.
* CN1-first + lift (self-built chains) lowers the known-site fraction and adds mostly novel segdup calls.
* The damage-type (C>T/G>A) fraction of high-tier calls is not changed by lifting.
* ClinVar panel coverage and carriers are not improved by any T2T arm.
* T2T-first mapping does not remove a paralogue artefact at any of the followed P/LP sites in these libraries; it creates two (CFH on CHM13-native, KRT14 on CHM13-native and CHM13-lifted).
* PRSS1/ABCD1: nothing to test in these libraries.
* BCS1L p.Arg119Ter remains unconfirmed in every arm.

## 6. Caveats

* Truth-free proxies only. "Known in 1000 Genomes" favours positions that short reads map well on GRC and cannot credit a correct call in sequence that 1000 Genomes could not call.
* The GRCh38 known rate uses the 2019 GRCh38 recall; it is lower than the GRCh37 rate for that reason and the two must not be compared.
* The CN1 chains are self-built (minimap2 asm5 + netting); the CN1-lifted excess may reflect the chain rather than the reference.
* Exome captures at a median calling depth of about 4× per library at covered sites; the high tier requires two libraries, so rare alleles are in the unconfirmed tier by construction.
* Annotation sets and ClinVar releases differ between CHM13 (2022-03-13 lift, CAT/Liftoff) and hs37d5 (2026-11-29, GENCODE v35lift37).
* Health-relevant findings (CPT1A in particular) are population-level observations covered by the agreement with the Metlakatla and Lax Kw'alaams First Nations and should be discussed with the communities before dissemination.
