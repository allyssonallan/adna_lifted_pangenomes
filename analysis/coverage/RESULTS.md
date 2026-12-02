# Coverage track — results: breadth and depth of coverage across reference builds

Question: *What is the performance of a new reference in horizontal coverage (breadth) and depth between the builds?*

All 26 libraries × 8 BAMs (4 direct + 4 levioSAM2-lifted) were processed at full depth with one filter: mapped primary alignments, MAPQ ≥ 25, duplicates removed (`samtools markdup -r`; single-end rule: same 5′ unclipped coordinate and strand). Headline statistics use the 24 primary libraries (23 Lindo exome captures + shotgun Enoque65); Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports made upstream of this track) are a sensitivity arm and are reported separately. Methods, commands and deviations: `cov_METHODS.md`.

**Update, 2 December 2026.** Sections F and G at the end of this document add (F) the headline comparisons under two other duplicate rules (no duplicate removal; fragment-level removal) and (G) the cause of the chrX PAR and chrY lift-over losses, with two fixes tested without re-mapping. They qualify two statements made below: the small gain in aligned bases of CHM13→hs37d5 over chr1–22, X, Y (table D) is not robust to the duplicate rule, and the lower chrY coverage of the lifted arms is in part the removal of false chrY placements made by the direct GRC mapping in female libraries. All breadth results and the CN1-lifted depth gains are robust.

## Answer in brief

1. **The effect of the reference on breadth and depth is real but small (well under 1% genome-wide and over CDS).** Over chromosomes 1–22, X, Y the median library has 91,427,464 bp covered ≥1× on hs37d5. In hs37d5 coordinates the CN1-lifted arm covers +0.276% (24/24 libraries gain, p=1.2e-07) more bases (median +284,392 bp [+133,047, +415,743]) and the CHM13-lifted arm +0.069% (23/24 libraries gain, p=3.6e-07). In GRCh38 coordinates CN1-lifted gives +0.225% (24/24 libraries gain, p=1.2e-07), while CHM13-lifted is **not different** from direct GRCh38 in breadth (-0.006% (10/24 libraries gain, p=0.065)) and slightly lower in aligned bases (-0.052% (2/24 libraries gain, p=1.2e-06)).
2. **Direct mapping, absolute bp (different coordinate systems).** Relative to direct hs37d5 the bases covered ≥1× on chr1–22, X, Y change by +0.345% (24/24 libraries gain, p=1.2e-07) for GRCh38, +0.572% (24/24 libraries gain, p=1.2e-07) for CHM13 and +0.559% (24/24 libraries gain, p=1.2e-07) for CN1; relative to direct GRCh38, CHM13 gives +0.256% (24/24 libraries gain, p=1.2e-07) and CN1 +0.178% (24/24 libraries gain, p=1.2e-07). Because the T2T assemblies are larger, the *fraction* of the non-N reference covered is lower on them (median % ≥1×: hs37d5 3.198, GRCh38 3.138, CHM13 2.954, CN1 2.970).
3. **CDS.** Against direct mapping to the same build, CDS bases covered ≥1× change by +0.128% (24/24 libraries gain, p=1.2e-07) (CN1→hs37d5), +0.112% (24/24 libraries gain, p=1.2e-07) (CN1→GRCh38), +0.043% (24/24 libraries gain, p=1.2e-07) (CHM13→hs37d5) and -0.001% (10/24 libraries gain, p=0.812) (CHM13→GRCh38; a null result). CDS aligned bases (depth) follow the same pattern: +0.157% (24/24 libraries gain, p=1.2e-07), +0.131% (24/24 libraries gain, p=1.2e-07), +0.038% (23/24 libraries gain, p=8.3e-07), -0.013% (5/24 libraries gain, p=0.004). In the pooled depth of the 24 libraries the CDS covered ≥1× is 94.83% (hs37d5 direct), 94.92% (CHM13→hs37d5), 95.01% (CN1→hs37d5), 94.88% (GRCh38 direct), 94.93% (CHM13→GRCh38), 95.02% (CN1→GRCh38); pooled CDS ≥10×: 86.13%, 86.16%, 86.24%, 86.10%, 86.09%, 86.19% in the same order.
4. **Depth evenness does not change.** Over CDS (23 exomes, median) the coefficient of variation of depth is 1.227 on hs37d5 direct and 1.226 / 1.226 for CN1- / CHM13-lifted; Gini 0.6072 vs 0.6068 / 0.6071; evenness E 0.5405 vs 0.5408 / 0.5406. The largest median paired change over CDS among the four lifted-vs-direct comparisons is 0.0010 (CV), 0.00041 (Gini) and 0.00043 (E): statistically detectable in some comparisons (see `cov_paired_stats.tsv`) but negligible in size.
5. **The gains are concentrated in difficult sequence; ordinary sequence is unchanged.** In hs37d5 coordinates, CN1-lifted vs direct: low-mappability regions +10.103% (24/24 libraries gain, p=1.2e-07), segmental duplications +2.898% (24/24 libraries gain, p=1.2e-07), regions missing or multiply aligned in GRCh38 +14.022% (24/24 libraries gain, p=1.2e-07), KIR +13.307% (23/24 libraries gain, p=2.7e-05), CDS ∩ low mappability +9.201% (24/24 libraries gain, p=1.2e-07), CDS ∩ segdups +3.138% (24/24 libraries gain, p=1.2e-07); not-difficult regions +0.050% (24/24 libraries gain, p=1.2e-07) and CDS ∩ not-difficult +0.006% (15/24 libraries gain, p=0.029). CHM13-lifted vs direct hs37d5: low mappability +1.204% (21/24 libraries gain, p=3.0e-06), segdups -0.011% (11/24 libraries gain, p=0.747), CDS ∩ low mappability +2.065% (24/24 libraries gain, p=1.2e-07), CDS ∩ segdups +0.829% (24/24 libraries gain, p=1.2e-07), KIR +5.316% (23/24 libraries gain, p=2.7e-05). In GRCh38 coordinates: CN1-lifted low mappability +8.086% (24/24 libraries gain, p=1.2e-07), segdups +2.424% (24/24 libraries gain, p=1.2e-07); CHM13-lifted low mappability +0.245% (15/24 libraries gain, p=0.546), segdups -0.125% (11/24 libraries gain, p=0.069); the correct copy of GRCh38 false duplications gains +111.413% (23/24 libraries gain, p=2.7e-05) (CHM13-lifted) and +124.028% (23/24 libraries gain, p=2.7e-05) (CN1-lifted) from a small base (median 1,542 bp).
6. **Losses (negative results).** (a) chrX PAR: CN1→hs37d5 -8.647% (0/24 libraries gain, p=1.2e-07) and CHM13→GRCh38 -35.347% (0/24 libraries gain, p=1.2e-07) (CDS ∩ PAR -9.393% (0/24 libraries gain, p=1.8e-05) and -43.343% (0/24 libraries gain, p=1.2e-07)); CHM13→hs37d5 (+0.765% (17/24 libraries gain, p=5.7e-04)) and CN1→GRCh38 (+0.632% (21/24 libraries gain, p=5.3e-05)) do not show it, so the loss is specific to the source–target pair, not to T2T mapping as such. (b) GRCh38 collapsed-duplication regions change by -17.302% (0/24 libraries gain, p=1.2e-07) with CHM13-lifted (CN1-lifted: +1.362% (14/24 libraries gain, p=1.000)); the KMT2C duplication stratum changes by -46.755% (0/24 libraries gain, p=9.8e-04) / -46.491% (0/24 libraries gain, p=9.8e-04) on GRCh38 (median 254 bp covered in direct GRCh38). (c) MHC: CN1→hs37d5 -0.261% (0/24 libraries gain, p=2.7e-05), CN1→GRCh38 -0.074% (6/24 libraries gain, p=0.003); CHM13→hs37d5 +0.034% (16/24 libraries gain, p=0.005), CHM13→GRCh38 +0.171% (23/24 libraries gain, p=2.7e-05). (d) CHM13→hs37d5 changes by -10.724% (0/24 libraries gain, p=1.2e-07) in the hs37d5 regions missing/multiply aligned in GRCh38. (e) chrY: every lifted arm covers less of chrY than direct mapping (CHM13→hs37d5 -2.250% (0/24 libraries gain, p=1.2e-07), CN1→hs37d5 -1.570% (4/24 libraries gain, p=1.8e-04), CHM13→GRCh38 -5.660% (0/24 libraries gain, p=1.2e-07), CN1→GRCh38 -4.429% (0/24 libraries gain, p=1.2e-07)); chrX as a whole: CHM13→GRCh38 -1.283% (0/24 libraries gain, p=1.2e-07), CN1→hs37d5 -0.234% (0/24 libraries gain, p=1.2e-07). (f) Non-chromosomal contigs (hs37d5 decoy, unplaced, EBV): lifted arms keep only a fraction of the covered bases there (CHM13→hs37d5 -73.889% (0/24 libraries gain, p=1.2e-07), CN1→hs37d5 -66.965% (0/24 libraries gain, p=1.2e-07), CHM13→GRCh38 -28.942% (0/24 libraries gain, p=1.2e-07), CN1→GRCh38 -45.572% (0/24 libraries gain, p=1.2e-07)), so over *all* contigs the hs37d5-lifted arms show fewer covered bases than direct hs37d5 (CHM13→hs37d5 -0.429% (0/24 libraries gain, p=1.2e-07); CN1→hs37d5 -0.138% (7/24 libraries gain, p=4.3e-04)); chrM: CHM13→hs37d5 -0.979% (0/24 libraries gain, p=2.0e-04) (the chrM chain was dropped for that pair upstream). The cause of the chrX PAR and chrY losses is traced read by read in section G (follow-up).
7. **Genes.** Of 20,485 genes with CDS on hs37d5, pooled CDS breadth increases for 551 and decreases for 79 with CN1→hs37d5 (195 / 21 by ≥100 bp; 246 / 38 at BH q<0.05 across libraries; net +62,481 bp), and for 437 / 84 with CHM13→hs37d5 (134 / 15 by ≥100 bp; net +33,545 bp). On GRCh38 (20,386 genes): CN1-lifted 517 gain / 79 loss (net +52,020 bp), CHM13-lifted 411 / 79 (net +18,265 bp). Genes whose pooled CDS coverage (≥100 bp in the direct arm) disappears completely after lift-over: 4 (CHM13→hs37d5), 7 (CN1→hs37d5), 4 (CHM13→GRCh38), 5 (CN1→GRCh38); genes covered (≥100 bp) only in the lifted arm: 19, 34, 17, 26. CMRG genes with CDS: 14 gain / 0 lose of 271 (CN1→hs37d5), 11 / 1 (CHM13→hs37d5), 13 / 0 (CN1→GRCh38), 12 / 2 (CHM13→GRCh38); i.e. more than 94% of CMRG genes show no change in pooled CDS breadth in any lifted arm.
8. **CN1 vs CHM13.** As direct mappings, CN1 covers marginally *fewer* bases than CHM13 on chr1–22, X, Y (-0.043% (2/24 libraries gain, p=6.0e-07); aligned bases -0.050% (1/24 libraries gain, p=2.4e-07)). After lift-over to a common GRC coordinate system the order reverses: CN1-lifted covers +0.224% (24/24 libraries gain, p=1.2e-07) more of hs37d5 and +0.243% (24/24 libraries gain, p=1.2e-07) more of GRCh38 than CHM13-lifted (CDS: +0.084% (24/24 libraries gain, p=1.2e-07) and +0.112% (24/24 libraries gain, p=1.2e-07)), almost entirely in low-mappability and segmental-duplication sequence (low mappability +8.688% (24/24 libraries gain, p=1.2e-07); not-difficult +0.005% (17/24 libraries gain, p=3.7e-04)). Genes: 401 gain / 258 lose pooled CDS breadth on hs37d5 and 384 / 258 on GRCh38. The reversal therefore arises in the lift-over step (the CN1→GRC chains were self-built for this project, the CHM13→GRC chains are the published ones; same commit/defer rules), not in the mapping; whether the extra CN1-lifted coverage in paralogous sequence is correctly placed was not tested here. The direct CN1-vs-CHM13 comparison of CDS matched by gene name is confounded by annotation (CN1: RefSeq Liftoff, 33,581,868 bp for the matched genes; CHM13: GENCODE v35 CAT/Liftoff, 35,061,966 bp) and should not be read as a coverage difference.
9. **Exomes vs shotgun.** The 23 exomes alone give the same estimates as the 24 libraries (tables in section D). Shotgun Enoque65 (non-UDG, 4,022,318 deduplicated reads on hs37d5) shows the same direction over chr1–22, X, Y: CN1→hs37d5 +0.256%, CHM13→hs37d5 +0.145%, CN1→GRCh38 +0.156%, CHM13→GRCh38 +0.021% in bp ≥1×; its few bases at ≥10× (9,988 bp in direct GRCh38, 3,213 bp in direct hs37d5) change by -77.113% (CHM13→GRCh38), -49.489% (CN1→GRCh38), -31.590% (CHM13→hs37d5) and -0.156% (CN1→hs37d5): in three of the four lifted arms a third to three quarters of the high-depth positions of the direct GRC mapping are not reproduced (their location was not examined here).
10. **Sensitivity arm (Brazil2, Brazil12; not in any headline statistic).** Brazil2: CN1→hs37d5 +0.219%, CHM13→hs37d5 +0.102%, CN1→GRCh38 +0.182%, CHM13→GRCh38 +0.033% (bp ≥1×, chr1–22, X, Y). Brazil12 gains about 1.1% in every lifted arm (+1.150%, +1.089%, +1.145%, +1.077%), about four times the primary-set effect and equally for CHM13 and CN1; these libraries are GRCh37-selected exports, so their values are provisional and cannot be generalised.

## What was not found (stated plainly)

* No lifted arm changes breadth or depth by as much as 1% over chr1–22, X, Y or over all CDS in the primary set, and no direct build differs from another by as much as 1% in absolute bp covered; the largest whole-CDS lifted-vs-direct effect is +0.201% (23/24 libraries gain, p=1.2e-06) in CDS bp ≥10× (CN1→hs37d5).
* CHM13 lifted to GRCh38 is not better than mapping to GRCh38 directly: breadth -0.006% (10/24 libraries gain, p=0.065) genome-wide and -0.001% (10/24 libraries gain, p=0.812) over CDS; reads, aligned bases and bp ≥3× / ≥10× are slightly lower (bp ≥10×: -0.097% (3/24 libraries gain, p=6.6e-06)).
* Not-difficult sequence (about 2.31 Gb in each GRC build) gains at most +0.050% (24/24 libraries gain, p=1.2e-07); CDS in not-difficult sequence: +0.006% (15/24 libraries gain, p=0.029) (CN1→hs37d5), -0.027% (1/24 libraries gain, p=6.0e-07) (CHM13→GRCh38, a small loss).
* ClinVar 2-star P/LP sites on hs37d5 (61,594 positions; counts of covered positions only, no genotypes): median covered 40,754 in direct hs37d5; CN1→hs37d5 +10 bp [+6, +17], CHM13→hs37d5 +8 bp [+6, +13] — a gain of about ten positions per library.
* Depth evenness (CV, Gini, E) is unchanged in practical terms.
* Lift-over is not loss-free: it removes coverage from chrX PAR (pair-specific), the MHC (CN1), and from a few genes entirely (section C/E lists).

## Reading the tables

* `cov_genome.tsv` — library × arm × scope (all contigs; chr1–22,X,Y; autosomes; chrX; chrY; chrM; other contigs): reads before/after dedup, aligned bases, bp and % of non-N reference at ≥1/3/10×, mean depth, CV, Gini, evenness E, max depth. Includes `POOLED_primary24` and `POOLED_exome23` (per-base sum of library depths).
* `cov_contigs.tsv` — the same counts per contig.
* `cov_strata.tsv` — library × arm × region for every BED in `strata/` and `strata_cds/` of the arm's coordinate build (plus the union of CMRG gene spans and, on hs37d5, the ClinVar P/LP panel).
* `cov_cmrg_genes.tsv` — library × arm × CMRG gene × {gene span, CDS}.
* `cov_genes_by_build.tsv.gz` — library × arm × gene (CDS merged per gene name) for all 8 arms.
* `cov_paired_stats.tsv` — paired statistics (median, bootstrap 95% CI, Wilcoxon p, BH, gain/loss counts) for every comparison × region × metric × library group.
* `cov_gene_gain_loss.tsv.gz`, `cov_gene_gain_loss_per_library.tsv.gz` — gene-level gains and losses, pooled and per library.
* `cov_top_gains_losses.tsv` — ranked genes, CMRG genes and strata for (i) CHM13-lifted vs direct GRC, (ii) CN1-lifted vs direct GRC, (iii) CN1 vs CHM13.

## A. Genome-wide breadth and depth per arm

Filter in every arm: mapped primary alignments, MAPQ ≥ 25, duplicates removed with `samtools markdup -r`. Statistics on non-N reference bases. Median over the 24 primary libraries (per-library values: `cov_genome.tsv`).

**Chromosomes 1–22, X, Y (the scope comparable across builds)**

| arm | non-N bp | dedup reads | aligned bases | bp ≥1× | % ≥1× | bp ≥3× | % ≥3× | bp ≥10× | % ≥10× | mean depth (×) | CV | Gini | evenness E | pooled-24 bp ≥1× | pooled-24 % ≥1× | pooled-24 bp ≥10× |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hs37d5 direct | 2,858,658,097 | 3,724,115 | 210,742,862 | 91,427,464 | 3.198 | 23,652,927 | 0.827 | 979,930 | 0.0343 | 0.0737 | 8.38 | 0.9850 | 0.0320 | 1,389,784,058 | 48.62 | 93,069,558 |
| CHM13→hs37d5 | 2,858,658,097 | 3,728,270 | 210,860,844 | 91,494,998 | 3.201 | 23,655,429 | 0.828 | 976,784 | 0.0342 | 0.0738 | 8.37 | 0.9850 | 0.0320 | 1,391,266,147 | 48.67 | 93,069,858 |
| CN1→hs37d5 | 2,858,658,097 | 3,735,641 | 211,408,277 | 91,704,946 | 3.208 | 23,717,744 | 0.830 | 985,874 | 0.0345 | 0.0740 | 8.37 | 0.9850 | 0.0321 | 1,392,720,442 | 48.72 | 93,329,487 |
| GRCh38 direct | 2,923,716,080 | 3,739,146 | 211,418,064 | 91,732,134 | 3.138 | 23,714,286 | 0.811 | 984,248 | 0.0337 | 0.0723 | 8.46 | 0.9853 | 0.0314 | 1,395,229,671 | 47.72 | 93,435,191 |
| CHM13→GRCh38 | 2,923,716,080 | 3,737,082 | 211,290,184 | 91,735,452 | 3.138 | 23,685,564 | 0.810 | 975,772 | 0.0334 | 0.0723 | 8.46 | 0.9853 | 0.0314 | 1,395,811,308 | 47.74 | 93,321,120 |
| CN1→GRCh38 | 2,923,716,080 | 3,745,694 | 211,881,096 | 91,963,690 | 3.145 | 23,761,151 | 0.813 | 985,381 | 0.0337 | 0.0725 | 8.45 | 0.9853 | 0.0315 | 1,397,780,465 | 47.81 | 93,592,013 |
| CHM13 direct | 3,114,479,961 | 3,740,006 | 211,534,702 | 91,989,440 | 2.954 | 23,720,972 | 0.762 | 977,946 | 0.0314 | 0.0679 | 8.72 | 0.9862 | 0.0295 | 1,401,398,095 | 45.00 | 93,606,720 |
| CN1 direct | 3,096,132,219 | 3,739,385 | 211,514,482 | 91,945,852 | 2.970 | 23,707,202 | 0.766 | 977,524 | 0.0316 | 0.0683 | 8.70 | 0.9861 | 0.0297 | 1,400,796,696 | 45.24 | 93,545,820 |

**All contigs (includes chrM, hs37d5 decoy / unplaced / EBV contigs)**

| arm | non-N bp | dedup reads | aligned bases | bp ≥1× | % ≥1× | bp ≥3× | % ≥3× | bp ≥10× | % ≥10× | mean depth (×) | CV | Gini | evenness E | pooled-24 bp ≥1× | pooled-24 % ≥1× | pooled-24 bp ≥10× |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hs37d5 direct | 2,900,340,137 | 3,759,196 | 212,675,662 | 92,000,978 | 3.172 | 23,795,450 | 0.820 | 1,012,814 | 0.0349 | 0.0733 | 8.51 | 0.9852 | 0.0317 | 1,400,467,438 | 48.29 | 93,797,872 |
| CHM13→hs37d5 | 2,900,340,137 | 3,737,200 | 211,341,354 | 91,657,542 | 3.160 | 23,688,308 | 0.817 | 986,749 | 0.0340 | 0.0729 | 8.44 | 0.9852 | 0.0316 | 1,393,671,694 | 48.05 | 93,278,029 |
| CN1→hs37d5 | 2,900,340,137 | 3,744,398 | 211,880,142 | 91,918,870 | 3.169 | 23,758,506 | 0.819 | 994,328 | 0.0343 | 0.0731 | 8.42 | 0.9852 | 0.0317 | 1,395,467,305 | 48.11 | 93,603,436 |
| GRCh38 direct | 2,934,876,545 | 3,748,634 | 211,809,776 | 91,853,869 | 3.130 | 23,752,854 | 0.809 | 995,093 | 0.0339 | 0.0722 | 8.47 | 0.9853 | 0.0313 | 1,397,034,783 | 47.60 | 93,616,278 |
| CHM13→GRCh38 | 2,934,876,545 | 3,743,377 | 211,535,546 | 91,827,906 | 3.129 | 23,706,556 | 0.808 | 981,956 | 0.0335 | 0.0721 | 8.47 | 0.9854 | 0.0313 | 1,397,306,184 | 47.61 | 93,439,104 |
| CN1→GRCh38 | 2,934,876,545 | 3,750,625 | 212,075,689 | 92,037,432 | 3.136 | 23,779,399 | 0.810 | 991,477 | 0.0338 | 0.0723 | 8.46 | 0.9853 | 0.0314 | 1,398,595,241 | 47.65 | 93,696,284 |
| CHM13 direct | 3,114,496,529 | 3,744,272 | 211,612,355 | 92,001,734 | 2.954 | 23,728,802 | 0.762 | 984,140 | 0.0316 | 0.0679 | 8.72 | 0.9862 | 0.0295 | 1,401,414,092 | 45.00 | 93,622,440 |
| CN1 direct | 3,096,148,787 | 3,742,494 | 211,574,675 | 91,955,974 | 2.970 | 23,713,993 | 0.766 | 981,954 | 0.0317 | 0.0683 | 8.70 | 0.9861 | 0.0297 | 1,400,812,050 | 45.24 | 93,559,767 |

**Read totals, 24 primary libraries (all contigs)**

| arm | MAPQ≥25 primary reads before dedup (sum) | after dedup (sum) | duplicate fraction, median of 23 exomes | duplicate fraction, Enoque65 |
|---|---|---|---|---|
| hs37d5 direct | 1,122,207,013 | 149,015,939 | 0.8674 | 0.1507 |
| CHM13→hs37d5 | 1,115,911,802 | 148,329,874 | 0.8670 | 0.1491 |
| CN1→hs37d5 | 1,119,241,821 | 148,733,971 | 0.8671 | 0.1492 |
| GRCh38 direct | 1,117,987,698 | 148,638,898 | 0.8672 | 0.1511 |
| CHM13→GRCh38 | 1,116,972,307 | 148,502,193 | 0.8671 | 0.1492 |
| CN1→GRCh38 | 1,120,050,513 | 148,895,277 | 0.8671 | 0.1495 |
| CHM13 direct | 1,118,198,896 | 148,695,109 | 0.8672 | 0.1497 |
| CN1 direct | 1,117,526,809 | 148,608,306 | 0.8672 | 0.1491 |

## D. Paired differences against direct hs37d5 and direct GRCh38

Cell format: median paired difference [bootstrap 95% CI of the median]; median relative difference; two-sided Wilcoxon signed-rank p; libraries with a gain. Lifted arms are compared in the target coordinate system (same BEDs). All rows, metrics and groups: `cov_paired_stats.tsv`.

**Genome (chr1–22, X, Y) — primary24**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +2,304 [+503, +2,806]; +0.042%; p=1.0e-05; 20/24 gain | +69,840 [+6,962, +120,574]; +0.021%; p=4.9e-04; 18/24 gain | +67,535 [+26,809, +119,358]; +0.069%; p=3.6e-07; 23/24 gain | +4,132 [+481, +10,815]; +0.022%; p=0.014; 17/24 gain | +24 [-1,015, +4,910]; -0.099%; p=0.399; 12/24 gain | +0.00002 [+0.00001, +0.00004]; p=3.6e-07; 23/24 gain |
| CN1→hs37d5 vs hs37d5 direct | +11,116 [+4,464, +24,852]; +0.308%; p=1.2e-07; 24/24 gain | +665,415 [+317,324, +1,748,632]; +0.298%; p=1.2e-07; 24/24 gain | +284,392 [+133,047, +415,743]; +0.276%; p=1.2e-07; 24/24 gain | +66,110 [+36,959, +131,976]; +0.303%; p=1.2e-07; 24/24 gain | +3,520 [+927, +66,590]; +0.297%; p=1.3e-05; 20/24 gain | +0.00010 [+0.00005, +0.00015]; p=1.2e-07; 24/24 gain |
| CHM13→GRCh38 vs GRCh38 direct | -742 [-3,362, -336]; -0.038%; p=2.0e-05; 2/24 gain | -157,962 [-320,999, -51,812]; -0.052%; p=1.2e-06; 2/24 gain | -5,042 [-12,952, +1,698]; -0.006%; p=0.065; 10/24 gain | -10,884 [-22,033, -6,060]; -0.045%; p=6.0e-07; 2/24 gain | -2,988 [-8,928, -1,305]; -0.097%; p=6.6e-06; 3/24 gain | -0.00000 [-0.00000, +0.00000]; p=0.065; 10/24 gain |
| CN1→GRCh38 vs GRCh38 direct | +5,896 [+3,485, +22,692]; +0.257%; p=1.2e-07; 24/24 gain | +415,897 [+262,937, +1,579,838]; +0.253%; p=1.2e-07; 24/24 gain | +231,555 [+116,894, +323,731]; +0.225%; p=1.2e-07; 24/24 gain | +59,718 [+23,161, +116,761]; +0.238%; p=3.0e-06; 23/24 gain | +1,419 [+233, +63,490]; +0.258%; p=5.7e-04; 19/24 gain | +0.00008 [+0.00004, +0.00011]; p=1.2e-07; 24/24 gain |

**Genome (chr1–22, X, Y) — exome23**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +2,283 [+503, +2,798]; +0.040%; p=2.1e-05; 19/23 gain | +62,619 [+6,962, +120,574]; +0.021%; p=9.8e-04; 17/23 gain | +66,897 [+26,809, +113,743]; +0.068%; p=7.2e-07; 22/23 gain | +4,189 [+928, +10,815]; +0.024%; p=0.007; 17/23 gain | +130 [-801, +9,637]; +0.003%; p=0.308; 12/23 gain | +0.00002 [+0.00001, +0.00004]; p=7.2e-07; 22/23 gain |
| CN1→hs37d5 vs hs37d5 direct | +11,459 [+4,464, +24,852]; +0.310%; p=2.4e-07; 23/23 gain | +816,731 [+317,324, +1,748,632]; +0.299%; p=2.4e-07; 23/23 gain | +279,487 [+133,047, +431,081]; +0.276%; p=2.4e-07; 23/23 gain | +71,836 [+41,296, +141,109]; +0.302%; p=2.4e-07; 23/23 gain | +4,640 [+961, +66,590]; +0.302%; p=1.0e-05; 20/23 gain | +0.00010 [+0.00005, +0.00015]; p=2.4e-07; 23/23 gain |
| CHM13→GRCh38 vs GRCh38 direct | -734 [-3,219, -336]; -0.034%; p=4.0e-05; 2/23 gain | -132,371 [-320,999, -51,812]; -0.044%; p=2.4e-06; 2/23 gain | -6,235 [-12,952, +606]; -0.008%; p=0.021; 9/23 gain | -7,997 [-22,033, -6,060]; -0.038%; p=1.2e-06; 2/23 gain | -2,937 [-8,928, -1,305]; -0.062%; p=1.3e-05; 3/23 gain | -0.00000 [-0.00000, +0.00000]; p=0.021; 9/23 gain |
| CN1→GRCh38 vs GRCh38 direct | +6,408 [+4,103, +22,692]; +0.258%; p=2.4e-07; 23/23 gain | +445,512 [+287,111, +1,579,838]; +0.257%; p=2.4e-07; 23/23 gain | +223,513 [+116,894, +333,041]; +0.226%; p=2.4e-07; 23/23 gain | +64,639 [+25,830, +123,094]; +0.242%; p=2.4e-07; 23/23 gain | +2,034 [+544, +63,490]; +0.262%; p=1.5e-04; 19/23 gain | +0.00008 [+0.00004, +0.00011]; p=2.4e-07; 23/23 gain |

**Genome (chr1–22, X, Y) — single libraries (difference; relative difference)**

| library | comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× |
|---|---|---|---|---|---|---|
| shotgun_Enoque65 | CHM13→hs37d5 vs hs37d5 direct | +5,690; +0.143% | +214,351; +0.125% | +235,631; +0.145% | -4,325; -0.845% | -1,015; -31.590% |
| shotgun_Enoque65 | CN1→hs37d5 vs hs37d5 direct | +10,772; +0.271% | +448,727; +0.261% | +415,743; +0.256% | +3,059; +0.598% | -5; -0.156% |
| shotgun_Enoque65 | CHM13→GRCh38 vs GRCh38 direct | -3,791; -0.095% | -256,797; -0.149% | +34,262; +0.021% | -37,766; -6.898% | -7,702; -77.113% |
| shotgun_Enoque65 | CN1→GRCh38 vs GRCh38 direct | +3,228; +0.081% | +80,073; +0.046% | +253,921; +0.156% | -25,146; -4.593% | -4,943; -49.489% |
| sensitivity_Brazil2 | CHM13→hs37d5 vs hs37d5 direct | +11,125; +0.099% | +404,364; +0.065% | +551,498; +0.102% | -42,750; -0.649% | -3,172; -98.235% |
| sensitivity_Brazil2 | CN1→hs37d5 vs hs37d5 direct | +26,842; +0.238% | +1,356,149; +0.219% | +1,187,639; +0.219% | +10,654; +0.162% | -509; -15.763% |
| sensitivity_Brazil2 | CHM13→GRCh38 vs GRCh38 direct | -3,132; -0.028% | -521,309; -0.084% | +181,608; +0.033% | -107,100; -1.606% | -14,388; -98.982% |
| sensitivity_Brazil2 | CN1→GRCh38 vs GRCh38 direct | +17,492; +0.154% | +769,392; +0.124% | +991,966; +0.182% | -44,263; -0.664% | -7,815; -53.763% |
| sensitivity_Brazil12 | CHM13→hs37d5 vs hs37d5 direct | +14,805; +1.114% | +626,519; +1.093% | +419,220; +1.089% | +42,281; +0.983% | +1,469; +6.124% |
| sensitivity_Brazil12 | CN1→hs37d5 vs hs37d5 direct | +15,618; +1.175% | +658,441; +1.149% | +442,523; +1.150% | +43,705; +1.017% | +1,895; +7.900% |
| sensitivity_Brazil12 | CHM13→GRCh38 vs GRCh38 direct | +14,609; +1.097% | +620,078; +1.080% | +415,283; +1.077% | +42,704; +0.992% | +1,309; +5.385% |
| sensitivity_Brazil12 | CN1→GRCh38 vs GRCh38 direct | +15,566; +1.169% | +657,595; +1.146% | +441,466; +1.145% | +44,821; +1.041% | +1,743; +7.170% |

**CDS (GENCODE v35, `strata/cds.bed`) — primary24**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +632 [+351, +1,928]; +0.042%; p=1.2e-07; 24/24 gain | +32,322 [+19,402, +118,487]; +0.038%; p=8.3e-07; 23/24 gain | +9,788 [+7,577, +11,896]; +0.043%; p=1.2e-07; 24/24 gain | +5,729 [+3,774, +6,846]; +0.033%; p=8.3e-07; 22/24 gain | +64 [-10, +3,961]; +0.027%; p=0.029; 16/24 gain | +0.00014 [+0.00011, +0.00017]; p=1.2e-07; 24/24 gain |
| CN1→hs37d5 vs hs37d5 direct | +1,919 [+1,364, +7,839]; +0.163%; p=1.2e-07; 24/24 gain | +122,284 [+72,291, +456,824]; +0.157%; p=1.2e-07; 24/24 gain | +27,392 [+22,212, +34,597]; +0.128%; p=1.2e-07; 24/24 gain | +17,916 [+9,775, +26,974]; +0.143%; p=1.2e-07; 24/24 gain | +2,269 [+607, +16,866]; +0.201%; p=1.2e-06; 23/24 gain | +0.00043 [+0.00040, +0.00046]; p=1.2e-07; 24/24 gain |
| CHM13→GRCh38 vs GRCh38 direct | -147 [-751, -53]; -0.020%; p=0.002; 5/24 gain | -7,598 [-33,033, -2,634]; -0.013%; p=0.004; 5/24 gain | -250 [-1,184, +1,273]; -0.001%; p=0.812; 10/24 gain | -764 [-2,494, -429]; -0.008%; p=0.002; 5/24 gain | -178 [-1,091, +9]; -0.011%; p=0.003; 8/24 gain | -0.00002 [-0.00004, +0.00000]; p=0.264; 8/24 gain |
| CN1→GRCh38 vs GRCh38 direct | +1,618 [+1,151, +6,137]; +0.137%; p=1.2e-07; 24/24 gain | +100,200 [+63,079, +321,571]; +0.131%; p=1.2e-07; 24/24 gain | +24,346 [+19,402, +29,524]; +0.112%; p=1.2e-07; 24/24 gain | +15,072 [+8,899, +23,460]; +0.117%; p=3.6e-07; 23/24 gain | +1,746 [+236, +14,274]; +0.227%; p=3.6e-07; 23/24 gain | +0.00040 [+0.00038, +0.00043]; p=1.2e-07; 24/24 gain |

**CDS (GENCODE v35, `strata/cds.bed`) — exome23**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +697 [+438, +2,004]; +0.043%; p=2.4e-07; 23/23 gain | +33,079 [+20,749, +121,458]; +0.039%; p=2.4e-07; 23/23 gain | +9,886 [+9,289, +12,128]; +0.042%; p=2.4e-07; 23/23 gain | +5,931 [+4,245, +7,329]; +0.032%; p=1.7e-06; 21/23 gain | +118 [+1, +6,128]; +0.028%; p=0.020; 16/23 gain | +0.00015 [+0.00013, +0.00017]; p=2.4e-07; 23/23 gain |
| CN1→hs37d5 vs hs37d5 direct | +1,999 [+1,379, +7,839]; +0.163%; p=2.4e-07; 23/23 gain | +128,705 [+81,791, +456,824]; +0.156%; p=2.4e-07; 23/23 gain | +28,343 [+23,256, +35,665]; +0.126%; p=2.4e-07; 23/23 gain | +18,032 [+12,497, +26,974]; +0.142%; p=2.4e-07; 23/23 gain | +3,118 [+782, +19,321]; +0.174%; p=1.7e-06; 22/23 gain | +0.00044 [+0.00040, +0.00046]; p=2.4e-07; 23/23 gain |
| CHM13→GRCh38 vs GRCh38 direct | -150 [-751, -53]; -0.021%; p=6.4e-04; 4/23 gain | -7,698 [-33,033, -2,982]; -0.013%; p=0.002; 4/23 gain | -312 [-1,184, +496]; -0.001%; p=0.988; 9/23 gain | -919 [-2,509, -504]; -0.008%; p=0.002; 4/23 gain | -191 [-1,091, -41]; -0.011%; p=0.002; 7/23 gain | -0.00003 [-0.00005, -0.00000]; p=0.134; 7/23 gain |
| CN1→GRCh38 vs GRCh38 direct | +1,734 [+1,205, +6,598]; +0.137%; p=2.4e-07; 23/23 gain | +109,945 [+67,654, +368,126]; +0.131%; p=2.4e-07; 23/23 gain | +24,982 [+20,704, +30,768]; +0.112%; p=2.4e-07; 23/23 gain | +15,601 [+9,588, +23,460]; +0.116%; p=7.2e-07; 22/23 gain | +2,697 [+379, +17,019]; +0.221%; p=7.2e-07; 22/23 gain | +0.00041 [+0.00038, +0.00043]; p=2.4e-07; 23/23 gain |

**CDS (GENCODE v35, `strata/cds.bed`) — single libraries (difference; relative difference)**

| library | comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× |
|---|---|---|---|---|---|---|
| shotgun_Enoque65 | CHM13→hs37d5 vs hs37d5 direct | +9; +0.012% | -2,856; -0.105% | +3,528; +0.153% | +540; +1.563% | -21; -0.280% |
| shotgun_Enoque65 | CN1→hs37d5 vs hs37d5 direct | +289; +0.370% | +10,402; +0.383% | +5,369; +0.233% | +609; +1.763% | +45; +0.600% |
| shotgun_Enoque65 | CHM13→GRCh38 vs GRCh38 direct | +153; +0.195% | +4,922; +0.181% | +2,997; +0.130% | +477; +1.375% | +25; +0.335% |
| shotgun_Enoque65 | CN1→GRCh38 vs GRCh38 direct | +275; +0.351% | +9,902; +0.364% | +5,130; +0.222% | +565; +1.628% | +45; +0.603% |
| sensitivity_Brazil2 | CHM13→hs37d5 vs hs37d5 direct | -39; -0.016% | -4,212; -0.044% | +3,389; +0.041% | -339; -0.242% | -255; -3.954% |
| sensitivity_Brazil2 | CN1→hs37d5 vs hs37d5 direct | +321; +0.134% | +12,635; +0.131% | +9,962; +0.121% | +352; +0.251% | -17; -0.264% |
| sensitivity_Brazil2 | CHM13→GRCh38 vs GRCh38 direct | +38; +0.016% | +1,481; +0.015% | +1,608; +0.020% | -75; -0.054% | +0; +0.000% |
| sensitivity_Brazil2 | CN1→GRCh38 vs GRCh38 direct | +291; +0.121% | +12,047; +0.124% | +9,392; +0.114% | +332; +0.237% | +14; +0.218% |
| sensitivity_Brazil12 | CHM13→hs37d5 vs hs37d5 direct | +971; +0.275% | +38,501; +0.278% | +21,913; +0.261% | +4,204; +0.321% | +67; +3.166% |
| sensitivity_Brazil12 | CN1→hs37d5 vs hs37d5 direct | +1,112; +0.315% | +43,683; +0.315% | +24,187; +0.288% | +4,940; +0.377% | +100; +4.726% |
| sensitivity_Brazil12 | CHM13→GRCh38 vs GRCh38 direct | +944; +0.268% | +37,369; +0.270% | +20,845; +0.248% | +4,412; +0.337% | +27; +1.252% |
| sensitivity_Brazil12 | CN1→GRCh38 vs GRCh38 direct | +1,097; +0.311% | +42,855; +0.309% | +23,542; +0.280% | +5,120; +0.391% | +39; +1.809% |

**RefSeq CDS (`strata/refseq_cds.bed`) — primary24**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +652 [+369, +1,995]; +0.046%; p=1.2e-07; 24/24 gain | +33,704 [+19,788, +121,821]; +0.040%; p=1.2e-07; 24/24 gain | +9,645 [+7,452, +11,420]; +0.043%; p=1.2e-07; 24/24 gain | +5,527 [+3,676, +6,674]; +0.033%; p=8.3e-07; 22/24 gain | +179 [+9, +3,710]; +0.032%; p=0.007; 18/24 gain | +0.00015 [+0.00010, +0.00017]; p=1.2e-07; 24/24 gain |
| CN1→hs37d5 vs hs37d5 direct | +1,856 [+1,312, +7,691]; +0.162%; p=1.2e-07; 24/24 gain | +118,084 [+71,435, +447,453]; +0.154%; p=1.2e-07; 24/24 gain | +26,055 [+21,089, +32,722]; +0.123%; p=1.2e-07; 24/24 gain | +17,396 [+9,575, +26,330]; +0.142%; p=1.2e-07; 24/24 gain | +2,256 [+661, +16,278]; +0.212%; p=1.2e-06; 23/24 gain | +0.00042 [+0.00040, +0.00046]; p=1.2e-07; 24/24 gain |
| CHM13→GRCh38 vs GRCh38 direct | -150 [-804, -68]; -0.021%; p=0.001; 5/24 gain | -8,602 [-36,758, -2,719]; -0.015%; p=0.001; 5/24 gain | -570 [-1,627, +1,029]; -0.002%; p=0.877; 10/24 gain | -818 [-2,518, -495]; -0.009%; p=3.7e-04; 5/24 gain | -302 [-1,334, +9]; -0.012%; p=0.002; 8/24 gain | -0.00003 [-0.00004, -0.00001]; p=0.121; 6/24 gain |
| CN1→GRCh38 vs GRCh38 direct | +1,586 [+1,122, +6,057]; +0.137%; p=1.2e-07; 24/24 gain | +98,516 [+61,556, +313,913]; +0.131%; p=1.2e-07; 24/24 gain | +23,820 [+18,875, +28,552]; +0.110%; p=1.2e-07; 24/24 gain | +14,776 [+8,877, +23,237]; +0.117%; p=3.6e-07; 23/24 gain | +1,732 [+216, +14,230]; +0.228%; p=3.6e-07; 23/24 gain | +0.00040 [+0.00038, +0.00042]; p=1.2e-07; 24/24 gain |

**RefSeq CDS (`strata/refseq_cds.bed`) — exome23**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× | evenness E |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | +725 [+434, +2,059]; +0.045%; p=2.4e-07; 23/23 gain | +36,448 [+20,472, +122,011]; +0.039%; p=2.4e-07; 23/23 gain | +9,656 [+8,505, +11,664]; +0.042%; p=2.4e-07; 23/23 gain | +5,757 [+4,202, +7,471]; +0.032%; p=1.7e-06; 21/23 gain | +303 [+9, +5,869]; +0.032%; p=0.007; 17/23 gain | +0.00016 [+0.00013, +0.00017]; p=2.4e-07; 23/23 gain |
| CN1→hs37d5 vs hs37d5 direct | +1,947 [+1,354, +7,691]; +0.162%; p=2.4e-07; 23/23 gain | +125,485 [+78,508, +447,453]; +0.153%; p=2.4e-07; 23/23 gain | +26,870 [+22,683, +33,910]; +0.122%; p=2.4e-07; 23/23 gain | +17,492 [+12,091, +26,330]; +0.140%; p=2.4e-07; 23/23 gain | +3,109 [+774, +18,840]; +0.195%; p=1.7e-06; 22/23 gain | +0.00042 [+0.00040, +0.00046]; p=2.4e-07; 23/23 gain |
| CHM13→GRCh38 vs GRCh38 direct | -153 [-804, -68]; -0.023%; p=6.4e-04; 4/23 gain | -9,016 [-36,758, -2,719]; -0.016%; p=9.8e-04; 4/23 gain | -649 [-1,627, +235]; -0.002%; p=0.665; 9/23 gain | -994 [-2,625, -522]; -0.009%; p=2.1e-04; 4/23 gain | -391 [-1,334, -62]; -0.012%; p=0.001; 7/23 gain | -0.00003 [-0.00005, -0.00001]; p=0.048; 5/23 gain |
| CN1→GRCh38 vs GRCh38 direct | +1,706 [+1,197, +6,542]; +0.136%; p=2.4e-07; 23/23 gain | +108,711 [+67,412, +363,921]; +0.131%; p=2.4e-07; 23/23 gain | +24,340 [+20,230, +28,676]; +0.109%; p=2.4e-07; 23/23 gain | +15,381 [+9,500, +23,237]; +0.117%; p=7.2e-07; 22/23 gain | +2,679 [+367, +16,763]; +0.223%; p=7.2e-07; 22/23 gain | +0.00040 [+0.00039, +0.00042]; p=2.4e-07; 23/23 gain |

**RefSeq CDS (`strata/refseq_cds.bed`) — single libraries (difference; relative difference)**

| library | comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥3× | bp ≥10× |
|---|---|---|---|---|---|---|
| shotgun_Enoque65 | CHM13→hs37d5 vs hs37d5 direct | +173; +0.242% | +5,752; +0.235% | +3,460; +0.155% | +569; +2.226% | +25; +2.142% |
| shotgun_Enoque65 | CN1→hs37d5 vs hs37d5 direct | +223; +0.312% | +7,642; +0.312% | +5,111; +0.229% | +559; +2.187% | +29; +2.485% |
| shotgun_Enoque65 | CHM13→GRCh38 vs GRCh38 direct | +145; +0.203% | +4,680; +0.191% | +2,703; +0.121% | +504; +1.972% | +25; +2.203% |
| shotgun_Enoque65 | CN1→GRCh38 vs GRCh38 direct | +212; +0.297% | +7,296; +0.298% | +4,896; +0.220% | +551; +2.156% | +29; +2.555% |
| sensitivity_Brazil2 | CHM13→hs37d5 vs hs37d5 direct | +71; +0.031% | +1,851; +0.020% | +2,992; +0.038% | -301; -0.236% | -31; -59.615% |
| sensitivity_Brazil2 | CN1→hs37d5 vs hs37d5 direct | +264; +0.115% | +10,497; +0.114% | +8,695; +0.110% | +393; +0.308% | -31; -59.615% |
| sensitivity_Brazil2 | CHM13→GRCh38 vs GRCh38 direct | +33; +0.014% | +1,300; +0.014% | +1,463; +0.019% | -66; -0.052% | +0; +0.000% |
| sensitivity_Brazil2 | CN1→GRCh38 vs GRCh38 direct | +224; +0.098% | +9,466; +0.103% | +7,880; +0.100% | +324; +0.254% | +0; +0.000% |
| sensitivity_Brazil12 | CHM13→hs37d5 vs hs37d5 direct | +964; +0.276% | +38,249; +0.279% | +21,722; +0.261% | +4,183; +0.322% | +67; +3.174% |
| sensitivity_Brazil12 | CN1→hs37d5 vs hs37d5 direct | +1,066; +0.305% | +41,727; +0.304% | +23,309; +0.280% | +4,646; +0.358% | +100; +4.737% |
| sensitivity_Brazil12 | CHM13→GRCh38 vs GRCh38 direct | +932; +0.267% | +36,976; +0.270% | +20,659; +0.248% | +4,330; +0.334% | +27; +1.255% |
| sensitivity_Brazil12 | CN1→GRCh38 vs GRCh38 direct | +1,070; +0.307% | +41,729; +0.304% | +23,113; +0.278% | +4,895; +0.378% | +39; +1.813% |

### Direct CHM13 and CN1 against the GRC builds (different coordinate systems)

**Absolute bp, chr1–22, X, Y — primary24**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥10× |
|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | +12,792 [+2,637, +21,368]; +0.255%; p=1.2e-07; 24/24 gain | +847,997 [+217,541, +1,646,944]; +0.264%; p=1.2e-07; 24/24 gain | +326,978 [+130,095, +635,313]; +0.345%; p=1.2e-07; 24/24 gain | +4,700 [-36, +37,899]; +0.188%; p=0.005; 15/24 gain |
| CHM13 direct vs hs37d5 direct | +16,328 [+4,565, +32,764]; +0.391%; p=1.2e-07; 24/24 gain | +873,920 [+383,640, +2,564,530]; +0.395%; p=1.2e-07; 24/24 gain | +561,976 [+206,374, +1,027,631]; +0.572%; p=1.2e-07; 24/24 gain | -74 [-627, +58,555]; -0.065%; p=0.143; 12/24 gain |
| CN1 direct vs hs37d5 direct | +15,710 [+3,476, +29,798]; +0.333%; p=1.2e-07; 24/24 gain | +843,928 [+292,831, +2,256,906]; +0.341%; p=1.2e-07; 24/24 gain | +518,388 [+182,875, +938,977]; +0.559%; p=1.2e-07; 24/24 gain | -144 [-911, +50,953]; -0.219%; p=0.303; 11/24 gain |
| CHM13 direct vs GRCh38 direct | +2,444 [+1,124, +11,534]; +0.137%; p=8.3e-07; 23/24 gain | +175,334 [+77,547, +971,180]; +0.135%; p=8.3e-07; 23/24 gain | +240,802 [+69,042, +517,301]; +0.256%; p=1.2e-07; 24/24 gain | -7 [-642, +20,656]; +0.024%; p=0.178; 12/24 gain |
| CN1 direct vs GRCh38 direct | +1,714 [+686, +8,430]; +0.091%; p=6.6e-06; 23/24 gain | +118,834 [+45,904, +595,553]; +0.088%; p=6.6e-06; 23/24 gain | +198,728 [+49,356, +428,647]; +0.178%; p=1.2e-07; 24/24 gain | -124 [-1,542, +13,054]; -0.082%; p=0.406; 11/24 gain |
| CN1 direct vs CHM13 direct | -1,062 [-4,358, -424]; -0.047%; p=2.4e-07; 1/24 gain | -88,644 [-375,627, -27,295]; -0.050%; p=2.4e-07; 1/24 gain | -35,608 [-66,535, -18,357]; -0.043%; p=6.0e-07; 2/24 gain | -2,666 [-7,602, -6]; -0.037%; p=6.5e-04; 7/24 gain |

**Absolute bp, chr1–22, X, Y — exome23**

| comparison | dedup reads | aligned bases (bp) | bp ≥1× | bp ≥10× |
|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | +10,546 [+2,637, +22,303]; +0.253%; p=2.4e-07; 23/23 gain | +698,293 [+217,541, +1,646,944]; +0.257%; p=2.4e-07; 23/23 gain | +310,824 [+130,095, +635,313]; +0.345%; p=2.4e-07; 23/23 gain | +3,157 [-36, +37,899]; +0.184%; p=0.009; 14/23 gain |
| CHM13 direct vs hs37d5 direct | +12,180 [+4,565, +32,764]; +0.388%; p=2.4e-07; 23/23 gain | +793,293 [+383,640, +2,564,530]; +0.391%; p=2.4e-07; 23/23 gain | +542,876 [+206,374, +1,174,980]; +0.569%; p=2.4e-07; 23/23 gain | +96 [-485, +58,555]; +0.037%; p=0.111; 12/23 gain |
| CN1 direct vs hs37d5 direct | +11,761 [+3,476, +31,735]; +0.331%; p=2.4e-07; 23/23 gain | +771,868 [+292,831, +2,299,686]; +0.341%; p=2.4e-07; 23/23 gain | +491,085 [+182,875, +1,087,361]; +0.565%; p=2.4e-07; 23/23 gain | -124 [-893, +50,953]; -0.155%; p=0.234; 11/23 gain |
| CHM13 direct vs GRCh38 direct | +2,670 [+1,634, +11,534]; +0.139%; p=2.4e-07; 23/23 gain | +194,487 [+95,000, +971,180]; +0.137%; p=2.4e-07; 23/23 gain | +240,884 [+69,042, +539,667]; +0.279%; p=2.4e-07; 23/23 gain | +96 [-642, +20,656]; +0.084%; p=0.126; 12/23 gain |
| CN1 direct vs GRCh38 direct | +1,793 [+839, +9,432]; +0.096%; p=2.4e-07; 23/23 gain | +119,756 [+65,371, +652,742]; +0.093%; p=2.4e-07; 23/23 gain | +192,567 [+49,356, +452,048]; +0.183%; p=2.4e-07; 23/23 gain | -88 [-1,542, +13,054]; -0.054%; p=0.315; 11/23 gain |
| CN1 direct vs CHM13 direct | -1,089 [-4,358, -424]; -0.049%; p=4.8e-07; 1/23 gain | -90,809 [-375,627, -21,920]; -0.050%; p=4.8e-07; 1/23 gain | -35,385 [-66,535, -18,250]; -0.046%; p=1.2e-06; 2/23 gain | -3,205 [-7,602, -6]; -0.037%; p=0.001; 7/23 gain |

**CDS of genes matched by name — primary24**

| comparison | genes | CDS bp (test) | CDS bp (ref) | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | 20,315 | 36,261,932 | 36,178,837 | +13,738 [+9,142, +16,671]; +0.064%; p=1.2e-07; 24/24 gain | +19 [-64, +4,878]; +0.002%; p=0.072; 12/24 gain | -0.1003 [-0.1315, -0.0632]; p=1.2e-07; 0/24 gain | -0.0038 [-0.0142, -0.0021]; p=1.2e-07; 0/24 gain |
| CHM13 direct vs hs37d5 direct | 20,218 | 36,404,529 | 36,098,023 | +61,302 [+36,803, +82,763]; +0.298%; p=1.2e-07; 24/24 gain | +4,592 [+1,315, +32,185]; +0.260%; p=5.3e-05; 18/24 gain | -0.3442 [-0.4318, -0.1926]; p=1.2e-07; 0/24 gain | -0.0104 [-0.0420, -0.0052]; p=3.6e-07; 1/24 gain |
| CN1 direct vs hs37d5 direct | 19,138 | 33,584,101 | 34,806,269 | -470,522 [-605,984, -229,299]; -2.128%; p=1.2e-07; 0/24 gain | -9,785 [-219,987, -1,338]; -1.838%; p=1.2e-07; 0/24 gain | +0.7934 [+0.5677, +0.9413]; p=1.2e-07; 24/24 gain | +0.0328 [+0.0163, +0.1295]; p=1.2e-07; 24/24 gain |
| CHM13 direct vs GRCh38 direct | 20,284 | 36,476,121 | 36,245,898 | +38,448 [+22,555, +55,714]; +0.197%; p=1.2e-07; 24/24 gain | +4,719 [+1,836, +20,564]; +0.182%; p=3.0e-05; 20/24 gain | -0.2788 [-0.3369, -0.1539]; p=1.2e-07; 0/24 gain | -0.0082 [-0.0328, -0.0037]; p=6.0e-07; 1/24 gain |
| CN1 direct vs GRCh38 direct | 19,185 | 33,636,165 | 34,910,101 | -498,551 [-639,056, -247,072]; -2.256%; p=1.2e-07; 0/24 gain | -10,336 [-235,991, -1,275]; -1.945%; p=2.4e-07; 1/24 gain | +0.7950 [+0.5710, +0.9517]; p=1.2e-07; 24/24 gain | +0.0329 [+0.0165, +0.1313]; p=1.2e-07; 24/24 gain |
| CN1 direct vs CHM13 direct | 19,153 | 33,581,868 | 35,061,966 | -540,304 [-692,019, -268,668]; -2.446%; p=1.2e-07; 0/24 gain | -14,666 [-256,389, -3,431]; -2.201%; p=3.6e-07; 1/24 gain | +1.0618 [+0.7090, +1.2311]; p=1.2e-07; 24/24 gain | +0.0404 [+0.0203, +0.1604]; p=1.2e-07; 24/24 gain |

**CDS of genes matched by name — exome23**

| comparison | genes | CDS bp (test) | CDS bp (ref) | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | 20,315 | 36,261,932 | 36,178,837 | +13,794 [+11,100, +17,240]; +0.064%; p=2.4e-07; 23/23 gain | +38 [-81, +4,878]; +0.004%; p=0.054; 12/23 gain | -0.1009 [-0.1331, -0.0812]; p=2.4e-07; 0/23 gain | -0.0040 [-0.0142, -0.0023]; p=2.4e-07; 0/23 gain |
| CHM13 direct vs hs37d5 direct | 20,218 | 36,404,529 | 36,098,023 | +63,547 [+49,325, +85,358]; +0.298%; p=2.4e-07; 23/23 gain | +5,459 [+1,315, +32,185]; +0.260%; p=1.1e-04; 17/23 gain | -0.3515 [-0.4318, -0.2799]; p=2.4e-07; 0/23 gain | -0.0117 [-0.0420, -0.0076]; p=2.4e-07; 0/23 gain |
| CN1 direct vs hs37d5 direct | 19,138 | 33,584,101 | 34,806,269 | -474,030 [-616,810, -347,477]; -2.097%; p=2.4e-07; 0/23 gain | -13,925 [-219,987, -1,646]; -1.841%; p=2.4e-07; 0/23 gain | +0.8155 [+0.7637, +1.0195]; p=2.4e-07; 23/23 gain | +0.0357 [+0.0221, +0.1295]; p=2.4e-07; 23/23 gain |
| CHM13 direct vs GRCh38 direct | 20,284 | 36,476,121 | 36,245,898 | +40,840 [+31,031, +58,795]; +0.193%; p=2.4e-07; 23/23 gain | +4,759 [+1,836, +20,564]; +0.178%; p=6.0e-05; 19/23 gain | -0.2871 [-0.3369, -0.2255]; p=2.4e-07; 0/23 gain | -0.0091 [-0.0328, -0.0059]; p=2.4e-07; 0/23 gain |
| CN1 direct vs GRCh38 direct | 19,185 | 33,636,165 | 34,910,101 | -502,074 [-650,378, -370,053]; -2.219%; p=2.4e-07; 0/23 gain | -14,830 [-235,991, -1,352]; -1.952%; p=2.4e-07; 0/23 gain | +0.8132 [+0.7522, +1.0188]; p=2.4e-07; 23/23 gain | +0.0357 [+0.0225, +0.1313]; p=2.4e-07; 23/23 gain |
| CN1 direct vs CHM13 direct | 19,153 | 33,581,868 | 35,061,966 | -549,743 [-703,036, -399,376]; -2.414%; p=2.4e-07; 0/23 gain | -19,165 [-256,389, -3,611]; -2.194%; p=4.8e-07; 1/23 gain | +1.0942 [+0.9887, +1.3137]; p=2.4e-07; 23/23 gain | +0.0445 [+0.0278, +0.1604]; p=2.4e-07; 23/23 gain |

**CDS of genes matched by name — single libraries**

| library | comparison | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|
| shotgun_Enoque65 | GRCh38 direct vs hs37d5 direct | +2,862; +0.122% | -64; -0.847% | -0.0070 | -0.0001 |
| shotgun_Enoque65 | CHM13 direct vs hs37d5 direct | +11,305; +0.482% | +2,531; +33.630% | -0.0237 | +0.0014 |
| shotgun_Enoque65 | CN1 direct vs hs37d5 direct | -75,141; -3.311% | -20; -1.751% | +0.0135 | +0.0001 |
| shotgun_Enoque65 | CHM13 direct vs GRCh38 direct | +7,658; +0.326% | +2,563; +34.201% | -0.0199 | +0.0015 |
| shotgun_Enoque65 | CN1 direct vs GRCh38 direct | -80,247; -3.527% | +12; +1.081% | +0.0083 | +0.0001 |
| shotgun_Enoque65 | CN1 direct vs CHM13 direct | -86,095; -3.774% | -37; -3.192% | +0.0304 | +0.0003 |
| sensitivity_Brazil2 | GRCh38 direct vs hs37d5 direct | +6,066; +0.073% | -31; -0.479% | -0.0361 | -0.0005 |
| sensitivity_Brazil2 | CHM13 direct vs hs37d5 direct | +35,636; +0.427% | +2,599; +40.145% | -0.0967 | +0.0003 |
| sensitivity_Brazil2 | CN1 direct vs hs37d5 direct | -302,794; -3.747% | -31; -59.615% | -0.0568 | -0.0007 |
| sensitivity_Brazil2 | CHM13 direct vs GRCh38 direct | +26,199; +0.313% | +2,630; +40.819% | -0.0737 | +0.0006 |
| sensitivity_Brazil2 | CN1 direct vs GRCh38 direct | -317,464; -3.919% | +0; +0.000% | -0.0650 | -0.0007 |
| sensitivity_Brazil2 | CN1 direct vs CHM13 direct | -341,100; -4.199% | +0; +0.000% | +0.0054 | +0.0001 |
| sensitivity_Brazil12 | GRCh38 direct vs hs37d5 direct | +5,563; +0.065% | +40; +1.890% | -0.0389 | -0.0007 |
| sensitivity_Brazil12 | CHM13 direct vs hs37d5 direct | +17,050; +0.199% | +142; +6.711% | -0.1530 | -0.0026 |
| sensitivity_Brazil12 | CN1 direct vs hs37d5 direct | -195,577; -2.341% | +53; +2.557% | +0.2913 | +0.0045 |
| sensitivity_Brazil12 | CHM13 direct vs GRCh38 direct | +9,716; +0.113% | +102; +4.731% | -0.1227 | -0.0021 |
| sensitivity_Brazil12 | CN1 direct vs GRCh38 direct | -205,834; -2.460% | -8; -0.375% | +0.2958 | +0.0046 |
| sensitivity_Brazil12 | CN1 direct vs CHM13 direct | -214,096; -2.556% | -11; -0.515% | +0.4153 | +0.0066 |

**CDS of genes matched by name with CDS length within 1% in both builds — primary24**

| comparison | genes | CDS bp (test) | CDS bp (ref) | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | 20,183 | 35,922,578 | 35,922,326 | +6,254 [+4,339, +7,567]; +0.032%; p=1.2e-07; 24/24 gain | +322 [-41, +2,965]; +0.019%; p=0.022; 13/24 gain | +0.0172 [+0.0118, +0.0207]; p=1.2e-07; 24/24 gain | +0.0006 [+0.0003, +0.0022]; p=1.2e-07; 24/24 gain |
| CHM13 direct vs hs37d5 direct | 18,380 | 34,714,551 | 34,627,923 | +57,980 [+35,504, +75,293]; +0.283%; p=1.2e-07; 24/24 gain | +4,780 [+1,373, +31,798]; +0.272%; p=4.4e-05; 19/24 gain | +0.0163 [+0.0122, +0.0221]; p=1.2e-07; 24/24 gain | +0.0015 [+0.0004, +0.0030]; p=6.0e-07; 23/24 gain |
| CN1 direct vs hs37d5 direct | 8,545 | 14,331,606 | 14,323,436 | +4,130 [+1,887, +6,594]; +0.059%; p=2.3e-06; 23/24 gain | -12 [-183, +15]; -0.006%; p=0.391; 10/24 gain | +0.0008 [-0.0051, +0.0065]; p=0.456; 14/24 gain | -0.0011 [-0.0027, -0.0003]; p=3.6e-07; 1/24 gain |
| CHM13 direct vs GRCh38 direct | 18,545 | 35,015,035 | 34,927,819 | +45,399 [+27,715, +61,958]; +0.230%; p=1.2e-07; 24/24 gain | +4,670 [+1,547, +25,203]; +0.216%; p=1.6e-05; 21/24 gain | -0.0106 [-0.0173, -0.0051]; p=6.4e-05; 6/24 gain | +0.0000 [-0.0002, +0.0003]; p=0.768; 13/24 gain |
| CN1 direct vs GRCh38 direct | 8,616 | 14,433,816 | 14,425,550 | +386 [-402, +1,318]; +0.004%; p=0.218; 14/24 gain | -4 [-1,902, +15]; -0.016%; p=0.078; 11/24 gain | -0.0241 [-0.0338, -0.0182]; p=1.2e-07; 0/24 gain | -0.0017 [-0.0050, -0.0007]; p=1.2e-07; 0/24 gain |
| CN1 direct vs CHM13 direct | 8,578 | 13,938,496 | 13,950,719 | -24,826 [-27,022, -17,122]; -0.280%; p=1.2e-07; 0/24 gain | -4,196 [-18,601, -571]; -0.378%; p=3.7e-05; 5/24 gain | -0.1191 [-0.1242, -0.0938]; p=1.2e-07; 0/24 gain | -0.0081 [-0.0257, -0.0036]; p=1.2e-07; 0/24 gain |

**CDS of genes matched by name with CDS length within 1% in both builds — exome23**

| comparison | genes | CDS bp (test) | CDS bp (ref) | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|---|---|
| GRCh38 direct vs hs37d5 direct | 20,183 | 35,922,578 | 35,922,326 | +6,324 [+5,672, +7,700]; +0.031%; p=2.4e-07; 23/23 gain | +434 [-37, +2,965]; +0.020%; p=0.017; 13/23 gain | +0.0174 [+0.0152, +0.0209]; p=2.4e-07; 23/23 gain | +0.0006 [+0.0003, +0.0022]; p=2.4e-07; 23/23 gain |
| CHM13 direct vs hs37d5 direct | 18,380 | 34,714,551 | 34,627,923 | +58,243 [+47,073, +76,538]; +0.283%; p=2.4e-07; 23/23 gain | +5,261 [+1,373, +31,798]; +0.271%; p=8.8e-05; 18/23 gain | +0.0165 [+0.0122, +0.0243]; p=2.4e-07; 23/23 gain | +0.0013 [+0.0004, +0.0030]; p=1.2e-06; 22/23 gain |
| CN1 direct vs hs37d5 direct | 8,545 | 14,331,606 | 14,323,436 | +4,706 [+1,887, +7,227]; +0.059%; p=3.3e-06; 22/23 gain | -17 [-287, +15]; -0.005%; p=0.429; 10/23 gain | +0.0007 [-0.0051, +0.0090]; p=0.540; 13/23 gain | -0.0012 [-0.0027, -0.0004]; p=2.4e-07; 0/23 gain |
| CHM13 direct vs GRCh38 direct | 18,545 | 35,015,035 | 34,927,819 | +46,151 [+37,536, +62,148]; +0.229%; p=2.4e-07; 23/23 gain | +4,961 [+1,547, +25,203]; +0.215%; p=3.3e-05; 20/23 gain | -0.0123 [-0.0173, -0.0056]; p=4.0e-05; 5/23 gain | +0.0000 [-0.0002, +0.0003]; p=0.988; 12/23 gain |
| CN1 direct vs GRCh38 direct | 8,616 | 14,433,816 | 14,425,550 | +245 [-402, +1,940]; +0.003%; p=0.259; 13/23 gain | +0 [-1,910, +15]; +0.000%; p=0.072; 11/23 gain | -0.0246 [-0.0411, -0.0195]; p=2.4e-07; 0/23 gain | -0.0019 [-0.0050, -0.0010]; p=2.4e-07; 0/23 gain |
| CN1 direct vs CHM13 direct | 8,578 | 13,938,496 | 13,950,719 | -25,463 [-27,022, -19,177]; -0.282%; p=2.4e-07; 0/23 gain | -4,262 [-18,601, -934]; -0.390%; p=2.6e-05; 4/23 gain | -0.1201 [-0.1283, -0.0943]; p=2.4e-07; 0/23 gain | -0.0084 [-0.0257, -0.0041]; p=2.4e-07; 0/23 gain |

**CDS of genes matched by name with CDS length within 1% in both builds — single libraries**

| library | comparison | bp ≥1× | bp ≥10× | % of CDS ≥1× (pp) | mean depth (×) |
|---|---|---|---|---|---|
| shotgun_Enoque65 | GRCh38 direct vs hs37d5 direct | +1,008; +0.043% | -64; -0.847% | +0.0028 | +0.0000 |
| shotgun_Enoque65 | CHM13 direct vs hs37d5 direct | +9,078; +0.399% | +2,297; +31.797% | +0.0098 | +0.0016 |
| shotgun_Enoque65 | CN1 direct vs hs37d5 direct | +1,475; +0.156% | -7; -1.556% | +0.0065 | +0.0000 |
| shotgun_Enoque65 | CHM13 direct vs GRCh38 direct | +7,036; +0.308% | +2,329; +32.383% | +0.0038 | +0.0016 |
| shotgun_Enoque65 | CN1 direct vs GRCh38 direct | +528; +0.056% | -7; -1.556% | -0.0001 | -0.0001 |
| shotgun_Enoque65 | CN1 direct vs CHM13 direct | -1,991; -0.216% | +1; +0.251% | -0.0085 | -0.0001 |
| sensitivity_Brazil2 | GRCh38 direct vs hs37d5 direct | -795; -0.010% | -31; -0.479% | -0.0024 | -0.0000 |
| sensitivity_Brazil2 | CHM13 direct vs hs37d5 direct | +30,919; +0.383% | +2,438; +39.765% | +0.0309 | +0.0018 |
| sensitivity_Brazil2 | CN1 direct vs hs37d5 direct | +5,013; +0.153% | +0; —% | +0.0220 | +0.0001 |
| sensitivity_Brazil2 | CHM13 direct vs GRCh38 direct | +26,578; +0.327% | +2,438; +39.765% | +0.0180 | +0.0016 |
| sensitivity_Brazil2 | CN1 direct vs GRCh38 direct | +3,093; +0.094% | +0; —% | +0.0084 | -0.0000 |
| sensitivity_Brazil2 | CN1 direct vs CHM13 direct | -9,123; -0.286% | +0; —% | -0.0454 | -0.0006 |
| sensitivity_Brazil12 | GRCh38 direct vs hs37d5 direct | +2,280; +0.027% | +108; +5.273% | +0.0062 | +0.0001 |
| sensitivity_Brazil12 | CHM13 direct vs hs37d5 direct | +13,856; +0.166% | +210; +10.324% | -0.0202 | -0.0004 |
| sensitivity_Brazil12 | CN1 direct vs hs37d5 direct | -7,858; -0.230% | +145; +18.057% | -0.0684 | -0.0012 |
| sensitivity_Brazil12 | CHM13 direct vs GRCh38 direct | +10,249; +0.122% | +102; +4.762% | -0.0305 | -0.0006 |
| sensitivity_Brazil12 | CN1 direct vs GRCh38 direct | -10,017; -0.293% | +16; +1.717% | -0.0830 | -0.0015 |
| sensitivity_Brazil12 | CN1 direct vs CHM13 direct | -14,193; -0.432% | +22; +2.483% | -0.0812 | -0.0013 |

## B. Strata (lifted arm vs direct mapping to the same build; 24 primary libraries)

bp ≥1× and aligned bases inside each stratum: median paired difference [95% CI]; relative; Wilcoxon p; libraries with a gain. `cds_x_*` = CDS ∩ stratum. `alldifficult` and `notdifficult` do not cover chrM or part of chrY, so `cds` is slightly larger than `cds_x_alldifficult` + `cds_x_notdifficult` (about 35 kb of CDS lies outside both; see methods section 3). Per library × arm × stratum values (reads, aligned bases, bp and % ≥1/3/10×, mean depth, CV, Gini, E): `cov_strata.tsv`.

**CHM13→hs37d5 vs hs37d5 direct**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| CMRG_falselyduplicatedgenes | 0 | +0 [+0, +18]; +23.148%; p=0.018; 7/24 gain | 0.022 | +0 [+0, +18]; +18.116%; p=0.018; 7/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_KIR | 1,451 | +91 [+57, +148]; +5.452%; p=5.9e-05; 21/24 gain | 1.2e-04 | +868 [+357, +2,526]; +16.692%; p=6.0e-05; 21/24 gain | +0 [+0, +20]; +21.373%; p=0.017; 9/24 gain |
| KIR | 5,110 | +246 [+166, +462]; +5.316%; p=2.7e-05; 23/24 gain | 5.6e-05 | +1,336 [+538, +2,845]; +8.831%; p=2.7e-05; 23/24 gain | +0 [+0, +32]; +8.507%; p=0.010; 10/24 gain |
| cds_x_hs37d5_decoy_alignments | 52,277 | +1,236 [+691, +1,498]; +2.188%; p=1.2e-07; 24/24 gain | 3.8e-07 | +3,264 [+971, +8,899]; +1.663%; p=1.2e-07; 24/24 gain | +0 [+0, +479]; +1.984%; p=0.013; 11/24 gain |
| cds_x_lowmappability | 283,238 | +6,488 [+4,399, +9,089]; +2.065%; p=1.2e-07; 24/24 gain | 3.8e-07 | +15,496 [+7,458, +52,538]; +1.705%; p=1.2e-07; 24/24 gain | +61 [+0, +1,803]; +1.504%; p=0.010; 14/24 gain |
| cds_x_VDJ | 6,923 | +182 [+120, +233]; +1.916%; p=1.3e-04; 19/24 gain | 2.4e-04 | +666 [+224, +1,913]; +2.945%; p=1.3e-04; 19/24 gain | +0 [+0, +89]; +2.368%; p=0.005; 10/24 gain |
| lowmappability | 1,763,703 | +23,979 [+11,188, +43,014]; +1.204%; p=3.0e-06; 21/24 gain | 7.4e-06 | -4,910 [-12,575, +3,600]; -0.094%; p=0.331; 8/24 gain | -592 [-1,264, -52]; -13.474%; p=0.605; 6/24 gain |
| cds_x_lowmap_or_segdup | 844,620 | +8,242 [+5,823, +10,673]; +0.895%; p=1.2e-07; 24/24 gain | 3.8e-07 | +23,524 [+12,103, +76,204]; +0.774%; p=1.2e-07; 24/24 gain | +172 [-47, +2,782]; +0.522%; p=0.017; 13/24 gain |
| cds_x_segdups | 752,442 | +6,513 [+4,303, +8,976]; +0.829%; p=1.2e-07; 24/24 gain | 3.8e-07 | +17,911 [+6,791, +52,702]; +0.604%; p=3.6e-07; 23/24 gain | +82 [-13, +1,560]; +0.324%; p=0.021; 13/24 gain |
| chrX_PAR | 110,444 | +520 [+45, +2,598]; +0.765%; p=5.7e-04; 17/24 gain | 9.0e-04 | +400 [-100, +2,056]; +0.072%; p=0.019; 15/24 gain | +0 [-18, +0]; +0.000%; p=0.034; 4/24 gain |
| VDJ | 108,260 | +458 [+176, +745]; +0.602%; p=0.171; 17/24 gain | 0.190 | +1,562 [+687, +8,473]; +1.356%; p=0.001; 20/24 gain | +29 [+0, +350]; +1.866%; p=6.5e-04; 15/24 gain |
| cmrg_gene_spans | 815,542 | +2,348 [+896, +3,689]; +0.223%; p=1.8e-05; 24/24 gain | 4.1e-05 | +4,328 [+1,878, +15,565]; +0.168%; p=1.2e-07; 24/24 gain | +13 [+0, +432]; +0.083%; p=0.002; 13/24 gain |
| lowmap_or_segdup | 5,843,445 | +15,141 [+897, +23,477]; +0.210%; p=2.4e-04; 19/24 gain | 4.0e-04 | -27,730 [-56,962, -18,993]; -0.173%; p=5.7e-04; 5/24 gain | -527 [-1,724, +2,002]; -5.105%; p=0.903; 7/24 gain |
| cds_x_tandemrepeats_homopolymers | 596,026 | +1,122 [+746, +1,386]; +0.179%; p=1.8e-05; 24/24 gain | 4.1e-05 | +6,394 [+3,409, +17,338]; +0.333%; p=1.2e-07; 24/24 gain | +86 [+20, +593]; +0.384%; p=3.2e-04; 21/24 gain |
| cds_x_alldifficult | 4,613,492 | +8,600 [+6,438, +11,256]; +0.172%; p=1.2e-07; 24/24 gain | 3.8e-07 | +26,165 [+16,155, +84,566]; +0.143%; p=1.2e-07; 24/24 gain | +242 [+9, +3,113]; +0.135%; p=0.011; 17/24 gain |
| CMRG_smallvar_benchmark_regions | 792,888 | +1,654 [+737, +2,520]; +0.159%; p=1.2e-07; 24/24 gain | 3.8e-07 | +3,373 [+1,702, +13,271]; +0.145%; p=1.2e-07; 24/24 gain | +13 [+0, +394]; +0.084%; p=0.002; 13/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 393,540 | +578 [+427, +645]; +0.152%; p=1.8e-05; 24/24 gain | 4.1e-05 | +1,694 [+935, +7,852]; +0.153%; p=1.2e-07; 24/24 gain | +13 [+0, +337]; +0.083%; p=0.003; 13/24 gain |
| gc_lt25_or_gt65 | 9,886,230 | +10,376 [+6,673, +13,946]; +0.095%; p=1.2e-07; 24/24 gain | 3.8e-07 | +21,392 [+13,344, +49,023]; +0.065%; p=1.2e-07; 24/24 gain | +130 [+54, +1,904]; +0.057%; p=0.007; 18/24 gain |
| alldifficult | 20,962,138 | +19,208 [+5,978, +25,758]; +0.093%; p=6.4e-05; 19/24 gain | 1.2e-04 | -16,046 [-35,974, +595]; -0.048%; p=0.031; 8/24 gain | -282 [-1,528, +2,940]; -1.061%; p=0.877; 9/24 gain |
| cds_x_MHC | 165,294 | +100 [+63, +196]; +0.085%; p=2.0e-04; 18/24 gain | 3.4e-04 | +203 [+34, +566]; +0.031%; p=1.6e-04; 18/24 gain | +0 [+0, +2]; +0.000%; p=0.012; 8/24 gain |
| clinvar_plp2star_gene_spans | 6,961,940 | +4,337 [+1,904, +9,834]; +0.067%; p=1.2e-07; 24/24 gain | 3.8e-07 | +15,651 [+8,294, +35,815]; +0.075%; p=1.2e-07; 24/24 gain | +173 [+56, +1,162]; +0.090%; p=2.7e-05; 23/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,541,406 | +2,293 [+1,793, +2,553]; +0.061%; p=1.2e-07; 24/24 gain | 3.8e-07 | +8,451 [+5,342, +23,763]; +0.063%; p=1.2e-07; 24/24 gain | +40 [+5, +1,254]; +0.053%; p=0.009; 18/24 gain |
| notdifficult | 71,103,480 | +36,297 [+7,077, +106,137]; +0.050%; p=1.2e-07; 24/24 gain | 3.8e-07 | +110,455 [+13,540, +149,933]; +0.031%; p=3.6e-07; 23/24 gain | +206 [-16, +2,511]; +0.013%; p=0.011; 15/24 gain |
| cds | 22,085,628 | +9,788 [+7,577, +11,896]; +0.043%; p=1.2e-07; 24/24 gain | 3.8e-07 | +32,322 [+19,402, +118,487]; +0.038%; p=8.3e-07; 23/24 gain | +64 [-10, +3,961]; +0.027%; p=0.029; 16/24 gain |
| refseq_cds | 21,743,631 | +9,645 [+7,452, +11,420]; +0.043%; p=1.2e-07; 24/24 gain | 3.8e-07 | +33,704 [+19,788, +121,821]; +0.040%; p=1.2e-07; 24/24 gain | +179 [+9, +3,710]; +0.032%; p=0.007; 18/24 gain |
| clinvar_plp2star_sites | 40,754 | +8 [+6, +13]; +0.035%; p=1.8e-05; 24/24 gain | 4.1e-05 | +91 [+35, +264]; +0.066%; p=1.2e-07; 24/24 gain | +2 [+1, +8]; +0.032%; p=2.8e-04; 17/24 gain |
| MHC | 384,415 | +162 [+0, +199]; +0.034%; p=0.005; 16/24 gain | 0.006 | +295 [+18, +973]; +0.020%; p=0.001; 17/24 gain | +0 [+0, +14]; +0.000%; p=0.028; 9/24 gain |
| cds_x_notdifficult | 17,078,894 | +844 [+623, +1,243]; +0.008%; p=1.2e-07; 24/24 gain | 3.8e-07 | +9,484 [+2,828, +19,360]; +0.011%; p=1.2e-07; 24/24 gain | +59 [-3, +854]; +0.007%; p=0.015; 14/24 gain |
| tandemrepeats_homopolymers | 4,099,332 | +36 [-3,351, +2,071]; +0.004%; p=0.726; 12/24 gain | 0.744 | -11,886 [-33,901, -3,011]; -0.195%; p=6.5e-04; 4/24 gain | -542 [-935, -62]; -0.180%; p=0.009; 7/24 gain |
| CMRG_KMT2C_duplication | 71 | +0 [+0, +0]; +0.000%; p=0.043; 0/24 gain | 0.050 | +0 [+0, +0]; +0.000%; p=0.043; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_chrX_PAR | 18,944 | +0 [+0, +0]; +0.000%; p=0.068; 4/24 gain | 0.078 | +0 [+0, +21]; +0.000%; p=0.008; 9/24 gain | +0 [+0, +0]; +0.000%; p=0.180; 2/24 gain |
| segdups | 5,425,319 | -142 [-4,516, +10,570]; -0.011%; p=0.747; 11/24 gain | 0.761 | -27,350 [-97,252, -20,394]; -0.287%; p=2.5e-05; 2/24 gain | -348 [-1,660, +477]; -2.226%; p=0.627; 8/24 gain |
| hs37d5_decoy_alignments | 1,256,003 | -2,362 [-14,220, -745]; -0.410%; p=0.002; 6/24 gain | 0.003 | -7,070 [-32,898, -1,979]; -0.363%; p=9.6e-04; 5/24 gain | -88 [-314, -4]; -0.674%; p=0.059; 6/24 gain |
| cds_x_missing_or_multiple_in_GRCh38 | 27,492 | -160 [-537, +346]; -0.523%; p=0.643; 11/24 gain | 0.663 | -12,072 [-50,151, -7,142]; -12.805%; p=1.2e-07; 0/24 gain | -518 [-918, -162]; -15.477%; p=8.9e-05; 0/24 gain |
| missing_or_multiple_in_GRCh38 | 290,752 | -23,868 [-57,381, -11,621]; -10.724%; p=1.2e-07; 0/24 gain | 3.8e-07 | -108,213 [-265,324, -44,866]; -15.782%; p=1.2e-07; 0/24 gain | -2,892 [-7,956, -1,096]; -40.025%; p=2.7e-05; 0/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

**CN1→hs37d5 vs hs37d5 direct**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| CMRG_falselyduplicatedgenes | 0 | +0 [+0, +51]; +51.852%; p=0.008; 9/24 gain | 0.009 | +0 [+0, +51]; +40.580%; p=0.008; 9/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_KIR | 1,451 | +282 [+187, +377]; +16.917%; p=2.7e-05; 23/24 gain | 4.1e-05 | +1,273 [+547, +4,222]; +32.139%; p=2.7e-05; 23/24 gain | +0 [+0, +60]; +16.649%; p=0.007; 9/24 gain |
| missing_or_multiple_in_GRCh38 | 290,752 | +37,196 [+20,219, +59,781]; +14.022%; p=1.2e-07; 24/24 gain | 2.5e-07 | +74,262 [+31,454, +200,155]; +10.893%; p=1.2e-07; 24/24 gain | +49 [-32, +5,711]; +2.158%; p=0.040; 13/24 gain |
| KIR | 5,110 | +753 [+501, +849]; +13.307%; p=2.7e-05; 23/24 gain | 4.1e-05 | +2,657 [+1,313, +6,924]; +20.950%; p=2.7e-05; 23/24 gain | +3 [+0, +203]; +12.796%; p=0.002; 12/24 gain |
| lowmappability | 1,763,703 | +191,292 [+120,513, +308,376]; +10.103%; p=1.2e-07; 24/24 gain | 2.5e-07 | +540,250 [+265,845, +1,536,456]; +12.129%; p=1.2e-07; 24/24 gain | +3,614 [+988, +51,917]; +12.016%; p=3.7e-04; 17/24 gain |
| cds_x_lowmappability | 283,238 | +27,522 [+17,871, +38,454]; +9.201%; p=1.2e-07; 24/24 gain | 2.5e-07 | +112,306 [+51,047, +405,821]; +13.097%; p=1.2e-07; 24/24 gain | +1,971 [+498, +15,473]; +29.874%; p=5.3e-05; 21/24 gain |
| cds_x_missing_or_multiple_in_GRCh38 | 27,492 | +1,982 [+1,186, +3,407]; +7.840%; p=1.2e-07; 24/24 gain | 2.5e-07 | +5,400 [+3,147, +22,019]; +5.734%; p=1.2e-07; 24/24 gain | +130 [+34, +580]; +4.515%; p=2.9e-04; 17/24 gain |
| hs37d5_decoy_alignments | 1,256,003 | +61,070 [+31,344, +87,097]; +4.949%; p=1.2e-07; 24/24 gain | 2.5e-07 | +131,492 [+46,277, +346,699]; +5.325%; p=1.2e-07; 24/24 gain | +280 [+0, +11,899]; +4.791%; p=0.002; 16/24 gain |
| cds_x_hs37d5_decoy_alignments | 52,277 | +1,901 [+1,462, +2,897]; +4.161%; p=1.2e-07; 24/24 gain | 2.5e-07 | +8,192 [+4,935, +36,942]; +5.102%; p=1.2e-07; 24/24 gain | +102 [+15, +943]; +5.987%; p=2.9e-04; 17/24 gain |
| cds_x_segdups | 752,442 | +24,756 [+17,596, +33,889]; +3.138%; p=1.2e-07; 24/24 gain | 2.5e-07 | +102,282 [+52,610, +374,296]; +4.044%; p=1.2e-07; 24/24 gain | +1,915 [+486, +14,863]; +4.259%; p=6.0e-05; 20/24 gain |
| cds_x_lowmap_or_segdup | 844,620 | +27,238 [+19,140, +37,109]; +3.093%; p=1.2e-07; 24/24 gain | 2.5e-07 | +112,983 [+56,697, +410,387]; +3.989%; p=1.2e-07; 24/24 gain | +2,073 [+518, +16,332]; +4.301%; p=6.0e-05; 20/24 gain |
| cds_x_VDJ | 6,923 | +162 [+103, +341]; +3.032%; p=6.1e-05; 21/24 gain | 8.4e-05 | +496 [+243, +1,825]; +2.688%; p=4.0e-05; 22/24 gain | +0 [+0, +13]; +0.289%; p=0.017; 9/24 gain |
| lowmap_or_segdup | 5,843,445 | +195,256 [+125,487, +292,564]; +2.988%; p=1.2e-07; 24/24 gain | 2.5e-07 | +530,470 [+267,707, +1,583,694]; +3.160%; p=1.2e-07; 24/24 gain | +3,105 [+665, +57,956]; +2.789%; p=1.1e-04; 18/24 gain |
| segdups | 5,425,319 | +172,828 [+105,583, +251,403]; +2.898%; p=1.2e-07; 24/24 gain | 2.5e-07 | +455,420 [+249,411, +1,497,684]; +3.123%; p=1.2e-07; 24/24 gain | +2,812 [+707, +55,125]; +2.828%; p=3.0e-04; 18/24 gain |
| VDJ | 108,260 | +734 [+514, +998]; +1.260%; p=0.031; 20/24 gain | 0.034 | +2,114 [+1,122, +12,850]; +2.275%; p=4.9e-04; 21/24 gain | +22 [+0, +472]; +2.238%; p=8.1e-04; 14/24 gain |
| alldifficult | 20,962,138 | +208,673 [+126,609, +303,320]; +1.036%; p=1.2e-07; 24/24 gain | 2.5e-07 | +533,904 [+271,813, +1,597,146]; +1.182%; p=1.2e-07; 24/24 gain | +3,094 [+682, +58,718]; +1.150%; p=2.0e-05; 20/24 gain |
| tandemrepeats_homopolymers | 4,099,332 | +23,802 [+11,709, +44,780]; +0.583%; p=1.2e-07; 24/24 gain | 2.5e-07 | +51,496 [+20,367, +106,998]; +0.538%; p=1.2e-07; 24/24 gain | +135 [-24, +3,153]; +0.522%; p=0.021; 14/24 gain |
| cds_x_alldifficult | 4,613,492 | +26,905 [+20,147, +35,495]; +0.561%; p=1.2e-07; 24/24 gain | 2.5e-07 | +113,068 [+60,340, +406,350]; +0.743%; p=1.2e-07; 24/24 gain | +2,095 [+474, +16,132]; +0.988%; p=1.2e-06; 23/24 gain |
| cmrg_gene_spans | 815,542 | +3,286 [+1,532, +5,654]; +0.355%; p=1.2e-07; 24/24 gain | 2.5e-07 | +7,416 [+3,799, +30,588]; +0.333%; p=1.2e-07; 24/24 gain | +52 [+0, +923]; +0.225%; p=5.0e-04; 16/24 gain |
| gc_lt25_or_gt65 | 9,886,230 | +25,014 [+18,294, +47,138]; +0.295%; p=1.2e-07; 24/24 gain | 2.5e-07 | +60,866 [+38,647, +262,917]; +0.291%; p=1.2e-07; 24/24 gain | +305 [+134, +9,376]; +0.282%; p=3.9e-06; 22/24 gain |
| CMRG_smallvar_benchmark_regions | 792,888 | +2,698 [+1,281, +4,710]; +0.295%; p=1.2e-07; 24/24 gain | 2.5e-07 | +5,670 [+2,949, +21,204]; +0.256%; p=1.2e-07; 24/24 gain | +17 [+0, +745]; +0.134%; p=0.001; 14/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 393,540 | +874 [+690, +1,217]; +0.254%; p=1.2e-07; 24/24 gain | 2.5e-07 | +2,116 [+1,577, +9,799]; +0.208%; p=1.2e-07; 24/24 gain | +14 [+0, +370]; +0.131%; p=0.002; 13/24 gain |
| cds_x_tandemrepeats_homopolymers | 596,026 | +1,554 [+1,001, +2,152]; +0.243%; p=3.6e-07; 23/24 gain | 6.8e-07 | +7,825 [+2,703, +11,451]; +0.352%; p=1.2e-07; 24/24 gain | +83 [+26, +357]; +0.277%; p=4.8e-04; 20/24 gain |
| cds | 22,085,628 | +27,392 [+22,212, +34,597]; +0.128%; p=1.2e-07; 24/24 gain | 2.5e-07 | +122,284 [+72,291, +456,824]; +0.157%; p=1.2e-07; 24/24 gain | +2,269 [+607, +16,866]; +0.201%; p=1.2e-06; 23/24 gain |
| refseq_cds | 21,743,631 | +26,055 [+21,089, +32,722]; +0.123%; p=1.2e-07; 24/24 gain | 2.5e-07 | +118,084 [+71,435, +447,453]; +0.154%; p=1.2e-07; 24/24 gain | +2,256 [+661, +16,278]; +0.212%; p=1.2e-06; 23/24 gain |
| clinvar_plp2star_gene_spans | 6,961,940 | +7,259 [+3,195, +12,465]; +0.100%; p=1.2e-07; 24/24 gain | 2.5e-07 | +20,579 [+12,033, +60,528]; +0.104%; p=1.2e-07; 24/24 gain | +104 [+66, +2,739]; +0.108%; p=6.0e-05; 21/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,541,406 | +2,239 [+1,453, +2,936]; +0.055%; p=1.2e-07; 24/24 gain | 2.5e-07 | +8,308 [+4,736, +25,280]; +0.065%; p=1.2e-07; 24/24 gain | +120 [+36, +828]; +0.061%; p=1.7e-04; 21/24 gain |
| notdifficult | 71,103,480 | +39,511 [+6,989, +122,069]; +0.050%; p=1.2e-07; 24/24 gain | 2.5e-07 | +129,701 [+22,096, +178,307]; +0.036%; p=1.2e-07; 24/24 gain | +432 [+122, +2,200]; +0.030%; p=6.0e-05; 21/24 gain |
| clinvar_plp2star_sites | 40,754 | +10 [+6, +17]; +0.029%; p=2.7e-05; 23/24 gain | 4.1e-05 | +78 [+29, +262]; +0.047%; p=1.2e-07; 24/24 gain | +2 [+0, +7]; +0.038%; p=4.3e-04; 16/24 gain |
| cds_x_notdifficult | 17,078,894 | +400 [-59, +1,288]; +0.006%; p=0.029; 15/24 gain | 0.031 | +12,856 [+7,601, +27,600]; +0.019%; p=1.2e-07; 24/24 gain | +229 [+102, +734]; +0.018%; p=8.9e-05; 20/24 gain |
| CMRG_KMT2C_duplication | 71 | +0 [+0, +0]; +0.000%; p=0.068; 0/24 gain | 0.071 | +0 [+0, +0]; +0.000%; p=0.068; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_MHC | 165,294 | -178 [-265, -132]; -0.121%; p=7.0e-05; 2/24 gain | 9.5e-05 | -1,156 [-4,047, -469]; -0.205%; p=4.0e-05; 0/24 gain | -6 [-188, +0]; -0.172%; p=9.8e-04; 0/24 gain |
| MHC | 384,415 | -1,290 [-1,666, -687]; -0.261%; p=2.7e-05; 0/24 gain | 4.1e-05 | -3,134 [-15,233, -1,835]; -0.283%; p=2.7e-05; 0/24 gain | -7 [-648, +0]; -0.271%; p=9.8e-04; 0/24 gain |
| chrX_PAR | 110,444 | -8,495 [-14,723, -6,580]; -8.647%; p=1.2e-07; 0/24 gain | 2.5e-07 | -31,783 [-115,610, -15,846]; -11.179%; p=1.2e-07; 0/24 gain | -349 [-5,446, -107]; -12.340%; p=2.9e-04; 0/24 gain |
| cds_x_chrX_PAR | 18,944 | -1,866 [-1,904, -1,667]; -9.393%; p=1.8e-05; 0/24 gain | 3.1e-05 | -9,652 [-38,194, -5,271]; -12.822%; p=1.2e-07; 0/24 gain | -124 [-1,707, -55]; -12.465%; p=2.9e-04; 0/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; —%; p=0.102; 3/24 gain | 0.105 | +0 [+0, +0]; —%; p=0.102; 3/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

**CHM13→GRCh38 vs GRCh38 direct**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| cds_x_false_dup_correct_copy | 53 | +110 [+72, +328]; +193.333%; p=4.0e-05; 22/24 gain | 8.8e-05 | +140 [+84, +935]; +274.590%; p=4.0e-05; 22/24 gain | +0 [+0, +0]; —%; p=0.028; 6/24 gain |
| false_dup_correct_copy | 1,542 | +1,443 [+777, +3,516]; +111.413%; p=2.7e-05; 23/24 gain | 6.4e-05 | +2,476 [+1,064, +7,920]; +121.547%; p=2.7e-05; 23/24 gain | +0 [+0, +47]; +96.674%; p=0.005; 10/24 gain |
| cds_x_lowmappability | 288,148 | +5,334 [+3,322, +7,559]; +1.555%; p=1.2e-07; 24/24 gain | 5.9e-07 | +11,022 [+6,994, +40,922]; +1.466%; p=1.2e-07; 24/24 gain | +52 [+12, +767]; +1.361%; p=2.5e-04; 18/24 gain |
| KIR | 13,210 | +114 [+31, +266]; +0.797%; p=3.3e-04; 20/24 gain | 5.8e-04 | +556 [+320, +1,610]; +1.489%; p=2.7e-05; 23/24 gain | +0 [+0, +10]; +0.048%; p=0.182; 8/24 gain |
| cds_x_KIR | 4,802 | +32 [+4, +88]; +0.749%; p=2.8e-04; 17/24 gain | 5.0e-04 | +542 [+221, +1,392]; +3.060%; p=2.7e-05; 23/24 gain | +0 [+0, +12]; +0.613%; p=0.028; 8/24 gain |
| cds_x_lowmap_or_segdup | 842,178 | +6,864 [+4,533, +8,263]; +0.712%; p=1.2e-07; 24/24 gain | 5.9e-07 | +22,180 [+14,001, +79,504]; +0.883%; p=1.2e-07; 24/24 gain | +296 [+44, +2,200]; +0.914%; p=6.9e-05; 20/24 gain |
| cds_x_segdups | 752,039 | +5,820 [+3,569, +7,061]; +0.679%; p=1.2e-07; 24/24 gain | 5.9e-07 | +18,735 [+11,684, +66,996]; +0.831%; p=1.2e-07; 24/24 gain | +274 [+21, +1,715]; +0.835%; p=8.8e-05; 20/24 gain |
| lowmappability | 1,840,648 | +4,384 [-3,609, +10,243]; +0.245%; p=0.546; 15/24 gain | 0.575 | -2,978 [-29,853, +12,200]; -0.138%; p=0.303; 10/24 gain | -158 [-1,073, -19]; -7.507%; p=0.362; 6/24 gain |
| MHC | 384,415 | +756 [+447, +1,054]; +0.171%; p=2.7e-05; 23/24 gain | 6.4e-05 | +3,164 [+1,578, +13,507]; +0.259%; p=2.7e-05; 23/24 gain | +14 [+0, +585]; +0.188%; p=0.002; 13/24 gain |
| cmrg_gene_spans | 802,388 | +1,228 [+716, +1,854]; +0.127%; p=1.2e-07; 24/24 gain | 5.9e-07 | +2,858 [+1,778, +10,132]; +0.120%; p=1.2e-07; 24/24 gain | +64 [+0, +255]; +0.056%; p=6.5e-04; 15/24 gain |
| cds_x_MHC | 165,250 | +173 [+37, +306]; +0.110%; p=1.2e-04; 19/24 gain | 2.5e-04 | +935 [+354, +4,364]; +0.142%; p=4.0e-05; 22/24 gain | +4 [+0, +89]; +0.043%; p=0.002; 12/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 388,579 | +278 [+258, +398]; +0.096%; p=2.7e-05; 23/24 gain | 6.4e-05 | +1,254 [+618, +3,800]; +0.088%; p=2.7e-05; 23/24 gain | +8 [+0, +127]; +0.029%; p=0.001; 13/24 gain |
| cds_x_alldifficult | 4,688,142 | +5,212 [+2,827, +5,628]; +0.084%; p=1.2e-07; 24/24 gain | 5.9e-07 | +10,266 [+4,270, +24,957]; +0.051%; p=1.0e-05; 22/24 gain | +20 [-24, +696]; +0.062%; p=0.121; 16/24 gain |
| CMRG_smallvar_benchmark_regions | 778,462 | +721 [+507, +1,135]; +0.082%; p=1.2e-07; 24/24 gain | 5.9e-07 | +1,966 [+1,234, +6,749]; +0.086%; p=1.2e-07; 24/24 gain | +12 [+0, +200]; +0.045%; p=9.8e-04; 14/24 gain |
| cds_x_tandemrepeats_homopolymers | 713,570 | +353 [+74, +767]; +0.044%; p=9.6e-04; 19/24 gain | 0.002 | -950 [-3,075, +348]; -0.054%; p=0.089; 10/24 gain | +10 [-89, +101]; +0.051%; p=0.648; 14/24 gain |
| gc_lt25_or_gt65 | 9,916,890 | +1,605 [+515, +2,972]; +0.015%; p=0.014; 18/24 gain | 0.019 | -17,768 [-47,988, -4,799]; -0.054%; p=1.8e-04; 5/24 gain | -656 [-1,406, -59]; -0.053%; p=5.7e-04; 6/24 gain |
| notdifficult | 71,026,416 | +9,207 [-5,892, +92,887]; +0.013%; p=0.034; 13/24 gain | 0.044 | -30,699 [-62,570, -11,334]; -0.033%; p=0.039; 5/24 gain | -245 [-6,470, -5]; -0.046%; p=3.3e-04; 4/24 gain |
| CMRG_falselyduplicatedgenes | 592 | +0 [+0, +0]; +0.000%; p=0.180; 2/24 gain | 0.208 | +0 [+0, +0]; +0.000%; p=0.180; 2/24 gain | +0 [+0, +0]; +0.000%; p=—; 0/24 gain |
| cds_x_VDJ | 7,824 | +0 [+0, +37]; +0.000%; p=0.003; 11/24 gain | 0.005 | +3 [+0, +177]; +0.022%; p=0.002; 12/24 gain | +0 [+0, +0]; +0.000%; p=0.043; 5/24 gain |
| false_dup_incorrect_copy | 585 | +0 [+0, +0]; +0.000%; p=0.686; 3/24 gain | 0.711 | +0 [+0, +0]; +0.000%; p=0.528; 3/24 gain | +0 [+0, +0]; +0.000%; p=0.180; 0/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_false_dup_incorrect_copy | 113 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=0.180; 0/24 gain | +0 [+0, +0]; -4.444%; p=0.317; 0/24 gain |
| cds | 22,115,898 | -250 [-1,184, +1,273]; -0.001%; p=0.812; 10/24 gain | 0.834 | -7,598 [-33,033, -2,634]; -0.013%; p=0.004; 5/24 gain | -178 [-1,091, +9]; -0.011%; p=0.003; 8/24 gain |
| refseq_cds | 21,772,867 | -570 [-1,627, +1,029]; -0.002%; p=0.877; 10/24 gain | 0.894 | -8,602 [-36,758, -2,719]; -0.015%; p=0.001; 5/24 gain | -302 [-1,334, +9]; -0.012%; p=0.002; 8/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,547,838 | -276 [-560, -31]; -0.007%; p=0.208; 7/24 gain | 0.237 | -1,983 [-9,409, -760]; -0.022%; p=0.006; 7/24 gain | -50 [-424, +3]; -0.027%; p=0.015; 8/24 gain |
| cds_x_notdifficult | 17,035,721 | -4,386 [-5,805, -3,551]; -0.027%; p=6.0e-07; 1/24 gain | 2.4e-06 | -13,710 [-62,332, -8,357]; -0.030%; p=1.2e-06; 2/24 gain | -115 [-2,885, -4]; -0.029%; p=2.9e-04; 3/24 gain |
| lowmap_or_segdup | 5,908,450 | -4,428 [-29,266, +6,521]; -0.121%; p=0.065; 11/24 gain | 0.081 | +944 [-22,670, +17,717]; +0.019%; p=0.527; 13/24 gain | -188 [-990, +0]; -4.308%; p=0.927; 7/24 gain |
| segdups | 5,481,571 | -3,604 [-34,024, +5,384]; -0.125%; p=0.069; 11/24 gain | 0.086 | -7,072 [-20,332, +5,514]; -0.033%; p=0.160; 10/24 gain | -173 [-1,018, +2,184]; -3.570%; p=0.693; 8/24 gain |
| alldifficult | 21,577,368 | -17,360 [-88,278, +720]; -0.153%; p=0.003; 8/24 gain | 0.005 | -67,712 [-258,429, -10,319]; -0.097%; p=5.3e-05; 4/24 gain | -1,213 [-2,587, -68]; -0.234%; p=0.034; 7/24 gain |
| tandemrepeats_homopolymers | 4,535,550 | -31,390 [-105,205, -5,410]; -0.774%; p=1.7e-06; 2/24 gain | 5.9e-06 | -134,404 [-304,825, -16,931]; -0.744%; p=3.9e-06; 2/24 gain | -2,172 [-4,330, -317]; -1.067%; p=1.6e-05; 3/24 gain |
| VDJ | 115,252 | -1,173 [-5,196, -413]; -1.942%; p=3.6e-07; 1/24 gain | 1.6e-06 | -6,488 [-12,644, -1,052]; -1.928%; p=3.6e-07; 1/24 gain | -42 [-180, -2]; -1.124%; p=5.4e-04; 1/24 gain |
| cds_x_collapsed_dup_FP | 6,919 | -517 [-770, -353]; -9.222%; p=1.2e-07; 0/24 gain | 5.9e-07 | -3,125 [-11,959, -1,870]; -14.666%; p=1.2e-07; 0/24 gain | -101 [-209, -18]; -17.743%; p=2.9e-04; 0/24 gain |
| collapsed_dup_FP | 181,978 | -27,278 [-61,415, -8,486]; -17.302%; p=1.2e-07; 0/24 gain | 5.9e-07 | -103,590 [-225,798, -31,930]; -17.675%; p=1.2e-07; 0/24 gain | -1,283 [-4,671, -621]; -19.896%; p=6.1e-05; 1/24 gain |
| chrX_PAR | 114,003 | -36,328 [-64,782, -27,527]; -35.347%; p=1.2e-07; 0/24 gain | 5.9e-07 | -124,334 [-415,506, -62,310]; -39.653%; p=1.2e-07; 0/24 gain | -1,036 [-19,513, -195]; -42.682%; p=2.0e-04; 0/24 gain |
| cds_x_chrX_PAR | 19,003 | -8,184 [-9,122, -6,834]; -43.343%; p=1.2e-07; 0/24 gain | 5.9e-07 | -36,564 [-157,247, -13,878]; -45.262%; p=1.2e-07; 0/24 gain | -455 [-7,493, -121]; -45.887%; p=2.0e-04; 0/24 gain |
| CMRG_KMT2C_duplication | 254 | -180 [-506, +0]; -46.755%; p=9.8e-04; 0/24 gain | 0.002 | -200 [-576, +0]; -52.601%; p=9.8e-04; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

**CN1→GRCh38 vs GRCh38 direct**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| cds_x_false_dup_correct_copy | 53 | +174 [+87, +389]; +219.565%; p=5.9e-05; 21/24 gain | 1.1e-04 | +336 [+101, +1,285]; +476.923%; p=6.0e-05; 21/24 gain | +0 [+0, +0]; —%; p=0.018; 7/24 gain |
| false_dup_correct_copy | 1,542 | +1,429 [+794, +3,920]; +124.028%; p=2.7e-05; 23/24 gain | 5.9e-05 | +2,613 [+1,116, +8,324]; +130.972%; p=2.7e-05; 23/24 gain | +0 [+0, +73]; +133.120%; p=0.005; 10/24 gain |
| lowmappability | 1,840,648 | +153,211 [+99,815, +266,005]; +8.086%; p=1.2e-07; 24/24 gain | 4.0e-07 | +430,987 [+243,273, +1,393,553]; +9.886%; p=1.2e-07; 24/24 gain | +3,702 [+66, +48,659]; +10.806%; p=5.3e-04; 18/24 gain |
| cds_x_lowmappability | 288,148 | +24,398 [+15,455, +33,436]; +7.930%; p=1.2e-07; 24/24 gain | 4.0e-07 | +102,284 [+46,322, +366,030]; +12.060%; p=1.2e-07; 24/24 gain | +1,982 [+429, +13,938]; +28.657%; p=4.0e-05; 22/24 gain |
| cds_x_VDJ | 7,824 | +222 [+94, +444]; +2.904%; p=6.0e-05; 21/24 gain | 1.1e-04 | +324 [+99, +858]; +1.341%; p=6.0e-05; 21/24 gain | +0 [+0, +3]; +0.122%; p=0.005; 10/24 gain |
| cds_x_segdups | 752,039 | +21,193 [+15,008, +28,370]; +2.803%; p=1.2e-07; 24/24 gain | 4.0e-07 | +88,844 [+48,891, +266,842]; +3.624%; p=1.2e-07; 24/24 gain | +1,650 [+273, +12,054]; +3.948%; p=4.6e-05; 21/24 gain |
| cds_x_lowmap_or_segdup | 842,178 | +23,478 [+16,072, +30,933]; +2.693%; p=1.2e-07; 24/24 gain | 4.0e-07 | +97,192 [+51,809, +310,190]; +3.578%; p=1.2e-07; 24/24 gain | +1,769 [+256, +13,576]; +3.562%; p=4.6e-05; 21/24 gain |
| segdups | 5,481,571 | +140,950 [+96,736, +219,130]; +2.424%; p=1.2e-07; 24/24 gain | 4.0e-07 | +382,124 [+227,527, +1,369,992]; +2.663%; p=1.2e-07; 24/24 gain | +3,046 [-2, +52,622]; +2.515%; p=0.001; 16/24 gain |
| lowmap_or_segdup | 5,908,450 | +148,599 [+102,626, +242,883]; +2.404%; p=1.2e-07; 24/24 gain | 4.0e-07 | +405,560 [+242,260, +1,432,213]; +2.620%; p=3.6e-07; 23/24 gain | +3,129 [-2, +54,957]; +2.496%; p=0.002; 16/24 gain |
| KIR | 13,210 | +284 [+157, +393]; +1.464%; p=4.0e-05; 22/24 gain | 8.2e-05 | +1,277 [+741, +3,486]; +3.425%; p=2.7e-05; 23/24 gain | +0 [+0, +48]; +0.231%; p=0.101; 9/24 gain |
| cds_x_KIR | 4,802 | +64 [+27, +134]; +1.464%; p=6.1e-04; 17/24 gain | 9.5e-04 | +801 [+314, +2,891]; +4.800%; p=4.0e-05; 22/24 gain | +0 [+0, +24]; +0.000%; p=0.173; 8/24 gain |
| cds_x_collapsed_dup_FP | 6,919 | +76 [-90, +308]; +1.362%; p=0.317; 14/24 gain | 0.330 | -167 [-633, +27]; -1.496%; p=0.170; 8/24 gain | +0 [-10, +2]; +0.000%; p=0.215; 8/24 gain |
| collapsed_dup_FP | 181,978 | +1,194 [-1,949, +2,392]; +1.362%; p=1.000; 14/24 gain | 1.000 | +4,292 [+475, +10,872]; +1.185%; p=0.039; 19/24 gain | -13 [-373, +968]; -10.270%; p=0.394; 11/24 gain |
| alldifficult | 21,577,368 | +138,520 [+101,302, +231,219]; +0.799%; p=1.2e-07; 24/24 gain | 4.0e-07 | +381,434 [+136,085, +1,434,428]; +0.970%; p=3.0e-06; 23/24 gain | +990 [+86, +55,943]; +0.953%; p=0.001; 18/24 gain |
| chrX_PAR | 114,003 | +764 [+189, +1,637]; +0.632%; p=5.3e-05; 21/24 gain | 1.0e-04 | +1,308 [+453, +2,866]; +0.260%; p=4.6e-05; 21/24 gain | +0 [+0, +11]; +0.040%; p=0.023; 11/24 gain |
| cds_x_alldifficult | 4,688,142 | +23,343 [+16,902, +29,913]; +0.485%; p=1.2e-07; 24/24 gain | 4.0e-07 | +93,402 [+52,950, +284,397]; +0.616%; p=1.2e-07; 24/24 gain | +1,609 [+167, +13,198]; +1.070%; p=1.7e-06; 23/24 gain |
| VDJ | 115,252 | +355 [-874, +622]; +0.436%; p=0.509; 15/24 gain | 0.520 | +1,428 [+820, +10,364]; +1.909%; p=0.060; 19/24 gain | +6 [+0, +355]; +1.725%; p=0.013; 12/24 gain |
| gc_lt25_or_gt65 | 9,916,890 | +21,886 [+16,818, +38,059]; +0.266%; p=1.2e-07; 24/24 gain | 4.0e-07 | +45,063 [+20,095, +239,209]; +0.255%; p=2.3e-06; 22/24 gain | +178 [+44, +8,766]; +0.234%; p=0.005; 18/24 gain |
| cmrg_gene_spans | 802,388 | +1,832 [+1,052, +2,350]; +0.202%; p=1.2e-07; 24/24 gain | 4.0e-07 | +4,596 [+2,638, +20,503]; +0.208%; p=1.2e-07; 24/24 gain | +30 [+0, +677]; +0.129%; p=0.001; 14/24 gain |
| CMRG_smallvar_benchmark_regions | 778,462 | +1,208 [+763, +1,803]; +0.146%; p=1.2e-07; 24/24 gain | 4.0e-07 | +2,504 [+1,380, +11,414]; +0.133%; p=1.8e-05; 24/24 gain | +5 [+0, +488]; +0.050%; p=0.003; 12/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 388,579 | +464 [+353, +743]; +0.143%; p=2.7e-05; 23/24 gain | 5.9e-05 | +1,396 [+777, +4,766]; +0.101%; p=2.7e-05; 23/24 gain | +5 [+0, +208]; +0.036%; p=0.003; 12/24 gain |
| cds | 22,115,898 | +24,346 [+19,402, +29,524]; +0.112%; p=1.2e-07; 24/24 gain | 4.0e-07 | +100,200 [+63,079, +321,571]; +0.131%; p=1.2e-07; 24/24 gain | +1,746 [+236, +14,274]; +0.227%; p=3.6e-07; 23/24 gain |
| refseq_cds | 21,772,867 | +23,820 [+18,875, +28,552]; +0.110%; p=1.2e-07; 24/24 gain | 4.0e-07 | +98,516 [+61,556, +313,913]; +0.131%; p=1.2e-07; 24/24 gain | +1,732 [+216, +14,230]; +0.228%; p=3.6e-07; 23/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,547,838 | +3,098 [+2,225, +3,552]; +0.082%; p=1.8e-05; 24/24 gain | 4.4e-05 | +10,171 [+8,033, +38,887]; +0.097%; p=1.2e-07; 24/24 gain | +181 [+70, +1,453]; +0.122%; p=8.3e-07; 23/24 gain |
| notdifficult | 71,026,416 | +39,074 [+6,799, +120,825]; +0.050%; p=1.2e-07; 24/24 gain | 4.0e-07 | +120,810 [+22,150, +176,970]; +0.032%; p=1.2e-07; 24/24 gain | +476 [+23, +2,406]; +0.021%; p=1.4e-04; 20/24 gain |
| cds_x_notdifficult | 17,035,721 | +222 [-389, +1,015]; +0.004%; p=0.290; 13/24 gain | 0.305 | +7,544 [+3,704, +14,732]; +0.012%; p=3.6e-07; 23/24 gain | +96 [+25, +546]; +0.011%; p=1.3e-04; 19/24 gain |
| cds_x_false_dup_incorrect_copy | 113 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=0.180; 0/24 gain | +0 [+0, +0]; -4.444%; p=0.317; 0/24 gain |
| CMRG_falselyduplicatedgenes | 592 | +0 [+0, +0]; +0.000%; p=0.180; 2/24 gain | 0.194 | +0 [+0, +0]; +0.000%; p=0.109; 3/24 gain | +0 [+0, +0]; +0.000%; p=0.317; 1/24 gain |
| false_dup_incorrect_copy | 585 | +0 [+0, +0]; +0.000%; p=0.068; 0/24 gain | 0.081 | +0 [+0, +0]; +0.000%; p=0.043; 0/24 gain | +0 [+0, +0]; +0.000%; p=0.180; 0/24 gain |
| cds_x_chrX_PAR | 19,003 | +0 [+0, +0]; +0.000%; p=0.859; 6/24 gain | 0.866 | +35 [+0, +69]; +0.022%; p=0.002; 15/24 gain | +0 [+0, +0]; +0.000%; p=0.042; 5/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| MHC | 384,415 | -416 [-790, -48]; -0.074%; p=0.003; 6/24 gain | 0.004 | -369 [-2,230, -76]; -0.042%; p=0.004; 5/24 gain | +0 [-59, +0]; +0.000%; p=0.134; 7/24 gain |
| cds_x_MHC | 165,250 | -94 [-222, -36]; -0.077%; p=0.002; 4/24 gain | 0.003 | -353 [-970, -127]; -0.063%; p=4.2e-04; 4/24 gain | +0 [-33, +0]; +0.000%; p=0.047; 6/24 gain |
| tandemrepeats_homopolymers | 4,535,550 | -4,527 [-23,702, +2,045]; -0.082%; p=0.031; 10/24 gain | 0.040 | -25,890 [-146,023, -2,317]; -0.318%; p=3.7e-04; 5/24 gain | -311 [-1,378, +85]; -1.906%; p=0.097; 8/24 gain |
| cds_x_tandemrepeats_homopolymers | 713,570 | -874 [-1,642, -363]; -0.118%; p=8.5e-04; 6/24 gain | 0.001 | -15,830 [-58,531, -7,758]; -0.621%; p=3.0e-06; 3/24 gain | -634 [-1,116, -34]; -0.335%; p=3.3e-04; 4/24 gain |
| CMRG_KMT2C_duplication | 254 | -174 [-530, +0]; -46.491%; p=9.8e-04; 0/24 gain | 0.001 | -190 [-595, +0]; -48.959%; p=9.8e-04; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

**CN1→hs37d5 vs CHM13→hs37d5**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; +30.564%; p=0.018; 7/24 gain | 0.021 | +0 [+0, +0]; +28.419%; p=0.018; 7/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| missing_or_multiple_in_GRCh38 | 250,051 | +71,258 [+35,840, +100,561]; +26.304%; p=1.2e-07; 24/24 gain | 3.4e-07 | +198,718 [+98,689, +444,216]; +34.591%; p=1.2e-07; 24/24 gain | +2,879 [+863, +13,667]; +61.680%; p=4.0e-05; 22/24 gain |
| cds_x_KIR | 1,650 | +146 [+91, +224]; +9.943%; p=3.5e-05; 22/24 gain | 5.9e-05 | +516 [+265, +1,696]; +11.885%; p=2.7e-05; 23/24 gain | +0 [+0, +6]; +2.642%; p=0.059; 8/24 gain |
| lowmappability | 1,783,232 | +170,576 [+114,315, +263,463]; +8.688%; p=1.2e-07; 24/24 gain | 3.4e-07 | +552,824 [+271,710, +1,545,927]; +12.338%; p=1.2e-07; 24/24 gain | +6,054 [+2,031, +52,838]; +23.934%; p=4.6e-05; 22/24 gain |
| cds_x_missing_or_multiple_in_GRCh38 | 27,223 | +2,520 [+2,311, +2,803]; +8.597%; p=1.2e-07; 24/24 gain | 3.4e-07 | +17,922 [+9,847, +73,505]; +20.347%; p=1.2e-07; 24/24 gain | +740 [+205, +1,940]; +17.945%; p=8.9e-05; 20/24 gain |
| KIR | 5,444 | +436 [+243, +566]; +7.248%; p=2.7e-05; 23/24 gain | 4.7e-05 | +1,250 [+657, +4,079]; +10.222%; p=2.7e-05; 23/24 gain | +0 [+0, +89]; +8.164%; p=0.003; 11/24 gain |
| cds_x_lowmappability | 289,115 | +20,396 [+15,028, +28,233]; +6.938%; p=1.2e-07; 24/24 gain | 3.4e-07 | +99,018 [+40,668, +353,283]; +11.521%; p=1.2e-07; 24/24 gain | +2,147 [+426, +13,460]; +24.497%; p=4.0e-05; 22/24 gain |
| hs37d5_decoy_alignments | 1,241,610 | +70,406 [+31,967, +99,290]; +5.326%; p=1.2e-07; 24/24 gain | 3.4e-07 | +162,907 [+72,114, +359,008]; +5.889%; p=1.2e-07; 24/24 gain | +1,217 [+153, +10,251]; +5.847%; p=9.9e-05; 19/24 gain |
| segdups | 5,436,498 | +168,380 [+111,440, +251,628]; +2.918%; p=1.2e-07; 24/24 gain | 3.4e-07 | +521,558 [+265,481, +1,523,443]; +3.420%; p=1.2e-07; 24/24 gain | +7,064 [+2,136, +51,753]; +4.668%; p=4.4e-05; 21/24 gain |
| lowmap_or_segdup | 5,860,626 | +183,618 [+116,271, +269,172]; +2.843%; p=1.2e-07; 24/24 gain | 3.4e-07 | +585,128 [+277,021, +1,567,718]; +3.379%; p=1.2e-07; 24/24 gain | +7,476 [+2,878, +52,804]; +7.533%; p=8.3e-07; 22/24 gain |
| cds_x_segdups | 758,286 | +17,086 [+11,508, +24,345]; +2.359%; p=1.2e-07; 24/24 gain | 3.4e-07 | +86,936 [+37,284, +321,594]; +3.518%; p=1.2e-07; 24/24 gain | +2,178 [+270, +12,143]; +3.640%; p=4.0e-05; 21/24 gain |
| cds_x_lowmap_or_segdup | 852,145 | +18,198 [+12,268, +26,133]; +2.227%; p=1.2e-07; 24/24 gain | 3.4e-07 | +92,336 [+38,523, +334,183]; +3.331%; p=1.2e-07; 24/24 gain | +2,278 [+248, +12,453]; +3.246%; p=4.6e-05; 21/24 gain |
| cds_x_hs37d5_decoy_alignments | 53,457 | +913 [+651, +1,379]; +1.933%; p=1.2e-07; 24/24 gain | 3.4e-07 | +5,734 [+2,995, +23,765]; +3.626%; p=1.2e-07; 24/24 gain | +110 [+0, +242]; +3.544%; p=7.1e-04; 16/24 gain |
| alldifficult | 20,975,332 | +189,068 [+113,790, +268,807]; +0.957%; p=1.2e-07; 24/24 gain | 3.4e-07 | +592,380 [+271,017, +1,538,015]; +1.224%; p=1.2e-07; 24/24 gain | +7,566 [+2,997, +51,246]; +1.611%; p=1.7e-06; 21/24 gain |
| cds_x_VDJ | 7,104 | +45 [+0, +189]; +0.686%; p=0.035; 14/24 gain | 0.041 | -90 [-281, +0]; -0.353%; p=0.050; 7/24 gain | +0 [+0, +0]; +0.000%; p=0.017; 1/24 gain |
| tandemrepeats_homopolymers | 4,099,402 | +24,169 [+10,002, +45,048]; +0.537%; p=1.2e-07; 24/24 gain | 3.4e-07 | +84,652 [+23,378, +162,327]; +0.716%; p=2.4e-07; 23/24 gain | +972 [+419, +3,434]; +0.674%; p=1.8e-04; 17/24 gain |
| VDJ | 108,652 | +337 [+67, +1,044]; +0.472%; p=0.031; 19/24 gain | 0.037 | +864 [+176, +3,730]; +0.710%; p=0.002; 19/24 gain | +0 [+0, +35]; +0.547%; p=0.102; 11/24 gain |
| cds_x_alldifficult | 4,620,366 | +17,194 [+11,967, +24,337]; +0.384%; p=1.2e-07; 24/24 gain | 3.4e-07 | +93,108 [+37,767, +321,784]; +0.567%; p=1.2e-07; 24/24 gain | +2,526 [+251, +11,796]; +0.630%; p=3.6e-07; 23/24 gain |
| gc_lt25_or_gt65 | 9,899,014 | +16,730 [+11,387, +33,192]; +0.200%; p=1.2e-07; 24/24 gain | 3.4e-07 | +45,823 [+21,443, +201,267]; +0.210%; p=2.4e-07; 23/24 gain | +385 [+76, +6,869]; +0.214%; p=3.2e-04; 18/24 gain |
| cmrg_gene_spans | 816,338 | +1,101 [+713, +1,822]; +0.121%; p=2.7e-05; 23/24 gain | 4.7e-05 | +3,888 [+1,355, +15,578]; +0.152%; p=2.7e-05; 23/24 gain | +38 [+0, +491]; +0.112%; p=4.6e-04; 16/24 gain |
| CMRG_smallvar_benchmark_regions | 793,543 | +968 [+618, +1,485]; +0.120%; p=2.7e-05; 23/24 gain | 4.7e-05 | +2,666 [+1,080, +6,558]; +0.092%; p=2.7e-05; 23/24 gain | +12 [+0, +318]; +0.071%; p=0.002; 13/24 gain |
| cds | 22,095,757 | +17,019 [+12,414, +23,764]; +0.084%; p=1.2e-07; 24/24 gain | 3.4e-07 | +97,040 [+41,924, +335,366]; +0.125%; p=1.2e-07; 24/24 gain | +2,771 [+606, +11,830]; +0.223%; p=2.4e-07; 23/24 gain |
| refseq_cds | 21,753,223 | +16,518 [+11,810, +21,688]; +0.080%; p=1.2e-07; 24/24 gain | 3.4e-07 | +91,866 [+40,474, +325,442]; +0.120%; p=1.2e-07; 24/24 gain | +2,722 [+606, +11,479]; +0.202%; p=3.6e-07; 23/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 394,237 | +338 [+89, +591]; +0.079%; p=3.5e-05; 22/24 gain | 5.9e-05 | +716 [+41, +1,587]; +0.051%; p=1.8e-04; 20/24 gain | +10 [+0, +62]; +0.015%; p=0.002; 13/24 gain |
| cds_x_tandemrepeats_homopolymers | 596,850 | +524 [+103, +947]; +0.076%; p=0.003; 17/24 gain | 0.004 | +35 [-149, +1,694]; +0.005%; p=0.303; 13/24 gain | +19 [-30, +54]; +0.025%; p=0.548; 14/24 gain |
| clinvar_plp2star_gene_spans | 6,971,901 | +2,619 [+994, +3,476]; +0.031%; p=6.0e-07; 22/24 gain | 1.4e-06 | +5,360 [+1,467, +22,954]; +0.029%; p=1.2e-06; 22/24 gain | +34 [-13, +1,152]; +0.016%; p=0.032; 13/24 gain |
| clinvar_plp2star_sites | 40,768 | +2 [+0, +5]; +0.009%; p=0.134; 15/24 gain | 0.145 | -12 [-24, -3]; -0.013%; p=0.010; 6/24 gain | +0 [-1, +1]; +0.000%; p=0.830; 8/24 gain |
| notdifficult | 71,158,457 | +3,434 [+598, +13,048]; +0.005%; p=3.7e-04; 17/24 gain | 5.1e-04 | +18,787 [+7,843, +29,001]; +0.008%; p=1.2e-07; 24/24 gain | +114 [+1, +441]; +0.023%; p=0.082; 17/24 gain |
| CMRG_KMT2C_duplication | 71 | +0 [+0, +0]; +0.000%; p=0.317; 1/24 gain | 0.327 | +0 [+0, +0]; +0.000%; p=0.317; 1/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_notdifficult | 17,080,456 | -356 [-947, -185]; -0.004%; p=6.1e-04; 5/24 gain | 8.2e-04 | +4,038 [+1,841, +5,084]; +0.006%; p=1.2e-07; 24/24 gain | +28 [+0, +166]; +0.003%; p=0.205; 15/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,543,834 | -168 [-320, +74]; -0.005%; p=0.303; 9/24 gain | 0.316 | -648 [-1,181, +143]; -0.010%; p=0.241; 9/24 gain | -5 [-121, +29]; -0.002%; p=0.274; 11/24 gain |
| cds_x_MHC | 165,412 | -352 [-450, -203]; -0.224%; p=4.0e-05; 0/24 gain | 6.3e-05 | -1,374 [-4,547, -782]; -0.246%; p=4.0e-05; 0/24 gain | -6 [-193, +0]; -0.192%; p=9.8e-04; 0/24 gain |
| MHC | 384,606 | -1,418 [-2,024, -883]; -0.289%; p=2.7e-05; 0/24 gain | 4.7e-05 | -3,247 [-14,987, -1,961]; -0.304%; p=2.7e-05; 0/24 gain | -7 [-671, +0]; -0.282%; p=9.8e-04; 0/24 gain |
| chrX_PAR | 111,646 | -9,819 [-16,599, -6,620]; -9.385%; p=1.2e-07; 0/24 gain | 3.4e-07 | -32,120 [-116,361, -17,902]; -11.524%; p=1.2e-07; 0/24 gain | -349 [-5,411, -107]; -12.363%; p=2.9e-04; 0/24 gain |
| cds_x_chrX_PAR | 18,960 | -1,874 [-1,904, -1,667]; -9.393%; p=1.8e-05; 0/24 gain | 3.7e-05 | -9,659 [-38,194, -5,271]; -12.828%; p=1.2e-07; 0/24 gain | -124 [-1,707, -55]; -12.569%; p=2.9e-04; 0/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; —%; p=0.102; 3/24 gain | 0.112 | +0 [+0, +0]; —%; p=0.102; 3/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

**CN1→GRCh38 vs CHM13→GRCh38**

| stratum | median bp ≥1× in reference arm | Δ bp ≥1× | BH q (bp ≥1×) | Δ aligned bases | Δ bp ≥10× |
|---|---|---|---|---|---|
| cds_x_chrX_PAR | 10,668 | +8,218 [+6,834, +9,122]; +76.670%; p=1.2e-07; 24/24 gain | 3.2e-07 | +36,615 [+13,878, +157,356]; +82.732%; p=1.2e-07; 24/24 gain | +455 [+121, +7,493]; +84.422%; p=2.0e-04; 18/24 gain |
| chrX_PAR | 75,843 | +37,300 [+27,557, +66,237]; +55.951%; p=1.2e-07; 24/24 gain | 3.2e-07 | +125,283 [+63,569, +416,941]; +66.160%; p=1.2e-07; 24/24 gain | +1,036 [+195, +19,532]; +74.311%; p=2.0e-04; 18/24 gain |
| cds_x_false_dup_correct_copy | 149 | +58 [+0, +106]; +22.295%; p=0.002; 15/24 gain | 0.002 | +111 [+0, +350]; +31.536%; p=8.6e-04; 15/24 gain | +0 [+0, +0]; +78.547%; p=0.042; 5/24 gain |
| collapsed_dup_FP | 154,832 | +32,880 [+14,932, +52,990]; +21.770%; p=1.2e-07; 24/24 gain | 3.2e-07 | +84,514 [+37,548, +201,833]; +24.348%; p=1.2e-07; 24/24 gain | +829 [+163, +4,853]; +26.752%; p=2.1e-04; 19/24 gain |
| cds_x_collapsed_dup_FP | 6,432 | +732 [+561, +883]; +11.047%; p=1.8e-05; 24/24 gain | 3.5e-05 | +3,110 [+1,474, +10,181]; +15.195%; p=1.2e-07; 24/24 gain | +84 [+0, +380]; +19.895%; p=4.4e-04; 16/24 gain |
| lowmappability | 1,845,090 | +163,218 [+104,194, +257,236]; +7.828%; p=1.2e-07; 24/24 gain | 3.2e-07 | +480,522 [+231,073, +1,361,489]; +10.343%; p=1.2e-07; 24/24 gain | +5,372 [+1,429, +47,643]; +20.474%; p=4.0e-05; 22/24 gain |
| cds_x_lowmappability | 292,418 | +19,242 [+13,836, +25,834]; +6.279%; p=1.2e-07; 24/24 gain | 3.2e-07 | +91,968 [+37,194, +325,108]; +10.373%; p=1.2e-07; 24/24 gain | +1,990 [+391, +12,672]; +28.025%; p=4.0e-05; 22/24 gain |
| cds_x_VDJ | 7,824 | +219 [+78, +337]; +2.537%; p=6.0e-05; 21/24 gain | 9.6e-05 | +323 [+99, +644]; +1.223%; p=6.0e-05; 21/24 gain | +0 [+0, +0]; +0.000%; p=0.128; 6/24 gain |
| segdups | 5,480,210 | +165,040 [+99,475, +248,882]; +2.510%; p=1.2e-07; 24/24 gain | 3.2e-07 | +466,102 [+212,628, +1,276,678]; +2.842%; p=1.2e-07; 24/24 gain | +4,941 [+1,588, +44,615]; +5.777%; p=1.7e-06; 22/24 gain |
| lowmap_or_segdup | 5,906,057 | +174,128 [+103,058, +267,571]; +2.461%; p=1.2e-07; 24/24 gain | 3.2e-07 | +487,237 [+226,953, +1,321,177]; +2.815%; p=1.2e-07; 24/24 gain | +5,724 [+1,707, +46,016]; +3.939%; p=3.9e-05; 22/24 gain |
| cds_x_segdups | 757,240 | +15,478 [+10,201, +21,309]; +2.115%; p=1.2e-07; 24/24 gain | 3.2e-07 | +73,732 [+32,685, +183,396]; +2.945%; p=1.2e-07; 24/24 gain | +1,504 [+109, +10,369]; +2.541%; p=1.1e-04; 20/24 gain |
| VDJ | 113,102 | +1,204 [+848, +2,469]; +2.041%; p=4.3e-04; 21/24 gain | 5.9e-04 | +3,647 [+1,872, +21,027]; +3.045%; p=1.6e-05; 22/24 gain | +35 [+2, +598]; +3.448%; p=5.4e-04; 17/24 gain |
| cds_x_lowmap_or_segdup | 848,220 | +16,628 [+11,041, +22,669]; +1.993%; p=1.2e-07; 24/24 gain | 3.2e-07 | +78,238 [+33,948, +205,263]; +2.813%; p=1.2e-07; 24/24 gain | +1,604 [+171, +10,846]; +2.412%; p=1.2e-04; 20/24 gain |
| false_dup_correct_copy | 2,848 | +83 [-16, +259]; +1.440%; p=0.043; 14/24 gain | 0.048 | +190 [+0, +678]; +4.525%; p=0.006; 16/24 gain | +0 [+0, +26]; +15.748%; p=0.008; 9/24 gain |
| alldifficult | 21,445,115 | +191,655 [+109,502, +292,397]; +0.927%; p=1.2e-07; 24/24 gain | 3.2e-07 | +520,880 [+281,904, +1,425,325]; +1.108%; p=1.2e-07; 24/24 gain | +6,474 [+1,898, +50,778]; +1.045%; p=8.3e-06; 21/24 gain |
| KIR | 13,329 | +140 [+71, +183]; +0.872%; p=9.9e-05; 20/24 gain | 1.5e-04 | +917 [+318, +1,876]; +1.632%; p=3.5e-05; 22/24 gain | +0 [+0, +32]; +0.544%; p=0.093; 10/24 gain |
| tandemrepeats_homopolymers | 4,494,742 | +34,630 [+11,167, +71,173]; +0.721%; p=1.2e-07; 24/24 gain | 3.2e-07 | +82,726 [+14,807, +198,205]; +0.460%; p=6.0e-07; 22/24 gain | +1,427 [-10, +3,481]; +0.417%; p=0.002; 16/24 gain |
| cds_x_KIR | 4,894 | +22 [-5, +46]; +0.489%; p=0.039; 13/24 gain | 0.045 | +348 [+63, +766]; +1.762%; p=4.2e-04; 20/24 gain | +0 [+0, +0]; +0.000%; p=0.916; 7/24 gain |
| cds_x_alldifficult | 4,690,875 | +18,522 [+12,622, +24,230]; +0.392%; p=1.2e-07; 24/24 gain | 3.2e-07 | +87,653 [+36,290, +290,325]; +0.513%; p=1.2e-07; 24/24 gain | +1,688 [+200, +12,812]; +0.595%; p=8.3e-06; 21/24 gain |
| gc_lt25_or_gt65 | 9,922,614 | +20,916 [+15,594, +39,282]; +0.254%; p=1.2e-07; 24/24 gain | 3.2e-07 | +61,086 [+33,055, +274,453]; +0.301%; p=2.4e-07; 23/24 gain | +446 [+127, +10,204]; +0.297%; p=1.5e-04; 19/24 gain |
| cds | 22,115,346 | +23,940 [+16,840, +29,836]; +0.112%; p=1.2e-07; 24/24 gain | 3.2e-07 | +113,154 [+46,255, +402,047]; +0.144%; p=1.2e-07; 24/24 gain | +1,924 [+205, +18,110]; +0.183%; p=3.6e-07; 23/24 gain |
| refseq_cds | 21,772,160 | +23,536 [+16,728, +29,325]; +0.111%; p=1.2e-07; 24/24 gain | 3.2e-07 | +112,804 [+46,770, +401,636]; +0.143%; p=1.2e-07; 24/24 gain | +1,924 [+204, +18,097]; +0.186%; p=2.7e-05; 23/24 gain |
| cds_x_gc_lt25_or_gt65 | 3,547,530 | +3,018 [+2,488, +3,876]; +0.087%; p=6.0e-07; 22/24 gain | 1.3e-06 | +10,609 [+4,506, +51,131]; +0.114%; p=2.4e-07; 23/24 gain | +222 [+29, +2,296]; +0.108%; p=3.9e-04; 19/24 gain |
| cmrg_gene_spans | 802,783 | +500 [+252, +1,057]; +0.060%; p=6.0e-07; 22/24 gain | 1.3e-06 | +1,425 [+476, +9,880]; +0.083%; p=2.7e-05; 23/24 gain | +1 [+0, +253]; +0.004%; p=0.013; 12/24 gain |
| cds_x_CMRG_smallvar_benchmark_regions | 388,909 | +140 [+49, +280]; +0.048%; p=8.2e-04; 19/24 gain | 0.001 | +342 [-51, +968]; +0.019%; p=0.012; 15/24 gain | +0 [+0, +30]; +0.000%; p=0.009; 11/24 gain |
| notdifficult | 71,055,508 | +27,556 [+18,105, +40,782]; +0.040%; p=1.2e-07; 24/24 gain | 3.2e-07 | +93,166 [+50,392, +286,884]; +0.061%; p=1.2e-07; 24/24 gain | +744 [+139, +14,017]; +0.081%; p=6.0e-05; 21/24 gain |
| CMRG_smallvar_benchmark_regions | 778,748 | +386 [+101, +818]; +0.038%; p=1.3e-04; 20/24 gain | 1.9e-04 | +635 [+179, +3,831]; +0.034%; p=5.6e-04; 18/24 gain | +0 [+0, +100]; +0.000%; p=0.013; 11/24 gain |
| cds_x_notdifficult | 17,031,382 | +5,224 [+4,368, +5,349]; +0.031%; p=1.2e-07; 24/24 gain | 3.2e-07 | +23,148 [+10,580, +100,482]; +0.042%; p=1.2e-07; 24/24 gain | +274 [+83, +5,298]; +0.046%; p=8.8e-05; 20/24 gain |
| CMRG_falselyduplicatedgenes | 614 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=0.317; 1/24 gain | +0 [+0, +0]; +0.000%; p=0.317; 1/24 gain |
| CMRG_KMT2C_duplication | 111 | +0 [+0, +22]; +0.000%; p=0.108; 7/24 gain | 0.116 | +0 [+0, +22]; +0.000%; p=0.108; 7/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_false_dup_incorrect_copy | 113 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | +0 [+0, +0]; +0.000%; p=—; 0/24 gain |
| false_dup_incorrect_copy | 585 | +0 [+0, +0]; +0.000%; p=0.068; 0/24 gain | 0.075 | +0 [+0, +0]; +0.000%; p=0.068; 0/24 gain | +0 [+0, +0]; +0.000%; p=—; 0/24 gain |
| cds_x_CMRG_falselyduplicatedgenes | 0 | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | — | +0 [+0, +0]; +0.000%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |
| cds_x_MHC | 165,498 | -249 [-453, -146]; -0.180%; p=3.8e-05; 1/24 gain | 6.6e-05 | -1,507 [-6,059, -402]; -0.238%; p=3.1e-05; 1/24 gain | -6 [-189, +0]; -0.145%; p=0.002; 2/24 gain |
| MHC | 384,966 | -1,378 [-2,054, -546]; -0.237%; p=2.7e-05; 0/24 gain | 4.9e-05 | -3,344 [-15,910, -2,132]; -0.307%; p=2.7e-05; 0/24 gain | -7 [-833, +0]; -0.244%; p=0.002; 3/24 gain |
| cds_x_tandemrepeats_homopolymers | 713,851 | -1,468 [-1,874, -966]; -0.268%; p=1.0e-04; 3/24 gain | 1.6e-04 | -12,526 [-49,823, -9,167]; -0.660%; p=1.2e-07; 0/24 gain | -446 [-1,801, -31]; -0.591%; p=3.0e-04; 4/24 gain |
| cds_x_CMRG_KMT2C_duplication | 0 | +0 [+0, +0]; —%; p=—; 0/24 gain | — | +0 [+0, +0]; —%; p=—; 0/24 gain | +0 [+0, +0]; —%; p=—; 0/24 gain |

## C. Genes that gain or lose CDS coverage

Per gene (CDS merged per gene name), pooled depth of the 24 primary libraries and per-library paired tests (`cov_gene_gain_loss.tsv.gz`; per library: `cov_gene_gain_loss_per_library.tsv.gz`; raw per library × arm × gene: `cov_genes_by_build.tsv.gz`; CMRG gene spans and CDS for every arm: `cov_cmrg_genes.tsv`). "BH q<0.05" = Wilcoxon signed-rank on the per-library % of CDS ≥1× (24 libraries), Benjamini–Hochberg within each comparison.

| comparison | gene matching | genes | pooled-24 breadth gain | pooled-24 breadth loss | gain ≥100 bp | loss ≥100 bp | BH q<0.05 breadth gain | BH q<0.05 breadth loss | BH q<0.05 depth gain | BH q<0.05 depth loss | net pooled bp ≥1× | genes covered only in test arm (≥100 bp vs 0) | genes covered only in reference arm | CMRG genes gain / loss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | same coordinates | 20,485 | 437 | 84 | 134 | 15 | 116 | 37 | 336 | 58 | +33,545 | 19 | 4 | 11 / 1 of 271 |
| CN1→hs37d5 vs hs37d5 direct | same coordinates | 20,485 | 551 | 79 | 195 | 21 | 246 | 38 | 476 | 54 | +62,481 | 34 | 7 | 14 / 0 of 271 |
| CHM13→GRCh38 vs GRCh38 direct | same coordinates | 20,386 | 411 | 79 | 116 | 16 | 102 | 36 | 311 | 59 | +18,265 | 17 | 4 | 12 / 2 of 271 |
| CN1→GRCh38 vs GRCh38 direct | same coordinates | 20,386 | 517 | 79 | 175 | 26 | 227 | 43 | 440 | 59 | +52,020 | 26 | 5 | 13 / 0 of 271 |
| CN1→hs37d5 vs CHM13→hs37d5 | same coordinates | 20,485 | 401 | 258 | 135 | 65 | 203 | 66 | 307 | 145 | +28,936 | 25 | 12 | 12 / 6 of 271 |
| CN1→GRCh38 vs CHM13→GRCh38 | same coordinates | 20,386 | 384 | 258 | 131 | 64 | 193 | 71 | 299 | 144 | +33,755 | 18 | 9 | 12 / 8 of 271 |
| GRCh38 direct vs hs37d5 direct | by gene name, CDS length within 1% | 20,183 | 225 | 182 | 90 | 87 | 138 | 117 | 195 | 155 | +7,734 | 23 | 39 | 6 / 11 of 268 |
| CHM13 direct vs hs37d5 direct | by gene name, CDS length within 1% | 18,380 | 6354 | 2979 | 183 | 110 | 2205 | 7887 | 2444 | 10605 | +109,758 | 28 | 20 | 88 / 43 of 252 |
| CN1 direct vs hs37d5 direct | by gene name, CDS length within 1% | 8,545 | 2147 | 827 | 92 | 75 | 1829 | 2072 | 2117 | 3686 | +24,399 | 12 | 14 | 18 / 12 of 97 |
| CHM13 direct vs GRCh38 direct | by gene name, CDS length within 1% | 18,545 | 6389 | 3042 | 164 | 113 | 2187 | 7949 | 2408 | 10709 | +88,496 | 32 | 17 | 90 / 45 of 253 |
| CN1 direct vs GRCh38 direct | by gene name, CDS length within 1% | 8,616 | 2151 | 848 | 80 | 79 | 1819 | 2088 | 2102 | 3721 | +11,892 | 9 | 13 | 19 / 12 of 97 |
| CN1 direct vs CHM13 direct | by gene name, CDS length within 1% | 8,578 | 588 | 686 | 51 | 83 | 728 | 490 | 1029 | 651 | -24,452 | 5 | 14 | 7 / 8 of 96 |

For the cross-build rows the gain/loss counts use the % of CDS covered (the CDS models differ between annotations: CHM13 CAT/Liftoff CDS are systematically a few bp longer per gene than GENCODE on GRC, and the CN1 annotation is a RefSeq Liftoff), so they are indicative only; the same-coordinate rows are the direct evidence.

### CMRG genes (GIAB challenging medically relevant genes), CDS, lifted vs direct

**CHM13→hs37d5 vs hs37d5 direct — CMRG genes with the largest pooled-24 change in CDS bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | CYP4F12 | 1,629 | 1,362 | 1,629 | +267 | 126.9 | 164.8 | 22 / 0 | 0.006 |
| gain | PPIP5K1 | 4,793 | 1,309 | 1,544 | +235 | 24.4 | 24.6 | 6 / 0 | 0.144 |
| gain | HYDIN | 15,730 | 5,581 | 5,719 | +138 | 17.4 | 17.6 | 11 / 0 | 0.037 |
| gain | RGPD3 | 5,306 | 1,403 | 1,517 | +114 | 11.5 | 11.7 | 11 / 0 | 0.037 |
| gain | PDPK1 | 1,890 | 675 | 770 | +95 | 37.6 | 37.8 | 9 / 0 | 0.062 |
| gain | PKD1 | 12,909 | 11,504 | 11,556 | +52 | 81.0 | 81.6 | 16 / 0 | 0.013 |
| gain | ANKRD11 | 8,448 | 7,882 | 7,930 | +48 | 105.2 | 105.2 | 1 / 0 | 0.323 |
| gain | SIGLEC16 | 1,474 | 880 | 911 | +31 | 31.0 | 31.2 | 3 / 0 | 0.309 |
| loss | KMT2C | 14,910 | 14,583 | 14,492 | -91 | 103.0 | 101.8 | 0 / 19 | 0.008 |

**CN1→hs37d5 vs hs37d5 direct — CMRG genes with the largest pooled-24 change in CDS bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | HYDIN | 15,730 | 5,581 | 6,396 | +815 | 17.4 | 18.3 | 19 / 0 | 0.003 |
| gain | FLG | 12,183 | 10,827 | 11,134 | +307 | 180.9 | 184.9 | 20 / 2 | 0.003 |
| gain | CYP4F12 | 1,629 | 1,362 | 1,629 | +267 | 126.9 | 164.8 | 22 / 0 | 0.002 |
| gain | PKD1 | 12,909 | 11,504 | 11,701 | +197 | 81.0 | 81.8 | 17 / 0 | 0.004 |
| gain | RGPD3 | 5,306 | 1,403 | 1,587 | +184 | 11.5 | 14.2 | 17 / 0 | 0.004 |
| gain | MRC1 | 4,368 | 0 | 167 | +167 | 0.0 | 0.1 | 3 / 0 | 0.276 |
| gain | IGHV3-21 | 351 | 104 | 169 | +65 | 1.8 | 2.5 | 3 / 0 | 0.276 |
| gain | SIGLEC16 | 1,474 | 880 | 925 | +45 | 31.0 | 29.1 | 9 / 5 | 0.366 |

**CHM13→GRCh38 vs GRCh38 direct — CMRG genes with the largest pooled-24 change in CDS bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | PPIP5K1 | 4,793 | 1,309 | 1,544 | +235 | 24.4 | 24.6 | 6 / 0 | 0.154 |
| gain | RGPD3 | 5,306 | 1,403 | 1,517 | +114 | 11.5 | 11.7 | 11 / 0 | 0.039 |
| gain | PDPK1 | 1,890 | 675 | 770 | +95 | 37.6 | 37.8 | 9 / 0 | 0.066 |
| gain | GTF2I | 3,516 | 1,421 | 1,507 | +86 | 42.9 | 42.9 | 2 / 0 | 0.323 |
| gain | PKD1 | 12,909 | 11,504 | 11,556 | +52 | 81.0 | 81.5 | 16 / 0 | 0.014 |
| gain | ANKRD11 | 8,448 | 7,882 | 7,930 | +48 | 105.2 | 105.2 | 1 / 0 | 0.323 |
| gain | SIGLEC16 | 1,474 | 880 | 925 | +45 | 31.0 | 31.3 | 4 / 0 | 0.254 |
| gain | MUC1 | 3,843 | 1,563 | 1,602 | +39 | 39.2 | 39.2 | 1 / 0 | 0.323 |
| loss | KMT2C | 14,910 | 14,415 | 14,367 | -48 | 101.5 | 101.3 | 0 / 14 | 0.019 |
| loss | IGHV3-21 | 351 | 169 | 122 | -47 | 2.5 | 2.0 | 0 / 2 | 0.323 |

**CN1→GRCh38 vs GRCh38 direct — CMRG genes with the largest pooled-24 change in CDS bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | HYDIN | 15,730 | 5,697 | 6,286 | +589 | 19.4 | 19.9 | 16 / 0 | 0.006 |
| gain | FLG | 12,183 | 10,827 | 11,146 | +319 | 180.9 | 184.7 | 20 / 2 | 0.002 |
| gain | PKD1 | 12,909 | 11,504 | 11,701 | +197 | 81.0 | 81.7 | 17 / 0 | 0.004 |
| gain | RGPD3 | 5,306 | 1,403 | 1,587 | +184 | 11.5 | 14.5 | 15 / 0 | 0.007 |
| gain | NCF1 | 1,333 | 462 | 537 | +75 | 6.3 | 11.1 | 15 / 0 | 0.007 |
| gain | SIGLEC16 | 1,474 | 880 | 925 | +45 | 31.0 | 29.1 | 9 / 5 | 0.367 |
| gain | ANKRD11 | 8,448 | 7,882 | 7,919 | +37 | 105.2 | 105.3 | 3 / 0 | 0.283 |
| gain | DPY19L2 | 2,410 | 2,119 | 2,150 | +31 | 74.0 | 74.2 | 4 / 0 | 0.211 |

## E. Largest gains and losses (full ranked table, top 20 per list: `cov_top_gains_losses.tsv`)

### (i) CHM13-lifted vs direct GRC

**Genes (CDS), CHM13→hs37d5 vs hs37d5 direct — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | MUC4 | 16,254 | 11,557 | 12,422 | +865 | 77.8 | 83.9 | 23 / 0 | 0.006 |
| gain | AGAP10 | 2,545 | 35 | 678 | +643 | 0.3 | 7.9 | 19 / 0 | 0.008 |
| gain | WASHC2A | 4,065 | 473 | 1,041 | +568 | 5.9 | 6.1 | 11 / 0 | 0.037 |
| gain | SPATA31A1 | 4,041 | 68 | 634 | +566 | 0.0 | 0.9 | 13 / 0 | 0.022 |
| gain | NBPF12 | 10,001 | 608 | 1,169 | +561 | 1.3 | 2.4 | 20 / 0 | 0.007 |
| gain | NBPF20 | 13,863 | 719 | 1,258 | +539 | 1.5 | 1.6 | 14 / 0 | 0.018 |
| gain | RP13-996F3.4 | 1,650 | 249 | 765 | +516 | 0.5 | 2.5 | 15 / 0 | 0.017 |
| gain | TCAF2 | 3,098 | 286 | 793 | +507 | 0.1 | 2.3 | 18 / 0 | 0.009 |
| gain | GOLGA8B | 2,067 | 204 | 692 | +488 | 0.2 | 1.7 | 14 / 0 | 0.018 |
| gain | GOLGA8A | 2,061 | 288 | 773 | +485 | 0.8 | 4.2 | 16 / 0 | 0.013 |
| loss | MUC12 | 16,434 | 8,849 | 7,887 | -962 | 66.3 | 61.8 | 0 / 22 | 0.006 |
| loss | NBPF14 | 2,795 | 1,308 | 352 | -956 | 31.7 | 0.6 | 0 / 22 | 0.006 |
| loss | AL627309.1 | 777 | 440 | 0 | -440 | 44.4 | 0.0 | 0 / 22 | 0.006 |
| loss | HRNR | 8,550 | 5,218 | 4,913 | -305 | 82.2 | 82.7 | 2 / 14 | 0.035 |
| loss | GOLGA6B | 2,079 | 638 | 369 | -269 | 6.4 | 2.7 | 1 / 18 | 0.009 |
| loss | CT45A10 | 512 | 250 | 0 | -250 | 37.3 | 0.0 | 0 / 19 | 0.008 |
| loss | USP17L7 | 1,590 | 1,553 | 1,379 | -174 | 132.2 | 73.7 | 0 / 21 | 0.007 |
| loss | FAM86B2 | 990 | 257 | 126 | -131 | 1.9 | 0.4 | 0 / 8 | 0.081 |
| loss | CT45A7 | 439 | 122 | 0 | -122 | 5.3 | 0.0 | 0 / 18 | 0.009 |
| loss | AL358813.2 | 507 | 317 | 201 | -116 | 20.9 | 7.1 | 0 / 13 | 0.022 |

**Genes (CDS), CHM13→hs37d5 vs hs37d5 direct — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | KRT14 | 175.4 | 244.4 | +69.0 | 23 / 0 | 0.007 |
| gain | 2 | BOD1 | 64.7 | 121.4 | +56.8 | 23 / 0 | 0.007 |
| gain | 3 | CYP4F12 | 126.9 | 164.8 | +37.9 | 22 / 0 | 0.007 |
| gain | 4 | PRB1 | 75.3 | 104.4 | +29.1 | 18 / 0 | 0.009 |
| gain | 5 | ORM1 | 106.6 | 133.9 | +27.3 | 19 / 0 | 0.008 |
| gain | 6 | ZDHHC11 | 114.8 | 141.9 | +27.1 | 22 / 0 | 0.007 |
| gain | 7 | PRSS1 | 149.3 | 173.5 | +24.2 | 18 / 0 | 0.009 |
| gain | 8 | KRTAP10-7 | 139.2 | 163.0 | +23.8 | 19 / 0 | 0.008 |
| gain | 9 | TNFRSF10C | 152.9 | 173.8 | +20.9 | 17 / 0 | 0.010 |
| gain | 10 | OR4Q3 | 86.2 | 105.2 | +19.0 | 16 / 0 | 0.012 |
| loss | 1 | TPTE | 221.1 | 142.7 | -78.3 | 0 / 24 | 1.1e-04 |
| loss | 2 | KCNJ12 | 241.8 | 163.6 | -78.2 | 0 / 23 | 0.007 |
| loss | 3 | USP17L7 | 132.2 | 73.7 | -58.5 | 0 / 21 | 0.007 |
| loss | 4 | NPY4R2 | 222.7 | 169.4 | -53.3 | 0 / 23 | 0.007 |
| loss | 5 | NPY4R | 222.9 | 169.6 | -53.3 | 0 / 23 | 0.007 |
| loss | 6 | PDE4DIP | 194.8 | 145.4 | -49.3 | 0 / 24 | 1.1e-04 |
| loss | 7 | DUSP22 | 245.6 | 197.4 | -48.2 | 0 / 22 | 0.007 |
| loss | 8 | SEC22B | 386.8 | 338.8 | -48.1 | 0 / 23 | 0.007 |
| loss | 9 | AL627309.1 | 44.4 | 0.0 | -44.4 | 0 / 22 | 0.007 |
| loss | 10 | CT45A10 | 37.3 | 0.0 | -37.3 | 0 / 19 | 0.008 |

**Strata, CHM13→hs37d5 vs hs37d5 direct — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | CMRG_falselyduplicatedgenes | 0 | +0 | +23.15% | 7 / 0 | 0.022 |
| stratum | gain | 2 | KIR | 5,110 | +246 | +5.32% | 23 / 0 | 5.6e-05 |
| stratum | gain | 3 | lowmappability | 1,763,703 | +23,979 | +1.20% | 21 / 3 | 7.4e-06 |
| stratum | gain | 4 | chrX_PAR | 110,444 | +520 | +0.77% | 17 / 7 | 9.0e-04 |
| stratum | gain | 5 | VDJ | 108,260 | +458 | +0.60% | 17 / 6 | 0.190 |
| stratum | gain | 6 | cmrg_gene_spans | 815,542 | +2,348 | +0.22% | 24 / 0 | 4.1e-05 |
| stratum | loss | 1 | missing_or_multiple_in_GRCh38 | 290,752 | -23,868 | -10.72% | 0 / 24 | 3.8e-07 |
| stratum | loss | 2 | hs37d5_decoy_alignments | 1,256,003 | -2,362 | -0.41% | 6 / 18 | 0.003 |
| stratum | loss | 3 | segdups | 5,425,319 | -142 | -0.01% | 11 / 13 | 0.761 |
| cds_x_stratum | gain | 1 | cds_x_KIR | 1,451 | +91 | +5.45% | 21 / 0 | 1.2e-04 |
| cds_x_stratum | gain | 2 | cds_x_hs37d5_decoy_alignments | 52,277 | +1,236 | +2.19% | 24 / 0 | 3.8e-07 |
| cds_x_stratum | gain | 3 | cds_x_lowmappability | 283,238 | +6,488 | +2.07% | 24 / 0 | 3.8e-07 |
| cds_x_stratum | gain | 4 | cds_x_VDJ | 6,923 | +182 | +1.92% | 19 / 0 | 2.4e-04 |
| cds_x_stratum | gain | 5 | cds_x_lowmap_or_segdup | 844,620 | +8,242 | +0.90% | 24 / 0 | 3.8e-07 |
| cds_x_stratum | gain | 6 | cds_x_segdups | 752,442 | +6,513 | +0.83% | 24 / 0 | 3.8e-07 |
| cds_x_stratum | loss | 1 | cds_x_missing_or_multiple_in_GRCh38 | 27,492 | -160 | -0.52% | 11 / 13 | 0.663 |

**Genes (CDS), CHM13→GRCh38 vs GRCh38 direct — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | TCAF2 | 3,098 | 286 | 793 | +507 | 0.1 | 2.3 | 18 / 0 | 0.010 |
| gain | CNTNAP3 | 3,892 | 1,328 | 1,821 | +493 | 16.5 | 18.7 | 17 / 0 | 0.012 |
| gain | GOLGA8B | 2,067 | 204 | 692 | +488 | 0.2 | 1.7 | 14 / 0 | 0.019 |
| gain | GOLGA8A | 2,061 | 288 | 773 | +485 | 0.8 | 4.2 | 16 / 0 | 0.014 |
| gain | LRRC37A2 | 5,100 | 923 | 1,363 | +440 | 3.3 | 5.1 | 15 / 0 | 0.016 |
| gain | POTEI | 3,231 | 589 | 993 | +404 | 8.0 | 10.7 | 18 / 0 | 0.010 |
| gain | SPATA31A5 | 4,041 | 63 | 462 | +399 | 0.0 | 0.2 | 9 / 0 | 0.066 |
| gain | NPIPA2 | 1,422 | 131 | 490 | +359 | 0.2 | 1.2 | 10 / 0 | 0.050 |
| gain | ARHGEF35 | 1,452 | 227 | 563 | +336 | 20.3 | 21.5 | 13 / 0 | 0.024 |
| gain | NBPF14 | 8,964 | 981 | 1,304 | +323 | 2.8 | 2.9 | 11 / 0 | 0.039 |
| loss | AKAP17A | 4,548 | 2,269 | 89 | -2,180 | 135.9 | 0.0 | 0 / 24 | 0.006 |
| loss | ASMTL | 3,726 | 1,863 | 324 | -1,539 | 134.8 | 0.2 | 0 / 24 | 0.006 |
| loss | CSF2RA | 3,136 | 1,549 | 260 | -1,289 | 105.8 | 0.2 | 0 / 24 | 0.006 |
| loss | MUC3A | 9,969 | 8,482 | 7,290 | -1,192 | 2.9 | 1.8 | 0 / 15 | 0.016 |
| loss | ASMT | 2,318 | 1,099 | 0 | -1,099 | 108.1 | 0.0 | 0 / 23 | 0.006 |
| loss | IL3RA | 2,268 | 1,134 | 76 | -1,058 | 123.5 | 0.1 | 0 / 24 | 0.006 |
| loss | MUC12 | 16,434 | 8,849 | 7,887 | -962 | 66.6 | 61.3 | 0 / 23 | 0.006 |
| loss | CRLF2 | 2,658 | 978 | 79 | -899 | 61.2 | 0.0 | 0 / 24 | 0.006 |
| loss | SLC25A6 | 1,788 | 894 | 0 | -894 | 123.4 | 0.0 | 0 / 22 | 0.006 |
| loss | HRNR | 8,550 | 5,218 | 4,913 | -305 | 82.2 | 82.7 | 2 / 14 | 0.038 |

**Genes (CDS), CHM13→GRCh38 vs GRCh38 direct — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | KRT14 | 175.4 | 245.0 | +69.7 | 23 / 0 | 0.007 |
| gain | 2 | KRTAP9-3 | 176.9 | 227.7 | +50.8 | 20 / 0 | 0.008 |
| gain | 3 | SPRR1B | 181.9 | 211.5 | +29.6 | 15 / 0 | 0.015 |
| gain | 4 | ORM1 | 106.6 | 133.9 | +27.3 | 19 / 0 | 0.008 |
| gain | 5 | ZDHHC11 | 114.6 | 141.3 | +26.7 | 22 / 0 | 0.007 |
| gain | 6 | PRB1 | 75.3 | 100.8 | +25.5 | 18 / 0 | 0.010 |
| gain | 7 | TNFRSF10C | 152.9 | 173.8 | +20.9 | 17 / 0 | 0.011 |
| gain | 8 | OR4Q3 | 86.2 | 105.2 | +19.0 | 16 / 0 | 0.012 |
| gain | 9 | IFITM2 | 111.4 | 130.0 | +18.6 | 16 / 0 | 0.012 |
| gain | 10 | HLA-A | 98.8 | 117.4 | +18.6 | 20 / 0 | 0.008 |
| loss | 1 | AKAP17A | 135.9 | 0.0 | -135.9 | 0 / 24 | 6.7e-05 |
| loss | 2 | ASMTL | 134.8 | 0.2 | -134.6 | 0 / 24 | 6.7e-05 |
| loss | 3 | SLC25A6 | 123.4 | 0.0 | -123.4 | 0 / 22 | 0.007 |
| loss | 4 | IL3RA | 123.5 | 0.1 | -123.4 | 0 / 24 | 6.7e-05 |
| loss | 5 | ASMT | 108.1 | 0.0 | -108.1 | 0 / 23 | 0.007 |
| loss | 6 | CSF2RA | 105.8 | 0.2 | -105.6 | 0 / 24 | 6.7e-05 |
| loss | 7 | TPTE | 221.1 | 142.7 | -78.3 | 0 / 24 | 6.7e-05 |
| loss | 8 | CRLF2 | 61.2 | 0.0 | -61.2 | 0 / 24 | 6.7e-05 |
| loss | 9 | USP17L7 | 132.2 | 73.7 | -58.5 | 0 / 21 | 0.007 |
| loss | 10 | MAP2K3 | 210.0 | 154.2 | -55.8 | 0 / 23 | 0.007 |

**Strata, CHM13→GRCh38 vs GRCh38 direct — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | false_dup_correct_copy | 1,542 | +1,443 | +111.41% | 23 / 0 | 6.4e-05 |
| stratum | gain | 2 | KIR | 13,210 | +114 | +0.80% | 20 / 3 | 5.8e-04 |
| stratum | gain | 3 | lowmappability | 1,840,648 | +4,384 | +0.24% | 15 / 9 | 0.575 |
| stratum | gain | 4 | MHC | 384,415 | +756 | +0.17% | 23 / 0 | 6.4e-05 |
| stratum | gain | 5 | cmrg_gene_spans | 802,388 | +1,228 | +0.13% | 24 / 0 | 5.9e-07 |
| stratum | gain | 6 | CMRG_smallvar_benchmark_regions | 778,462 | +721 | +0.08% | 24 / 0 | 5.9e-07 |
| stratum | loss | 1 | CMRG_KMT2C_duplication | 254 | -180 | -46.76% | 0 / 14 | 0.002 |
| stratum | loss | 2 | chrX_PAR | 114,003 | -36,328 | -35.35% | 0 / 24 | 5.9e-07 |
| stratum | loss | 3 | collapsed_dup_FP | 181,978 | -27,278 | -17.30% | 0 / 24 | 5.9e-07 |
| stratum | loss | 4 | VDJ | 115,252 | -1,173 | -1.94% | 1 / 23 | 1.6e-06 |
| stratum | loss | 5 | tandemrepeats_homopolymers | 4,535,550 | -31,390 | -0.77% | 2 / 22 | 5.9e-06 |
| stratum | loss | 6 | alldifficult | 21,577,368 | -17,360 | -0.15% | 8 / 16 | 0.005 |
| cds_x_stratum | gain | 1 | cds_x_false_dup_correct_copy | 53 | +110 | +193.33% | 22 / 0 | 8.8e-05 |
| cds_x_stratum | gain | 2 | cds_x_lowmappability | 288,148 | +5,334 | +1.55% | 24 / 0 | 5.9e-07 |
| cds_x_stratum | gain | 3 | cds_x_KIR | 4,802 | +32 | +0.75% | 17 / 1 | 5.0e-04 |
| cds_x_stratum | gain | 4 | cds_x_lowmap_or_segdup | 842,178 | +6,864 | +0.71% | 24 / 0 | 5.9e-07 |
| cds_x_stratum | gain | 5 | cds_x_segdups | 752,039 | +5,820 | +0.68% | 24 / 0 | 5.9e-07 |
| cds_x_stratum | gain | 6 | cds_x_MHC | 165,250 | +173 | +0.11% | 19 / 2 | 2.5e-04 |
| cds_x_stratum | loss | 1 | cds_x_chrX_PAR | 19,003 | -8,184 | -43.34% | 0 / 24 | 5.9e-07 |
| cds_x_stratum | loss | 2 | cds_x_collapsed_dup_FP | 6,919 | -517 | -9.22% | 0 / 24 | 5.9e-07 |
| cds_x_stratum | loss | 3 | cds_x_notdifficult | 17,035,721 | -4,386 | -0.03% | 1 / 23 | 2.4e-06 |
| cds_x_stratum | loss | 4 | cds_x_gc_lt25_or_gt65 | 3,547,838 | -276 | -0.01% | 7 / 17 | 0.237 |

### (ii) CN1-lifted vs direct GRC

**Genes (CDS), CN1→hs37d5 vs hs37d5 direct — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | TCAF1 | 2,764 | 762 | 2,764 | +2,002 | 36.4 | 279.0 | 24 / 0 | 0.002 |
| gain | TCAF2 | 3,098 | 286 | 2,232 | +1,946 | 0.1 | 173.1 | 24 / 0 | 6.2e-05 |
| gain | LRRC37A2 | 5,100 | 923 | 2,790 | +1,867 | 3.3 | 66.7 | 24 / 0 | 6.2e-05 |
| gain | NSF | 2,326 | 921 | 2,309 | +1,388 | 49.4 | 257.8 | 24 / 0 | 0.002 |
| gain | USP17L3 | 1,590 | 198 | 1,426 | +1,228 | 0.2 | 85.7 | 21 / 0 | 0.002 |
| gain | HRNR | 8,550 | 5,218 | 6,308 | +1,090 | 82.2 | 88.3 | 23 / 0 | 0.002 |
| gain | USP17L8 | 1,590 | 495 | 1,483 | +988 | 0.8 | 80.6 | 21 / 0 | 0.002 |
| gain | AGAP9 | 2,435 | 0 | 972 | +972 | 0.0 | 10.1 | 21 / 0 | 0.002 |
| gain | WASHC2A | 4,065 | 473 | 1,395 | +922 | 5.9 | 9.2 | 18 / 0 | 0.003 |
| gain | SPATA31A1 | 4,041 | 68 | 972 | +904 | 0.0 | 3.7 | 18 / 0 | 0.003 |
| loss | P2RY8 | 2,154 | 1,077 | 0 | -1,077 | 133.0 | 0.0 | 0 / 23 | 0.002 |
| loss | OR2G6 | 948 | 948 | 0 | -948 | 125.7 | 0.0 | 0 / 24 | 6.2e-05 |
| loss | ANO9 | 2,346 | 2,346 | 1,418 | -928 | 205.5 | 119.2 | 0 / 24 | 0.002 |
| loss | ASMTL | 3,726 | 1,863 | 1,143 | -720 | 134.8 | 77.0 | 0 / 24 | 0.002 |
| loss | H2BW1 | 525 | 525 | 0 | -525 | 134.8 | 0.0 | 0 / 23 | 0.002 |
| loss | H2BW2 | 462 | 462 | 0 | -462 | 174.3 | 0.0 | 0 / 22 | 0.002 |
| loss | GOLGA6B | 2,079 | 638 | 350 | -288 | 6.4 | 2.8 | 1 / 18 | 0.003 |
| loss | CTRB1 | 913 | 424 | 159 | -265 | 59.8 | 39.9 | 0 / 21 | 0.002 |
| loss | CT45A10 | 512 | 250 | 0 | -250 | 37.3 | 0.0 | 0 / 19 | 0.003 |
| loss | MUC20 | 2,322 | 1,380 | 1,190 | -190 | 73.0 | 50.5 | 0 / 21 | 0.002 |

**Genes (CDS), CN1→hs37d5 vs hs37d5 direct — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | LGALS9B | 1.2 | 250.5 | +249.3 | 24 / 0 | 4.4e-05 |
| gain | 2 | TCAF1 | 36.4 | 279.0 | +242.6 | 24 / 0 | 4.4e-05 |
| gain | 3 | NSF | 49.4 | 257.8 | +208.4 | 24 / 0 | 4.4e-05 |
| gain | 4 | GRAP | 52.7 | 242.8 | +190.1 | 23 / 0 | 0.003 |
| gain | 5 | TCAF2 | 0.1 | 173.1 | +173.0 | 24 / 0 | 4.4e-05 |
| gain | 6 | ACOT2 | 37.2 | 195.0 | +157.8 | 23 / 0 | 0.003 |
| gain | 7 | SIGLEC5 | 88.5 | 224.7 | +136.3 | 24 / 0 | 4.4e-05 |
| gain | 8 | APOBEC3A | 56.1 | 167.0 | +110.8 | 22 / 0 | 0.003 |
| gain | 9 | AC018755.2 | 73.9 | 177.5 | +103.6 | 24 / 0 | 4.4e-05 |
| gain | 10 | CTAGE15 | 0.8 | 92.3 | +91.5 | 23 / 0 | 0.003 |
| loss | 1 | H2BW2 | 174.3 | 0.0 | -174.3 | 0 / 22 | 0.003 |
| loss | 2 | H2BW1 | 134.8 | 0.0 | -134.8 | 0 / 23 | 0.003 |
| loss | 3 | P2RY8 | 133.0 | 0.0 | -133.0 | 0 / 23 | 0.003 |
| loss | 4 | OR2G6 | 125.7 | 0.0 | -125.7 | 0 / 24 | 4.4e-05 |
| loss | 5 | ANO9 | 205.5 | 119.2 | -86.3 | 0 / 24 | 4.4e-05 |
| loss | 6 | ASMTL | 134.8 | 77.0 | -57.8 | 0 / 24 | 4.4e-05 |
| loss | 7 | USP17L7 | 132.2 | 79.7 | -52.5 | 0 / 21 | 0.003 |
| loss | 8 | HLA-DRB1 | 115.6 | 63.9 | -51.6 | 0 / 21 | 0.003 |
| loss | 9 | MAGEA1 | 179.8 | 139.4 | -40.4 | 0 / 20 | 0.004 |
| loss | 10 | CT45A10 | 37.3 | 0.0 | -37.3 | 0 / 19 | 0.004 |

**Strata, CN1→hs37d5 vs hs37d5 direct — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | CMRG_falselyduplicatedgenes | 0 | +0 | +51.85% | 9 / 0 | 0.009 |
| stratum | gain | 2 | missing_or_multiple_in_GRCh38 | 290,752 | +37,196 | +14.02% | 24 / 0 | 2.5e-07 |
| stratum | gain | 3 | KIR | 5,110 | +753 | +13.31% | 23 / 0 | 4.1e-05 |
| stratum | gain | 4 | lowmappability | 1,763,703 | +191,292 | +10.10% | 24 / 0 | 2.5e-07 |
| stratum | gain | 5 | hs37d5_decoy_alignments | 1,256,003 | +61,070 | +4.95% | 24 / 0 | 2.5e-07 |
| stratum | gain | 6 | lowmap_or_segdup | 5,843,445 | +195,256 | +2.99% | 24 / 0 | 2.5e-07 |
| stratum | loss | 1 | chrX_PAR | 110,444 | -8,495 | -8.65% | 0 / 24 | 2.5e-07 |
| stratum | loss | 2 | MHC | 384,415 | -1,290 | -0.26% | 0 / 23 | 4.1e-05 |
| cds_x_stratum | gain | 1 | cds_x_KIR | 1,451 | +282 | +16.92% | 23 / 0 | 4.1e-05 |
| cds_x_stratum | gain | 2 | cds_x_lowmappability | 283,238 | +27,522 | +9.20% | 24 / 0 | 2.5e-07 |
| cds_x_stratum | gain | 3 | cds_x_missing_or_multiple_in_GRCh38 | 27,492 | +1,982 | +7.84% | 24 / 0 | 2.5e-07 |
| cds_x_stratum | gain | 4 | cds_x_hs37d5_decoy_alignments | 52,277 | +1,901 | +4.16% | 24 / 0 | 2.5e-07 |
| cds_x_stratum | gain | 5 | cds_x_segdups | 752,442 | +24,756 | +3.14% | 24 / 0 | 2.5e-07 |
| cds_x_stratum | gain | 6 | cds_x_lowmap_or_segdup | 844,620 | +27,238 | +3.09% | 24 / 0 | 2.5e-07 |
| cds_x_stratum | loss | 1 | cds_x_chrX_PAR | 18,944 | -1,866 | -9.39% | 0 / 24 | 3.1e-05 |
| cds_x_stratum | loss | 2 | cds_x_MHC | 165,294 | -178 | -0.12% | 2 / 20 | 9.5e-05 |

**Genes (CDS), CN1→GRCh38 vs GRCh38 direct — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | TCAF1 | 2,764 | 762 | 2,764 | +2,002 | 36.4 | 279.0 | 24 / 0 | 0.002 |
| gain | LRRC37A2 | 5,100 | 923 | 2,871 | +1,948 | 3.3 | 75.8 | 24 / 0 | 0.002 |
| gain | TCAF2 | 3,098 | 286 | 2,232 | +1,946 | 0.1 | 173.2 | 24 / 0 | 6.1e-05 |
| gain | NSF | 2,326 | 921 | 2,309 | +1,388 | 49.4 | 257.8 | 24 / 0 | 0.002 |
| gain | USP17L3 | 1,590 | 198 | 1,426 | +1,228 | 0.2 | 85.7 | 21 / 0 | 0.002 |
| gain | HRNR | 8,550 | 5,218 | 6,308 | +1,090 | 82.2 | 88.3 | 23 / 0 | 0.002 |
| gain | USP17L8 | 1,590 | 495 | 1,483 | +988 | 0.8 | 80.6 | 21 / 0 | 0.002 |
| gain | USP17L13 | 1,590 | 79 | 982 | +903 | 0.1 | 16.7 | 22 / 0 | 0.002 |
| gain | CTAGE15 | 2,331 | 175 | 916 | +741 | 0.8 | 92.3 | 23 / 0 | 0.002 |
| gain | AC135068.3 | 948 | 125 | 786 | +661 | 0.1 | 60.9 | 21 / 0 | 0.002 |
| loss | MUC3A | 9,969 | 8,482 | 7,432 | -1,050 | 2.9 | 1.8 | 0 / 16 | 0.006 |
| loss | OR2G6 | 948 | 948 | 0 | -948 | 125.7 | 0.0 | 0 / 24 | 6.1e-05 |
| loss | ANO9 | 2,346 | 2,346 | 1,418 | -928 | 205.5 | 119.2 | 0 / 24 | 0.002 |
| loss | MUC4 | 16,254 | 14,621 | 13,734 | -887 | 185.0 | 112.2 | 0 / 23 | 0.002 |
| loss | H2BW1 | 525 | 525 | 0 | -525 | 134.2 | 0.0 | 0 / 23 | 0.002 |
| loss | H2BW2 | 462 | 462 | 0 | -462 | 174.3 | 0.0 | 0 / 22 | 0.002 |
| loss | GOLGA6B | 2,079 | 638 | 350 | -288 | 6.4 | 2.8 | 1 / 18 | 0.004 |
| loss | CTRB1 | 913 | 424 | 159 | -265 | 59.8 | 39.9 | 0 / 21 | 0.002 |
| loss | NBPF19 | 11,533 | 568 | 327 | -241 | 2.6 | 0.7 | 0 / 19 | 0.003 |
| loss | AC242842.3 | 11,529 | 568 | 327 | -241 | 2.6 | 0.7 | 0 / 19 | 0.003 |

**Genes (CDS), CN1→GRCh38 vs GRCh38 direct — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | LGALS9B | 1.2 | 250.5 | +249.3 | 24 / 0 | 4.7e-05 |
| gain | 2 | TCAF1 | 36.4 | 279.0 | +242.6 | 24 / 0 | 4.7e-05 |
| gain | 3 | NSF | 49.4 | 257.8 | +208.4 | 24 / 0 | 4.7e-05 |
| gain | 4 | GRAP | 52.7 | 242.8 | +190.1 | 23 / 0 | 0.004 |
| gain | 5 | TCAF2 | 0.1 | 173.2 | +173.1 | 24 / 0 | 4.7e-05 |
| gain | 6 | ACOT2 | 37.2 | 207.1 | +169.9 | 23 / 0 | 0.004 |
| gain | 7 | SIGLEC5 | 88.5 | 224.7 | +136.3 | 24 / 0 | 4.7e-05 |
| gain | 8 | APOBEC3A | 56.1 | 169.0 | +112.8 | 22 / 0 | 0.004 |
| gain | 9 | AC135068.1 | 3.3 | 109.4 | +106.1 | 23 / 0 | 0.004 |
| gain | 10 | AC018755.2 | 73.9 | 177.5 | +103.6 | 24 / 0 | 4.7e-05 |
| loss | 1 | H2BW2 | 174.3 | 0.0 | -174.3 | 0 / 22 | 0.004 |
| loss | 2 | H2BW1 | 134.2 | 0.0 | -134.2 | 0 / 23 | 0.004 |
| loss | 3 | OR2G6 | 125.7 | 0.0 | -125.7 | 0 / 24 | 4.7e-05 |
| loss | 4 | ANO9 | 205.5 | 119.2 | -86.3 | 0 / 24 | 4.7e-05 |
| loss | 5 | MUC4 | 185.0 | 112.2 | -72.9 | 0 / 23 | 0.004 |
| loss | 6 | CCL3L3 | 140.4 | 72.8 | -67.6 | 0 / 22 | 0.004 |
| loss | 7 | USP17L7 | 132.2 | 79.7 | -52.5 | 0 / 21 | 0.004 |
| loss | 8 | MAP2K3 | 210.0 | 157.7 | -52.4 | 0 / 23 | 0.004 |
| loss | 9 | HLA-DRB1 | 115.6 | 63.7 | -51.9 | 0 / 21 | 0.004 |
| loss | 10 | MUC6 | 222.1 | 172.9 | -49.2 | 0 / 24 | 4.7e-05 |

**Strata, CN1→GRCh38 vs GRCh38 direct — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | false_dup_correct_copy | 1,542 | +1,429 | +124.03% | 23 / 0 | 5.9e-05 |
| stratum | gain | 2 | lowmappability | 1,840,648 | +153,211 | +8.09% | 24 / 0 | 4.0e-07 |
| stratum | gain | 3 | segdups | 5,481,571 | +140,950 | +2.42% | 24 / 0 | 4.0e-07 |
| stratum | gain | 4 | lowmap_or_segdup | 5,908,450 | +148,599 | +2.40% | 24 / 0 | 4.0e-07 |
| stratum | gain | 5 | KIR | 13,210 | +284 | +1.46% | 22 / 1 | 8.2e-05 |
| stratum | gain | 6 | collapsed_dup_FP | 181,978 | +1,194 | +1.36% | 14 / 10 | 1.000 |
| stratum | loss | 1 | CMRG_KMT2C_duplication | 254 | -174 | -46.49% | 0 / 14 | 0.001 |
| stratum | loss | 2 | tandemrepeats_homopolymers | 4,535,550 | -4,527 | -0.08% | 10 / 14 | 0.040 |
| stratum | loss | 3 | MHC | 384,415 | -416 | -0.07% | 6 / 17 | 0.004 |
| cds_x_stratum | gain | 1 | cds_x_false_dup_correct_copy | 53 | +174 | +219.57% | 21 / 0 | 1.1e-04 |
| cds_x_stratum | gain | 2 | cds_x_lowmappability | 288,148 | +24,398 | +7.93% | 24 / 0 | 4.0e-07 |
| cds_x_stratum | gain | 3 | cds_x_VDJ | 7,824 | +222 | +2.90% | 21 / 0 | 1.1e-04 |
| cds_x_stratum | gain | 4 | cds_x_segdups | 752,039 | +21,193 | +2.80% | 24 / 0 | 4.0e-07 |
| cds_x_stratum | gain | 5 | cds_x_lowmap_or_segdup | 842,178 | +23,478 | +2.69% | 24 / 0 | 4.0e-07 |
| cds_x_stratum | gain | 6 | cds_x_KIR | 4,802 | +64 | +1.46% | 17 / 5 | 9.5e-04 |
| cds_x_stratum | loss | 1 | cds_x_tandemrepeats_homopolymers | 713,570 | -874 | -0.12% | 6 / 18 | 0.001 |
| cds_x_stratum | loss | 2 | cds_x_MHC | 165,250 | -94 | -0.08% | 4 / 19 | 0.003 |

### (iii) CN1 vs CHM13

**Genes (CDS), CN1→hs37d5 vs CHM13→hs37d5 — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | TCAF1 | 2,764 | 762 | 2,764 | +2,002 | 36.4 | 279.0 | 24 / 0 | 0.002 |
| gain | LRRC37A2 | 5,100 | 1,207 | 2,790 | +1,583 | 3.5 | 66.7 | 24 / 0 | 3.8e-05 |
| gain | TCAF2 | 3,098 | 793 | 2,232 | +1,439 | 2.3 | 173.1 | 24 / 0 | 3.8e-05 |
| gain | HRNR | 8,550 | 4,913 | 6,308 | +1,395 | 82.7 | 88.3 | 23 / 0 | 0.002 |
| gain | NSF | 2,326 | 921 | 2,309 | +1,388 | 49.4 | 257.8 | 24 / 0 | 0.002 |
| gain | USP17L3 | 1,590 | 126 | 1,426 | +1,300 | 0.2 | 85.7 | 21 / 0 | 0.002 |
| gain | USP17L8 | 1,590 | 495 | 1,483 | +988 | 0.6 | 80.6 | 21 / 0 | 0.002 |
| gain | AGAP9 | 2,435 | 0 | 972 | +972 | 0.0 | 10.1 | 21 / 0 | 0.002 |
| gain | USP17L13 | 1,590 | 79 | 982 | +903 | 0.1 | 16.7 | 22 / 0 | 0.002 |
| gain | NBPF14 | 2,795 | 352 | 1,213 | +861 | 0.6 | 28.2 | 22 / 0 | 0.002 |
| loss | P2RY8 | 2,154 | 1,077 | 0 | -1,077 | 133.0 | 0.0 | 0 / 23 | 0.002 |
| loss | OR2G6 | 948 | 948 | 0 | -948 | 125.7 | 0.0 | 0 / 24 | 3.8e-05 |
| loss | ANO9 | 2,346 | 2,346 | 1,418 | -928 | 205.5 | 119.2 | 0 / 24 | 0.002 |
| loss | ASMTL | 3,726 | 1,863 | 1,143 | -720 | 134.9 | 77.0 | 0 / 24 | 0.002 |
| loss | MUC4 | 16,254 | 12,422 | 11,730 | -692 | 83.9 | 71.9 | 1 / 22 | 0.002 |
| loss | AGAP10 | 2,545 | 678 | 35 | -643 | 7.9 | 0.3 | 0 / 19 | 0.003 |
| loss | RP13-996F3.4 | 1,650 | 765 | 231 | -534 | 2.5 | 0.4 | 0 / 15 | 0.007 |
| loss | H2BW1 | 525 | 525 | 0 | -525 | 134.8 | 0.0 | 0 / 23 | 0.002 |
| loss | H2BW2 | 462 | 462 | 0 | -462 | 174.3 | 0.0 | 0 / 22 | 0.002 |
| loss | SPATA31A4 | 4,070 | 488 | 98 | -390 | 0.2 | 0.0 | 0 / 9 | 0.044 |

**Genes (CDS), CN1→hs37d5 vs CHM13→hs37d5 — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | LGALS9B | 1.2 | 250.5 | +249.3 | 24 / 0 | 3.0e-05 |
| gain | 2 | TCAF1 | 36.4 | 279.0 | +242.6 | 24 / 0 | 3.0e-05 |
| gain | 3 | NSF | 49.4 | 257.8 | +208.4 | 24 / 0 | 3.0e-05 |
| gain | 4 | GRAP | 52.7 | 242.8 | +190.1 | 23 / 0 | 0.003 |
| gain | 5 | TCAF2 | 2.3 | 173.1 | +170.8 | 24 / 0 | 3.0e-05 |
| gain | 6 | KCNJ12 | 163.6 | 323.6 | +160.1 | 24 / 0 | 3.0e-05 |
| gain | 7 | ACOT2 | 37.2 | 195.0 | +157.8 | 23 / 0 | 0.003 |
| gain | 8 | SIGLEC5 | 89.7 | 224.7 | +135.1 | 24 / 0 | 3.0e-05 |
| gain | 9 | APOBEC3A | 56.2 | 167.0 | +110.8 | 22 / 0 | 0.003 |
| gain | 10 | AC018755.2 | 75.0 | 177.5 | +102.5 | 24 / 0 | 3.0e-05 |
| loss | 1 | H2BW2 | 174.3 | 0.0 | -174.3 | 0 / 22 | 0.003 |
| loss | 2 | H2BW1 | 134.8 | 0.0 | -134.8 | 0 / 23 | 0.003 |
| loss | 3 | P2RY8 | 133.0 | 0.0 | -133.0 | 0 / 23 | 0.003 |
| loss | 4 | OR2G6 | 125.7 | 0.0 | -125.7 | 0 / 24 | 3.0e-05 |
| loss | 5 | ANO9 | 205.5 | 119.2 | -86.3 | 0 / 24 | 3.0e-05 |
| loss | 6 | KRT14 | 244.4 | 181.6 | -62.7 | 0 / 23 | 0.003 |
| loss | 7 | ASMTL | 134.9 | 77.0 | -57.9 | 0 / 24 | 3.0e-05 |
| loss | 8 | HLA-DRB1 | 115.4 | 63.9 | -51.5 | 0 / 21 | 0.003 |
| loss | 9 | ZDHHC11 | 141.9 | 95.7 | -46.2 | 0 / 22 | 0.003 |
| loss | 10 | MAGEA1 | 179.8 | 139.4 | -40.4 | 0 / 20 | 0.003 |

**Strata, CN1→hs37d5 vs CHM13→hs37d5 — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | CMRG_falselyduplicatedgenes | 0 | +0 | +30.56% | 7 / 0 | 0.021 |
| stratum | gain | 2 | missing_or_multiple_in_GRCh38 | 250,051 | +71,258 | +26.30% | 24 / 0 | 3.4e-07 |
| stratum | gain | 3 | lowmappability | 1,783,232 | +170,576 | +8.69% | 24 / 0 | 3.4e-07 |
| stratum | gain | 4 | KIR | 5,444 | +436 | +7.25% | 23 / 0 | 4.7e-05 |
| stratum | gain | 5 | hs37d5_decoy_alignments | 1,241,610 | +70,406 | +5.33% | 24 / 0 | 3.4e-07 |
| stratum | gain | 6 | segdups | 5,436,498 | +168,380 | +2.92% | 24 / 0 | 3.4e-07 |
| stratum | loss | 1 | chrX_PAR | 111,646 | -9,819 | -9.39% | 0 / 24 | 3.4e-07 |
| stratum | loss | 2 | MHC | 384,606 | -1,418 | -0.29% | 0 / 23 | 4.7e-05 |
| cds_x_stratum | gain | 1 | cds_x_KIR | 1,650 | +146 | +9.94% | 22 / 1 | 5.9e-05 |
| cds_x_stratum | gain | 2 | cds_x_missing_or_multiple_in_GRCh38 | 27,223 | +2,520 | +8.60% | 24 / 0 | 3.4e-07 |
| cds_x_stratum | gain | 3 | cds_x_lowmappability | 289,115 | +20,396 | +6.94% | 24 / 0 | 3.4e-07 |
| cds_x_stratum | gain | 4 | cds_x_segdups | 758,286 | +17,086 | +2.36% | 24 / 0 | 3.4e-07 |
| cds_x_stratum | gain | 5 | cds_x_lowmap_or_segdup | 852,145 | +18,198 | +2.23% | 24 / 0 | 3.4e-07 |
| cds_x_stratum | gain | 6 | cds_x_hs37d5_decoy_alignments | 53,457 | +913 | +1.93% | 24 / 0 | 3.4e-07 |
| cds_x_stratum | loss | 1 | cds_x_chrX_PAR | 18,960 | -1,874 | -9.39% | 0 / 24 | 3.7e-05 |
| cds_x_stratum | loss | 2 | cds_x_MHC | 165,412 | -352 | -0.22% | 0 / 22 | 6.3e-05 |
| cds_x_stratum | loss | 3 | cds_x_gc_lt25_or_gt65 | 3,543,834 | -168 | -0.01% | 9 / 15 | 0.316 |
| cds_x_stratum | loss | 4 | cds_x_notdifficult | 17,080,456 | -356 | -0.00% | 5 / 19 | 8.2e-04 |

**Genes (CDS), CN1→GRCh38 vs CHM13→GRCh38 — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | AKAP17A | 4,548 | 89 | 2,269 | +2,180 | 0.0 | 135.9 | 24 / 0 | 0.002 |
| gain | TCAF1 | 2,764 | 762 | 2,764 | +2,002 | 36.4 | 279.0 | 24 / 0 | 0.002 |
| gain | ASMTL | 3,726 | 324 | 1,863 | +1,539 | 0.2 | 134.8 | 24 / 0 | 0.002 |
| gain | LRRC37A2 | 5,100 | 1,363 | 2,871 | +1,508 | 5.1 | 75.8 | 24 / 0 | 0.002 |
| gain | TCAF2 | 3,098 | 793 | 2,232 | +1,439 | 2.3 | 173.2 | 24 / 0 | 3.8e-05 |
| gain | HRNR | 8,550 | 4,913 | 6,308 | +1,395 | 82.7 | 88.3 | 23 / 0 | 0.002 |
| gain | NSF | 2,326 | 921 | 2,309 | +1,388 | 49.4 | 257.8 | 24 / 0 | 0.002 |
| gain | USP17L3 | 1,590 | 126 | 1,426 | +1,300 | 0.2 | 85.7 | 21 / 0 | 0.002 |
| gain | CSF2RA | 3,136 | 260 | 1,549 | +1,289 | 0.2 | 105.8 | 24 / 0 | 0.002 |
| gain | ASMT | 2,318 | 0 | 1,099 | +1,099 | 0.0 | 108.1 | 23 / 0 | 0.002 |
| loss | MUC4 | 16,254 | 14,756 | 13,734 | -1,022 | 186.4 | 112.2 | 0 / 23 | 0.002 |
| loss | OR2G6 | 948 | 948 | 0 | -948 | 125.7 | 0.0 | 0 / 24 | 3.8e-05 |
| loss | ANO9 | 2,346 | 2,346 | 1,418 | -928 | 205.5 | 119.2 | 0 / 24 | 0.002 |
| loss | H2BW1 | 525 | 525 | 0 | -525 | 134.2 | 0.0 | 0 / 23 | 0.002 |
| loss | H2BW2 | 462 | 462 | 0 | -462 | 174.3 | 0.0 | 0 / 22 | 0.002 |
| loss | SPATA31A5 | 4,041 | 462 | 63 | -399 | 0.2 | 0.0 | 0 / 9 | 0.046 |
| loss | AC242842.3 | 11,529 | 652 | 327 | -325 | 2.6 | 0.7 | 0 / 20 | 0.003 |
| loss | NBPF19 | 11,533 | 652 | 327 | -325 | 2.6 | 0.7 | 0 / 20 | 0.003 |
| loss | CEL | 2,268 | 1,984 | 1,689 | -295 | 103.4 | 80.1 | 0 / 21 | 0.002 |
| loss | MUC20 | 2,322 | 1,484 | 1,190 | -294 | 77.5 | 50.5 | 0 / 22 | 0.002 |

**Genes (CDS), CN1→GRCh38 vs CHM13→GRCh38 — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | LGALS9B | 1.2 | 250.5 | +249.3 | 24 / 0 | 2.7e-05 |
| gain | 2 | TCAF1 | 36.4 | 279.0 | +242.6 | 24 / 0 | 2.7e-05 |
| gain | 3 | NSF | 49.4 | 257.8 | +208.4 | 24 / 0 | 2.7e-05 |
| gain | 4 | GRAP | 52.7 | 242.8 | +190.1 | 23 / 0 | 0.003 |
| gain | 5 | TCAF2 | 2.3 | 173.2 | +170.9 | 24 / 0 | 2.7e-05 |
| gain | 6 | ACOT2 | 37.2 | 207.1 | +169.9 | 23 / 0 | 0.003 |
| gain | 7 | AKAP17A | 0.0 | 135.9 | +135.9 | 24 / 0 | 2.7e-05 |
| gain | 8 | SIGLEC5 | 89.7 | 224.7 | +135.1 | 24 / 0 | 2.7e-05 |
| gain | 9 | ASMTL | 0.2 | 134.8 | +134.6 | 24 / 0 | 2.7e-05 |
| gain | 10 | SLC25A6 | 0.0 | 123.5 | +123.5 | 22 / 0 | 0.003 |
| loss | 1 | H2BW2 | 174.3 | 0.0 | -174.3 | 0 / 22 | 0.003 |
| loss | 2 | H2BW1 | 134.2 | 0.0 | -134.2 | 0 / 23 | 0.003 |
| loss | 3 | OR2G6 | 125.7 | 0.0 | -125.7 | 0 / 24 | 2.7e-05 |
| loss | 4 | ANO9 | 205.5 | 119.2 | -86.3 | 0 / 24 | 2.7e-05 |
| loss | 5 | MUC4 | 186.4 | 112.2 | -74.2 | 0 / 23 | 0.003 |
| loss | 6 | KRT14 | 245.0 | 182.3 | -62.7 | 0 / 23 | 0.003 |
| loss | 7 | KRTAP9-3 | 227.7 | 181.4 | -46.3 | 0 / 20 | 0.004 |
| loss | 8 | ZDHHC11 | 141.3 | 95.5 | -45.8 | 0 / 22 | 0.003 |
| loss | 9 | HLA-A | 117.4 | 73.1 | -44.3 | 2 / 19 | 0.004 |
| loss | 10 | PRAMEF18 | 108.9 | 67.9 | -41.0 | 0 / 23 | 0.003 |

**Strata, CN1→GRCh38 vs CHM13→GRCh38 — ranked by relative change in bp ≥1× (24 primary libraries)**

| type | direction | rank | stratum | median bp ≥1× (reference arm) | median Δ bp | median relative Δ | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|
| stratum | gain | 1 | chrX_PAR | 75,843 | +37,300 | +55.95% | 24 / 0 | 3.2e-07 |
| stratum | gain | 2 | collapsed_dup_FP | 154,832 | +32,880 | +21.77% | 24 / 0 | 3.2e-07 |
| stratum | gain | 3 | lowmappability | 1,845,090 | +163,218 | +7.83% | 24 / 0 | 3.2e-07 |
| stratum | gain | 4 | segdups | 5,480,210 | +165,040 | +2.51% | 24 / 0 | 3.2e-07 |
| stratum | gain | 5 | lowmap_or_segdup | 5,906,057 | +174,128 | +2.46% | 24 / 0 | 3.2e-07 |
| stratum | gain | 6 | VDJ | 113,102 | +1,204 | +2.04% | 21 / 3 | 5.9e-04 |
| stratum | loss | 1 | MHC | 384,966 | -1,378 | -0.24% | 0 / 23 | 4.9e-05 |
| cds_x_stratum | gain | 1 | cds_x_chrX_PAR | 10,668 | +8,218 | +76.67% | 24 / 0 | 3.2e-07 |
| cds_x_stratum | gain | 2 | cds_x_false_dup_correct_copy | 149 | +58 | +22.30% | 15 / 3 | 0.002 |
| cds_x_stratum | gain | 3 | cds_x_collapsed_dup_FP | 6,432 | +732 | +11.05% | 24 / 0 | 3.5e-05 |
| cds_x_stratum | gain | 4 | cds_x_lowmappability | 292,418 | +19,242 | +6.28% | 24 / 0 | 3.2e-07 |
| cds_x_stratum | gain | 5 | cds_x_VDJ | 7,824 | +219 | +2.54% | 21 / 0 | 9.6e-05 |
| cds_x_stratum | gain | 6 | cds_x_segdups | 757,240 | +15,478 | +2.12% | 24 / 0 | 3.2e-07 |
| cds_x_stratum | loss | 1 | cds_x_tandemrepeats_homopolymers | 713,851 | -1,468 | -0.27% | 3 / 21 | 1.6e-04 |
| cds_x_stratum | loss | 2 | cds_x_MHC | 165,498 | -249 | -0.18% | 1 / 22 | 6.6e-05 |

**Genes (CDS), CN1 direct vs CHM13 direct — ranked by pooled-24 Δ bp ≥1×**

| direction | gene | CDS bp | pooled-24 bp ≥1× (reference arm) | pooled-24 bp ≥1× (test arm) | Δ bp ≥1× | pooled mean depth, reference (×) | pooled mean depth, test (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|---|---|
| gain | USP17L2 | 1,593 | 278 | 1,507 | +1,229 | 3.3 | 89.2 | 21 / 0 | 1.2e-04 |
| gain | CTAGE6 | 2,334 | 24 | 895 | +871 | 0.0 | 92.0 | 23 / 0 | 6.9e-05 |
| gain | ACOT2 | 1,452 | 912 | 1,452 | +540 | 37.1 | 208.1 | 23 / 0 | 6.9e-05 |
| gain | CR1 | 6,126 | 4,660 | 5,087 | +427 | 74.2 | 76.0 | 22 / 2 | 3.8e-05 |
| gain | SIGLEC5 | 1,656 | 1,315 | 1,656 | +341 | 87.8 | 224.7 | 24 / 0 | 8.9e-07 |
| gain | MUC5B | 17,312 | 14,621 | 14,962 | +341 | 118.2 | 117.1 | 12 / 12 | 0.654 |
| gain | GOLGA8K | 1,896 | 266 | 581 | +315 | 6.3 | 6.9 | 19 / 3 | 0.005 |
| gain | PCSK7 | 2,359 | 1,773 | 2,048 | +275 | 133.9 | 144.3 | 23 / 1 | 2.9e-06 |
| gain | AGAP5 | 2,070 | 750 | 1,017 | +267 | 15.3 | 15.7 | 22 / 0 | 8.8e-05 |
| gain | SAGE1 | 2,715 | 2,453 | 2,715 | +262 | 88.4 | 114.8 | 21 / 0 | 1.2e-04 |
| loss | ARHGEF5 | 4,794 | 3,883 | 509 | -3,374 | 361.8 | 9.0 | 0 / 24 | 8.9e-07 |
| loss | CROCC | 6,059 | 6,054 | 3,998 | -2,056 | 176.1 | 77.1 | 0 / 24 | 8.9e-07 |
| loss | OR2A1 | 933 | 933 | 0 | -933 | 370.2 | 0.0 | 0 / 24 | 5.8e-05 |
| loss | OR2A4 | 933 | 933 | 161 | -772 | 497.7 | 8.5 | 0 / 24 | 5.9e-05 |
| loss | OR2T29 | 948 | 622 | 0 | -622 | 62.1 | 0.0 | 0 / 23 | 6.9e-05 |
| loss | UPK3BL1 | 792 | 680 | 77 | -603 | 178.5 | 20.8 | 0 / 23 | 6.9e-05 |
| loss | UPK3BL2 | 792 | 680 | 77 | -603 | 178.5 | 11.1 | 0 / 23 | 6.9e-05 |
| loss | FOXD4L1 | 1,227 | 1,081 | 495 | -586 | 21.1 | 2.4 | 0 / 19 | 2.4e-04 |
| loss | OR2T5 | 948 | 576 | 0 | -576 | 23.3 | 0.0 | 0 / 17 | 5.1e-04 |
| loss | FOXD4 | 1,320 | 1,192 | 639 | -553 | 88.6 | 16.2 | 0 / 22 | 8.8e-05 |

**Genes (CDS), CN1 direct vs CHM13 direct — ranked by pooled-24 Δ mean depth**

| direction | rank | gene | pooled mean depth, reference (×) | test (×) | Δ (×) | libraries gain / loss | BH q |
|---|---|---|---|---|---|---|---|
| gain | 1 | ACOT2 | 37.1 | 208.1 | +171.0 | 23 / 0 | 5.7e-05 |
| gain | 2 | SIGLEC5 | 87.8 | 224.7 | +136.9 | 24 / 0 | 5.4e-07 |
| gain | 3 | KRTAP4-6 | 174.8 | 270.2 | +95.5 | 22 / 0 | 7.5e-05 |
| gain | 4 | CTAGE6 | 0.0 | 92.0 | +92.0 | 23 / 0 | 5.7e-05 |
| gain | 5 | USP17L2 | 3.3 | 89.2 | +85.9 | 21 / 0 | 1.1e-04 |
| gain | 6 | UGT2B15 | 57.0 | 127.2 | +70.2 | 23 / 0 | 5.7e-05 |
| gain | 7 | KRTAP4-7 | 106.6 | 173.0 | +66.3 | 18 / 4 | 6.6e-04 |
| gain | 8 | SPANXD | 31.9 | 85.9 | +54.0 | 18 / 0 | 3.2e-04 |
| gain | 9 | CGB7 | 7.8 | 60.9 | +53.1 | 20 / 0 | 1.5e-04 |
| gain | 10 | LCE1D | 98.1 | 143.6 | +45.5 | 18 / 0 | 3.2e-04 |
| loss | 1 | OR2A4 | 497.7 | 8.5 | -489.1 | 0 / 24 | 5.4e-07 |
| loss | 2 | OR2A1 | 370.2 | 0.0 | -370.2 | 0 / 24 | 5.4e-07 |
| loss | 3 | ARHGEF5 | 361.8 | 9.0 | -352.7 | 0 / 24 | 5.4e-07 |
| loss | 4 | ORM2 | 411.1 | 81.3 | -329.9 | 0 / 23 | 5.7e-05 |
| loss | 5 | OR51A4 | 276.3 | 19.7 | -256.6 | 0 / 24 | 5.4e-07 |
| loss | 6 | UPK3BL2 | 178.5 | 11.1 | -167.4 | 0 / 23 | 5.7e-05 |
| loss | 7 | UPK3BL1 | 178.5 | 20.8 | -157.7 | 0 / 23 | 5.7e-05 |
| loss | 8 | CROCC | 176.1 | 77.1 | -99.0 | 0 / 24 | 5.4e-07 |
| loss | 9 | KRTAP9-2 | 145.4 | 56.1 | -89.4 | 4 / 19 | 1.7e-04 |
| loss | 10 | EIF5A | 136.5 | 53.7 | -82.9 | 0 / 24 | 5.4e-07 |

---

# Follow-up (2 December 2026)

Two items of the earlier "not done" list were carried out on all 26 libraries × 8 BAMs, at full depth: (F) the headline comparisons under two alternative duplicate rules, and (G) the cause of the lift-over losses in chrX PAR and on chrY, with two fixes tested without re-mapping. Methods: sections 12–13 of `cov_METHODS.md`.

## F. Robustness of the headline comparisons to the duplicate-removal rule

Three rules were applied to the same filtered reads (mapped, primary, MAPQ ≥ 25):

* **markdup** — `samtools markdup -r` (same unclipped 5′ coordinate and strand; the rule of the main analysis);
* **nodedup** — no duplicate removal;
* **fragdedup** — fragment-level rule: a read whose fragment end is known (its length differs from the sequencing read length of the library, or it is a collapsed pair) is a duplicate only if unclipped start, unclipped end and strand are all identical; a full-length read (end not observed) is a duplicate if unclipped 5′ coordinate and strand are identical; the two classes are never merged.

Read-length threshold per library: 100 bp for 22 Lindo exomes (single-end 100 cycles; 4.0–24.6% of the filtered reads are full-length), 94 bp for Lindo507 (its longest read; 29.9% of reads), 101 and 151 bp for Enoque65 (two cycle numbers; 0.12% of reads), none for Brazil2/Brazil12 (every read is a collapsed pair, so start + end + strand applies to all). Per library × arm: `cov_dedup_readlen.tsv`.

Check of the implementation: the number of distinct (5′ coordinate, strand) keys equals the number of reads `samtools markdup -r` kept in 208 of 208 BAMs, and the filtered read count equals the markdup input in 208 of 208.

**Reads kept per rule (direct hs37d5 arm)**

| library | MAPQ≥25 primary reads (nodedup) | kept by markdup | % | kept by fragdedup | % | full-length read length(s), bp | % reads full-length | max depth nodedup (×) | max depth fragdedup (×) |
|---|---|---|---|---|---|---|---|---|---|
| Lindo125 | 1,102,314 | 551,748 | 50.1 | 651,797 | 59.1 | 100 | 10.73 | 3,321 | 524 |
| Lindo158 | 76,845,457 | 3,496,073 | 4.5 | 8,795,519 | 11.4 | 100 | 5.02 | 24,844 | 1,834 |
| Lindo163 | 862,080 | 63,798 | 7.4 | 89,918 | 10.4 | 100 | 6.87 | 28,223 | 541 |
| Lindo167 | 1,116,069 | 521,468 | 46.7 | 617,717 | 55.3 | 100 | 18.22 | 6,030 | 615 |
| Lindo168 | 137,062,859 | 13,451,142 | 9.8 | 20,336,334 | 14.8 | 100 | 8.05 | 47,072 | 3,295 |
| Lindo181 | 100,623,355 | 11,380,676 | 11.3 | 23,578,811 | 23.4 | 100 | 22.00 | 63,697 | 4,976 |
| Lindo300 | 25,413,611 | 5,353,859 | 21.1 | 6,355,310 | 25.0 | 100 | 11.90 | 5,382 | 863 |
| Lindo302 | 15,527,919 | 10,337,799 | 66.6 | 13,011,663 | 83.8 | 100 | 8.69 | 8,951 | 3,472 |
| Lindo311 | 7,952,950 | 2,137,745 | 26.9 | 3,011,751 | 37.9 | 100 | 23.80 | 2,790 | 827 |
| Lindo318 | 12,030,350 | 580,204 | 4.8 | 994,917 | 8.3 | 100 | 3.97 | 32,344 | 522 |
| Lindo322 | 6,910,133 | 1,366,766 | 19.8 | 1,737,323 | 25.1 | 100 | 5.70 | 3,869 | 959 |
| Lindo357 | 28,978,901 | 7,409,374 | 25.6 | 9,802,439 | 33.8 | 100 | 6.68 | 11,388 | 2,753 |
| Lindo365 | 35,787,810 | 10,511,800 | 29.4 | 14,187,881 | 39.6 | 100 | 14.60 | 33,552 | 4,932 |
| Lindo386 | 1,004,293 | 294,956 | 29.4 | 343,279 | 34.2 | 100 | 20.46 | 3,978 | 259 |
| Lindo406 | 9,039,931 | 1,177,047 | 13.0 | 2,485,682 | 27.5 | 100 | 24.60 | 3,604 | 890 |
| Lindo412 | 7,155,762 | 571,223 | 8.0 | 825,066 | 11.5 | 100 | 8.50 | 6,550 | 307 |
| Lindo413 | 51,642,236 | 5,099,084 | 9.9 | 10,251,645 | 19.9 | 100 | 18.07 | 12,638 | 1,989 |
| Lindo443 | 83,015,854 | 23,338,566 | 28.1 | 37,156,562 | 44.8 | 100 | 10.48 | 31,501 | 5,151 |
| Lindo468 | 120,778,734 | 18,521,677 | 15.3 | 31,143,323 | 25.8 | 100 | 17.20 | 65,627 | 4,710 |
| Lindo470 | 145,689,093 | 18,446,592 | 12.7 | 30,825,839 | 21.2 | 100 | 24.61 | 79,809 | 4,876 |
| Lindo507 | 12,091,834 | 1,603,007 | 13.3 | 2,559,726 | 21.2 | 94 | 29.91 | 8,570 | 1,286 |
| Lindo525 | 129,920,215 | 3,064,497 | 2.4 | 7,633,998 | 5.9 | 100 | 7.09 | 54,349 | 1,664 |
| Lindo532 | 106,919,257 | 5,714,520 | 5.3 | 9,709,349 | 9.1 | 100 | 10.54 | 67,313 | 2,345 |
| Enoque65 | 4,735,996 | 4,022,318 | 84.9 | 4,059,495 | 85.7 | 101,151 | 0.12 | 612 | 300 |
| Brazil2 | 11,419,145 | 11,379,347 | 99.7 | 11,418,541 | 100.0 | none (all reads are collapsed pairs) | 0.00 | 337 | 326 |
| Brazil12 | 1,359,486 | 1,331,131 | 97.9 | 1,356,681 | 99.8 | none (all reads are collapsed pairs) | 0.00 | 203 | 179 |

### Verdicts

Each headline (comparison × region × metric; 196 for the 24 primary libraries) was classified by comparing the three rules: sign of the median relative difference, significance (Wilcoxon p < 0.05) and size (within 2-fold, or within 0.05 percentage points).

| library group | NOT robust: sign changes with the duplicate rule | robust: same sign, same significance, size within 2-fold or 0.05 percentage points | sign and significance robust; size depends on the duplicate rule | sign robust; significance depends on the duplicate rule | single library: same sign under all rules | single library: same sign under all rules; size depends on the rule | single library: sign changes with the duplicate rule | single library: sign changes with the duplicate rule; size depends on the rule |
|---|---|---|---|---|---|---|---|---|
| primary24 | 2 | 179 | 7 | 8 | 0 | 0 | 0 | 0 |
| exome23 | 2 | 178 | 8 | 8 | 0 | 0 | 0 | 0 |
| shotgun_Enoque65 | 0 | 0 | 0 | 0 | 187 | 5 | 1 | 3 |
| sensitivity_Brazil2 | 0 | 0 | 0 | 0 | 195 | 0 | 1 | 0 |
| sensitivity_Brazil12 | 0 | 0 | 0 | 0 | 195 | 0 | 1 | 0 |

**Breadth (bp ≥1×): all 98 headlines are robust** (98 of 98); the largest shift of a median relative difference between rules is 0.0067 percentage points. Breadth is almost independent of duplicate handling because duplicates cover (almost) the same positions as the read that is kept.

**Depth (aligned bases): 81 of 98 headlines are robust; 17 are not fully robust**, listed here:

| comparison | region | markdup | nodedup | fragdedup | verdict |
|---|---|---|---|---|---|
| CHM13→hs37d5 vs hs37d5 direct | chrX_PAR | +0.072% [-0.085, +0.412]; p=0.019; 15/24 | -0.047% [-0.092, +0.031]; p=0.197; 9/24 | +0.050% [-0.034, +0.209]; p=0.018; 14/24 | **not robust (sign changes)** |
| CHM13→hs37d5 vs hs37d5 direct | primary_chr1-22_X_Y | +0.021% [+0.006, +0.035]; p=4.9e-04; 18/24 | -0.032% [-0.052, -0.015]; p=0.007; 7/24 | +0.002% [-0.015, +0.022]; p=0.966; 13/24 | **not robust (sign changes)** |
| CHM13 direct vs hs37d5 direct | cds_x_lowmappability | +0.080% [-0.055, +0.321]; p=0.197; 14/24 | +0.224% [-0.219, +0.975]; p=0.290; 14/24 | +0.062% [-0.134, +0.569]; p=0.197; 13/24 | sign + significance robust; size differs |
| CHM13→hs37d5 vs hs37d5 direct | segdups | -0.287% [-0.405, -0.176]; p=2.5e-05; 2/24 | -0.751% [-0.882, -0.600]; p=8.3e-06; 2/24 | -0.446% [-0.500, -0.281]; p=3.6e-07; 1/24 | sign + significance robust; size differs |
| CN1→GRCh38 vs CHM13→GRCh38 | cds_x_segdups | +2.945% [+2.195, +3.069]; p=1.2e-07; 24/24 | +1.023% [+0.601, +1.843]; p=4.4e-05; 21/24 | +2.342% [+1.568, +2.748]; p=1.2e-07; 24/24 | sign + significance robust; size differs |
| CN1→GRCh38 vs GRCh38 direct | cds_x_segdups | +3.624% [+3.166, +3.877]; p=1.2e-07; 24/24 | +1.791% [+1.392, +2.489]; p=3.0e-06; 22/24 | +3.209% [+2.516, +3.558]; p=1.2e-07; 24/24 | sign + significance robust; size differs |
| CN1→GRCh38 vs GRCh38 direct | chrX_PAR | +0.260% [+0.143, +0.324]; p=4.6e-05; 21/24 | +0.118% [+0.063, +0.188]; p=4.6e-05; 21/24 | +0.191% [+0.119, +0.303]; p=4.6e-05; 21/24 | sign + significance robust; size differs |
| CN1→GRCh38 vs CHM13→GRCh38 | chrY | +2.096% [+0.696, +30.361]; p=1.2e-06; 23/24 | +0.608% [+0.186, +48.389]; p=8.3e-06; 21/24 | +1.573% [+0.549, +32.096]; p=1.2e-06; 23/24 | sign + significance robust; size differs |
| GRCh38 direct vs hs37d5 direct | chrX_PAR | +1.227% [+0.952, +1.736]; p=2.7e-05; 23/24 | +0.504% [+0.371, +0.729]; p=2.7e-05; 23/24 | +0.918% [+0.784, +1.208]; p=2.7e-05; 23/24 | sign + significance robust; size differs |
| CHM13 direct vs hs37d5 direct | lowmappability | +2.323% [+1.448, +2.959]; p=6.0e-07; 23/24 | +0.429% [+0.004, +1.137]; p=0.114; 17/24 | +1.257% [+0.840, +1.727]; p=2.5e-05; 21/24 | sign robust; significance differs |
| CHM13→GRCh38 vs GRCh38 direct | lowmappability | -0.138% [-0.576, +0.229]; p=0.303; 10/24 | -0.522% [-0.769, -0.255]; p=4.3e-04; 5/24 | -0.306% [-0.716, +0.014]; p=0.011; 8/24 | sign robust; significance differs |
| CHM13→GRCh38 vs GRCh38 direct | segdups | -0.033% [-0.332, +0.059]; p=0.160; 10/24 | -0.107% [-0.314, -0.053]; p=6.5e-04; 5/24 | -0.086% [-0.278, +0.042]; p=0.074; 9/24 | sign robust; significance differs |
| CHM13→hs37d5 vs hs37d5 direct | lowmappability | -0.094% [-0.494, +0.004]; p=0.331; 8/24 | -1.528% [-1.668, -1.342]; p=3.0e-06; 1/24 | -0.585% [-0.845, -0.495]; p=3.6e-07; 1/24 | sign robust; significance differs |
| CN1 direct vs hs37d5 direct | MHC | +0.191% [+0.037, +0.292]; p=6.5e-04; 18/24 | +0.022% [-0.090, +0.132]; p=0.317; 14/24 | +0.094% [-0.006, +0.237]; p=0.016; 16/24 | sign robust; significance differs |
| CN1→GRCh38 vs GRCh38 direct | MHC | -0.042% [-0.092, -0.013]; p=0.004; 5/24 | -0.040% [-0.091, -0.013]; p=0.029; 5/24 | -0.019% [-0.078, +0.029]; p=0.236; 9/24 | sign robust; significance differs |
| CN1→hs37d5 vs hs37d5 direct | chrY | -1.290% [-1.903, -0.096]; p=0.013; 7/24 | -0.679% [-1.070, +2.906]; p=0.169; 9/24 | -1.169% [-1.745, +0.797]; p=0.019; 7/24 | sign robust; significance differs |
| GRCh38 direct vs hs37d5 direct | segdups | -0.472% [-0.672, -0.000]; p=0.331; 7/24 | -1.209% [-1.434, -0.999]; p=6.6e-06; 2/24 | -0.831% [-1.129, -0.681]; p=2.1e-04; 2/24 | sign robust; significance differs |

Plain statements for the main headlines (markdup / nodedup / fragdedup; 24 primary libraries):

1. CN1-lifted gains over direct mapping are robust in sign, size and significance: bp ≥1× on chr1–22, X, Y +0.276% / +0.276% / +0.276% (hs37d5) and +0.225% / +0.225% / +0.225% (GRCh38); aligned bases +0.298% / +0.267% / +0.287% and +0.253% / +0.235% / +0.245%; CDS aligned bases +0.157% / +0.149% / +0.158% and +0.131% / +0.076% / +0.119% (the CN1→GRCh38 CDS depth gain is smaller without duplicate removal but stays positive and significant, p=1.2e-06).
2. CHM13→GRCh38 remains a null in breadth under every rule (-0.006% / -0.006% / -0.006% genome; -0.001% / -0.001% / -0.001% CDS) and a small, significant deficit in aligned bases under every rule (-0.052% / -0.072% / -0.058%).
3. CHM13→hs37d5: the breadth gain is robust (+0.069% / +0.069% / +0.069%), but the genome-wide *depth* difference is **not**: +0.021% / -0.032% / +0.002% (p = 4.9e-04 / 0.007 / 0.966); the earlier statement of a +0.021% gain in aligned bases holds only under the markdup rule and should be read as "no consistent difference". The CDS depth gain is robust (+0.038% / +0.025% / +0.042%).
4. Direct builds versus hs37d5 (absolute bp): breadth identical under all rules (GRCh38 +0.345% / +0.345% / +0.345%; CHM13 +0.572% / +0.572% / +0.572%; CN1 +0.559% / +0.559% / +0.559%); aligned bases keep sign and significance, with smaller values without duplicate removal (GRCh38 +0.264% / +0.202% / +0.219%; CHM13 +0.395% / +0.297% / +0.340%; CN1 +0.341% / +0.229% / +0.292%).
5. CN1 versus CHM13: direct, CN1 slightly lower under every rule (bp ≥1× -0.043% / -0.043% / -0.043%; aligned bases -0.050% / -0.050% / -0.051%); lifted, CN1 higher under every rule (hs37d5: +0.224% / +0.224% / +0.224% breadth, +0.288% / +0.300% / +0.284% depth; GRCh38: +0.243% / +0.243% / +0.243%, +0.305% / +0.299% / +0.311%).
6. Difficult strata: the CN1-lifted gains in low-mappability and segmental-duplication sequence are robust (hs37d5 low mappability, aligned bases +12.129% / +11.905% / +12.148%; segdups +3.123% / +2.774% / +3.022%). For CHM13-lifted the *depth* in these strata depends on the rule: low mappability on hs37d5 -0.094% / -1.528% / -0.585% and on GRCh38 -0.138% / -0.522% / -0.306% (not significant with markdup, a significant deficit without duplicate removal); the reads that CHM13-lifted lacks in low-mappability sequence are therefore mostly reads that markdup removes as duplicates.
7. Losses: chrX PAR (CHM13→GRCh38 -35.347% / -35.348% / -35.348%; CN1→hs37d5 -8.647% / -8.646% / -8.646%) and chrY breadth (CHM13→GRCh38 -5.660% / -5.660% / -5.660%) are the same under all rules to within 0.001 percentage points; the MHC change for CN1→hs37d5 is robust (-0.261% / -0.261% / -0.261% breadth).

### Lifted vs direct mapping to the same build — 24 primary libraries, side by side

Cell: median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries with a gain.

**CHM13→GRCh38 vs GRCh38 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | +0.171% [+0.108, +0.225]; p=2.7e-05; 23/24 | +0.170% [+0.108, +0.224]; p=2.7e-05; 23/24 | +0.170% [+0.108, +0.224]; p=2.7e-05; 23/24 | robust |
| cds | bp ≥1× | -0.001% [-0.004, +0.011]; p=0.812; 10/24 | -0.001% [-0.004, +0.011]; p=0.812; 10/24 | -0.001% [-0.004, +0.011]; p=0.812; 10/24 | robust |
| cds_x_lowmappability | bp ≥1× | +1.555% [+1.334, +1.839]; p=1.2e-07; 24/24 | +1.554% [+1.335, +1.840]; p=1.2e-07; 24/24 | +1.554% [+1.335, +1.840]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +0.679% [+0.588, +0.840]; p=1.2e-07; 24/24 | +0.680% [+0.588, +0.842]; p=1.2e-07; 24/24 | +0.680% [+0.588, +0.842]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | -35.347% [-39.240, -33.740]; p=1.2e-07; 0/24 | -35.348% [-39.240, -33.740]; p=1.2e-07; 0/24 | -35.348% [-39.240, -33.740]; p=1.2e-07; 0/24 | robust |
| chrY | bp ≥1× | -5.660% [-31.845, -5.017]; p=1.2e-07; 0/24 | -5.660% [-31.846, -5.017]; p=1.2e-07; 0/24 | -5.660% [-31.846, -5.017]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.127% [+0.096, +0.178]; p=1.2e-07; 24/24 | +0.127% [+0.096, +0.177]; p=1.2e-07; 24/24 | +0.127% [+0.096, +0.177]; p=1.2e-07; 24/24 | robust |
| lowmappability | bp ≥1× | +0.245% [-0.233, +0.498]; p=0.546; 15/24 | +0.245% [-0.233, +0.498]; p=0.546; 15/24 | +0.245% [-0.233, +0.498]; p=0.546; 15/24 | robust |
| notdifficult | bp ≥1× | +0.013% [-0.026, +0.058]; p=0.034; 13/24 | +0.013% [-0.026, +0.058]; p=0.034; 13/24 | +0.013% [-0.026, +0.058]; p=0.034; 13/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | -0.006% [-0.013, +0.001]; p=0.065; 10/24 | -0.006% [-0.013, +0.001]; p=0.065; 10/24 | -0.006% [-0.013, +0.001]; p=0.065; 10/24 | robust |
| segdups | bp ≥1× | -0.125% [-0.351, +0.131]; p=0.069; 11/24 | -0.125% [-0.350, +0.130]; p=0.069; 11/24 | -0.125% [-0.350, +0.131]; p=0.069; 11/24 | robust |
| MHC | aligned bases | +0.259% [+0.209, +0.295]; p=2.7e-05; 23/24 | +0.228% [+0.164, +0.285]; p=7.7e-05; 22/24 | +0.284% [+0.206, +0.352]; p=2.7e-05; 23/24 | robust |
| cds | aligned bases | -0.013% [-0.023, -0.002]; p=0.004; 5/24 | -0.031% [-0.040, -0.013]; p=4.3e-04; 4/24 | -0.021% [-0.027, -0.010]; p=0.003; 6/24 | robust |
| cds_x_lowmappability | aligned bases | +1.466% [+1.241, +1.560]; p=1.2e-07; 24/24 | +1.066% [+0.871, +1.230]; p=1.2e-06; 23/24 | +1.407% [+1.290, +1.601]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +0.831% [+0.672, +0.870]; p=1.2e-07; 24/24 | +0.677% [+0.536, +0.796]; p=1.2e-07; 24/24 | +0.859% [+0.752, +0.962]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | aligned bases | -39.653% [-41.212, -38.266]; p=1.2e-07; 0/24 | -40.804% [-42.151, -40.212]; p=1.2e-07; 0/24 | -40.618% [-42.136, -39.061]; p=1.2e-07; 0/24 | robust |
| chrY | aligned bases | -8.102% [-36.341, -6.032]; p=1.2e-07; 0/24 | -5.413% [-57.950, -4.390]; p=1.2e-07; 0/24 | -7.716% [-37.787, -5.869]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | aligned bases | +0.120% [+0.100, +0.143]; p=1.2e-07; 24/24 | +0.115% [+0.090, +0.140]; p=1.2e-07; 24/24 | +0.126% [+0.112, +0.145]; p=1.2e-07; 24/24 | robust |
| lowmappability | aligned bases | -0.138% [-0.576, +0.229]; p=0.303; 10/24 | -0.522% [-0.769, -0.255]; p=4.3e-04; 5/24 | -0.306% [-0.716, +0.014]; p=0.011; 8/24 | sign robust; significance differs |
| notdifficult | aligned bases | -0.033% [-0.044, -0.012]; p=0.039; 5/24 | -0.050% [-0.055, -0.046]; p=5.1e-06; 2/24 | -0.041% [-0.048, -0.025]; p=0.005; 4/24 | robust |
| primary_chr1-22_X_Y | aligned bases | -0.052% [-0.081, -0.039]; p=1.2e-06; 2/24 | -0.072% [-0.085, -0.064]; p=3.6e-07; 1/24 | -0.058% [-0.091, -0.044]; p=1.7e-06; 2/24 | robust |
| segdups | aligned bases | -0.033% [-0.332, +0.059]; p=0.160; 10/24 | -0.107% [-0.314, -0.053]; p=6.5e-04; 5/24 | -0.086% [-0.278, +0.042]; p=0.074; 9/24 | sign robust; significance differs |

**CHM13→hs37d5 vs hs37d5 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | +0.034% [+0.000, +0.051]; p=0.005; 16/24 | +0.034% [+0.000, +0.051]; p=0.005; 16/24 | +0.034% [+0.000, +0.051]; p=0.005; 16/24 | robust |
| cds | bp ≥1× | +0.043% [+0.038, +0.052]; p=1.2e-07; 24/24 | +0.043% [+0.038, +0.052]; p=1.2e-07; 24/24 | +0.043% [+0.038, +0.052]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +2.065% [+1.651, +2.317]; p=1.2e-07; 24/24 | +2.063% [+1.651, +2.316]; p=1.2e-07; 24/24 | +2.063% [+1.651, +2.316]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +0.829% [+0.694, +0.964]; p=1.2e-07; 24/24 | +0.829% [+0.694, +0.965]; p=1.2e-07; 24/24 | +0.829% [+0.694, +0.966]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | +0.765% [+0.087, +1.654]; p=5.7e-04; 17/24 | +0.768% [+0.087, +1.649]; p=5.7e-04; 17/24 | +0.768% [+0.087, +1.649]; p=5.7e-04; 17/24 | robust |
| chrY | bp ≥1× | -2.250% [-13.936, -1.929]; p=1.2e-07; 0/24 | -2.250% [-13.943, -1.929]; p=1.2e-07; 0/24 | -2.250% [-13.943, -1.929]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.223% [+0.171, +0.280]; p=1.8e-05; 24/24 | +0.222% [+0.171, +0.280]; p=1.2e-07; 24/24 | +0.222% [+0.171, +0.280]; p=1.2e-07; 24/24 | robust |
| lowmappability | bp ≥1× | +1.204% [+0.864, +1.357]; p=3.0e-06; 21/24 | +1.204% [+0.863, +1.359]; p=3.0e-06; 21/24 | +1.204% [+0.863, +1.359]; p=3.0e-06; 21/24 | robust |
| notdifficult | bp ≥1× | +0.050% [+0.029, +0.079]; p=1.2e-07; 24/24 | +0.050% [+0.029, +0.079]; p=1.2e-07; 24/24 | +0.050% [+0.029, +0.079]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.069% [+0.056, +0.088]; p=3.6e-07; 23/24 | +0.069% [+0.056, +0.088]; p=3.6e-07; 23/24 | +0.069% [+0.056, +0.088]; p=3.6e-07; 23/24 | robust |
| segdups | bp ≥1× | -0.011% [-0.157, +0.132]; p=0.747; 11/24 | -0.011% [-0.158, +0.131]; p=0.747; 11/24 | -0.011% [-0.158, +0.131]; p=0.747; 11/24 | robust |
| MHC | aligned bases | +0.020% [+0.003, +0.028]; p=0.001; 17/24 | +0.019% [+0.014, +0.024]; p=1.5e-04; 19/24 | +0.018% [+0.009, +0.028]; p=5.2e-04; 18/24 | robust |
| cds | aligned bases | +0.038% [+0.028, +0.046]; p=8.3e-07; 23/24 | +0.025% [+0.021, +0.038]; p=3.9e-06; 21/24 | +0.042% [+0.031, +0.047]; p=1.7e-06; 23/24 | robust |
| cds_x_lowmappability | aligned bases | +1.705% [+1.533, +2.037]; p=1.2e-07; 24/24 | +1.256% [+0.643, +1.496]; p=5.1e-06; 21/24 | +1.683% [+1.486, +1.884]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +0.604% [+0.495, +0.748]; p=3.6e-07; 23/24 | +0.415% [+0.050, +0.662]; p=0.007; 17/24 | +0.630% [+0.496, +0.720]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | aligned bases | +0.072% [-0.085, +0.412]; p=0.019; 15/24 | -0.047% [-0.092, +0.031]; p=0.197; 9/24 | +0.050% [-0.034, +0.209]; p=0.018; 14/24 | **not robust (sign changes)** |
| chrY | aligned bases | -2.579% [-14.690, -2.113]; p=1.2e-07; 0/24 | -2.229% [-18.399, -1.594]; p=1.2e-07; 0/24 | -2.531% [-12.429, -2.053]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | aligned bases | +0.168% [+0.144, +0.209]; p=1.2e-07; 24/24 | +0.146% [+0.119, +0.168]; p=1.6e-05; 23/24 | +0.175% [+0.151, +0.202]; p=1.2e-07; 24/24 | robust |
| lowmappability | aligned bases | -0.094% [-0.494, +0.004]; p=0.331; 8/24 | -1.528% [-1.668, -1.342]; p=3.0e-06; 1/24 | -0.585% [-0.845, -0.495]; p=3.6e-07; 1/24 | sign robust; significance differs |
| notdifficult | aligned bases | +0.031% [+0.019, +0.040]; p=3.6e-07; 23/24 | +0.018% [+0.011, +0.024]; p=6.4e-05; 22/24 | +0.027% [+0.021, +0.036]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.021% [+0.006, +0.035]; p=4.9e-04; 18/24 | -0.032% [-0.052, -0.015]; p=0.007; 7/24 | +0.002% [-0.015, +0.022]; p=0.966; 13/24 | **not robust (sign changes)** |
| segdups | aligned bases | -0.287% [-0.405, -0.176]; p=2.5e-05; 2/24 | -0.751% [-0.882, -0.600]; p=8.3e-06; 2/24 | -0.446% [-0.500, -0.281]; p=3.6e-07; 1/24 | sign + significance robust; size differs |

**CN1→GRCh38 vs GRCh38 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | -0.074% [-0.151, -0.027]; p=0.003; 6/24 | -0.074% [-0.152, -0.027]; p=0.003; 6/24 | -0.074% [-0.152, -0.027]; p=0.003; 6/24 | robust |
| cds | bp ≥1× | +0.112% [+0.107, +0.120]; p=1.2e-07; 24/24 | +0.112% [+0.107, +0.120]; p=1.2e-07; 24/24 | +0.112% [+0.107, +0.120]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +7.930% [+7.073, +9.071]; p=1.2e-07; 24/24 | +7.930% [+7.074, +9.074]; p=1.2e-07; 24/24 | +7.930% [+7.074, +9.074]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +2.803% [+2.674, +3.026]; p=1.2e-07; 24/24 | +2.803% [+2.674, +3.028]; p=1.2e-07; 24/24 | +2.803% [+2.674, +3.027]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | +0.632% [+0.391, +0.962]; p=5.3e-05; 21/24 | +0.632% [+0.391, +0.958]; p=5.3e-05; 21/24 | +0.632% [+0.391, +0.959]; p=5.3e-05; 21/24 | robust |
| chrY | bp ≥1× | -4.429% [-19.059, -3.601]; p=1.2e-07; 0/24 | -4.430% [-19.035, -3.599]; p=1.2e-07; 0/24 | -4.430% [-19.035, -3.599]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.202% [+0.161, +0.238]; p=1.2e-07; 24/24 | +0.202% [+0.161, +0.240]; p=1.2e-07; 24/24 | +0.202% [+0.161, +0.240]; p=1.2e-07; 24/24 | robust |
| lowmappability | bp ≥1× | +8.086% [+7.448, +8.867]; p=1.2e-07; 24/24 | +8.086% [+7.449, +8.867]; p=1.2e-07; 24/24 | +8.086% [+7.449, +8.867]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | +0.050% [+0.020, +0.086]; p=1.2e-07; 24/24 | +0.050% [+0.020, +0.086]; p=1.2e-07; 24/24 | +0.050% [+0.020, +0.086]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.225% [+0.213, +0.249]; p=1.2e-07; 24/24 | +0.225% [+0.213, +0.249]; p=1.2e-07; 24/24 | +0.225% [+0.213, +0.249]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | +2.424% [+2.317, +2.542]; p=1.2e-07; 24/24 | +2.424% [+2.317, +2.541]; p=1.2e-07; 24/24 | +2.424% [+2.317, +2.541]; p=1.2e-07; 24/24 | robust |
| MHC | aligned bases | -0.042% [-0.092, -0.013]; p=0.004; 5/24 | -0.040% [-0.091, -0.013]; p=0.029; 5/24 | -0.019% [-0.078, +0.029]; p=0.236; 9/24 | sign robust; significance differs |
| cds | aligned bases | +0.131% [+0.112, +0.142]; p=1.2e-07; 24/24 | +0.076% [+0.063, +0.102]; p=1.2e-06; 23/24 | +0.119% [+0.102, +0.134]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +12.060% [+10.773, +13.115]; p=1.2e-07; 24/24 | +10.550% [+9.986, +11.980]; p=1.2e-07; 24/24 | +12.363% [+11.196, +13.132]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +3.624% [+3.166, +3.877]; p=1.2e-07; 24/24 | +1.791% [+1.392, +2.489]; p=3.0e-06; 22/24 | +3.209% [+2.516, +3.558]; p=1.2e-07; 24/24 | sign + significance robust; size differs |
| chrX_PAR | aligned bases | +0.260% [+0.143, +0.324]; p=4.6e-05; 21/24 | +0.118% [+0.063, +0.188]; p=4.6e-05; 21/24 | +0.191% [+0.119, +0.303]; p=4.6e-05; 21/24 | sign + significance robust; size differs |
| chrY | aligned bases | -6.815% [-25.032, -5.274]; p=1.2e-07; 0/24 | -5.156% [-27.898, -3.958]; p=1.2e-07; 0/24 | -6.540% [-26.942, -5.472]; p=1.2e-07; 0/24 | robust |
| cmrg_gene_spans | aligned bases | +0.208% [+0.180, +0.237]; p=1.2e-07; 24/24 | +0.229% [+0.180, +0.279]; p=1.2e-07; 24/24 | +0.238% [+0.199, +0.258]; p=1.2e-07; 24/24 | robust |
| lowmappability | aligned bases | +9.886% [+9.560, +10.619]; p=1.2e-07; 24/24 | +10.333% [+9.712, +10.982]; p=2.4e-07; 23/24 | +10.486% [+9.952, +11.098]; p=1.2e-07; 24/24 | robust |
| notdifficult | aligned bases | +0.032% [+0.025, +0.045]; p=1.2e-07; 24/24 | +0.028% [+0.023, +0.032]; p=1.2e-07; 24/24 | +0.035% [+0.032, +0.043]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.253% [+0.231, +0.272]; p=1.2e-07; 24/24 | +0.235% [+0.221, +0.241]; p=2.3e-05; 23/24 | +0.245% [+0.225, +0.264]; p=6.0e-07; 23/24 | robust |
| segdups | aligned bases | +2.663% [+2.514, +2.823]; p=1.2e-07; 24/24 | +2.454% [+2.347, +2.667]; p=2.4e-07; 23/24 | +2.633% [+2.459, +2.838]; p=3.6e-07; 23/24 | robust |

**CN1→hs37d5 vs hs37d5 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | -0.261% [-0.302, -0.222]; p=2.7e-05; 0/24 | -0.261% [-0.302, -0.222]; p=2.7e-05; 0/24 | -0.261% [-0.302, -0.222]; p=2.7e-05; 0/24 | robust |
| cds | bp ≥1× | +0.128% [+0.123, +0.138]; p=1.2e-07; 24/24 | +0.128% [+0.123, +0.138]; p=1.8e-05; 24/24 | +0.128% [+0.123, +0.138]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +9.201% [+8.117, +9.843]; p=1.2e-07; 24/24 | +9.202% [+8.117, +9.852]; p=1.2e-07; 24/24 | +9.202% [+8.117, +9.852]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +3.138% [+3.031, +3.309]; p=1.2e-07; 24/24 | +3.137% [+3.030, +3.311]; p=1.2e-07; 24/24 | +3.137% [+3.030, +3.311]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | -8.647% [-9.238, -7.979]; p=1.2e-07; 0/24 | -8.646% [-9.240, -7.979]; p=1.2e-07; 0/24 | -8.646% [-9.240, -7.979]; p=1.2e-07; 0/24 | robust |
| chrY | bp ≥1× | -1.570% [-2.114, -0.630]; p=1.8e-04; 4/24 | -1.569% [-2.114, -0.630]; p=1.8e-04; 4/24 | -1.569% [-2.114, -0.630]; p=1.8e-04; 4/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.355% [+0.297, +0.432]; p=1.2e-07; 24/24 | +0.355% [+0.299, +0.432]; p=1.2e-07; 24/24 | +0.355% [+0.299, +0.432]; p=1.2e-07; 24/24 | robust |
| lowmappability | bp ≥1× | +10.103% [+9.395, +10.356]; p=1.2e-07; 24/24 | +10.104% [+9.396, +10.358]; p=1.2e-07; 24/24 | +10.104% [+9.396, +10.358]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | +0.050% [+0.026, +0.087]; p=1.2e-07; 24/24 | +0.050% [+0.026, +0.087]; p=1.2e-07; 24/24 | +0.050% [+0.026, +0.087]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.276% [+0.268, +0.296]; p=1.2e-07; 24/24 | +0.276% [+0.268, +0.296]; p=1.2e-07; 24/24 | +0.276% [+0.268, +0.296]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | +2.898% [+2.846, +3.003]; p=1.2e-07; 24/24 | +2.898% [+2.846, +3.003]; p=1.2e-07; 24/24 | +2.898% [+2.846, +3.003]; p=1.2e-07; 24/24 | robust |
| MHC | aligned bases | -0.283% [-0.330, -0.264]; p=2.7e-05; 0/24 | -0.272% [-0.344, -0.210]; p=2.7e-05; 0/24 | -0.270% [-0.310, -0.228]; p=2.7e-05; 0/24 | robust |
| cds | aligned bases | +0.157% [+0.150, +0.178]; p=1.2e-07; 24/24 | +0.149% [+0.125, +0.157]; p=1.2e-07; 24/24 | +0.158% [+0.147, +0.167]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +13.097% [+12.490, +14.889]; p=1.2e-07; 24/24 | +13.029% [+12.727, +15.770]; p=1.2e-07; 24/24 | +14.013% [+13.119, +15.160]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +4.044% [+3.593, +4.486]; p=1.2e-07; 24/24 | +3.359% [+2.996, +3.843]; p=1.2e-07; 24/24 | +3.938% [+3.445, +4.222]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | aligned bases | -11.180% [-11.996, -9.816]; p=1.2e-07; 0/24 | -15.032% [-15.583, -14.354]; p=1.2e-07; 0/24 | -12.451% [-13.403, -11.802]; p=1.2e-07; 0/24 | robust |
| chrY | aligned bases | -1.290% [-1.903, -0.096]; p=0.013; 7/24 | -0.679% [-1.070, +2.906]; p=0.169; 9/24 | -1.169% [-1.745, +0.797]; p=0.019; 7/24 | sign robust; significance differs |
| cmrg_gene_spans | aligned bases | +0.333% [+0.312, +0.352]; p=1.2e-07; 24/24 | +0.311% [+0.274, +0.341]; p=1.2e-07; 24/24 | +0.339% [+0.315, +0.362]; p=1.2e-07; 24/24 | robust |
| lowmappability | aligned bases | +12.129% [+11.241, +12.585]; p=1.2e-07; 24/24 | +11.905% [+11.502, +12.338]; p=1.2e-07; 24/24 | +12.148% [+11.590, +12.919]; p=1.2e-07; 24/24 | robust |
| notdifficult | aligned bases | +0.036% [+0.029, +0.047]; p=1.2e-07; 24/24 | +0.032% [+0.025, +0.037]; p=1.2e-07; 24/24 | +0.037% [+0.034, +0.045]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.298% [+0.280, +0.316]; p=1.2e-07; 24/24 | +0.267% [+0.250, +0.277]; p=1.2e-07; 24/24 | +0.287% [+0.277, +0.297]; p=1.2e-07; 24/24 | robust |
| segdups | aligned bases | +3.123% [+2.916, +3.381]; p=1.2e-07; 24/24 | +2.774% [+2.587, +2.868]; p=1.2e-07; 24/24 | +3.022% [+2.832, +3.164]; p=1.2e-07; 24/24 | robust |

### Direct builds vs direct hs37d5 (absolute bp; strata are build-specific definitions) — 24 primary libraries, side by side

Cell: median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries with a gain.

**CHM13 direct vs hs37d5 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | +0.868% [+0.719, +1.021]; p=1.2e-07; 24/24 | +0.870% [+0.719, +1.021]; p=1.8e-05; 24/24 | +0.870% [+0.719, +1.021]; p=1.8e-05; 24/24 | robust |
| cds | bp ≥1× | +0.303% [+0.297, +0.315]; p=1.2e-07; 24/24 | +0.303% [+0.297, +0.315]; p=1.2e-07; 24/24 | +0.303% [+0.297, +0.315]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +0.983% [+0.300, +1.262]; p=1.3e-04; 19/24 | +0.985% [+0.300, +1.265]; p=1.3e-04; 19/24 | +0.985% [+0.300, +1.265]; p=1.3e-04; 19/24 | robust |
| cds_x_segdups | bp ≥1× | -15.685% [-16.197, -15.476]; p=1.2e-07; 0/24 | -15.688% [-16.203, -15.475]; p=1.2e-07; 0/24 | -15.688% [-16.202, -15.475]; p=1.2e-07; 0/24 | robust |
| chrX_PAR | bp ≥1× | +0.388% [-0.836, +2.890]; p=0.039; 15/24 | +0.389% [-0.844, +2.890]; p=0.039; 15/24 | +0.389% [-0.844, +2.890]; p=0.039; 15/24 | robust |
| chrY | bp ≥1× | -0.912% [-25.556, -0.286]; p=0.546; 6/24 | -0.912% [-25.551, -0.286]; p=0.546; 6/24 | -0.912% [-25.551, -0.286]; p=0.546; 6/24 | robust |
| cmrg_gene_spans | bp ≥1× | -6.488% [-6.765, -5.355]; p=1.2e-07; 0/24 | -6.487% [-6.767, -5.354]; p=1.2e-07; 0/24 | -6.487% [-6.767, -5.354]; p=1.2e-07; 0/24 | robust |
| lowmappability | bp ≥1× | +6.917% [+4.758, +9.420]; p=1.2e-07; 24/24 | +6.918% [+4.755, +9.421]; p=1.2e-07; 24/24 | +6.918% [+4.754, +9.421]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | +0.424% [+0.281, +0.502]; p=1.2e-07; 24/24 | +0.424% [+0.281, +0.502]; p=1.2e-07; 24/24 | +0.424% [+0.281, +0.502]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.572% [+0.511, +0.696]; p=1.2e-07; 24/24 | +0.572% [+0.510, +0.696]; p=1.2e-07; 24/24 | +0.572% [+0.510, +0.696]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | -3.383% [-4.662, -0.532]; p=0.188; 7/24 | -3.382% [-4.663, -0.532]; p=0.188; 7/24 | -3.382% [-4.663, -0.533]; p=0.188; 7/24 | robust |
| MHC | aligned bases | +0.885% [+0.783, +1.010]; p=1.2e-07; 24/24 | +0.817% [+0.596, +0.939]; p=1.2e-07; 24/24 | +0.863% [+0.756, +0.910]; p=1.2e-07; 24/24 | robust |
| cds | aligned bases | +0.293% [+0.289, +0.317]; p=1.2e-07; 24/24 | +0.283% [+0.266, +0.318]; p=1.2e-07; 24/24 | +0.296% [+0.282, +0.314]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +0.080% [-0.055, +0.321]; p=0.197; 14/24 | +0.224% [-0.219, +0.975]; p=0.290; 14/24 | +0.062% [-0.134, +0.569]; p=0.197; 13/24 | sign + significance robust; size differs |
| cds_x_segdups | aligned bases | -16.795% [-17.046, -16.366]; p=1.2e-07; 0/24 | -16.821% [-17.114, -16.453]; p=1.2e-07; 0/24 | -16.848% [-17.145, -16.542]; p=1.2e-07; 0/24 | robust |
| chrX_PAR | aligned bases | -1.662% [-2.319, -0.255]; p=0.019; 6/24 | -2.640% [-2.942, -1.910]; p=2.3e-06; 1/24 | -2.040% [-2.559, -1.556]; p=1.1e-04; 3/24 | robust |
| chrY | aligned bases | -1.723% [-30.882, -0.924]; p=0.002; 3/24 | -2.526% [-40.352, -1.462]; p=2.0e-05; 2/24 | -1.623% [-36.323, -0.904]; p=4.9e-04; 3/24 | robust |
| cmrg_gene_spans | aligned bases | -6.744% [-7.156, -6.461]; p=1.2e-07; 0/24 | -7.196% [-7.435, -7.056]; p=1.2e-07; 0/24 | -7.026% [-7.282, -6.855]; p=1.2e-07; 0/24 | robust |
| lowmappability | aligned bases | +2.323% [+1.448, +2.959]; p=6.0e-07; 23/24 | +0.429% [+0.004, +1.137]; p=0.114; 17/24 | +1.257% [+0.840, +1.727]; p=2.5e-05; 21/24 | sign robust; significance differs |
| notdifficult | aligned bases | +0.432% [+0.407, +0.480]; p=1.2e-07; 24/24 | +0.382% [+0.332, +0.411]; p=1.2e-07; 24/24 | +0.395% [+0.352, +0.434]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.395% [+0.356, +0.450]; p=1.2e-07; 24/24 | +0.297% [+0.251, +0.341]; p=1.2e-07; 24/24 | +0.340% [+0.306, +0.400]; p=1.2e-07; 24/24 | robust |
| segdups | aligned bases | -6.298% [-6.719, -5.729]; p=1.2e-06; 1/24 | -7.559% [-7.918, -7.117]; p=3.6e-07; 1/24 | -6.897% [-7.259, -6.488]; p=6.0e-07; 1/24 | robust |

**CN1 direct vs hs37d5 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | +0.431% [+0.242, +0.642]; p=4.4e-05; 22/24 | +0.431% [+0.243, +0.635]; p=2.3e-06; 22/24 | +0.431% [+0.243, +0.636]; p=2.3e-06; 22/24 | robust |
| cds | bp ≥1× | -2.855% [-2.933, -2.795]; p=1.2e-07; 0/24 | -2.855% [-2.933, -2.795]; p=1.2e-07; 0/24 | -2.856% [-2.933, -2.795]; p=1.2e-07; 0/24 | robust |
| chrY | bp ≥1× | -1.820% [-13.800, -0.747]; p=0.584; 7/24 | -1.821% [-13.802, -0.747]; p=0.584; 7/24 | -1.821% [-13.802, -0.747]; p=0.584; 7/24 | robust |
| cmrg_gene_spans | bp ≥1× | -11.742% [-12.329, -10.992]; p=1.2e-07; 0/24 | -11.742% [-12.329, -10.995]; p=1.2e-07; 0/24 | -11.742% [-12.329, -10.995]; p=1.2e-07; 0/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.559% [+0.463, +0.653]; p=1.2e-07; 24/24 | +0.559% [+0.463, +0.653]; p=1.2e-07; 24/24 | +0.559% [+0.463, +0.653]; p=1.2e-07; 24/24 | robust |
| MHC | aligned bases | +0.191% [+0.037, +0.292]; p=6.5e-04; 18/24 | +0.022% [-0.090, +0.132]; p=0.317; 14/24 | +0.094% [-0.006, +0.237]; p=0.016; 16/24 | sign robust; significance differs |
| cds | aligned bases | -2.734% [-2.799, -2.682]; p=1.2e-07; 0/24 | -2.741% [-2.781, -2.693]; p=1.2e-07; 0/24 | -2.756% [-2.829, -2.722]; p=1.2e-07; 0/24 | robust |
| chrY | aligned bases | -2.493% [-22.773, -1.295]; p=0.004; 4/24 | -2.610% [-17.179, -1.673]; p=8.3e-06; 2/24 | -2.178% [-22.277, -1.285]; p=4.3e-04; 3/24 | robust |
| cmrg_gene_spans | aligned bases | -10.723% [-11.111, -10.311]; p=1.2e-07; 0/24 | -10.004% [-10.241, -9.768]; p=1.2e-07; 0/24 | -10.451% [-10.707, -10.071]; p=1.2e-07; 0/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.341% [+0.318, +0.399]; p=1.2e-07; 24/24 | +0.229% [+0.208, +0.270]; p=1.2e-07; 24/24 | +0.292% [+0.260, +0.330]; p=1.2e-07; 24/24 | robust |

**GRCh38 direct vs hs37d5 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | +0.000% [+0.000, +0.000]; p=0.799; 3/24 | +0.000% [+0.000, +0.000]; p=0.799; 3/24 | +0.000% [+0.000, +0.000]; p=0.799; 3/24 | robust |
| cds | bp ≥1× | +0.139% [+0.135, +0.145]; p=1.2e-07; 24/24 | +0.139% [+0.135, +0.145]; p=1.2e-07; 24/24 | +0.139% [+0.135, +0.145]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +1.990% [+1.846, +2.130]; p=1.2e-07; 24/24 | +1.990% [+1.841, +2.130]; p=1.2e-07; 24/24 | +1.990% [+1.842, +2.130]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +0.018% [-0.320, +0.316]; p=0.345; 13/24 | +0.018% [-0.320, +0.316]; p=0.331; 13/24 | +0.018% [-0.320, +0.316]; p=0.331; 13/24 | robust |
| chrX_PAR | bp ≥1× | +2.150% [+1.624, +4.298]; p=2.7e-05; 23/24 | +2.150% [+1.623, +4.299]; p=2.7e-05; 23/24 | +2.150% [+1.623, +4.299]; p=2.7e-05; 23/24 | robust |
| chrY | bp ≥1× | +6.802% [+4.707, +44.515]; p=1.2e-07; 24/24 | +6.801% [+4.707, +44.411]; p=1.2e-07; 24/24 | +6.801% [+4.707, +44.412]; p=1.2e-07; 24/24 | robust |
| cmrg_gene_spans | bp ≥1× | -1.175% [-1.520, -0.364]; p=0.002; 5/24 | -1.175% [-1.519, -0.368]; p=0.002; 5/24 | -1.175% [-1.519, -0.368]; p=0.002; 5/24 | robust |
| lowmappability | bp ≥1× | +4.001% [+2.987, +5.203]; p=1.2e-07; 24/24 | +4.002% [+2.988, +5.202]; p=1.2e-07; 24/24 | +4.002% [+2.988, +5.202]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | -0.117% [-0.138, -0.068]; p=1.2e-06; 2/24 | -0.117% [-0.138, -0.068]; p=1.2e-06; 2/24 | -0.117% [-0.138, -0.068]; p=1.2e-06; 2/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.345% [+0.289, +0.389]; p=1.2e-07; 24/24 | +0.345% [+0.289, +0.389]; p=1.2e-07; 24/24 | +0.345% [+0.289, +0.389]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | +1.210% [+0.345, +1.848]; p=1.3e-05; 21/24 | +1.210% [+0.344, +1.847]; p=1.3e-05; 21/24 | +1.210% [+0.344, +1.847]; p=1.3e-05; 21/24 | robust |
| MHC | aligned bases | +0.000% [+0.000, +0.000]; p=0.933; 3/24 | +0.000% [+0.000, +0.000]; p=0.726; 4/24 | +0.000% [+0.000, +0.000]; p=0.726; 4/24 | robust |
| cds | aligned bases | +0.134% [+0.125, +0.139]; p=1.2e-07; 24/24 | +0.161% [+0.143, +0.181]; p=3.6e-07; 23/24 | +0.145% [+0.137, +0.151]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +1.498% [+1.331, +1.811]; p=2.4e-07; 23/24 | +2.049% [+1.784, +2.466]; p=1.3e-05; 23/24 | +1.663% [+1.393, +2.029]; p=5.1e-06; 23/24 | robust |
| cds_x_segdups | aligned bases | -1.206% [-1.529, -1.004]; p=1.2e-07; 0/24 | -1.454% [-2.062, -0.978]; p=1.6e-05; 2/24 | -1.815% [-2.066, -1.480]; p=1.2e-07; 0/24 | robust |
| chrX_PAR | aligned bases | +1.227% [+0.952, +1.736]; p=2.7e-05; 23/24 | +0.504% [+0.371, +0.729]; p=2.7e-05; 23/24 | +0.918% [+0.784, +1.208]; p=2.7e-05; 23/24 | sign + significance robust; size differs |
| chrY | aligned bases | +8.688% [+4.894, +51.287]; p=1.2e-07; 24/24 | +4.995% [+3.015, +52.800]; p=2.4e-07; 23/24 | +7.442% [+4.922, +56.285]; p=1.2e-07; 24/24 | robust |
| cmrg_gene_spans | aligned bases | -1.534% [-1.765, -1.399]; p=3.6e-07; 1/24 | -1.631% [-1.814, -1.492]; p=3.6e-07; 1/24 | -1.516% [-1.878, -1.396]; p=3.6e-07; 1/24 | robust |
| lowmappability | aligned bases | +2.179% [+1.982, +2.789]; p=1.2e-07; 24/24 | +1.421% [+1.158, +1.628]; p=8.3e-07; 23/24 | +1.772% [+1.518, +2.538]; p=1.2e-07; 24/24 | robust |
| notdifficult | aligned bases | -0.133% [-0.152, -0.115]; p=1.2e-07; 0/24 | -0.171% [-0.190, -0.158]; p=1.2e-07; 0/24 | -0.149% [-0.173, -0.136]; p=1.2e-07; 0/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.264% [+0.226, +0.295]; p=1.2e-07; 24/24 | +0.202% [+0.181, +0.227]; p=1.2e-07; 24/24 | +0.219% [+0.205, +0.269]; p=1.2e-07; 24/24 | robust |
| segdups | aligned bases | -0.472% [-0.672, -0.000]; p=0.331; 7/24 | -1.209% [-1.434, -0.999]; p=6.6e-06; 2/24 | -0.831% [-1.129, -0.681]; p=2.1e-04; 2/24 | sign robust; significance differs |

### CN1-lifted vs CHM13-lifted — 24 primary libraries, side by side

Cell: median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries with a gain.

**CN1→GRCh38 vs CHM13→GRCh38**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | -0.237% [-0.336, -0.175]; p=2.7e-05; 0/24 | -0.237% [-0.338, -0.175]; p=2.7e-05; 0/24 | -0.237% [-0.338, -0.175]; p=2.7e-05; 0/24 | robust |
| cds | bp ≥1× | +0.112% [+0.106, +0.115]; p=1.2e-07; 24/24 | +0.112% [+0.106, +0.115]; p=1.2e-07; 24/24 | +0.112% [+0.106, +0.115]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +6.279% [+5.373, +6.871]; p=1.2e-07; 24/24 | +6.277% [+5.375, +6.880]; p=1.2e-07; 24/24 | +6.277% [+5.375, +6.880]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +2.115% [+2.050, +2.260]; p=1.2e-07; 24/24 | +2.114% [+2.049, +2.258]; p=1.2e-07; 24/24 | +2.114% [+2.049, +2.258]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | +55.951% [+50.920, +64.935]; p=1.2e-07; 24/24 | +55.954% [+50.920, +64.935]; p=1.2e-07; 24/24 | +55.954% [+50.920, +64.935]; p=1.2e-07; 24/24 | robust |
| chrY | bp ≥1× | +1.760% [+0.960, +26.971]; p=7.6e-05; 20/24 | +1.759% [+0.960, +26.971]; p=7.6e-05; 20/24 | +1.759% [+0.960, +26.971]; p=7.6e-05; 20/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.060% [+0.045, +0.088]; p=6.0e-07; 22/24 | +0.060% [+0.045, +0.090]; p=6.0e-07; 22/24 | +0.060% [+0.045, +0.090]; p=6.0e-07; 22/24 | robust |
| lowmappability | bp ≥1× | +7.828% [+6.962, +8.563]; p=1.2e-07; 24/24 | +7.830% [+6.962, +8.563]; p=1.2e-07; 24/24 | +7.830% [+6.962, +8.562]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | +0.040% [+0.035, +0.050]; p=1.2e-07; 24/24 | +0.040% [+0.035, +0.050]; p=1.2e-07; 24/24 | +0.040% [+0.035, +0.050]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.243% [+0.217, +0.267]; p=1.2e-07; 24/24 | +0.243% [+0.217, +0.267]; p=1.2e-07; 24/24 | +0.243% [+0.217, +0.267]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | +2.510% [+2.366, +2.876]; p=1.2e-07; 24/24 | +2.509% [+2.368, +2.876]; p=1.2e-07; 24/24 | +2.509% [+2.368, +2.876]; p=1.2e-07; 24/24 | robust |
| MHC | aligned bases | -0.307% [-0.342, -0.266]; p=2.7e-05; 0/24 | -0.250% [-0.315, -0.221]; p=2.7e-05; 0/24 | -0.282% [-0.321, -0.251]; p=2.7e-05; 0/24 | robust |
| cds | aligned bases | +0.144% [+0.131, +0.150]; p=1.2e-07; 24/24 | +0.104% [+0.090, +0.125]; p=1.7e-06; 23/24 | +0.128% [+0.123, +0.140]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +10.373% [+9.506, +11.517]; p=1.2e-07; 24/24 | +9.625% [+8.908, +11.121]; p=1.2e-07; 24/24 | +10.923% [+9.218, +11.491]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +2.945% [+2.195, +3.069]; p=1.2e-07; 24/24 | +1.023% [+0.601, +1.843]; p=4.4e-05; 21/24 | +2.342% [+1.568, +2.748]; p=1.2e-07; 24/24 | sign + significance robust; size differs |
| chrX_PAR | aligned bases | +66.160% [+62.448, +70.470]; p=1.2e-07; 24/24 | +69.163% [+67.270, +72.993]; p=1.2e-07; 24/24 | +68.709% [+64.595, +73.103]; p=1.2e-07; 24/24 | robust |
| chrY | aligned bases | +2.096% [+0.696, +30.361]; p=1.2e-06; 23/24 | +0.608% [+0.186, +48.389]; p=8.3e-06; 21/24 | +1.573% [+0.549, +32.096]; p=1.2e-06; 23/24 | sign + significance robust; size differs |
| cmrg_gene_spans | aligned bases | +0.083% [+0.059, +0.102]; p=2.7e-05; 23/24 | +0.116% [+0.042, +0.166]; p=3.3e-04; 20/24 | +0.095% [+0.059, +0.136]; p=2.7e-05; 23/24 | robust |
| lowmappability | aligned bases | +10.343% [+9.730, +11.261]; p=1.2e-07; 24/24 | +11.027% [+10.587, +11.837]; p=1.2e-07; 24/24 | +10.992% [+10.361, +11.592]; p=1.2e-07; 24/24 | robust |
| notdifficult | aligned bases | +0.061% [+0.051, +0.071]; p=1.2e-07; 24/24 | +0.076% [+0.070, +0.085]; p=1.2e-07; 24/24 | +0.067% [+0.063, +0.079]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.305% [+0.294, +0.321]; p=1.2e-07; 24/24 | +0.299% [+0.272, +0.313]; p=1.2e-07; 24/24 | +0.311% [+0.291, +0.322]; p=1.2e-07; 24/24 | robust |
| segdups | aligned bases | +2.842% [+2.686, +3.001]; p=1.2e-07; 24/24 | +2.622% [+2.520, +2.838]; p=1.2e-07; 24/24 | +2.797% [+2.714, +3.013]; p=1.2e-07; 24/24 | robust |

**CN1→hs37d5 vs CHM13→hs37d5**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | -0.289% [-0.348, -0.257]; p=2.7e-05; 0/24 | -0.289% [-0.348, -0.257]; p=2.7e-05; 0/24 | -0.289% [-0.348, -0.257]; p=2.7e-05; 0/24 | robust |
| cds | bp ≥1× | +0.084% [+0.081, +0.092]; p=1.2e-07; 24/24 | +0.084% [+0.082, +0.092]; p=1.2e-07; 24/24 | +0.084% [+0.082, +0.092]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | bp ≥1× | +6.938% [+5.881, +8.049]; p=1.2e-07; 24/24 | +6.940% [+5.884, +8.050]; p=1.2e-07; 24/24 | +6.940% [+5.884, +8.050]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | bp ≥1× | +2.359% [+2.292, +2.580]; p=1.2e-07; 24/24 | +2.359% [+2.292, +2.581]; p=1.2e-07; 24/24 | +2.358% [+2.292, +2.581]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | bp ≥1× | -9.385% [-9.767, -9.105]; p=1.2e-07; 0/24 | -9.392% [-9.767, -9.105]; p=1.2e-07; 0/24 | -9.392% [-9.767, -9.105]; p=1.2e-07; 0/24 | robust |
| chrY | bp ≥1× | +1.032% [+0.021, +16.689]; p=0.001; 17/24 | +1.032% [+0.018, +16.688]; p=0.001; 17/24 | +1.032% [+0.018, +16.688]; p=0.001; 17/24 | robust |
| cmrg_gene_spans | bp ≥1× | +0.121% [+0.094, +0.159]; p=2.7e-05; 23/24 | +0.121% [+0.096, +0.159]; p=2.7e-05; 23/24 | +0.121% [+0.096, +0.159]; p=2.7e-05; 23/24 | robust |
| lowmappability | bp ≥1× | +8.688% [+7.905, +10.046]; p=1.2e-07; 24/24 | +8.689% [+7.905, +10.045]; p=1.2e-07; 24/24 | +8.689% [+7.905, +10.045]; p=1.2e-07; 24/24 | robust |
| notdifficult | bp ≥1× | +0.005% [+0.002, +0.008]; p=3.7e-04; 17/24 | +0.005% [+0.002, +0.008]; p=3.7e-04; 17/24 | +0.005% [+0.002, +0.008]; p=3.7e-04; 17/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | +0.224% [+0.181, +0.238]; p=1.2e-07; 24/24 | +0.224% [+0.181, +0.239]; p=1.2e-07; 24/24 | +0.224% [+0.181, +0.239]; p=1.2e-07; 24/24 | robust |
| segdups | bp ≥1× | +2.918% [+2.760, +3.067]; p=1.2e-07; 24/24 | +2.918% [+2.759, +3.067]; p=1.2e-07; 24/24 | +2.918% [+2.759, +3.067]; p=1.2e-07; 24/24 | robust |
| MHC | aligned bases | -0.304% [-0.401, -0.284]; p=2.7e-05; 0/24 | -0.281% [-0.385, -0.235]; p=2.7e-05; 0/24 | -0.299% [-0.358, -0.243]; p=2.7e-05; 0/24 | robust |
| cds | aligned bases | +0.125% [+0.115, +0.129]; p=1.2e-07; 24/24 | +0.115% [+0.094, +0.132]; p=1.2e-07; 24/24 | +0.118% [+0.109, +0.122]; p=1.2e-07; 24/24 | robust |
| cds_x_lowmappability | aligned bases | +11.521% [+10.580, +12.559]; p=1.2e-07; 24/24 | +12.008% [+11.259, +14.041]; p=1.2e-07; 24/24 | +12.044% [+11.366, +13.104]; p=1.2e-07; 24/24 | robust |
| cds_x_segdups | aligned bases | +3.518% [+3.298, +3.824]; p=1.2e-07; 24/24 | +3.124% [+2.673, +3.521]; p=1.2e-07; 24/24 | +3.245% [+2.873, +3.592]; p=1.2e-07; 24/24 | robust |
| chrX_PAR | aligned bases | -11.524% [-11.915, -10.028]; p=1.2e-07; 0/24 | -14.947% [-15.609, -14.295]; p=1.2e-07; 0/24 | -12.603% [-13.366, -12.163]; p=1.2e-07; 0/24 | robust |
| chrY | aligned bases | +1.097% [+0.365, +23.837]; p=1.3e-05; 20/24 | +0.751% [+0.047, +25.351]; p=0.002; 18/24 | +0.918% [+0.301, +17.229]; p=1.3e-05; 20/24 | robust |
| cmrg_gene_spans | aligned bases | +0.152% [+0.129, +0.174]; p=2.7e-05; 23/24 | +0.169% [+0.111, +0.208]; p=6.0e-05; 22/24 | +0.164% [+0.137, +0.193]; p=2.7e-05; 23/24 | robust |
| lowmappability | aligned bases | +12.338% [+11.897, +12.795]; p=1.2e-07; 24/24 | +13.541% [+13.233, +14.288]; p=1.2e-07; 24/24 | +13.013% [+12.326, +13.529]; p=1.2e-07; 24/24 | robust |
| notdifficult | aligned bases | +0.008% [+0.005, +0.011]; p=1.2e-07; 24/24 | +0.014% [+0.011, +0.015]; p=3.6e-07; 23/24 | +0.010% [+0.009, +0.014]; p=1.2e-07; 24/24 | robust |
| primary_chr1-22_X_Y | aligned bases | +0.288% [+0.273, +0.300]; p=1.2e-07; 24/24 | +0.300% [+0.273, +0.324]; p=1.2e-07; 24/24 | +0.284% [+0.269, +0.303]; p=1.2e-07; 24/24 | robust |
| segdups | aligned bases | +3.420% [+3.276, +3.577]; p=1.2e-07; 24/24 | +3.504% [+3.335, +3.719]; p=1.2e-07; 24/24 | +3.401% [+3.298, +3.455]; p=1.2e-07; 24/24 | robust |

### CN1 direct vs CHM13 direct (absolute bp; CDS confounded by annotation) — 24 primary libraries, side by side

Cell: median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries with a gain.

**CN1 direct vs CHM13 direct**

| region | metric | markdup -r | no duplicate removal | fragment-level | verdict |
|---|---|---|---|---|---|
| MHC | bp ≥1× | -0.482% [-0.609, -0.219]; p=3.2e-04; 5/24 | -0.481% [-0.611, -0.218]; p=7.1e-04; 5/24 | -0.481% [-0.611, -0.218]; p=7.5e-04; 5/24 | robust |
| cds | bp ≥1× | -3.139% [-3.236, -3.073]; p=1.2e-07; 0/24 | -3.140% [-3.236, -3.073]; p=1.2e-07; 0/24 | -3.140% [-3.236, -3.073]; p=1.2e-07; 0/24 | robust |
| chrY | bp ≥1× | +0.198% [-0.566, +17.415]; p=0.546; 14/24 | +0.198% [-0.566, +17.407]; p=0.546; 14/24 | +0.198% [-0.566, +17.407]; p=0.546; 14/24 | robust |
| cmrg_gene_spans | bp ≥1× | -5.589% [-7.369, -4.617]; p=1.2e-07; 0/24 | -5.590% [-7.370, -4.617]; p=1.2e-07; 0/24 | -5.590% [-7.370, -4.617]; p=1.2e-07; 0/24 | robust |
| primary_chr1-22_X_Y | bp ≥1× | -0.043% [-0.060, -0.027]; p=6.0e-07; 2/24 | -0.043% [-0.060, -0.027]; p=6.0e-07; 2/24 | -0.043% [-0.060, -0.027]; p=6.0e-07; 2/24 | robust |
| MHC | aligned bases | -0.700% [-0.831, -0.528]; p=2.4e-07; 1/24 | -0.742% [-0.849, -0.560]; p=1.2e-07; 0/24 | -0.785% [-0.839, -0.544]; p=2.4e-07; 1/24 | robust |
| cds | aligned bases | -2.996% [-3.102, -2.964]; p=1.2e-07; 0/24 | -3.035% [-3.070, -2.964]; p=1.2e-07; 0/24 | -3.037% [-3.132, -3.006]; p=1.2e-07; 0/24 | robust |
| chrY | aligned bases | +0.191% [-0.375, +9.382]; p=0.360; 14/24 | +0.193% [-0.137, +60.341]; p=0.317; 14/24 | +0.132% [-0.372, +23.994]; p=0.208; 14/24 | robust |
| cmrg_gene_spans | aligned bases | -3.883% [-4.971, -3.354]; p=1.2e-07; 0/24 | -2.967% [-3.378, -2.600]; p=3.6e-07; 1/24 | -3.629% [-4.263, -3.255]; p=1.2e-07; 0/24 | robust |
| primary_chr1-22_X_Y | aligned bases | -0.050% [-0.062, -0.037]; p=2.4e-07; 1/24 | -0.050% [-0.065, -0.025]; p=7.6e-05; 4/24 | -0.051% [-0.072, -0.032]; p=6.0e-07; 2/24 | robust |

Exomes only, Enoque65, Brazil2 and Brazil12 (flagged; provisional) are in `cov_dedup_sensitivity_summary.tsv` / `cov_dedup_sensitivity.tsv`; per library × arm × region × rule values in `cov_dedup_sensitivity_values.tsv`.

Enoque65 (single library, no test): the sign is the same under the three rules in 192 of 196 headlines; its duplicate rate is low (kept by markdup 84.9%, by fragdedup 85.7%).

## G. Cause of the lift-over losses in chrX PAR and on chrY

Reads were traced by name: every read that any of the six GRC-coordinate arms places with MAPQ ≥ 25 in chrX PAR1/PAR2 or on chrY (26 libraries; 3,116,488 read names) was looked up in all eight BAMs. Read counts below are before duplicate removal (distinct 5′ positions are in the tables). chrY categories: GIAB v3.6 XY BEDs (PAR, X-transposed region, ampliconic; "other" = X-degenerate and remaining sequence).

### G1. Reads lost and gained (24 primary libraries pooled)

| lifted arm | region (target coordinates) | reads confident in direct arm | confident in lifted arm | lost | % lost | gained | % gained | net % |
|---|---|---|---|---|---|---|---|---|
| CHM13→hs37d5 | chrX_PAR1 | 1,918,776 | 1,921,113 | 587 | 0.03 | 2,924 | 0.15 | +0.12 |
| CHM13→hs37d5 | chrX_PAR2 | 331,416 | 328,777 | 2,704 | 0.82 | 65 | 0.02 | -0.80 |
| CHM13→hs37d5 | chrY_XTR | 24,274 | 24,503 | 4 | 0.02 | 233 | 0.96 | +0.94 |
| CHM13→hs37d5 | chrY_ampliconic | 254,171 | 244,208 | 10,047 | 3.95 | 84 | 0.03 | -3.92 |
| CHM13→hs37d5 | chrY_other | 460,342 | 452,249 | 9,951 | 2.16 | 1,858 | 0.40 | -1.76 |
| CHM13→GRCh38 | chrX_PAR1 | 1,930,597 | 1,020,681 | 911,324 | 47.20 | 1,408 | 0.07 | -47.13 |
| CHM13→GRCh38 | chrX_PAR2 | 332,754 | 332,068 | 732 | 0.22 | 46 | 0.01 | -0.21 |
| CHM13→GRCh38 | chrY_XTR | 24,274 | 24,364 | 3 | 0.01 | 93 | 0.38 | +0.37 |
| CHM13→GRCh38 | chrY_ampliconic | 256,391 | 244,255 | 12,240 | 4.77 | 104 | 0.04 | -4.73 |
| CHM13→GRCh38 | chrY_other | 510,917 | 472,405 | 39,474 | 7.73 | 962 | 0.19 | -7.54 |
| CN1→hs37d5 | chrX_PAR1 | 1,918,776 | 1,578,593 | 343,591 | 17.91 | 3,408 | 0.18 | -17.73 |
| CN1→hs37d5 | chrX_PAR2 | 331,416 | 334,074 | 86 | 0.03 | 2,744 | 0.83 | +0.80 |
| CN1→hs37d5 | chrY_XTR | 24,274 | 24,263 | 157 | 0.65 | 146 | 0.60 | -0.05 |
| CN1→hs37d5 | chrY_ampliconic | 254,171 | 238,582 | 15,784 | 6.21 | 195 | 0.08 | -6.13 |
| CN1→hs37d5 | chrY_other | 460,342 | 463,886 | 1,648 | 0.36 | 5,192 | 1.13 | +0.77 |
| CN1→GRCh38 | chrX_PAR1 | 1,930,597 | 1,932,604 | 80 | 0.00 | 2,087 | 0.11 | +0.10 |
| CN1→GRCh38 | chrX_PAR2 | 332,754 | 333,777 | 88 | 0.03 | 1,111 | 0.33 | +0.31 |
| CN1→GRCh38 | chrY_XTR | 24,274 | 24,260 | 159 | 0.66 | 145 | 0.60 | -0.06 |
| CN1→GRCh38 | chrY_ampliconic | 256,391 | 239,946 | 16,625 | 6.48 | 180 | 0.07 | -6.41 |
| CN1→GRCh38 | chrY_other | 510,917 | 483,814 | 28,947 | 5.67 | 1,844 | 0.36 | -5.30 |

**Single libraries, chrX PAR1** (Brazil2/Brazil12 are the sensitivity arm; provisional)

| library | lifted arm | reads confident in direct arm | lost | % lost | % of lost that are unliftable with the T2T source in chrX PAR1 |
|---|---|---|---|---|---|
| shotgun_Enoque65 | CHM13→GRCh38 | 3,259 | 1,030 | 31.6 | 99.3 |
| shotgun_Enoque65 | CN1→hs37d5 | 3,086 | 300 | 9.7 | 99.0 |
| sensitivity_Brazil2 | CHM13→GRCh38 | 8,627 | 2,778 | 32.2 | 99.7 |
| sensitivity_Brazil2 | CN1→hs37d5 | 8,174 | 868 | 10.6 | 99.8 |
| sensitivity_Brazil12 | CHM13→GRCh38 | 551 | 191 | 34.7 | 95.3 |
| sensitivity_Brazil12 | CN1→hs37d5 | 540 | 80 | 14.8 | 86.2 |

### G2. Fate of the lost reads

**chrX PAR1, 24 primary libraries**

| lifted arm | region | reads lost | fate (T2T source record; levioSAM2 outcome; final record) | reads | distinct 5′ positions | % of lost |
|---|---|---|---|---|---|---|
| CHM13→hs37d5 | chrX_PAR1 | 587 | lost 1d: unliftable (LO:Z:UM); T2T places the read on an autosome with MAPQ < 25 | 423 | 159 | 72.06 |
| CHM13→hs37d5 | chrX_PAR1 | 587 | lost 1a: unliftable (LO:Z:UM, unmapped in final); source confident in the homologous T2T region; no chain block | 115 | 22 | 19.59 |
| CHM13→hs37d5 | chrX_PAR1 | 587 | lost 1d: unliftable (LO:Z:UM); T2T places the read on an autosome with MAPQ >= 25 | 26 | 12 | 4.43 |
| CHM13→hs37d5 | chrX_PAR1 | 587 | lost 2: lifted and committed to another region (autosome) | 23 | 21 | 3.92 |
| CHM13→GRCh38 | chrX_PAR1 | 911,324 | lost 1a: unliftable (LO:Z:UM, unmapped in final); source confident in the homologous T2T region; no chain block | 904,928 | 96,303 | 99.30 |
| CHM13→GRCh38 | chrX_PAR1 | 911,324 | lost 1b: unliftable (LO:Z:UM); source in the homologous T2T region with MAPQ < 25; not deferred because unliftable | 5,919 | 1,250 | 0.65 |
| CHM13→GRCh38 | chrX_PAR1 | 911,324 | lost 1d: unliftable (LO:Z:UM); T2T places the read on an autosome with MAPQ < 25 | 429 | 146 | 0.05 |
| CHM13→GRCh38 | chrX_PAR1 | 911,324 | lost 2: lifted and committed to another region (autosome) | 24 | 22 | 0.00 |
| CN1→hs37d5 | chrX_PAR1 | 343,591 | lost 1a: unliftable (LO:Z:UM, unmapped in final); source confident in the homologous T2T region; no chain block | 228,130 | 22,946 | 66.40 |
| CN1→hs37d5 | chrX_PAR1 | 343,591 | lost 1b: unliftable (LO:Z:UM); source in the homologous T2T region with MAPQ < 25; not deferred because unliftable | 115,447 | 17,514 | 33.60 |
| CN1→hs37d5 | chrX_PAR1 | 343,591 | lost 2: lifted and committed to another region (autosome) | 10 | 8 | 0.00 |
| CN1→hs37d5 | chrX_PAR1 | 343,591 | lost 1d: unliftable (LO:Z:UM); T2T places the read on an autosome with MAPQ < 25 | 4 | 4 | 0.00 |
| CN1→GRCh38 | chrX_PAR1 | 80 | lost 1b: unliftable (LO:Z:UM); source in the homologous T2T region with MAPQ < 25; not deferred because unliftable | 35 | 34 | 43.75 |
| CN1→GRCh38 | chrX_PAR1 | 80 | lost 1a: unliftable (LO:Z:UM, unmapped in final); source confident in the homologous T2T region; no chain block | 25 | 23 | 31.25 |
| CN1→GRCh38 | chrX_PAR1 | 80 | lost 2: lifted and committed to another region (autosome) | 10 | 8 | 12.50 |
| CN1→GRCh38 | chrX_PAR1 | 80 | lost 1d: unliftable (LO:Z:UM); T2T places the read on an autosome with MAPQ < 25 | 9 | 7 | 11.25 |

**chrY (all categories), by genetic sex of the library (project rule on the CN1 mapping)**

| libraries | lifted arm | reads confident on chrY, direct | lifted | net % | lost | unliftable, T2T source confident on chrY (no chain block) | unliftable, T2T source on chrY with MAPQ<25 | unliftable, T2T places the read on an autosome or chrX | other |
|---|---|---|---|---|---|---|---|---|---|
| male (15) | CHM13→hs37d5 | 746,124 | 731,381 | -2.0 | 16,754 | 9,073 (54.2%) | 1,628 (9.7%) | 6,053 (36.1%) | 0 |
| male (15) | CHM13→GRCh38 | 770,699 | 735,368 | -4.6 | 36,351 | 9,182 (25.3%) | 2,050 (5.6%) | 25,119 (69.1%) | 0 |
| male (15) | CN1→hs37d5 | 746,124 | 733,134 | -1.7 | 17,053 | 14,365 (84.2%) | 1,941 (11.4%) | 739 (4.3%) | 8 |
| male (15) | CN1→GRCh38 | 770,699 | 737,833 | -4.3 | 34,685 | 14,431 (41.6%) | 2,264 (6.5%) | 17,916 (51.7%) | 74 |
| female (7) | CHM13→hs37d5 | 5,968 | 3,416 | -42.8 | 2,702 | 4 (0.1%) | 0 (0.0%) | 2,698 (99.9%) | 0 |
| female (7) | CHM13→GRCh38 | 15,252 | 3,179 | -79.2 | 12,202 | 4 (0.0%) | 3 (0.0%) | 12,194 (99.9%) | 1 |
| female (7) | CN1→hs37d5 | 5,968 | 6,805 | +14.0 | 446 | 10 (2.2%) | 0 (0.0%) | 430 (96.4%) | 6 |
| female (7) | CN1→GRCh38 | 15,252 | 7,032 | -53.9 | 8,501 | 9 (0.1%) | 3 (0.0%) | 8,460 (99.5%) | 29 |
| ambiguous (2) | CHM13→hs37d5 | 3,017 | 2,488 | -17.5 | 546 | 25 (4.6%) | 7 (1.3%) | 513 (94.0%) | 1 |
| ambiguous (2) | CHM13→GRCh38 | 5,631 | 2,477 | -56.0 | 3,164 | 26 (0.8%) | 7 (0.2%) | 3,130 (98.9%) | 1 |
| ambiguous (2) | CN1→hs37d5 | 3,017 | 3,116 | +3.3 | 90 | 36 (40.0%) | 3 (3.3%) | 51 (56.7%) | 0 |
| ambiguous (2) | CN1→GRCh38 | 5,631 | 3,155 | -44.0 | 2,545 | 36 (1.4%) | 4 (0.2%) | 2,504 (98.4%) | 1 |

Across the four lifts and all regions, 1,393,892 of 1,394,231 lost reads (99.98%) have the same fate: levioSAM2 cannot lift the T2T alignment (tag `LO:Z:UM`) and writes the read **unmapped** into the committed BAM, so the final lifted BAM contains it as an unmapped record. This happens whatever the T2T MAPQ is: an unliftable read is never deferred to the direct mapping, although a liftable read with the same MAPQ would be.

### G3. Chain content (mechanism 1) and BEDs (mechanism 3)

| chain | T2T chrX PAR1 (bp) | bp with a chain block to target chrX PAR1 | bp without any chain block | bp in the commit-source (unliftable) BED | T2T chrY PAR1 (hard-masked) → target chrX PAR1 (bp) | T2T chrY PAR1 (hard-masked) → target chrY PAR1 (bp) | T2T chrX PAR2 → target chrX PAR2 (bp) | target chrX PAR1 bp in the defer-target BED | T2T chrY bp in the commit-source BED |
|---|---|---|---|---|---|---|---|---|---|
| CHM13→hs37d5 | 2,394,410 | 2,203,939 (92.0%) | 190,470 | 145,309 | 0 | 2,255,115 | 327,450 of 333,732 | 166,426 | 36,853,121 |
| CHM13→GRCh38 | 2,394,410 | 1,402,930 (58.6%) | 991,480 | 835,061 | 1,735,758 | 0 | 327,451 of 333,732 | 48,848 | 36,024,599 |
| CN1→hs37d5 | 2,641,278 | 2,075,268 (78.6%) | 566,010 | 511,193 | 2,194,000 | 0 | 327,551 of 339,020 | 166,426 | 20,728,654 |
| CN1→GRCh38 | 2,641,278 | 2,489,402 (94.2%) | 151,876 | 77,630 | 2,302,576 | 0 | 327,552 of 339,020 | 48,848 | 20,281,842 |

* The published CHM13→GRCh38 chain has blocks for only 58.6% of the CHM13 chrX PAR1 (1,402,930 of 2,394,410 bp); the CHM13→hs37d5 chain covers 92.0%. In the GRCh38 chain 1,735,758 bp of GRCh38 chrX PAR1 are instead chained from the CHM13 **chrY** PAR1 — which is hard-masked in the project reference, so no read can use those blocks; in the hs37d5 chain the CHM13 chrY PAR1 goes to the hs37d5 chrY PAR1 (2,255,115 bp). No chain sends T2T chrX PAR sequence to the target chrY PAR (0 bp in all four chains).
* The self-built CN1→hs37d5 chain has blocks for 78.6% of the CN1 chrX PAR1 (511,193 bp in the commit-source BED); the CN1→GRCh38 chain covers 94.2%.
* Target masking: the chrY PAR1 is N-masked in both GRC analysis sets (non-N bp: hs37d5 100,286 of 2,739,806 in the GIAB interval; GRCh38 0); it plays no role in the loss.
* The defer-target BED covers little of the target chrX PAR1 (166,426 bp on hs37d5, 48,848 bp on GRCh38) and deferral cannot lose a read (the direct record is used); the commit-source BED covers 36,024,599 bp (CHM13→GRCh38) and 20,281,842 bp (CN1→GRCh38) of the T2T chrY, i.e. most of the T2T Y has no GRC counterpart.

**Target side: which T2T sequence the chain uses to reach the target chrX PAR1** (bp of the target PAR1 interval, N gaps included)

| chain | target chrX PAR1 (bp) | reached from T2T chrX | reached from T2T chrY PAR1 (masked) | from both | only from T2T chrY PAR1 | not reached |
|---|---|---|---|---|---|---|
| CHM13→GRCh38 | 2,771,479 | 1,402,930 | 1,735,758 | 742,584 | 993,174 | 375,375 |
| CHM13→hs37d5 | 2,639,520 | 2,203,940 | 0 | 0 | 0 | 435,580 |
| CN1→hs37d5 | 2,639,520 | 2,075,197 | 2,193,856 | 1,987,181 | 206,675 | 357,648 |
| CN1→GRCh38 | 2,771,479 | 2,325,877 | 2,302,432 | 2,286,712 | 15,720 | 429,882 |

* In the CHM13→GRCh38 chain 993,174 bp of GRCh38 chrX PAR1 can be reached **only** from the CHM13 chrY PAR1. That sequence is hard-masked in the project reference, so no read is ever aligned there: reads from this part of the PAR align to CHM13 chrX PAR1, where the chain has no block (991,480 bp of CHM13 chrX PAR1 without a block), and become unliftable. The self-built CN1→hs37d5 chain has the same construct on a smaller scale (206,675 bp of hs37d5 X PAR1 reached only from the CN1 chrY PAR1; CN1→GRCh38: 15,720 bp); the CHM13→hs37d5 chain uses the chrX PAR1 only.

### G4. T2T PAR masking (mechanism 2) and MAPQ after lift (mechanism 4)

* **CN1 PAR1 mask boundary: not the cause.** In the 300 kb beyond the CN1 chrY PAR1 mask (chrY:2,404,321) 5.2% of 37,390 reads have MAPQ 0, against 5.2% of 37,388 in the 300 kb beyond the CHM13 mask; the read profile beyond the CN1 boundary is the CHM13 profile shifted by about 54 kb, with no pile-up of multi-mapped reads. The approximate CN1 boundary does not leave unmasked PAR-homologous chrY sequence that would capture PAR reads.
* **CN1 chrX PAR1 contains a duplicated segment.** 15.0% of the 2,040,104 reads on the CN1 chrX PAR1 have MAPQ 0 (CHM13: 3.9% of 1,982,360), concentrated in two 200-kb bins (chrX:1600000-1800000: 95.6%; chrX:1400000-1600000: 84.7%). Reads that hs37d5 places uniquely near X:1.7 Mb are split between two copies on CN1 chrX (1.4–1.5 Mb and 1.6–1.7 Mb). On the way to hs37d5 one part of these MAPQ-0 reads is liftable and therefore deferred (direct record kept), the other part is unliftable and lost: 115,447 reads, 33.6% of the CN1→hs37d5 PAR1 loss.

* **MAPQ after lift: not a cause of loss.** Reads confident in the direct arm whose lifted record lies in the same region with MAPQ < 25: 0 in total over the four lifts and all regions (a committed read keeps its T2T MAPQ ≥ 25; a deferred read keeps the direct record). In the other direction 16,321 reads with MAPQ < 25 in the direct mapping become confident in the same region through the T2T MAPQ (a small gain).

### G5. chrY and sex assignment

The chrY "loss" has two different components. In the 15 male libraries the lifted arms place 1.7% (CN1→hs37d5) to 4.6% (CHM13→GRCh38) fewer reads on chrY (range corrected on 2 December 2026 after review; CHM13→hs37d5 2.0%, CN1→GRCh38 4.3%): reads that the T2T reference places in Y sequence without a chain block (ampliconic and other Y sequence that has no one-to-one GRC counterpart), or on an autosome in T2T-only sequence. In the 7 female libraries most direct-GRC chrY reads are lost in three of the four lifts (net −43% to −79%; CN1→hs37d5 gains instead), and for 96–100% of the lost reads the T2T reference places the read on an autosome (or chrX): these are reads that GRC can only put on chrY because the homologous autosomal sequence is missing from GRC, i.e. false chrY placements of the direct GRC mapping that the T2T route removes.

Sex metric (project rule: R_y = chrY read density / autosomal read density on deduplicated MAPQ ≥ 25 reads; M ≥ 0.03, F ≤ 0.003; `cov_sex_metrics_by_arm.tsv`): for the 7 female libraries R_y is 0.0024–0.0077 on direct GRCh38 (6 of 7 called "ambiguous"), 0.0008–0.0021 on direct hs37d5 and 0.0000–0.0007 on CHM13. No library changes between M and F in any arm. 11 library × arm calls differ between a lifted arm and the direct mapping to the same build, all from "ambiguous" (direct GRCh38) to "F" (lifted): Lindo158, Lindo168, Lindo181, Lindo300, Lindo357, Lindo365. The calls of the 15 male primary libraries and of the 2 libraries that are ambiguous on every arm (Lindo406, Lindo413) are the same in the direct and lifted arms; Brazil12 (sensitivity) is M in seven arms and ambiguous on direct CN1 (R_y 0.0296); Lindo300 is ambiguous on CN1→GRCh38 (R_y 0.0033).

| lifted arm | median change of R_y vs direct, 24 primary (%) | females (%) | males (%) | library calls that change vs direct (of 26) |
|---|---|---|---|---|
| CHM13→hs37d5 | -2.7 | -43.7 | -2.1 | 0 |
| CHM13→GRCh38 | -8.5 | -78.7 | -6.5 | 6 |
| CN1→hs37d5 | -1.4 | +5.5 | -2.0 | 0 |
| CN1→GRCh38 | -7.4 | -56.7 | -5.9 | 5 |

### G6. Fixes tested without re-mapping

* **fix 1 — wrapper rule:** reads that levioSAM2 cannot lift (`LO:Z:UM`) are treated like deferred reads and take their direct-mapping record. Evaluated on all 26 libraries, four lifts, at read level.
* **fix 2 — PAR-aware chain:** chain blocks for the T2T chrX PAR1 stretches without a chain were added from a minimap2 (asm5) alignment of the T2T chrX PAR1 to the target chrX PAR1, the levioSAM2 index was rebuilt, and the reads aligned to the T2T chrX PAR1 were re-lifted with the wrapper's rules (all 26 libraries; CHM13→GRCh38 and CN1→hs37d5). The patch adds 923,700 bp of chain blocks (CHM13→GRCh38) and 268,747 bp (CN1→hs37d5). Control: re-lifting with the *original* chain reproduced the position of 2,280,139 of 2,280,139 committed reads of the existing lifted BAMs. Unliftable reads among those aligned to the T2T chrX PAR1: 971,968 → 18,192 (CHM13→GRCh38), 377,569 → 26,006 (CN1→hs37d5).

**Difference from the direct mapping to the same build, 24 primary libraries** (median relative difference [95% CI]; Wilcoxon p; libraries with a gain; record-based coverage, one read per 5′ position and strand, the longest alignment kept)

| lifted arm | region | metric | lifted (as delivered) | fix 1: unliftable reads take the direct record | fix 2: PAR-patched chain |
|---|---|---|---|---|---|
| CHM13→hs37d5 | chrX_PAR | bp ≥1× | +0.77% [+0.09, +1.65]; p=5.7e-04; 17/24 | +0.86% [+0.49, +1.65]; p=1.2e-06; 23/24 | — |
| CHM13→hs37d5 | chrX_PAR | aligned bases | +0.07% [-0.08, +0.41]; p=0.019; 15/24 | +0.27% [+0.21, +0.60]; p=6.0e-07; 23/24 | — |
| CHM13→hs37d5 | chrY | bp ≥1× | -2.25% [-13.94, -1.93]; p=1.2e-07; 0/24 | +0.37% [+0.20, +1.58]; p=4.0e-05; 22/24 | — |
| CHM13→hs37d5 | chrY | aligned bases | -2.58% [-14.68, -2.11]; p=1.2e-07; 0/24 | +0.39% [+0.24, +1.07]; p=4.0e-05; 22/24 | — |
| CHM13→GRCh38 | chrX_PAR | bp ≥1× | -35.35% [-39.24, -33.74]; p=1.2e-07; 0/24 | +0.32% [+0.19, +0.59]; p=8.0e-05; 21/24 | -0.02% [-0.29, +0.41]; p=0.170; 12/24 |
| CHM13→GRCh38 | chrX_PAR | aligned bases | -39.66% [-41.21, -38.27]; p=1.2e-07; 0/24 | +0.14% [+0.08, +0.21]; p=2.3e-06; 23/24 | -0.30% [-0.41, -0.14]; p=0.003; 5/24 |
| CHM13→GRCh38 | chrY | bp ≥1× | -5.66% [-31.85, -5.02]; p=1.2e-07; 0/24 | +0.27% [+0.16, +0.62]; p=4.0e-05; 22/24 | -5.66% [-31.85, -5.02]; p=1.2e-07; 0/24 |
| CHM13→GRCh38 | chrY | aligned bases | -8.11% [-36.36, -6.04]; p=1.2e-07; 0/24 | +0.19% [+0.16, +0.40]; p=4.0e-05; 22/24 | -8.11% [-36.36, -6.04]; p=1.2e-07; 0/24 |
| CN1→hs37d5 | chrX_PAR | bp ≥1× | -8.65% [-9.24, -7.98]; p=1.2e-07; 0/24 | +0.92% [+0.72, +1.96]; p=4.0e-05; 22/24 | +0.78% [+0.63, +1.05]; p=3.1e-05; 22/24 |
| CN1→hs37d5 | chrX_PAR | aligned bases | -11.18% [-12.00, -9.82]; p=1.2e-07; 0/24 | +0.47% [+0.36, +0.54]; p=4.0e-05; 22/24 | +0.39% [+0.29, +0.47]; p=3.1e-05; 22/24 |
| CN1→hs37d5 | chrY | bp ≥1× | -1.57% [-2.11, -0.63]; p=1.8e-04; 4/24 | +1.06% [+0.76, +7.76]; p=1.8e-05; 24/24 | -1.57% [-2.11, -0.63]; p=1.8e-04; 4/24 |
| CN1→hs37d5 | chrY | aligned bases | -1.29% [-1.90, -0.10]; p=0.013; 7/24 | +1.11% [+0.67, +5.35]; p=1.2e-07; 24/24 | -1.29% [-1.90, -0.10]; p=0.013; 7/24 |
| CN1→GRCh38 | chrX_PAR | bp ≥1× | +0.63% [+0.39, +0.96]; p=5.3e-05; 21/24 | +0.66% [+0.39, +1.04]; p=4.0e-05; 22/24 | — |
| CN1→GRCh38 | chrX_PAR | aligned bases | +0.26% [+0.14, +0.32]; p=4.6e-05; 21/24 | +0.28% [+0.14, +0.34]; p=4.0e-05; 22/24 | — |
| CN1→GRCh38 | chrY | bp ≥1× | -4.43% [-19.04, -3.60]; p=1.2e-07; 0/24 | +0.76% [+0.49, +1.78]; p=1.2e-07; 24/24 | — |
| CN1→GRCh38 | chrY | aligned bases | -6.82% [-25.06, -5.29]; p=1.2e-07; 0/24 | +0.73% [+0.33, +1.05]; p=1.2e-07; 24/24 | — |

**Single libraries, chrX PAR bp ≥1× vs direct**

| library | lifted arm | lifted (as delivered) | fix 1 | fix 2 |
|---|---|---|---|---|
| shotgun_Enoque65 | CHM13→GRCh38 | -25.47% | +0.99% | +1.19% |
| shotgun_Enoque65 | CN1→hs37d5 | -5.41% | +2.53% | +1.51% |
| sensitivity_Brazil2 | CHM13→GRCh38 | -27.93% | +0.89% | +0.91% |
| sensitivity_Brazil2 | CN1→hs37d5 | -6.85% | +2.52% | +1.18% |
| sensitivity_Brazil12 | CHM13→GRCh38 | -22.23% | +1.08% | +1.35% |
| sensitivity_Brazil12 | CN1→hs37d5 | -6.15% | +2.96% | +1.32% |

Sex calls of the 26 libraries with chrY reads counted from each read set (autosomal count of the lifted arm): CHM13→GRCh38 direct 17 M / 1 F / 8 ambiguous; lifted 17 M / 7 F / 2 ambiguous; fix 1 17 M / 1 F / 8 ambiguous; fix 2 17 M / 7 F / 2 ambiguous. CN1→GRCh38: direct 17 M / 1 F / 8 ambiguous; lifted 17 M / 6 F / 3 ambiguous; fix 1 17 M / 1 F / 8 ambiguous. Fix 1 restores chrY coverage but also restores the false chrY placements of female libraries on GRCh38; fix 2 leaves chrY as in the lifted arm.

### G7. Conclusions

1. **chrX PAR, CHM13→GRCh38 (bp ≥1× −35.3%): a property of the chain, exposed by the Y-PAR masking.** 47.2% of the reads that direct GRCh38 places confidently in chrX PAR1 are lost; 99.3% of them are confidently mapped on the CHM13 chrX PAR1 in a stretch for which the published chain has no block to GRCh38 (835,061 bp in the commit-source BED); that part of GRCh38 chrX PAR1 is chained from the CHM13 chrY PAR1 instead, which the project masks. (993,174 bp of GRCh38 chrX PAR1 are reachable only from the masked chrY PAR1). The CHM13→hs37d5 chain does not have this gap, hence no loss there. Not caused by the target masking, the defer BED or MAPQ.
2. **chrX PAR, CN1→hs37d5 (−8.6%): a gap of the self-built chain, plus a duplicated segment in the CN1 PAR1.** 17.9% of the reads are lost, all unliftable: 66.4% confidently mapped on CN1 chrX PAR1 where the CN1→hs37d5 chain has no block (511,193 bp unliftable, against 77,630 bp in the CN1→GRCh38 chain), and 33.6% multi-mapped (MAPQ < 25) within the duplicated CN1 segment and unliftable. Part of the gap has the same origin as in the CHM13→GRCh38 chain: 206,675 bp of hs37d5 X PAR1 are reachable only from the masked CN1 chrY PAR1. The position of the CN1 chrY PAR1 mask boundary is not involved.
3. **Wrapper/levioSAM2 rule that turns both chain gaps into losses:** an unliftable read is written unmapped and is not deferred, even when its T2T MAPQ is below the commit threshold. This is the common final step of every loss traced here.
4. **chrY (−1.6% to −5.7% in breadth): partly a property of the references, partly a correction.** In males the lost reads map to T2T Y (or T2T-only autosomal) sequence without a GRC counterpart; in females the direct GRC chrY reads are false placements that the T2T route removes (6 of the 7 female libraries are "ambiguous" on direct GRCh38 and "F" after CHM13 lift-over). The wide confidence interval of the CHM13→GRCh38 chrY loss comes from these female libraries. No M/F call changes.
5. **Fixes.** Both fixes restore the chrX PAR without re-mapping: CHM13→GRCh38 from -35.35% [-39.24, -33.74]; p=1.2e-07; 0/24 to +0.32% [+0.19, +0.59]; p=8.0e-05; 21/24 (fix 1) and -0.02% [-0.29, +0.41]; p=0.170; 12/24 (fix 2); CN1→hs37d5 from -8.65% [-9.24, -7.98]; p=1.2e-07; 0/24 to +0.92% [+0.72, +1.96]; p=4.0e-05; 22/24 and +0.78% [+0.63, +1.05]; p=3.1e-05; 22/24 (bp ≥1×). In aligned bases: CHM13→GRCh38 -39.66% [-41.21, -38.27]; p=1.2e-07; 0/24 → +0.14% [+0.08, +0.21]; p=2.3e-06; 23/24 (fix 1) and -0.30% [-0.41, -0.14]; p=0.003; 5/24 (fix 2); CN1→hs37d5 -11.18% [-12.00, -9.82]; p=1.2e-07; 0/24 → +0.47% [+0.36, +0.54]; p=4.0e-05; 22/24 and +0.39% [+0.29, +0.47]; p=3.1e-05; 22/24. So the loss disappears with either fix; with fix 2 the CHM13→GRCh38 PAR is at parity with direct mapping in breadth and slightly below it in depth, and fix 1 gives slightly more than fix 2 because every remaining unliftable read also takes its direct record. These residuals depend on which read is kept among duplicates (by up to about one percentage point for aligned bases; wording corrected on 2 December 2026 after review): a first evaluation that kept the first record in file order gave fix 2 +0.22% (bp ≥1×) and +0.89% (aligned bases) for CHM13→GRCh38 and +0.89% / +1.20% for CN1→hs37d5; the values reported here keep the longest alignment, which is independent of record order and agrees with the main tables (METHODS 13.6). The removal of the −35% and −9% losses is the same in both evaluations. Suggested choice: the PAR-patched chain (fix 2) for the PAR, on the argument that it keeps the T2T placement and leaves the chrY correction intact (an argument, not a measured advantage in coverage); fix 1 is simpler and also recovers chrY coverage in males, but it re-imports the false chrY reads of female libraries on GRCh38 and its effect outside chrX PAR/chrY was not measured (it changes the fate of every unliftable read genome-wide). A full fix needs a re-run of the levioSAM2 lift (not of the mapping) for all libraries with the patched chains; that re-run was not done here — only the reads aligned to the T2T chrX PAR1 were re-lifted.

Files: `cov_dedup_sensitivity.tsv`, `cov_dedup_sensitivity_summary.tsv`, `cov_dedup_sensitivity_values.tsv`, `cov_dedup_readlen.tsv`, `cov_par_chrY_read_fate.tsv`, `cov_par_chrY_chain_content.tsv`, `cov_par_chrY_mechanisms.tsv`, `cov_sex_metrics_by_arm.tsv`, `cov_par_fix_test.tsv`, `cov_par_fix_test_summary.tsv`, `cov_par_fix_relift_check.tsv`, `cov_par_chain_target_side.tsv`.

