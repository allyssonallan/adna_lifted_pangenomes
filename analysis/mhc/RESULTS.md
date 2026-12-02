# MHC track — results

Question: *do we gain anything in the chr6 MHC by mapping ancient reads to T2T-CHM13 or T2T-CN1 first and lifting to GRC (levioSAM2, aDNA wrapper), versus mapping to GRC directly; and is CN1 better than CHM13?*

All statistics below are over the **24 primary libraries** (23 Lindo Prince Rupert Harbour exome captures + Enoque65 shotgun). Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports) are a **sensitivity arm only** and are reported separately in §8. Filters in every arm: primary alignments, MAPQ ≥ 25, duplicates removed with `samtools markdup` (the `prep` filter of `12_call_variants.py`); no depth reduction, no subsampling. Paired cells read: median per-library relative difference [bootstrap 95% CI of the median]; Wilcoxon signed-rank p; libraries improved/worse/tied.

**Declared deviations.** (1) CN1 gene models are *not* the pack models: the pack's CN1 `cds_named.bed` has 143 CDS gene names in the interval (87 of them `mrna-`/`LOC`/`Unknown` placeholders) against 181 in GENCODE v35, and carries a named CDS model for only 9 of the requested genes (HLA-DRA, -DRB1, -DRB3, -DQA1, -DPA1, -DMA, -DOB, C4B, CFB; none for HLA-A, -B, -C, -E, -F, -G, -DRB4, -DRB5, -DQA2, -DQB1, -DQB2, -DPB1, -DMB, -DOA, MICA/B, TAP1/2, C4A, CYP21A2, TNXB, C2, TNF, LTA [list completed on 2 December 2026 after review: 24 genes, not 18]), so all CN1 models are my own Liftoff projection of the GRCh38 GENCODE v35 models; four CHM13 models with missing/truncated CDS in the pack (HLA-DRB1, PRRC2A, VPS52, ZKSCAN8) were replaced the same way. (2) The locus labelled `HLA-DRB5` in the CHM13 pack annotation is renamed `HLA-DRB3` (RefSeq mRNA evidence, §1). (3) The CN1 MHC interval is the pack's approximate projection. Per-gene numbers on CN1 are therefore **provisional** to the extent that they depend on projected gene boundaries; whole-interval and GRC-coordinate numbers are not affected.

## Verdict (E)

1. **After the lift to GRC there is no useful gain in the MHC.** Confident deduplicated reads in the whole interval, lifted versus direct: CHM13→hs37d5 +0.021% (pooled +171 of 895,368 reads; 16/24 libraries up), CN1→hs37d5 **-0.287%** (-2,964 reads; 23/24 libraries down), CHM13→GRCh38 +0.294% (+2,502 reads; 23/24 up), CN1→GRCh38 -0.005% (-566 reads; 10 up / 12 down, p=0.153). Over CDS the same comparisons give +0.021%, -0.224%, +0.170% and -0.092%. The largest positive effect (CHM13→GRCh38) is a third of one percent and is consistent across libraries, but it is small; both CN1 lifts are null-to-negative.
2. **Why the lift cannot gain here.** The levioSAM2 defer-target BED covers 91.7% of the hs37d5 MHC, so on hs37d5 almost every read is replaced by its direct-hs37d5 record and lifted ≈ direct by construction. On GRCh38 the BED covers only 5.0% of the interval, but that part is exactly the polymorphic class I/II exons (HLA-DRB1 100%, HLA-DQA1 98%, HLA-DQB1 96%, HLA-C 69%, HLA-B 62% of CDS). Reads that the T2T reference places in sequence with no GRC counterpart (commit-source BED: all of CN1 HLA-DRB3 CDS, 46% of CN1 HLA-DRB1 CDS) are committed as unliftable and become unmapped: 4,224 of the 4,585 reads lost by CN1→GRCh38 and 4,223 of the 4,350 lost by CN1→hs37d5 end up unmapped although direct GRC mapping places them confidently.
3. **Natively (before the lift) CHM13 does gain, CN1 does not.** CHM13 versus direct GRCh38: reads +0.83% (23/24 libraries), bases ≥1× +0.87%, class II reads +2.22%, non-damage mismatch rate on the same reads -6.6% (24/24). CN1 versus GRCh38: reads +0.10% (15 up / 9 down), CDS reads -0.17%, mismatch rate **+5.8%** (worse in 21/24). CN1 versus CHM13: reads -0.72% (24/24 libraries lower), mismatch rate +15.7% (24/24 worse). This is the opposite of the genome-wide ranking in FULL_RUN.md (CN1 best): in the MHC, CN1 is the worst-fitting of the four references for these libraries and CHM13 the best.
4. **The native gain is haplotype matching, concentrated in a few genes.** Pooled confident deduplicated CDS reads, direct GRCh38 → CHM13 / CN1: HLA-DQA1 275 → 937 / 275; HLA-DQB1 837 → 1435 / 787; HLA-C 1507 → 2392 / 2555; HLA-A 2048 → 2421 / 1018; HLA-B 2698 → 2385 / 2592; HLA-DRB3 (absent from GRC) 1275 / 1068; HLA-DRB5 (GRC only) 402. The CN1 loss at HLA-A is competition from an extra HLA-A-like copy inside a CN1-specific 65.7-kb insertion (§6). None of the DQA1/DQB1/DRB3 gain survives the lift (lifted arms: HLA-DQA1 275, HLA-DQB1 830). C4A/C4B stay unresolvable in every arm (2–4 and 8–8 confident CDS reads pooled over 24 libraries).
5. **Reference choice changes the HLA-DQA1 Table 4 conclusion (D).** At the two 5′UTR SNPs that did not replicate on hs37d5, pooled derived-read fraction (MAPQ ≥ 25, deduplicated) is 0.60 and 0.61 on hs37d5 but **0.99 and 0.98 on CHM13**, whose DQA1 allele carries the derived base at 8 of the 9 sites. `chm13_to_hs37d5`, `cn1_to_hs37d5` and native CN1 return exactly the hs37d5 counts. See §7.
6. **Follow-up (§10): the gain can be carried into GRC coordinates by removing the defer-target BED, at a cost.** Re-lifting the CHM13 MHC reads without the BED raises confident reads by +0.87% (hdist:5) and +1.10% (hdist:15) over direct GRCh38 and HLA-DQA1 CDS reads from 275 to 707 / 887 (native CHM13 937); the gained reads carry 1.9% / 2.8% non-damage mismatches against GRC (retained reads 0.21%) and 1,040 / 1,402 of them conflict with a confident direct-GRC placement.

## 1. What each reference carries in the MHC

| build   |   mhc_start |   mhc_end |   MHC bp |   class I bp |   class III bp |   class II bp |   CDS genes |   CDS bp (per-gene sum) |
|:--------|------------:|----------:|---------:|-------------:|---------------:|--------------:|------------:|------------------------:|
| hs37d5  |    28477797 |  33448354 |  4970557 |      3018941 |         695106 |       1256510 |         181 |                  286345 |
| grch38  |    28510020 |  33480577 |  4970557 |      3018941 |         695106 |       1256510 |         181 |                  286270 |
| chm13   |    28381448 |  33301940 |  4920492 |      3000609 |         695208 |       1224675 |         181 |                  286962 |
| cn1     |    28553374 |  33539683 |  4986309 |      3067382 |         688568 |       1230359 |         181 |                  284354 |

Sub-regions tile the interval: class I = MHC start → *MCCD1* start (extended + classical class I); class III = *MCCD1* start → *NOTCH4* end; class II = *NOTCH4* end → MHC end. 180 CDS genes are shared by name across the four annotations; the 181st is HLA-DRB5 (GRC) or HLA-DRB3 (T2T).

**HLA-DRB haplotype and C4.** Best (primary) minimap2 `-x splice` alignment of each RefSeq mRNA to the MHC window; identity over the alignment block (edit distance; chr6 span):

| RefSeq mRNA   | hs37d5                           | grch38                           | chm13                             | cn1                               |
|:--------------|:---------------------------------|:---------------------------------|:----------------------------------|:----------------------------------|
| HLA-DRB1      | 1.000 (NM=0; 32546552-32557625)  | 1.000 (NM=0; 32578775-32589848)  | 0.953 (NM=57; 32345233-32422414)  | 0.954 (NM=56; 32576625-32653842)  |
| HLA-DRB3      | 0.944 (NM=69; 32546546-32557625) | 0.944 (NM=69; 32578769-32589848) | 0.987 (NM=16; 32345227-32358367)  | 0.986 (NM=17; 32576619-32589770)  |
| HLA-DRB4      | 0.919 (NM=95; 32520507-32557582) | 0.919 (NM=95; 32552730-32589805) | 0.935 (NM=77; 32383311-32422371)  | 0.932 (NM=80; 32614702-32653799)  |
| HLA-DRB5      | 1.000 (NM=0; 32485130-32498064)  | 1.000 (NM=0; 32517353-32530287)  | 0.916 (NM=106; 32345160-32422371) | 0.919 (NM=102; 32576552-32653799) |
| C4A           | 1.000 (NM=0; 31949834-31970458)  | 1.000 (NM=0; 31982057-32002681)  | 0.999 (NM=3; 31835263-31855887)   | 1.000 (NM=2; 32073860-32094484)   |
| C4B           | 1.000 (NM=0; 31982572-32003195)  | 1.000 (NM=0; 32014795-32035418)  | 0.999 (NM=4; 31868001-31888625)   | 1.000 (NM=1; 32106597-32120853)   |

* hs37d5 and GRCh38 (identical MHC sequence, PGF haplotype): **HLA-DRB1 + HLA-DRB5** (+ DRB6, DRB9 pseudogenes) — a DR51 haplotype. No DRB3, no DRB4.
* CHM13 and CN1: **HLA-DRB1 + HLA-DRB3** — a DR52 haplotype (DRB3 mRNA 98.6–98.7% identical; DRB5 mRNA ≤ 92.3%; the best DRB1/DRB4/DRB5 mRNA alignments on these references are chimeric across the DRB3 and DRB1 loci). The CHM13 GENCODE CAT/Liftoff and RefSeq-Liftoff annotations label the DRB3 locus `HLA-DRB5`; the CN1 annotation labels it HLA-DRB3. HLA-DRB6 lifts over at 44% coverage in both (absent as such).
* **No reference carries HLA-DRB4** (DR53 haplotypes: DRB1\*04/\*07/\*09). Reads from DRB4-bearing individuals have no cognate locus in any arm.
* All four references carry two C4 modules, C4A-like then C4B-like (edit distance 0–4 for the cognate mRNA, 12–15 for the other). The CN1 C4B is the short form (14.3 kb vs 20.6 kb).

**Fraction of the MHC inside the levioSAM2 BEDs** (defer-target = target-side regions where lifted reads are always discarded in favour of the direct-GRC record; commit-source = T2T-side sequence without a GRC counterpart, reads there are committed as unliftable):

| bed           | lift            |   MHC % |   CDS % |   class I % |   class III % |   class II % |
|:--------------|:----------------|--------:|--------:|------------:|--------------:|-------------:|
| commit_source | chm13_to_grch38 |     0.9 |     0.3 |         0   |           0   |          3.6 |
| commit_source | chm13_to_hs37d5 |     0.5 |     0   |         0   |           0   |          2.2 |
| commit_source | cn1_to_grch38   |     3   |     0.4 |         2.1 |           0   |          6.8 |
| commit_source | cn1_to_hs37d5   |     3   |     0.4 |         2.1 |           0   |          6.8 |
| defer_target  | chm13_to_grch38 |     5   |     2   |         3.1 |           0.6 |         11.8 |
| defer_target  | chm13_to_hs37d5 |    91.7 |    91.4 |        93.3 |          87.5 |         90.1 |
| defer_target  | cn1_to_grch38   |     5   |     2   |         3.1 |           0.6 |         11.8 |
| defer_target  | cn1_to_hs37d5   |    91.7 |    91.4 |        93.3 |          87.5 |         90.1 |

## 2. A. Confident reads, breadth and depth by arm

Sums over the 24 primary libraries (per-library values: `mhc_region_by_arm.tsv`).

| region   | arm             |   confident dedup reads (sum) |   bases ≥1× (sum) |   bases ≥3× (sum) |   mean depth (median of libraries) |   MAPQ<25 fraction (pooled) |
|:---------|:----------------|------------------------------:|------------------:|------------------:|-----------------------------------:|----------------------------:|
| MHC      | hs37d5          |                       895,368 |        11,725,263 |         5,104,838 |                              0.241 |                      0.1401 |
| MHC      | chm13_to_hs37d5 |                       895,539 |        11,728,232 |         5,106,484 |                              0.241 |                      0.1398 |
| MHC      | cn1_to_hs37d5   |                       892,404 |        11,691,068 |         5,091,031 |                              0.24  |                      0.1369 |
| MHC      | grch38          |                       895,369 |        11,725,219 |         5,104,833 |                              0.241 |                      0.1401 |
| MHC      | chm13_to_grch38 |                       897,871 |        11,745,661 |         5,113,294 |                              0.241 |                      0.1365 |
| MHC      | cn1_to_grch38   |                       894,803 |        11,711,692 |         5,098,881 |                              0.241 |                      0.1347 |
| MHC      | chm13           |                       903,704 |        11,837,471 |         5,150,676 |                              0.246 |                      0.1345 |
| MHC      | cn1             |                       896,839 |        11,792,614 |         5,123,324 |                              0.24  |                      0.1403 |
| MHC_CDS  | hs37d5          |                       567,135 |         3,578,391 |         2,404,884 |                              1.938 |                      0.1306 |
| MHC_CDS  | chm13_to_hs37d5 |                       567,270 |         3,581,539 |         2,406,102 |                              1.938 |                      0.1303 |
| MHC_CDS  | cn1_to_hs37d5   |                       565,674 |         3,573,854 |         2,401,029 |                              1.933 |                      0.1275 |
| MHC_CDS  | grch38          |                       566,859 |         3,577,603 |         2,404,364 |                              1.939 |                      0.1307 |
| MHC_CDS  | chm13_to_grch38 |                       567,819 |         3,581,795 |         2,407,173 |                              1.942 |                      0.1279 |
| MHC_CDS  | cn1_to_grch38   |                       566,142 |         3,574,448 |         2,402,246 |                              1.938 |                      0.1265 |
| MHC_CDS  | chm13           |                       571,853 |         3,609,461 |         2,429,426 |                              1.948 |                      0.1249 |
| MHC_CDS  | cn1             |                       566,154 |         3,567,288 |         2,401,387 |                              1.95  |                      0.1289 |
| classI   | hs37d5          |                       413,358 |         6,067,623 |         2,386,373 |                              0.191 |                      0.086  |
| classI   | chm13_to_hs37d5 |                       413,463 |         6,068,737 |         2,386,788 |                              0.191 |                      0.0856 |
| classI   | cn1_to_hs37d5   |                       412,035 |         6,056,827 |         2,380,689 |                              0.191 |                      0.0824 |
| classI   | grch38          |                       413,359 |         6,067,611 |         2,386,373 |                              0.191 |                      0.086  |
| classI   | chm13_to_grch38 |                       415,731 |         6,084,998 |         2,394,335 |                              0.192 |                      0.08   |
| classI   | cn1_to_grch38   |                       413,862 |         6,071,137 |         2,386,629 |                              0.191 |                      0.0779 |
| classI   | chm13           |                       415,078 |         6,069,530 |         2,396,417 |                              0.193 |                      0.0802 |
| classI   | cn1             |                       413,159 |         6,093,968 |         2,397,836 |                              0.188 |                      0.0864 |
| classIII | hs37d5          |                       277,019 |         2,972,835 |         1,552,650 |                              0.481 |                      0.2389 |
| classIII | chm13_to_hs37d5 |                       277,154 |         2,977,125 |         1,554,070 |                              0.482 |                      0.2386 |
| classIII | cn1_to_hs37d5   |                       277,624 |         2,984,881 |         1,556,491 |                              0.483 |                      0.2375 |
| classIII | grch38          |                       277,020 |         2,972,864 |         1,552,645 |                              0.481 |                      0.2388 |
| classIII | chm13_to_grch38 |                       277,470 |         2,980,273 |         1,555,097 |                              0.482 |                      0.238  |
| classIII | cn1_to_grch38   |                       277,871 |         2,987,874 |         1,557,677 |                              0.483 |                      0.237  |
| classIII | chm13           |                       278,828 |         2,994,354 |         1,564,870 |                              0.484 |                      0.2342 |
| classIII | cn1             |                       276,356 |         2,969,280 |         1,548,160 |                              0.486 |                      0.2404 |
| classII  | hs37d5          |                       204,991 |         2,684,805 |         1,165,815 |                              0.219 |                      0.0539 |
| classII  | chm13_to_hs37d5 |                       204,922 |         2,682,370 |         1,165,626 |                              0.219 |                      0.0536 |
| classII  | cn1_to_hs37d5   |                       202,745 |         2,649,360 |         1,153,851 |                              0.217 |                      0.0454 |
| classII  | grch38          |                       204,990 |         2,684,744 |         1,165,815 |                              0.219 |                      0.0539 |
| classII  | chm13_to_grch38 |                       204,670 |         2,680,390 |         1,163,862 |                              0.218 |                      0.049  |
| classII  | cn1_to_grch38   |                       203,070 |         2,652,681 |         1,154,575 |                              0.217 |                      0.0445 |
| classII  | chm13           |                       209,798 |         2,773,587 |         1,189,389 |                              0.229 |                      0.0475 |
| classII  | cn1             |                       207,324 |         2,729,366 |         1,177,328 |                              0.225 |                      0.0516 |

**Lifted versus direct on the same GRC build** (positive = lifted arm higher):

| region   | metric                | chm13_to_hs37d5 vs hs37d5                | cn1_to_hs37d5 vs hs37d5                  | chm13_to_grch38 vs grch38                | cn1_to_grch38 vs grch38                  |
|:---------|:----------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|
| MHC      | confident dedup reads | +0.02% [+0.00, +0.03]; p=0.003; 16/2/6   | -0.29% [-0.36, -0.26]; p=2.7e-05; 0/23/1 | +0.29% [+0.26, +0.34]; p=2.7e-05; 23/0/1 | -0.00% [-0.06, +0.02]; p=0.153; 10/12/2  |
| MHC      | bases ≥1×             | +0.03% [+0.00, +0.05]; p=0.005; 16/4/4   | -0.26% [-0.30, -0.22]; p=2.7e-05; 0/23/1 | +0.17% [+0.11, +0.23]; p=2.7e-05; 23/0/1 | -0.07% [-0.15, -0.03]; p=0.003; 6/17/1   |
| MHC      | bases ≥3×             | +0.01% [+0.00, +0.03]; p=0.002; 15/2/7   | -0.25% [-0.32, -0.19]; p=4.6e-05; 1/21/2 | +0.20% [+0.10, +0.27]; p=4.0e-05; 22/0/2 | -0.07% [-0.14, +0.02]; p=0.014; 7/16/1   |
| MHC      | mean depth            | +0.02% [+0.00, +0.03]; p=0.001; 17/3/4   | -0.28% [-0.35, -0.26]; p=2.7e-05; 0/23/1 | +0.26% [+0.21, +0.29]; p=2.7e-05; 23/0/1 | -0.04% [-0.09, -0.01]; p=0.004; 5/18/1   |
| MHC_CDS  | confident dedup reads | +0.02% [+0.00, +0.03]; p=2.9e-04; 17/1/6 | -0.22% [-0.26, -0.20]; p=4.0e-05; 0/22/2 | +0.17% [+0.15, +0.19]; p=4.0e-05; 22/0/2 | -0.09% [-0.14, -0.03]; p=5.0e-04; 4/18/2 |
| MHC_CDS  | bases ≥1×             | +0.09% [+0.06, +0.10]; p=2.0e-04; 18/0/6 | -0.12% [-0.17, -0.07]; p=7.0e-05; 2/20/2 | +0.11% [+0.05, +0.16]; p=1.2e-04; 19/2/3 | -0.08% [-0.12, -0.04]; p=0.002; 4/19/1   |
| MHC_CDS  | bases ≥3×             | +0.00% [+0.00, +0.06]; p=0.006; 13/3/8   | -0.13% [-0.23, -0.08]; p=1.6e-04; 2/19/3 | +0.08% [+0.03, +0.17]; p=1.9e-04; 18/2/4 | -0.10% [-0.12, +0.02]; p=0.027; 9/14/1   |
| MHC_CDS  | mean depth            | +0.03% [+0.01, +0.04]; p=1.6e-04; 18/1/5 | -0.21% [-0.23, -0.15]; p=4.0e-05; 0/22/2 | +0.14% [+0.13, +0.16]; p=4.0e-05; 22/0/2 | -0.06% [-0.12, -0.02]; p=4.2e-04; 4/19/1 |

**Native T2T versus direct GRC, and CN1 versus CHM13** (interval sizes differ slightly between builds, §1):

| region   | metric                | chm13 vs hs37d5                          | cn1 vs hs37d5                            | chm13 vs grch38                          | cn1 vs grch38                            | cn1 vs chm13                             |
|:---------|:----------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|
| MHC      | confident dedup reads | +0.84% [+0.75, +0.95]; p=2.7e-05; 23/0/1 | +0.09% [-0.01, +0.25]; p=0.007; 15/9/0   | +0.83% [+0.75, +0.91]; p=2.7e-05; 23/0/1 | +0.10% [-0.01, +0.25]; p=0.007; 15/9/0   | -0.72% [-0.84, -0.51]; p=1.8e-05; 0/24/0 |
| MHC      | bases ≥1×             | +0.87% [+0.72, +1.02]; p=1.2e-07; 24/0/0 | +0.43% [+0.24, +0.64]; p=4.4e-05; 22/2/0 | +0.87% [+0.73, +1.02]; p=1.2e-07; 24/0/0 | +0.43% [+0.24, +0.66]; p=4.4e-05; 22/2/0 | -0.48% [-0.61, -0.22]; p=3.2e-04; 5/19/0 |
| MHC      | bases ≥3×             | +0.89% [+0.59, +1.00]; p=4.6e-05; 21/2/1 | +0.17% [+0.08, +0.41]; p=0.007; 17/6/1   | +0.89% [+0.59, +1.00]; p=4.6e-05; 21/2/1 | +0.17% [+0.12, +0.41]; p=0.007; 17/6/1   | -0.59% [-0.77, -0.34]; p=7.2e-05; 2/21/1 |
| MHC      | mean depth            | +1.91% [+1.81, +2.04]; p=1.2e-07; 24/0/0 | -0.13% [-0.28, -0.02]; p=0.013; 5/19/0   | +1.91% [+1.81, +2.04]; p=1.2e-07; 24/0/0 | -0.13% [-0.28, -0.02]; p=0.013; 5/19/0   | -2.01% [-2.14, -1.84]; p=1.2e-07; 0/24/0 |
| MHC_CDS  | confident dedup reads | +0.76% [+0.63, +0.82]; p=3.1e-05; 22/1/1 | -0.20% [-0.40, -0.13]; p=9.6e-05; 2/22/0 | +0.80% [+0.66, +0.88]; p=3.1e-05; 22/1/1 | -0.17% [-0.30, -0.07]; p=2.1e-04; 3/20/1 | -0.96% [-1.05, -0.85]; p=2.3e-05; 1/23/0 |
| MHC_CDS  | bases ≥1×             | +0.90% [+0.72, +0.96]; p=2.3e-05; 23/1/0 | -0.31% [-0.40, -0.20]; p=2.4e-07; 1/23/0 | +0.91% [+0.74, +0.98]; p=3.6e-07; 23/1/0 | -0.30% [-0.38, -0.17]; p=2.1e-05; 1/23/0 | -1.18% [-1.25, -1.03]; p=2.4e-07; 1/23/0 |
| MHC_CDS  | bases ≥3×             | +1.02% [+0.77, +1.08]; p=4.0e-05; 22/1/1 | -0.14% [-0.26, -0.00]; p=0.041; 5/17/2   | +1.04% [+0.77, +1.12]; p=4.0e-05; 22/1/1 | -0.12% [-0.24, +0.00]; p=0.069; 6/16/2   | -1.12% [-1.28, -0.78]; p=3.5e-05; 1/22/1 |
| MHC_CDS  | mean depth            | +0.61% [+0.43, +0.70]; p=3.6e-07; 23/1/0 | +0.49% [+0.37, +0.59]; p=1.2e-07; 24/0/0 | +0.62% [+0.43, +0.68]; p=3.6e-07; 23/1/0 | +0.50% [+0.37, +0.61]; p=1.2e-07; 24/0/0 | -0.05% [-0.14, +0.04]; p=0.007; 8/16/0   |

**By sub-region, confident deduplicated reads:**

| region       | metric   | chm13_to_hs37d5 vs hs37d5                | cn1_to_hs37d5 vs hs37d5                  | chm13_to_grch38 vs grch38                | cn1_to_grch38 vs grch38                  | chm13 vs grch38                          | cn1 vs grch38                            | cn1 vs chm13                             |
|:-------------|:---------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|
| classI       | reads    | +0.03% [+0.00, +0.04]; p=0.003; 16/2/6   | -0.23% [-0.39, -0.16]; p=3.3e-05; 1/22/1 | +0.58% [+0.53, +0.64]; p=2.7e-05; 23/0/1 | +0.20% [+0.06, +0.32]; p=0.006; 18/4/2   | +0.31% [+0.21, +0.42]; p=1.1e-04; 20/3/1 | -0.00% [-0.24, +0.23]; p=0.951; 11/12/1  | -0.52% [-0.58, -0.19]; p=0.002; 6/18/0   |
| classIII     | reads    | +0.04% [+0.02, +0.06]; p=1.3e-04; 19/0/5 | +0.23% [+0.18, +0.26]; p=2.7e-05; 23/0/1 | +0.16% [+0.14, +0.18]; p=3.9e-05; 22/0/2 | +0.31% [+0.29, +0.37]; p=2.7e-05; 23/0/1 | +0.60% [+0.47, +0.68]; p=4.0e-05; 22/0/2 | -0.21% [-0.34, -0.11]; p=5.2e-04; 5/18/1 | -0.79% [-0.94, -0.63]; p=5.3e-05; 1/21/2 |
| classII      | reads    | -0.03% [-0.04, -0.01]; p=1.8e-04; 0/18/6 | -1.11% [-1.17, -0.94]; p=2.7e-05; 0/23/1 | -0.12% [-0.20, -0.06]; p=4.7e-04; 3/18/3 | -0.95% [-1.03, -0.75]; p=2.7e-05; 0/23/1 | +2.22% [+1.90, +2.40]; p=4.3e-05; 22/1/1 | +0.90% [+0.48, +1.33]; p=9.8e-04; 19/3/2 | -1.14% [-1.43, -0.90]; p=2.7e-05; 0/23/1 |
| classI_CDS   | reads    | +0.02% [+0.00, +0.03]; p=6.0e-04; 15/0/9 | -0.25% [-0.30, -0.20]; p=6.9e-05; 1/20/3 | +0.41% [+0.33, +0.48]; p=4.0e-05; 22/0/2 | +0.03% [-0.02, +0.28]; p=0.581; 13/9/2   | +0.53% [+0.38, +0.62]; p=7.6e-05; 21/2/1 | -0.19% [-0.48, -0.10]; p=0.002; 4/19/1   | -0.82% [-0.99, -0.68]; p=3.3e-05; 1/22/1 |
| classIII_CDS | reads    | +0.05% [+0.01, +0.07]; p=1.9e-04; 18/0/6 | +0.04% [+0.00, +0.08]; p=4.3e-04; 16/0/8 | +0.09% [+0.06, +0.12]; p=1.3e-04; 19/0/5 | +0.09% [+0.04, +0.13]; p=2.9e-04; 17/0/7 | +0.58% [+0.51, +0.67]; p=4.0e-05; 22/0/2 | -0.25% [-0.28, -0.17]; p=4.0e-05; 0/22/2 | -0.84% [-0.99, -0.67]; p=4.0e-05; 0/22/2 |
| classII_CDS  | reads    | -0.01% [-0.02, +0.00]; p=0.001; 0/13/11  | -0.66% [-0.76, -0.59]; p=4.0e-05; 0/22/2 | -0.10% [-0.17, +0.00]; p=7.1e-04; 3/16/5 | -0.67% [-0.75, -0.61]; p=4.0e-05; 0/22/2 | +1.46% [+1.06, +1.85]; p=4.0e-05; 21/2/1 | +0.17% [-0.26, +0.50]; p=0.315; 13/10/1  | -1.31% [-1.65, -0.99]; p=3.1e-05; 1/22/1 |

Reading: on hs37d5 both lifts change the read count by less than 0.3% in every sub-region except class II for CN1 (about −1.1%, 23/24 libraries lower). On GRCh38 the CHM13 lift adds ~0.6% in class I and ~0.16% in class III and loses ~0.1% in class II; the CN1 lift adds 0.2–0.3% in class I/III and loses ~1% in class II. Natively CHM13 is higher than GRCh38 in all three sub-regions (class II +2.2%); CN1 is higher only in class II (+0.9%) and lower over CDS.

## 3. A. Per gene (CDS)

Confident deduplicated reads assigned to the gene's CDS, summed over the 24 primary libraries; the last five columns give the number of libraries in which the first-named arm has more (↑) or fewer (↓) reads. `absent` = gene not in that reference. Bases ≥1×/≥3×, mean depth, MAPQ<25 fraction and mismatches per gene and library are in `mhc_gene_by_arm.tsv` (181 CDS genes plus non-coding genes), paired statistics in `mhc_paired_stats.tsv` (`unit = gene_cds:<gene>`).

| gene     | hs37d5   | chm13_to_hs37d5   | cn1_to_hs37d5   | grch38   | chm13_to_grch38   | cn1_to_grch38   | chm13   | cn1    | libs: chm13_to_grch38 vs grch38   | libs: cn1_to_grch38 vs grch38   | libs: chm13 vs grch38   | libs: cn1 vs grch38   | libs: cn1 vs chm13   |
|:---------|:---------|:------------------|:----------------|:---------|:------------------|:----------------|:--------|:-------|:----------------------------------|:--------------------------------|:------------------------|:----------------------|:---------------------|
| HLA-A    | 2,048    | 2,095             | 1,390           | 2,048    | 2,447             | 1,465           | 2,421   | 1,018  | 20↑/0↓                            | 3↑/17↓                          | 19↑/3↓                  | 1↑/22↓                | 0↑/23↓               |
| HLA-B    | 2,698    | 2,700             | 2,697           | 2,698    | 2,695             | 2,683           | 2,385   | 2,592  | 4↑/6↓                             | 2↑/8↓                           | 2↑/20↓                  | 5↑/15↓                | 17↑/5↓               |
| HLA-C    | 1,507    | 1,507             | 1,494           | 1,507    | 1,618             | 1,646           | 2,392   | 2,555  | 15↑/0↓                            | 17↑/0↓                          | 20↑/0↓                  | 22↑/0↓                | 15↑/5↓               |
| HLA-E    | 2,961    | 2,961             | 2,961           | 2,961    | 2,988             | 3,021           | 2,985   | 3,010  | 12↑/0↓                            | 15↑/0↓                          | 11↑/1↓                  | 14↑/1↓                | 9↑/4↓                |
| HLA-F    | 3,729    | 3,729             | 3,729           | 3,729    | 3,755             | 3,771           | 3,748   | 3,752  | 10↑/0↓                            | 15↑/0↓                          | 9↑/4↓                   | 11↑/2↓                | 8↑/3↓                |
| HLA-G    | 3,107    | 3,107             | 3,107           | 3,107    | 3,150             | 3,175           | 3,092   | 3,099  | 10↑/1↓                            | 11↑/0↓                          | 6↑/12↓                  | 6↑/12↓                | 8↑/5↓                |
| HLA-DRA  | 1,482    | 1,482             | 1,482           | 1,482    | 1,482             | 1,482           | 1,479   | 1,482  | 0↑/0↓                             | 0↑/0↓                           | 0↑/3↓                   | 0↑/0↓                 | 3↑/0↓                |
| HLA-DRB1 | 1,446    | 1,443             | 821             | 1,446    | 1,229             | 818             | 1,499   | 1,152  | 0↑/19↓                            | 0↑/21↓                          | 11↑/10↓                 | 4↑/18↓                | 2↑/21↓               |
| HLA-DRB3 | absent   | absent            | absent          | absent   | absent            | absent          | 1,275   | 1,068  | n/a                               | n/a                             | n/a                     | n/a                   | 4↑/18↓               |
| HLA-DRB4 | absent   | absent            | absent          | absent   | absent            | absent          | absent  | absent | n/a                               | n/a                             | n/a                     | n/a                   | n/a                  |
| HLA-DRB5 | 402      | 380               | 136             | 402      | 319               | 90              | absent  | absent | 0↑/16↓                            | 0↑/20↓                          | n/a                     | n/a                   | n/a                  |
| HLA-DQA1 | 275      | 275               | 275             | 275      | 275               | 275             | 937     | 275    | 0↑/0↓                             | 0↑/0↓                           | 22↑/1↓                  | 0↑/0↓                 | 1↑/22↓               |
| HLA-DQA2 | 1,181    | 1,181             | 1,181           | 1,181    | 1,280             | 1,181           | 1,176   | 1,181  | 18↑/0↓                            | 0↑/0↓                           | 9↑/8↓                   | 0↑/0↓                 | 8↑/9↓                |
| HLA-DQB1 | 837      | 837               | 829             | 837      | 830               | 829             | 1,435   | 787    | 0↑/5↓                             | 0↑/5↓                           | 22↑/0↓                  | 3↑/11↓                | 0↑/22↓               |
| HLA-DQB2 | 1,737    | 1,737             | 1,739           | 1,737    | 1,751             | 1,763           | 1,739   | 1,741  | 10↑/0↓                            | 8↑/0↓                           | 9↑/9↓                   | 7↑/4↓                 | 9↑/10↓               |
| HLA-DPA1 | 1,741    | 1,741             | 1,741           | 1,741    | 1,741             | 1,741           | 1,741   | 1,741  | 0↑/0↓                             | 0↑/0↓                           | 0↑/0↓                   | 0↑/0↓                 | 0↑/0↓                |
| HLA-DPB1 | 1,702    | 1,702             | 1,684           | 1,702    | 1,724             | 1,692           | 1,681   | 1,655  | 10↑/1↓                            | 2↑/7↓                           | 4↑/7↓                   | 1↑/15↓                | 1↑/11↓               |
| HLA-DMA  | 1,430    | 1,430             | 1,430           | 1,430    | 1,430             | 1,430           | 1,431   | 1,430  | 0↑/0↓                             | 0↑/0↓                           | 1↑/0↓                   | 0↑/0↓                 | 0↑/1↓                |
| HLA-DMB  | 1,021    | 1,021             | 1,021           | 1,021    | 1,021             | 1,021           | 1,021   | 1,021  | 0↑/0↓                             | 0↑/0↓                           | 0↑/0↓                   | 0↑/0↓                 | 0↑/0↓                |
| HLA-DOA  | 1,445    | 1,445             | 1,445           | 1,445    | 1,445             | 1,445           | 1,456   | 1,445  | 0↑/0↓                             | 0↑/0↓                           | 5↑/0↓                   | 0↑/0↓                 | 0↑/5↓                |
| HLA-DOB  | 508      | 508               | 508             | 508      | 508               | 508             | 512     | 508    | 0↑/0↓                             | 0↑/0↓                           | 2↑/0↓                   | 0↑/0↓                 | 0↑/2↓                |
| MICA     | 1,457    | 1,457             | 1,457           | 1,457    | 1,458             | 1,463           | 1,418   | 1,320  | 1↑/0↓                             | 5↑/0↓                           | 1↑/13↓                  | 0↑/17↓                | 0↑/14↓               |
| MICB     | 1,938    | 1,938             | 1,938           | 1,938    | 1,946             | 1,946           | 1,940   | 1,755  | 6↑/0↓                             | 6↑/0↓                           | 9↑/5↓                   | 1↑/19↓                | 1↑/20↓               |
| TAP1     | 5,101    | 5,101             | 5,101           | 5,101    | 5,101             | 5,101           | 5,112   | 5,101  | 0↑/0↓                             | 0↑/0↓                           | 6↑/0↓                   | 0↑/0↓                 | 0↑/6↓                |
| TAP2     | 5,041    | 5,041             | 5,041           | 5,041    | 5,041             | 5,041           | 5,042   | 5,041  | 0↑/0↓                             | 0↑/0↓                           | 2↑/1↓                   | 0↑/0↓                 | 1↑/2↓                |
| C4A      | 3        | 3                 | 4               | 3        | 3                 | 4               | 2       | 4      | 0↑/0↓                             | 1↑/0↓                           | 0↑/1↓                   | 1↑/0↓                 | 1↑/0↓                |
| C4B      | 8        | 8                 | 8               | 8        | 8                 | 8               | 8       | 8      | 0↑/0↓                             | 0↑/0↓                           | 0↑/0↓                   | 0↑/0↓                 | 0↑/0↓                |
| CYP21A2  | 1,032    | 1,038             | 1,053           | 1,032    | 1,041             | 1,071           | 1,183   | 885    | 7↑/0↓                             | 12↑/0↓                          | 13↑/4↓                  | 2↑/18↓                | 1↑/18↓               |
| TNXB     | 17,405   | 17,425            | 17,414          | 17,407   | 17,455            | 17,426          | 17,832  | 17,117 | 15↑/0↓                            | 8↑/0↓                           | 21↑/0↓                  | 1↑/19↓                | 0↑/21↓               |
| C2       | 1,388    | 1,388             | 1,388           | 1,388    | 1,388             | 1,388           | 1,391   | 1,398  | 0↑/0↓                             | 0↑/0↓                           | 3↑/0↓                   | 7↑/0↓                 | 6↑/0↓                |
| CFB      | 6,195    | 6,195             | 6,195           | 6,195    | 6,195             | 6,195           | 6,194   | 6,194  | 0↑/0↓                             | 0↑/0↓                           | 0↑/1↓                   | 0↑/1↓                 | 0↑/0↓                |
| TNF      | 1,430    | 1,430             | 1,430           | 1,430    | 1,430             | 1,430           | 1,432   | 1,430  | 0↑/0↓                             | 0↑/0↓                           | 1↑/0↓                   | 0↑/0↓                 | 0↑/1↓                |
| LTA      | 1,525    | 1,525             | 1,525           | 1,525    | 1,525             | 1,526           | 1,523   | 1,525  | 0↑/0↓                             | 1↑/0↓                           | 0↑/1↓                   | 1↑/1↓                 | 2↑/0↓                |

CDS bases covered ≥1× (sum over 24 libraries):

| gene     | hs37d5   | chm13_to_hs37d5   | cn1_to_hs37d5   | grch38   | chm13_to_grch38   | cn1_to_grch38   | chm13   | cn1     |
|:---------|:---------|:------------------|:----------------|:---------|:------------------|:----------------|:--------|:--------|
| HLA-A    | 14,039   | 14,044            | 12,015          | 14,039   | 15,045            | 12,434          | 14,812  | 10,493  |
| HLA-B    | 17,441   | 17,441            | 17,328          | 17,390   | 17,383            | 17,238          | 16,348  | 17,500  |
| HLA-C    | 13,512   | 13,512            | 13,512          | 13,512   | 13,594            | 13,826          | 16,442  | 16,786  |
| HLA-E    | 16,904   | 16,904            | 16,904          | 16,904   | 16,952            | 17,182          | 17,006  | 17,182  |
| HLA-F    | 21,972   | 21,972            | 21,972          | 21,972   | 21,977            | 22,043          | 22,085  | 22,043  |
| HLA-G    | 16,028   | 16,028            | 16,028          | 16,028   | 16,075            | 16,079          | 15,964  | 15,854  |
| HLA-DRA  | 11,526   | 11,526            | 11,526          | 11,526   | 11,526            | 11,526          | 11,559  | 11,526  |
| HLA-DRB1 | 9,968    | 9,945             | 7,829           | 9,968    | 9,167             | 7,812           | 10,634  | 9,266   |
| HLA-DRB3 | absent   | absent            | absent          | absent   | absent            | absent          | 8,913   | 6,359   |
| HLA-DRB4 | absent   | absent            | absent          | absent   | absent            | absent          | absent  | absent  |
| HLA-DRB5 | 4,991    | 4,988             | 2,717           | 4,991    | 4,230             | 2,003           | absent  | absent  |
| HLA-DQA1 | 4,910    | 4,910             | 4,910           | 4,910    | 4,910             | 4,910           | 9,308   | 4,910   |
| HLA-DQA2 | 9,962    | 9,962             | 9,962           | 9,962    | 10,237            | 9,962           | 10,352  | 9,962   |
| HLA-DQB1 | 8,907    | 8,907             | 8,907           | 8,907    | 8,907             | 8,907           | 10,771  | 8,779   |
| HLA-DQB2 | 11,336   | 11,336            | 11,356          | 11,336   | 11,336            | 11,363          | 11,320  | 11,335  |
| HLA-DPA1 | 11,656   | 11,656            | 11,656          | 11,656   | 11,656            | 11,656          | 11,695  | 11,656  |
| HLA-DPB1 | 11,556   | 11,556            | 11,501          | 11,556   | 11,571            | 11,501          | 11,530  | 11,385  |
| HLA-DMA  | 11,184   | 11,184            | 11,184          | 11,184   | 11,184            | 11,184          | 11,211  | 11,184  |
| HLA-DMB  | 10,495   | 10,495            | 10,495          | 10,495   | 10,495            | 10,495          | 10,501  | 10,495  |
| HLA-DOA  | 10,367   | 10,367            | 10,367          | 10,367   | 10,367            | 10,367          | 10,406  | 10,367  |
| HLA-DOB  | 10,923   | 10,923            | 10,923          | 10,923   | 10,923            | 10,923          | 10,953  | 10,923  |
| MICA     | 12,926   | 12,926            | 12,926          | 12,926   | 12,926            | 13,027          | 12,958  | 12,198  |
| MICB     | 15,213   | 15,213            | 15,213          | 15,213   | 15,213            | 15,213          | 15,123  | 13,659  |
| TAP1     | 35,463   | 35,463            | 35,463          | 35,463   | 35,463            | 35,463          | 35,530  | 35,463  |
| TAP2     | 32,936   | 32,936            | 32,936          | 32,918   | 32,918            | 32,918          | 32,994  | 32,918  |
| C4A      | 192      | 192               | 194             | 192      | 192               | 194             | 178     | 194     |
| C4B      | 406      | 406               | 406             | 406      | 406               | 406             | 406     | 406     |
| CYP21A2  | 9,276    | 9,417             | 9,532           | 9,276    | 9,421             | 9,577           | 10,563  | 6,878   |
| TNXB     | 145,779  | 146,808           | 145,920         | 145,808  | 147,096           | 145,961         | 150,338 | 143,052 |
| C2       | 39,943   | 39,943            | 39,943          | 39,943   | 39,943            | 39,943          | 39,991  | 39,943  |
| CFB      | 39,709   | 39,709            | 39,709          | 39,709   | 39,709            | 39,709          | 39,777  | 39,709  |
| TNF      | 8,417    | 8,417             | 8,417           | 8,417    | 8,417             | 8,417           | 8,465   | 8,417   |
| LTA      | 9,644    | 9,644             | 9,644           | 9,644    | 9,644             | 9,644           | 9,689   | 9,644   |

Fraction of mapped primary reads with MAPQ < 25 at each gene's CDS (pooled, before duplicate removal):

| gene     |   hs37d5 |   chm13_to_hs37d5 |   cn1_to_hs37d5 |   grch38 |   chm13_to_grch38 |   cn1_to_grch38 |   chm13 |     cn1 |
|:---------|---------:|------------------:|----------------:|---------:|------------------:|----------------:|--------:|--------:|
| HLA-A    |    0.458 |             0.44  |           0.432 |    0.46  |             0.311 |           0.4   |   0.283 |   0.534 |
| HLA-B    |    0.299 |             0.297 |           0.292 |    0.299 |             0.294 |           0.285 |   0.277 |   0.217 |
| HLA-C    |    0.325 |             0.325 |           0.313 |    0.326 |             0.292 |           0.277 |   0.248 |   0.19  |
| HLA-E    |    0.076 |             0.076 |           0.072 |    0.075 |             0.069 |           0.057 |   0.083 |   0.067 |
| HLA-F    |    0.078 |             0.078 |           0.076 |    0.078 |             0.068 |           0.055 |   0.069 |   0.062 |
| HLA-G    |    0.084 |             0.084 |           0.082 |    0.084 |             0.077 |           0.072 |   0.095 |   0.097 |
| HLA-DRA  |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| HLA-DRB1 |    0.437 |             0.434 |           0.411 |    0.436 |             0.394 |           0.406 |   0.426 |   0.531 |
| HLA-DRB3 |  nan     |           nan     |         nan     |  nan     |           nan     |         nan     |   0.319 |   0.368 |
| HLA-DRB4 |  nan     |           nan     |         nan     |  nan     |           nan     |         nan     | nan     | nan     |
| HLA-DRB5 |    0.829 |             0.838 |           0.8   |    0.83  |             0.8   |           0.868 | nan     | nan     |
| HLA-DQA1 |    0.824 |             0.824 |           0.824 |    0.824 |             0.817 |           0.823 |   0.485 |   0.823 |
| HLA-DQA2 |    0.364 |             0.364 |           0.364 |    0.365 |             0.339 |           0.365 |   0.282 |   0.366 |
| HLA-DQB1 |    0.101 |             0.101 |           0.089 |    0.1   |             0.097 |           0.088 |   0.009 |   0.082 |
| HLA-DQB2 |    0.044 |             0.044 |           0.044 |    0.045 |             0.042 |           0.039 |   0.005 |   0.049 |
| HLA-DPA1 |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| HLA-DPB1 |    0.28  |             0.28  |           0.222 |    0.282 |             0.256 |           0.223 |   0.174 |   0.257 |
| HLA-DMA  |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| HLA-DMB  |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| HLA-DOA  |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| HLA-DOB  |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| MICA     |    0.239 |             0.239 |           0.239 |    0.24  |             0.24  |           0.238 |   0.28  |   0.321 |
| MICB     |    0.162 |             0.162 |           0.162 |    0.162 |             0.16  |           0.161 |   0.169 |   0.222 |
| TAP1     |    0.022 |             0.022 |           0.022 |    0.022 |             0.022 |           0.022 |   0.022 |   0.021 |
| TAP2     |    0.028 |             0.028 |           0.028 |    0.029 |             0.029 |           0.029 |   0.029 |   0.029 |
| C4A      |    0.989 |             0.989 |           0.986 |    0.989 |             0.989 |           0.986 |   0.992 |   0.987 |
| C4B      |    0.973 |             0.973 |           0.973 |    0.973 |             0.973 |           0.973 |   0.974 |   0.972 |
| CYP21A2  |    0.797 |             0.797 |           0.796 |    0.797 |             0.796 |           0.795 |   0.786 |   0.818 |
| TNXB     |    0.42  |             0.419 |           0.417 |    0.42  |             0.419 |           0.416 |   0.402 |   0.416 |
| C2       |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| CFB      |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| TNF      |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |
| LTA      |    0     |             0     |           0     |    0     |             0     |           0     |   0     |   0     |

* Other CDS genes, largest pooled changes `chm13_to_grch38` − `grch38`: OR12D1 -4 (798→794); OR12D2 +44 (1,250→1,294); MUCL3 +73 (8,956→9,029); OR2J2 +84 (1,656→1,740); PBX2 +121 (1,741→1,862).
* Other CDS genes, largest pooled changes `cn1_to_grch38` − `grch38`: TUBB -1 (2,422→2,421); MDC1 +56 (11,853→11,909); RNF5 +61 (289→350); MUCL3 +85 (8,956→9,041); PBX2 +119 (1,741→1,860).
* Other CDS genes, largest pooled changes `chm13` − `grch38`: OR2J3 -83 (1,728→1,645); POU5F1 -56 (1,180→1,124); NOTCH4 -44 (14,469→14,425); RPS18 -15 (1,470→1,455); OR2J2 +63 (1,656→1,719); PBX2 +106 (1,741→1,847); HSPA1A +230 (475→705); HSPA1B +268 (327→595).
* Other CDS genes, largest pooled changes `cn1` − `grch38`: MDC1 -156 (11,853→11,697); TUBB -93 (2,422→2,329); MUC22 -41 (157→116); MUCL3 -38 (8,956→8,918); CDSN +23 (3,180→3,203); OR2J2 +27 (1,656→1,683); RNF5 +66 (289→355); PBX2 +97 (1,741→1,838).
* 140 of the 150 other CDS genes change by ≤ 5 pooled reads between `chm13_to_grch38` and `grch38`.

## 4. A. Multi-mapping (MAPQ < 25) fraction

| region   | metric                                              | chm13_to_hs37d5 vs hs37d5                | cn1_to_hs37d5 vs hs37d5                     | chm13_to_grch38 vs grch38                  | cn1_to_grch38 vs grch38                     | chm13 vs grch38                           | cn1 vs grch38                           | cn1 vs chm13                              |
|:---------|:----------------------------------------------------|:-----------------------------------------|:--------------------------------------------|:-------------------------------------------|:--------------------------------------------|:------------------------------------------|:----------------------------------------|:------------------------------------------|
| MHC      | MAPQ<25 fraction (negative = fewer ambiguous reads) | -0.19% [-0.23, -0.14]; p=6.0e-05; 21/0/3 | -2.07% [-2.60, -1.78]; p=1.2e-07; 24/0/0    | -2.49% [-2.65, -1.76]; p=1.2e-07; 24/0/0   | -3.70% [-4.55, -3.01]; p=1.2e-07; 24/0/0    | -3.59% [-4.37, -1.94]; p=2.4e-07; 23/1/0  | +0.16% [-0.28, +0.41]; p=0.290; 9/15/0  | +3.30% [+3.00, +4.78]; p=1.2e-07; 0/24/0  |
| MHC_CDS  | MAPQ<25 fraction (negative = fewer ambiguous reads) | -0.19% [-0.25, -0.03]; p=1.3e-04; 19/0/5 | -2.08% [-2.63, -1.55]; p=3.6e-07; 23/1/0    | -1.90% [-2.50, -0.99]; p=1.2e-07; 24/0/0   | -2.87% [-3.79, -2.10]; p=1.2e-07; 24/0/0    | -4.06% [-5.20, -1.10]; p=3.7e-05; 21/3/0  | -1.08% [-1.81, +0.13]; p=0.107; 14/10/0 | +2.44% [+1.11, +4.03]; p=4.4e-05; 3/21/0  |
| classI   | MAPQ<25 fraction (negative = fewer ambiguous reads) | -0.44% [-0.57, -0.23]; p=8.9e-05; 20/0/4 | -4.10% [-4.81, -3.64]; p=2.7e-05; 23/0/1    | -6.16% [-7.21, -5.03]; p=2.7e-05; 23/0/1   | -8.75% [-9.67, -7.50]; p=2.7e-05; 23/0/1    | -4.82% [-7.38, -2.56]; p=5.1e-06; 22/2/0  | +0.68% [+0.11, +2.60]; p=0.029; 6/18/0  | +7.59% [+5.00, +11.94]; p=3.0e-06; 1/23/0 |
| classIII | MAPQ<25 fraction (negative = fewer ambiguous reads) | -0.05% [-0.13, -0.02]; p=6.0e-05; 21/0/3 | -0.53% [-0.85, -0.22]; p=2.7e-05; 23/0/1    | -0.28% [-0.37, -0.06]; p=4.0e-05; 22/0/2   | -0.70% [-1.06, -0.23]; p=2.7e-05; 23/0/1    | -1.72% [-2.39, -1.05]; p=2.5e-05; 22/2/0  | +0.34% [+0.02, +0.62]; p=0.018; 6/18/0  | +2.02% [+1.12, +3.21]; p=1.1e-04; 2/22/0  |
| classII  | MAPQ<25 fraction (negative = fewer ambiguous reads) | -0.14% [-0.85, -0.01]; p=2.5e-04; 17/2/5 | -14.62% [-17.87, -13.66]; p=1.2e-07; 24/0/0 | -10.42% [-12.28, -8.02]; p=2.4e-07; 23/1/0 | -17.95% [-22.93, -14.79]; p=1.2e-07; 24/0/0 | -8.90% [-13.09, -5.85]; p=1.0e-05; 21/3/0 | -2.33% [-4.97, +3.54]; p=0.241; 15/9/0  | +9.89% [+8.09, +11.49]; p=2.4e-07; 1/23/0 |

Pooled MAPQ<25 fraction in the MHC: hs37d5 0.1401, chm13_to_hs37d5 0.1398, cn1_to_hs37d5 0.1369, grch38 0.1401, chm13_to_grch38 0.1365, cn1_to_grch38 0.1347, chm13 0.1345, cn1 0.1403. Class III carries the bulk of it (RCCX module: C4A/C4B, CYP21A2/CYP21A1P, TNXB/TNXA; ~24% of mapped reads) and it does not improve in any arm. The lower fraction in the lifted arms is partly real disambiguation (reads the T2T reference places uniquely) and partly reads that turn unmapped (§6), so it is not on its own evidence of a gain.

## 5. B. Non-deamination mismatch and indel rates

Two read sets: **all** = every confident deduplicated read of the arm, counted per aligned base inside the region (the read set differs between arms); **shared** = the deduplicated confident MHC reads of the direct hs37d5 arm that are confidently placed in the MHC by all eight arms (same molecules in every arm; 878,623 reads, 98.1% of the hs37d5 set). Negative = fewer mismatches than the baseline.

Pooled rates in the whole MHC:

| read set   | arm             |   aligned bases |   other mismatches / base |   C>T,G>A mismatches / base |   indel events / base |
|:-----------|:----------------|----------------:|--------------------------:|----------------------------:|----------------------:|
| all        | hs37d5          |      68,922,895 |                   0.00213 |                     0.00446 |               9.6e-05 |
| all        | chm13_to_hs37d5 |      68,936,331 |                   0.00213 |                     0.00446 |               9.6e-05 |
| all        | cn1_to_hs37d5   |      68,694,100 |                   0.00204 |                     0.00443 |               9.5e-05 |
| all        | grch38          |      68,922,849 |                   0.00213 |                     0.00446 |               9.6e-05 |
| all        | chm13_to_grch38 |      69,090,505 |                   0.00216 |                     0.00447 |               9.7e-05 |
| all        | cn1_to_grch38   |      68,853,284 |                   0.00208 |                     0.00445 |               9.5e-05 |
| all        | chm13           |      69,588,144 |                   0.00191 |                     0.0043  |               8.1e-05 |
| all        | cn1             |      69,062,184 |                   0.0022  |                     0.00443 |               9.7e-05 |
| shared     | hs37d5          |      67,662,738 |                   0.00195 |                     0.00436 |               8.8e-05 |
| shared     | chm13_to_hs37d5 |      67,662,738 |                   0.00195 |                     0.00436 |               8.8e-05 |
| shared     | cn1_to_hs37d5   |      67,662,738 |                   0.00195 |                     0.00436 |               8.8e-05 |
| shared     | grch38          |      67,662,738 |                   0.00195 |                     0.00436 |               8.8e-05 |
| shared     | chm13_to_grch38 |      67,662,683 |                   0.00195 |                     0.00436 |               8.8e-05 |
| shared     | cn1_to_grch38   |      67,662,717 |                   0.00196 |                     0.00436 |               8.8e-05 |
| shared     | chm13           |      67,663,610 |                   0.00177 |                     0.00422 |               7.2e-05 |
| shared     | cn1             |      67,661,599 |                   0.00209 |                     0.00437 |               8.9e-05 |

**Versus direct hs37d5:**

| region   | metric                            | chm13_to_hs37d5 vs hs37d5                | cn1_to_hs37d5 vs hs37d5                    | chm13 vs hs37d5                             | cn1 vs hs37d5                             | grch38 vs hs37d5                       |
|:---------|:----------------------------------|:-----------------------------------------|:-------------------------------------------|:--------------------------------------------|:------------------------------------------|:---------------------------------------|
| MHC      | other mismatch rate, all reads    | +0.00% [+0.00, +0.10]; p=0.263; 6/14/4   | -3.75% [-4.29, -3.25]; p=2.7e-05; 23/0/1   | -7.93% [-10.92, -6.13]; p=3.6e-07; 23/1/0   | +2.75% [+0.67, +5.07]; p=0.039; 7/17/0    | +0.00% [+0.00, +0.00]; p=0.612; 5/2/17 |
| MHC      | other mismatch rate, shared reads | +0.00% [+0.00, +0.00]; p=0.109; 0/3/21   | +0.00% [+0.00, +0.03]; p=0.012; 0/8/16     | -6.60% [-8.81, -5.28]; p=1.2e-07; 24/0/0    | +5.79% [+3.96, +7.85]; p=3.0e-05; 3/21/0  | +0.00% [+0.00, +0.00]; p=0.317; 1/0/23 |
| MHC      | indel rate, all reads             | -0.02% [-0.04, +0.00]; p=0.126; 14/6/4   | -1.26% [-2.19, -0.45]; p=0.024; 17/6/1     | -13.15% [-19.96, -7.15]; p=2.8e-04; 20/4/0  | +1.71% [-8.11, +13.81]; p=0.643; 11/13/0  | +0.00% [+0.00, +0.00]; p=0.128; 2/5/17 |
| MHC      | indel rate, shared reads          | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -13.40% [-20.09, -7.36]; p=3.1e-05; 22/1/1  | -0.70% [-8.54, +5.38]; p=0.761; 12/11/1   | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |
| classI   | other mismatch rate, all reads    | +0.16% [+0.06, +0.22]; p=0.001; 1/18/5   | -1.33% [-2.77, -0.43]; p=7.7e-05; 21/2/1   | -4.08% [-6.77, -2.24]; p=0.002; 20/4/0      | +4.93% [-0.18, +10.67]; p=0.069; 8/16/0   | +0.00% [+0.00, +0.00]; p=0.500; 3/2/19 |
| classI   | other mismatch rate, shared reads | +0.00% [+0.00, +0.00]; p=0.109; 0/3/21   | +0.00% [+0.00, +0.06]; p=0.012; 0/8/16     | -5.14% [-6.90, -3.60]; p=5.1e-06; 23/1/0    | +4.17% [+2.78, +9.40]; p=0.006; 6/17/1    | +0.00% [+0.00, +0.00]; p=0.317; 1/0/23 |
| classI   | indel rate, all reads             | -0.02% [-0.02, +0.00]; p=0.031; 15/3/6   | +0.04% [-1.20, +0.29]; p=0.670; 11/12/1    | -10.36% [-19.10, -0.83]; p=0.005; 19/5/0    | -2.45% [-14.50, +14.93]; p=0.922; 13/11/0 | +0.00% [+0.00, +0.00]; p=0.500; 2/3/19 |
| classI   | indel rate, shared reads          | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -9.13% [-17.36, -0.00]; p=0.004; 17/6/1     | -5.78% [-14.05, +7.14]; p=0.201; 14/9/1   | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |
| classIII | other mismatch rate, all reads    | +0.11% [+0.00, +0.27]; p=0.001; 3/16/5   | +0.05% [-0.12, +0.24]; p=0.294; 11/12/1    | -3.09% [-5.91, -1.75]; p=0.009; 18/6/0      | +7.68% [+4.07, +8.43]; p=3.7e-05; 2/22/0  | +0.00% [+0.00, +0.00]; p=0.655; 1/1/22 |
| classIII | other mismatch rate, shared reads | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -3.40% [-5.95, -1.16]; p=0.008; 19/4/1      | +7.92% [+4.68, +9.43]; p=1.3e-04; 2/21/1  | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |
| classIII | indel rate, all reads             | -0.04% [-0.06, +0.00]; p=0.243; 15/4/5   | -0.22% [-0.28, -0.19]; p=0.004; 21/2/1     | -16.51% [-20.10, -2.09]; p=1.4e-04; 21/2/1  | +7.24% [+0.11, +17.05]; p=0.009; 6/17/1   | +0.00% [+0.00, +0.00]; p=0.180; 0/2/22 |
| classIII | indel rate, shared reads          | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -14.64% [-18.57, -10.53]; p=0.001; 18/3/3   | +11.01% [+0.00, +30.44]; p=0.027; 6/15/3  | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |
| classII  | other mismatch rate, all reads    | -0.24% [-0.57, -0.06]; p=2.3e-04; 17/1/6 | -10.22% [-13.68, -8.61]; p=2.7e-05; 23/0/1 | -20.50% [-25.52, -15.18]; p=1.2e-07; 24/0/0 | -6.17% [-8.13, -1.69]; p=0.034; 18/6/0    | +0.00% [+0.00, +0.00]; p=0.317; 1/0/23 |
| classII  | other mismatch rate, shared reads | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -16.14% [-18.36, -9.50]; p=2.4e-07; 23/1/0  | +3.82% [+3.08, +8.49]; p=1.3e-05; 4/20/0  | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |
| classII  | indel rate, all reads             | +0.00% [+0.00, +0.03]; p=0.811; 5/13/6   | -4.15% [-7.47, +0.62]; p=0.006; 15/8/1     | -12.18% [-24.79, -7.27]; p=0.027; 19/5/0    | -0.79% [-9.73, +7.15]; p=0.966; 12/12/0   | +0.00% [+0.00, +0.00]; p=0.317; 0/1/23 |
| classII  | indel rate, shared reads          | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24       | -20.84% [-30.00, -13.70]; p=7.0e-04; 19/2/3 | +0.00% [-7.69, +10.21]; p=0.661; 11/11/2  | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24   |

**Versus direct GRCh38, and CN1 versus CHM13:**

| region   | metric                            | chm13_to_grch38 vs grch38                | cn1_to_grch38 vs grch38                   | chm13 vs grch38                             | cn1 vs grch38                             | cn1 vs chm13                                |
|:---------|:----------------------------------|:-----------------------------------------|:------------------------------------------|:--------------------------------------------|:------------------------------------------|:--------------------------------------------|
| MHC      | other mismatch rate, all reads    | +1.31% [+1.02, +1.58]; p=2.7e-05; 0/23/1 | -1.64% [-2.25, -1.33]; p=2.7e-05; 23/0/1  | -7.94% [-10.92, -6.12]; p=3.6e-07; 23/1/0   | +2.75% [+0.67, +5.07]; p=0.039; 7/17/0    | +13.42% [+8.52, +15.46]; p=8.3e-07; 1/23/0  |
| MHC      | other mismatch rate, shared reads | +0.02% [+0.00, +0.07]; p=0.053; 4/14/6   | +0.18% [+0.10, +0.23]; p=2.2e-04; 1/19/4  | -6.60% [-8.81, -5.28]; p=1.2e-07; 24/0/0    | +5.79% [+4.70, +7.85]; p=3.0e-05; 3/21/0  | +15.72% [+11.39, +18.73]; p=1.2e-07; 0/24/0 |
| MHC      | indel rate, all reads             | +0.78% [-0.14, +1.12]; p=0.007; 8/15/1   | -0.37% [-1.63, +0.87]; p=0.831; 13/10/1   | -13.15% [-19.96, -7.15]; p=1.8e-04; 21/3/0  | +1.43% [-8.11, +13.81]; p=0.747; 11/13/0  | +13.21% [+6.50, +23.48]; p=9.1e-05; 3/21/0  |
| MHC      | indel rate, shared reads          | +0.00% [+0.00, +0.42]; p=0.003; 0/11/13  | +0.30% [+0.00, +0.48]; p=0.002; 1/13/10   | -13.40% [-20.09, -7.60]; p=3.1e-05; 22/1/1  | -0.70% [-8.54, +5.38]; p=0.761; 12/11/1   | +14.99% [+4.69, +22.26]; p=3.0e-04; 4/19/1  |
| classI   | other mismatch rate, all reads    | +3.11% [+2.54, +3.47]; p=2.7e-05; 0/23/1 | +0.83% [-0.05, +1.39]; p=0.015; 8/15/1    | -4.08% [-6.74, -2.24]; p=0.002; 20/4/0      | +4.93% [-0.18, +10.67]; p=0.069; 8/16/0   | +10.15% [+5.17, +13.95]; p=4.3e-04; 4/20/0  |
| classI   | other mismatch rate, shared reads | +0.09% [+0.00, +0.16]; p=9.9e-04; 1/14/9 | +0.32% [+0.18, +0.39]; p=1.3e-04; 0/19/5  | -5.14% [-6.95, -3.60]; p=5.1e-06; 23/1/0    | +4.17% [+2.20, +8.86]; p=0.006; 6/17/1    | +12.57% [+5.79, +18.65]; p=8.3e-06; 2/22/0  |
| classI   | indel rate, all reads             | +0.27% [-0.37, +1.13]; p=0.064; 8/15/1   | +1.08% [-0.64, +2.87]; p=0.191; 9/14/1    | -10.36% [-19.10, -0.83]; p=0.005; 19/5/0    | -2.45% [-14.50, +14.93]; p=0.922; 13/11/0 | +8.34% [-2.17, +19.45]; p=0.039; 8/16/0     |
| classI   | indel rate, shared reads          | +0.00% [+0.00, +0.09]; p=0.018; 0/7/17   | +0.23% [+0.00, +0.82]; p=0.002; 1/12/11   | -9.13% [-17.36, -0.00]; p=0.004; 17/6/1     | -5.78% [-14.05, +7.14]; p=0.201; 14/9/1   | +9.25% [-1.12, +15.39]; p=0.083; 7/16/1     |
| classIII | other mismatch rate, all reads    | +0.39% [+0.26, +0.60]; p=4.6e-05; 1/21/2 | +0.26% [+0.13, +0.39]; p=0.013; 5/18/1    | -3.09% [-5.91, -1.75]; p=0.006; 19/5/0      | +7.68% [+4.07, +8.75]; p=3.7e-05; 2/22/0  | +10.49% [+3.82, +15.10]; p=2.7e-05; 0/23/1  |
| classIII | other mismatch rate, shared reads | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=0.317; 1/0/23    | -3.40% [-5.95, -1.16]; p=0.008; 19/4/1      | +7.92% [+4.68, +9.43]; p=1.3e-04; 2/21/1  | +10.78% [+5.54, +14.98]; p=2.7e-05; 0/23/1  |
| classIII | indel rate, all reads             | -0.15% [-0.18, -0.10]; p=0.067; 18/4/2   | -0.28% [-0.35, -0.17]; p=0.274; 17/6/1    | -16.51% [-19.41, -2.09]; p=1.4e-04; 21/2/1  | +7.24% [+0.00, +17.05]; p=0.031; 7/16/1   | +31.99% [+11.48, +43.28]; p=5.2e-05; 1/22/1 |
| classIII | indel rate, shared reads          | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24     | +0.00% [+0.00, +0.00]; p=0.317; 0/1/23    | -14.64% [-18.57, -10.53]; p=0.001; 18/3/3   | +11.01% [+0.00, +30.44]; p=0.027; 6/15/3  | +35.23% [+25.81, +53.44]; p=0.002; 3/19/2   |
| classII  | other mismatch rate, all reads    | -1.83% [-2.61, -0.40]; p=1.6e-04; 20/3/1 | -8.06% [-11.97, -7.34]; p=2.7e-05; 23/0/1 | -20.50% [-25.52, -14.92]; p=1.2e-07; 24/0/0 | -6.17% [-8.10, -1.69]; p=0.034; 18/6/0    | +21.56% [+15.62, +25.99]; p=1.2e-07; 0/24/0 |
| classII  | other mismatch rate, shared reads | +0.00% [-0.08, +0.00]; p=0.086; 7/2/15   | +0.02% [+0.00, +0.07]; p=0.002; 0/12/12   | -16.14% [-18.36, -9.50]; p=2.4e-07; 23/1/0  | +3.82% [+3.00, +8.49]; p=1.3e-05; 4/20/0  | +22.87% [+15.55, +28.13]; p=1.2e-07; 0/24/0 |
| classII  | indel rate, all reads             | +0.50% [+0.07, +1.59]; p=0.036; 5/18/1   | -4.25% [-7.58, +0.53]; p=0.005; 15/8/1    | -12.18% [-24.79, -4.82]; p=0.027; 19/5/0    | -0.79% [-9.73, +10.32]; p=0.966; 12/12/0  | +18.93% [-1.57, +39.07]; p=0.023; 8/16/0    |
| classII  | indel rate, shared reads          | +0.00% [+0.00, +1.32]; p=0.012; 0/8/16   | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24      | -20.84% [-29.17, -13.70]; p=7.0e-04; 19/2/3 | +0.00% [-7.69, +10.21]; p=0.661; 11/11/2  | +25.00% [+8.24, +57.15]; p=0.003; 4/19/1    |

Reading: (i) on the same molecules the lift changes nothing measurable (shared-read medians 0.00–0.18%), as expected when the lifted record equals the direct record. (ii) The lower all-read rate of the CN1 lifts (-3.7% on hs37d5, -1.6% on GRCh38) is a read-set effect: the reads those arms lose are divergent reads (§6), not better alignments. The CHM13→GRCh38 arm has a *higher* all-read rate (+1.3%, 23/24 libraries) because the reads it gains are divergent from GRCh38. (iii) Natively, CHM13 fits best (-6.6% vs GRC on shared reads; class II -16.1%) and CN1 worst (+5.8% vs GRC; +15.7% vs CHM13, 24/24 libraries). Indels: CHM13 -13.4% vs GRC on shared reads (22/24); CN1 not different from GRC (-0.7%, p=0.761). hs37d5 and GRCh38 give identical rates (identical MHC sequence).

## 6. C. Read-level tracking by read name

Every confident deduplicated MHC read of one arm was looked up by name in the other arm (window table, otherwise a genome-wide scan of the full BAM; all 514,594 scanned names were found, none duplicated). `gain` = confident in the first-named arm and not confidently at the same locus/gene in the baseline; `loss` = the reverse. Pooled over 24 libraries:

| comparison                |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other MHC gene |   …from outside MHC |   loss |   …to unmapped |   …to MAPQ<25 |   …to other MHC gene |   …to outside MHC |   net |
|:--------------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-----------------------:|--------------------:|-------:|---------------:|--------------:|---------------------:|------------------:|------:|
| chm13_to_hs37d5_vs_hs37d5 |      895539 |           895368 |    286 |               38 |             233 |                     14 |                   1 |    113 |             71 |             0 |                   11 |                31 |   171 |
| cn1_to_hs37d5_vs_hs37d5   |      892404 |           895368 |    959 |               30 |             832 |                     97 |                   0 |   4350 |           4223 |             0 |                   89 |                38 | -2964 |
| chm13_to_grch38_vs_grch38 |      897871 |           895369 |   3624 |              349 |            3061 |                    205 |                   9 |   1036 |            838 |             0 |                  167 |                31 |  2502 |
| cn1_to_grch38_vs_grch38   |      894803 |           895369 |   3720 |              371 |            3005 |                    339 |                   5 |   4585 |           4224 |             0 |                  309 |                52 |  -566 |
| cn1_vs_chm13              |      896839 |           903704 |  13513 |             3337 |            5015 |                   5117 |                  44 |  20657 |           4136 |         11290 |                 5123 |               108 | -6865 |
| chm13_vs_grch38           |      903704 |           895369 |  19434 |             6388 |            8645 |                   4342 |                  59 |  10879 |           2072 |          4238 |                 4457 |               112 |  8335 |
| cn1_vs_grch38             |      896839 |           895369 |  16095 |             5927 |            5842 |                   4283 |                  43 |  14728 |           2538 |          7666 |                 4388 |               136 |  1470 |
| chm13_to_grch38_vs_chm13  |      897871 |           903704 |  10316 |             2090 |            4062 |                   4084 |                  80 |  16233 |           7170 |          5090 |                 3934 |                39 | -5833 |
| cn1_to_grch38_vs_cn1      |      894803 |           896839 |  11531 |             2594 |            6705 |                   2150 |                  82 |  13450 |           9330 |          1990 |                 2108 |                22 | -2036 |

Consistency across libraries (number of the 24 libraries with net > 0 / net < 0 / net = 0): chm13_to_hs37d5_vs_hs37d5: 16/2/6; cn1_to_hs37d5_vs_hs37d5: 0/23/1; chm13_to_grch38_vs_grch38: 23/0/1; cn1_to_grch38_vs_grch38: 10/12/2; cn1_vs_chm13: 0/24/0.

**Are the gained reads good reads?** Non-damage mismatch rate against the GRC target of reads gained by the lifted arm, compared with retained reads: `chm13_to_hs37d5`: gained from MAPQ<25 1.08%, gained from unmapped 3.20%, retained 0.21%; `cn1_to_hs37d5`: gained from MAPQ<25 0.58%, gained from unmapped 4.99%, retained 0.20%; `chm13_to_grch38`: gained from MAPQ<25 1.37%, gained from unmapped 3.18%, retained 0.21%; `cn1_to_grch38`: gained from MAPQ<25 1.19%, gained from unmapped 3.34%, retained 0.20%. Reads lost to *unmapped* by the lift carry 2.36% (CN1→GRCh38) and 2.05% (CHM13→GRCh38) on the direct alignment. Gained reads are therefore 2.9–24× more divergent from the GRC sequence than retained reads: they are placed on GRC on the authority of a T2T haplotype they match better, and will show as clusters of mismatches in GRC coordinates. The lost reads are divergent too. Neither set resembles the retained reads, which make up 99.6–99.97% of each lifted arm.

**chm13_to_hs37d5 vs hs37d5** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):

| gene (CDS + introns)   |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other gene |   loss |   …to unmapped |   …to MAPQ<25 |   …to other gene |   net |   libs net>0 |   libs net<0 |
|:-----------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-------------------:|-------:|---------------:|--------------:|-----------------:|------:|-------------:|-------------:|
| HLA-A                  |        2356 |             2309 |     49 |                8 |              35 |                  6 |      0 |              0 |             0 |                0 |    47 |           14 |            0 |
| PBX2                   |        1880 |             1838 |     43 |                0 |              43 |                  0 |      0 |              0 |             0 |                0 |    42 |           11 |            0 |
| RNF5                   |         345 |              313 |     32 |                0 |              32 |                  0 |      0 |              0 |             0 |                0 |    32 |           10 |            0 |
| TNXB                   |       19103 |            19079 |     24 |                7 |              17 |                  0 |      0 |              0 |             0 |                0 |    24 |           13 |            0 |
| HLA-DRB5               |         411 |              433 |      0 |                0 |               0 |                  0 |     23 |             23 |             0 |                0 |   -22 |            0 |           12 |
| HLA-H                  |        1123 |             1106 |     18 |                0 |              18 |                  0 |      2 |              0 |             0 |                2 |    17 |            9 |            1 |
| CYP21A1P               |         632 |              619 |     13 |                1 |              12 |                  0 |      0 |              0 |             0 |                0 |    13 |            7 |            0 |
| TNXA                   |        1089 |             1079 |     10 |                0 |              10 |                  0 |      0 |              0 |             0 |                0 |    10 |            6 |            0 |
| intergenic             |      144076 |           144084 |     56 |                2 |              45 |                  8 |     63 |             39 |             0 |                0 |    -8 |            8 |            8 |
| HSPA1A                 |         482 |              475 |      7 |                0 |               7 |                  0 |      0 |              0 |             0 |                0 |     7 |            5 |            0 |

**cn1_to_hs37d5 vs hs37d5** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):

| gene (CDS + introns)   |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other gene |   loss |   …to unmapped |   …to MAPQ<25 |   …to other gene |   net |   libs net>0 |   libs net<0 |
|:-----------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-------------------:|-------:|---------------:|--------------:|-----------------:|------:|-------------:|-------------:|
| intergenic             |      143275 |           144084 |     88 |                2 |              57 |                 29 |    964 |            940 |             0 |                1 |  -809 |            0 |           21 |
| HLA-DRB6               |         190 |              958 |      0 |                0 |               0 |                  0 |    792 |            792 |             0 |                0 |  -768 |            0 |           22 |
| HLA-A                  |        1563 |             2309 |     61 |               19 |              27 |                 15 |    918 |            869 |             0 |               49 |  -746 |            1 |           19 |
| HLA-DRB1               |         853 |             1544 |      0 |                0 |               0 |                  0 |    826 |            826 |             0 |                0 |  -691 |            0 |           22 |
| TNXA                   |        1437 |             1079 |    358 |                0 |             358 |                  0 |      0 |              0 |             0 |                0 |   358 |           21 |            0 |
| HLA-DRB5               |         147 |              433 |      0 |                0 |               0 |                  0 |    296 |            296 |             0 |                0 |  -286 |            0 |           21 |
| HLA-H                  |        1225 |             1106 |    140 |                2 |              86 |                 52 |     31 |             28 |             0 |                3 |   119 |           18 |            1 |
| AL645929.1             |         937 |             1031 |      6 |                0 |               6 |                  0 |    118 |            116 |             0 |                2 |   -94 |            2 |           12 |
| C4A                    |          83 |                3 |     80 |                1 |              79 |                  0 |      0 |              0 |             0 |                0 |    80 |           12 |            0 |
| HCG9                   |        1288 |             1365 |      0 |                0 |               0 |                  0 |    103 |            103 |             0 |                0 |   -77 |            0 |           15 |

**chm13_to_grch38 vs grch38** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):

| gene (CDS + introns)   |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other gene |   loss |   …to unmapped |   …to MAPQ<25 |   …to other gene |   net |   libs net>0 |   libs net<0 |
|:-----------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-------------------:|-------:|---------------:|--------------:|-----------------:|------:|-------------:|-------------:|
| HLA-A                  |        2752 |             2309 |    477 |               42 |             419 |                 16 |      1 |              0 |             0 |                1 |   443 |           20 |            0 |
| HLA-DRB1               |        1301 |             1544 |      0 |                0 |               0 |                  0 |    298 |            273 |             0 |               25 |  -243 |            0 |           20 |
| HLA-H                  |        1262 |             1106 |    163 |                9 |             153 |                  1 |      7 |              0 |             0 |                7 |   156 |           18 |            0 |
| intergenic             |      144223 |           144076 |    619 |               75 |             499 |                 39 |    485 |            432 |             0 |               29 |   147 |           16 |            7 |
| AL645929.1             |        1165 |             1031 |    146 |                5 |              87 |                 54 |      9 |              0 |             0 |                9 |   134 |           20 |            0 |
| HCG9                   |        1499 |             1365 |    139 |                1 |             138 |                  0 |      0 |              0 |             0 |                0 |   134 |           19 |            0 |
| PBX2                   |        1959 |             1838 |    123 |                0 |             122 |                  0 |      0 |              0 |             0 |                0 |   121 |           14 |            0 |
| TSBP1                  |        6129 |             6015 |    126 |                6 |             120 |                  0 |      1 |              0 |             0 |                0 |   114 |           17 |            0 |
| HLA-DRB9               |         546 |              433 |    131 |                1 |              96 |                 34 |      2 |              2 |             0 |                0 |   113 |           15 |            1 |
| HLA-C                  |        1718 |             1606 |    124 |               38 |              76 |                 10 |      1 |              0 |             0 |                1 |   112 |           15 |            0 |

**cn1_to_grch38 vs grch38** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):

| gene (CDS + introns)   |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other gene |   loss |   …to unmapped |   …to MAPQ<25 |   …to other gene |   net |   libs net>0 |   libs net<0 |
|:-----------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-------------------:|-------:|---------------:|--------------:|-----------------:|------:|-------------:|-------------:|
| HLA-DRB6               |         190 |              958 |      0 |                0 |               0 |                  0 |    792 |            792 |             0 |                0 |  -768 |            0 |           22 |
| HLA-DRB1               |         850 |             1544 |      0 |                0 |               0 |                  0 |    830 |            826 |             0 |                4 |  -694 |            0 |           22 |
| HLA-A                  |        1644 |             2309 |    171 |               69 |              75 |                 27 |    934 |            869 |             0 |               65 |  -665 |            3 |           17 |
| TNXA                   |        1467 |             1079 |    391 |                1 |             390 |                  0 |      0 |              0 |             0 |                0 |   388 |           21 |            0 |
| intergenic             |      143710 |           144076 |    568 |               75 |             403 |                 86 |    983 |            942 |             0 |               18 |  -366 |            7 |           15 |
| HLA-DRB5               |         101 |              433 |      0 |                0 |               0 |                  0 |    341 |            296 |             0 |               45 |  -332 |            0 |           21 |
| HLA-H                  |        1366 |             1106 |    287 |                6 |             228 |                 53 |     33 |             28 |             0 |                5 |   260 |           19 |            1 |
| HLA-DRB9               |         609 |              433 |    211 |               26 |             150 |                 35 |     23 |             23 |             0 |                0 |   176 |           18 |            1 |
| AL671277.1             |         544 |              394 |    159 |               10 |             139 |                 10 |      2 |              2 |             0 |                0 |   150 |           14 |            0 |
| HLA-C                  |        1751 |             1606 |    170 |               41 |             103 |                 26 |     15 |             15 |             0 |                0 |   145 |           17 |            0 |

**cn1 vs chm13** — genes with the largest absolute net change (full list: `mhc_read_moves_gene_summary.tsv`; `intergenic` = MHC reads outside any annotated gene):

| gene (CDS + introns)   |   reads arm |   reads baseline |   gain |   …from unmapped |   …from MAPQ<25 |   …from other gene |   loss |   …to unmapped |   …to MAPQ<25 |   …to other gene |   net |   libs net>0 |   libs net<0 |
|:-----------------------|------------:|-----------------:|-------:|-----------------:|----------------:|-------------------:|-------:|---------------:|--------------:|-----------------:|------:|-------------:|-------------:|
| HLA-A                  |        1157 |             2717 |    503 |              354 |             121 |                 28 |   2059 |            123 |          1375 |              561 | -1560 |            0 |           23 |
| ABCF1-DT               |        1259 |                0 |   1259 |                0 |               2 |               1257 |      0 |              0 |             0 |                0 |  1259 |           24 |            0 |
| TNXB                   |       18672 |            19548 |    168 |                0 |             168 |                  0 |   1060 |             32 |          1003 |               25 |  -876 |            0 |           22 |
| intergenic             |      145245 |           144472 |   4904 |             1575 |            1003 |               2294 |   4113 |           1173 |          1142 |             1748 |   773 |           14 |            7 |
| HLA-DQB1               |         823 |             1527 |     54 |                5 |               4 |                 45 |    799 |            522 |           110 |              167 |  -704 |            1 |           22 |
| HLA-DQA1               |         297 |              988 |     18 |                9 |               8 |                  1 |    743 |            347 |           368 |               28 |  -691 |            1 |           21 |
| MSTRG.4815             |           0 |              570 |      0 |                0 |               0 |                  0 |    570 |              0 |             0 |              570 |  -570 |            0 |           22 |
| AL645929.1             |         804 |             1172 |     49 |                9 |              30 |                 10 |    419 |             14 |           318 |               87 |  -368 |            1 |           21 |
| HCG9                   |        1135 |             1500 |     68 |               35 |              23 |                 10 |    450 |            155 |           236 |               59 |  -365 |            0 |           22 |
| MSTRG.4802             |           0 |              357 |      0 |                0 |               0 |                  0 |    357 |             12 |             2 |              340 |  -357 |            0 |           23 |

**Where reads of absent HLA-DRB paralogues go** (pooled deduplicated reads; gene = CDS + introns):

* `HLA-DRB5` reads of `grch38` (n=433) in `chm13`: confident at HLA-DRB1 142; confident at HLA-DRB3 105; unmapped 82; MAPQ<25 at HLA-DRB1 28; confident at HLA-DRB6(partial_liftover) 27; confident at intergenic 23.
* `HLA-DRB5` reads of `grch38` (n=433) in `cn1`: confident at HLA-DRB1 117; confident at HLA-DRB3 81; confident at HLA-DRB9 64; unmapped 43; MAPQ<25 at HLA-DRB1 39; confident at intergenic 29.
* `HLA-DRB5` reads of `grch38` (n=433) in `chm13_to_grch38`: same locus 341; unmapped 86; confident at HLA-DRB9 5; confident at intergenic 1.
* `HLA-DRB5` reads of `grch38` (n=433) in `cn1_to_grch38`: unmapped 296; same locus 92; confident at HLA-DRB9 45.
* `HLA-DRB3` reads of `chm13` (n=1,374) in `grch38`: unmapped 543; confident at HLA-DRB1 235; MAPQ<25 at HLA-DRB1 225; MAPQ<25 at HLA-DRB5 217; confident at HLA-DRB5 81; MAPQ<25 at HLA-DRB6 34.
* `HLA-DRB3` reads of `cn1` (n=1,169) in `grch38`: unmapped 587; confident at HLA-DRB1 262; MAPQ<25 at HLA-DRB5 97; MAPQ<25 at HLA-DRB1 90; confident at HLA-DRB5 65; MAPQ<25 at HLA-DRB6 36.
* `HLA-DRB3` reads of `chm13` (n=1,374) in `chm13_to_grch38`: unmapped 1,148; confident at HLA-DRB1 90; MAPQ<25 at HLA-DRB5 50; confident at HLA-DRB5 46; MAPQ<25 at HLA-DRB1 31; confident at HLA-DRB9 8.
* `HLA-DRB3` reads of `cn1` (n=1,169) in `cn1_to_grch38`: unmapped 1,169.
* `HLA-DRB3` reads of `chm13` (n=1,374) in `chm13_to_hs37d5`: unmapped 543; confident at HLA-DRB1 235; MAPQ<25 at HLA-DRB5 232; MAPQ<25 at HLA-DRB1 211; confident at HLA-DRB5 81; MAPQ<25 at HLA-DRB6 35.
* `HLA-DRB3` reads of `cn1` (n=1,169) in `cn1_to_hs37d5`: unmapped 1,169.
* `HLA-DRB3` reads of `chm13` (n=1,374) in `cn1`: same gene 835; MAPQ<25 at HLA-DRB3 173; MAPQ<25 at HLA-DRB1 143; confident at HLA-DRB1 113; unmapped 68; confident at HLA-DRB9 15.
* `HLA-DRB1` reads of `grch38` (n=1,544) in `chm13`: same gene 660; MAPQ<25 at HLA-DRB1 225; confident at HLA-DRB3 209; unmapped 152; MAPQ<25 at HLA-DRB3 139; confident at HLA-DRB6(partial_liftover) 65.
* `HLA-DRB1` reads of `grch38` (n=1,544) in `cn1`: same gene 462; MAPQ<25 at HLA-DRB1 306; confident at HLA-DRB3 253; MAPQ<25 at HLA-DRB3 151; confident at HLA-DRB9 121; MAPQ<25 at HLA-DRB9 73.
* `HLA-DRB1` reads of `grch38` (n=1,544) in `cn1_to_grch38`: unmapped 826; same locus 714; confident at HLA-DRB9 3; confident at HLA-DPB1 1.
* `HLA-DRB6` reads of `grch38` (n=958) in `chm13`: confident at HLA-DRB6(partial_liftover) 750; unmapped 82; confident at HLA-DRB1 38; MAPQ<25 at HLA-DRB6(partial_liftover) 29; MAPQ<25 at HLA-DRB3 15; confident at HLA-DRB3 13.

Reading: reads that GRC assigns confidently to HLA-DRB5 are, on the DRB5-less T2T references, split between HLA-DRB1, HLA-DRB3, low-MAPQ and unmapped; reads that the T2T references assign to HLA-DRB3 are on GRC mostly unmapped or ambiguous, and 23% (CHM13) / 28% (CN1) are placed *confidently* on GRC HLA-DRB1 or HLA-DRB5. After the lift, CN1 HLA-DRB3 reads are unmapped (1,169 of 1,169 on GRCh38; 1,169 of 1,169 on hs37d5), CHM13 HLA-DRB3 reads are mostly unmapped on GRCh38 (1,148 of 1,374) and revert to the direct-GRC placement on hs37d5. Which placement is correct for a given library depends on its own DR haplotype, which was not typed (not requested). Because no reference carries HLA-DRB4, reads from DRB4 cannot be tracked at all.

**Other paralogue pairs:**

* `HLA-DQA1` reads of `chm13` (n=988) in `grch38`: unmapped 346; same gene 246; MAPQ<25 at HLA-DQA1 216; MAPQ<25 at HLA-DQA2 151; confident at HLA-DQA2 28; MAPQ<25 at intergenic 1.
* `HLA-DQB1` reads of `chm13` (n=1,527) in `grch38`: same gene 779; unmapped 481; confident at HLA-DQB2 140; MAPQ<25 at HLA-DQB2 80; MAPQ<25 at HLA-DQB1 46; MAPQ<25 at HLA-DRB1 1.
* `HLA-C` reads of `chm13` (n=2,518) in `grch38`: same gene 1,427; unmapped 352; MAPQ<25 at HLA-C 239; confident at HLA-B 228; MAPQ<25 at HLA-B 201; MAPQ<25 at HLA-G 14.
* `HLA-C` reads of `cn1` (n=2,684) in `grch38`: same gene 1,425; unmapped 387; confident at HLA-B 275; MAPQ<25 at HLA-C 243; MAPQ<25 at HLA-B 217; confident at HLA-J 31.
* `HLA-A` reads of `grch38` (n=2,309) in `cn1`: same gene 758; confident at intergenic 467; MAPQ<25 at intergenic 427; MAPQ<25 at HLA-A 320; unmapped 127; confident at HLA-H 81.
* `HLA-A` reads of `grch38` (n=2,309) in `cn1_to_grch38`: same locus 1,375; unmapped 869; confident at HLA-H 50; confident at HLA-J 8; confident at HLA-G 2; confident at AL645933.1 1.
* `HLA-A` reads of `chm13` (n=2,717) in `grch38`: same gene 1,937; MAPQ<25 at HLA-A 515; MAPQ<25 at HLA-H 134; unmapped 82; MAPQ<25 at HLA-J 8; MAPQ<25 at intergenic 7.
* `HLA-B` reads of `grch38` (n=2,907) in `chm13`: same gene 2,062; confident at HLA-C 250; MAPQ<25 at HLA-B 215; unmapped 195; MAPQ<25 at HLA-C 151; confident at AL645929.1 14.
* `CYP21A2` reads of `chm13` (n=1,197) in `grch38`: same gene 950; confident at CYP21A1P 141; MAPQ<25 at CYP21A2 49; MAPQ<25 at CYP21A1P 38; unmapped 18; conf_other_chromosome chr7 1.
* `C4A` reads of `cn1_to_grch38` (n=83) in `grch38`: MAPQ<25 at C4A 45; MAPQ<25 at C4B 34; same locus 3; unmapped 1.
* `TNXA` reads of `cn1_to_grch38` (n=1,467) in `grch38`: same locus 1,076; MAPQ<25 at TNXA 198; MAPQ<25 at TNXB 192; unmapped 1.

**Why CN1 loses HLA-A.** CN1 carries a 65,744-bp insertion at chr6:30,027,330–30,093,074 that has no GRC counterpart (it is in the commit-source BED) and contains an additional HLA-A-like sequence at chr6:30,051,667–30,055,460 (the GRCh38 HLA-A gene aligns there over 100% of its length at 77.6% block identity; neither GRCh38 nor CHM13 has a third hit; `mhc_hlaA_like_copies.tsv`). Of the 2,309 reads that direct GRCh38 places confidently at HLA-A, native CN1 places 758 (33%) confidently at its HLA-A, 466 (20%) confidently on the inserted copy and 403 (17%) on it at MAPQ<25 (19 of 24 libraries have confident reads there; `mhc_cn1_hlaA_insertion_reads.tsv`). Reads on the insertion cannot be lifted and become unmapped in both CN1 lifts, which is the HLA-A loss in §3 and in the tables above. The inserted copy was not compared with a named HLA sequence (it is in the position of the HLA-Y insertion haplotype described in the literature, but that identification was not tested here).

## 7. D. Lindo 2016 Table 4 HLA-DQA1 SNPs (aggregate only)

Pooled allele read counts over the 23 Prince Rupert Harbour exome libraries (no per-library allele counts are stored). Site coordinates: hs37d5/GRCh38 from dbSNP; CHM13/CN1 by pairwise alignment of the GRCh38 DQA1 segment. All nine sites lie inside the levioSAM2 defer-target BED on both GRC builds. The CHM13 DQA1 segment is 90.6% identical to GRCh38 over 6 kb (CN1: 99.3%) and its reference base is the *derived* allele at 8 of the 9 sites (all but rs3187964, where it is ancestral G; it differs from the GRC base at 7 of 9).

**Track filter (MAPQ ≥ 25, BQ ≥ 20, duplicates removed)** — ancestral/derived reads (derived fraction):

| SNP       | anc>der   |   paper PRH | hs37d5       | chm13_to_hs37d5   | cn1_to_hs37d5   | grch38       | chm13_to_grch38   | cn1_to_grch38   | cn1          | chm13        | CHM13 ref base   | libs anc/der/any on chm13   | libs anc/der/any on hs37d5   |
|:----------|:----------|------------:|:-------------|:------------------|:----------------|:-------------|:------------------|:----------------|:-------------|:-------------|:-----------------|:----------------------------|:-----------------------------|
| rs9272426 | A>G       |        1    | 0/15 (1.00)  | 0/15 (1.00)       | 0/15 (1.00)     | 0/15 (1.00)  | 0/15 (1.00)       | 0/15 (1.00)     | 0/15 (1.00)  | 0/134 (1.00) | G                | 0/15/15                     | 0/8/8                        |
| rs3207966 | G>A       |        1    | 10/15 (0.60) | 10/15 (0.60)      | 10/15 (0.60)    | 10/15 (0.60) | 10/15 (0.60)      | 10/15 (0.60)    | 10/15 (0.60) | 2/163 (0.99) | A                | 2/15/16                     | 4/10/12                      |
| rs3187964 | G>C       |        0    | 30/0 (0.00)  | 30/0 (0.00)       | 30/0 (0.00)     | 30/0 (0.00)  | 30/0 (0.00)       | 30/0 (0.00)     | 30/0 (0.00)  | 186/0 (0.00) | G                | 17/0/17                     | 12/0/12                      |
| rs1047985 | G>A       |        1    | 17/27 (0.61) | 17/27 (0.61)      | 17/27 (0.61)    | 17/27 (0.61) | 17/27 (0.61)      | 17/27 (0.61)    | 17/27 (0.61) | 4/199 (0.98) | A                | 4/15/17                     | 8/11/15                      |
| rs1047989 | C>A       |        1    | 1/87 (0.99)  | 1/87 (0.99)       | 1/87 (0.99)     | 1/87 (0.99)  | 1/87 (0.99)       | 1/87 (0.99)     | 1/87 (0.99)  | 0/181 (1.00) | A                | 0/20/20                     | 1/16/16                      |
| rs1047993 | C>T       |        1    | 11/72 (0.87) | 11/72 (0.87)      | 11/72 (0.87)    | 11/72 (0.87) | 11/72 (0.87)      | 11/72 (0.87)    | 11/72 (0.87) | 8/130 (0.94) | T                | 5/18/19                     | 6/13/15                      |
| rs10093   | G>C       |        0.89 | 1/93 (0.99)  | 1/93 (0.99)       | 1/93 (0.99)     | 1/93 (0.99)  | 1/93 (0.99)       | 1/93 (0.99)     | 1/93 (0.99)  | 1/190 (0.99) | C                | 1/15/15                     | 1/13/13                      |
| rs1129765 | T>C       |        0.84 | 4/96 (0.96)  | 4/96 (0.96)       | 4/96 (0.96)     | 4/96 (0.96)  | 4/96 (0.96)       | 4/96 (0.96)     | 4/96 (0.96)  | 6/209 (0.97) | C                | 3/14/14                     | 2/12/12                      |
| rs1142323 | A>G       |        0.77 | 4/73 (0.95)  | 4/73 (0.95)       | 4/73 (0.95)     | 4/73 (0.95)  | 4/73 (0.95)       | 4/73 (0.95)     | 4/73 (0.95)  | 6/193 (0.97) | G                | 2/15/15                     | 2/13/13                      |

**Replication filter of LITERATURE_VALIDATION.md (MAPQ ≥ 30, BQ ≥ 20, duplicates kept)** — the hs37d5 column reproduces `hla_dqa1_table4_replication.tsv` exactly:

| SNP       | anc>der   |   paper PRH | hs37d5        | chm13_to_hs37d5   | cn1_to_hs37d5   | grch38        | chm13_to_grch38   | cn1_to_grch38   | cn1           | chm13           | CHM13 ref base   | libs anc/der/any on chm13   | libs anc/der/any on hs37d5   |
|:----------|:----------|------------:|:--------------|:------------------|:----------------|:--------------|:------------------|:----------------|:--------------|:----------------|:-----------------|:----------------------------|:-----------------------------|
| rs9272426 | A>G       |        1    | 0/15 (1.00)   | 0/15 (1.00)       | 0/15 (1.00)     | 0/15 (1.00)   | 0/15 (1.00)       | 0/15 (1.00)     | 0/15 (1.00)   | 0/907 (1.00)    | G                | 0/15/15                     | 0/5/5                        |
| rs3207966 | G>A       |        1    | 12/7 (0.37)   | 12/7 (0.37)       | 12/7 (0.37)     | 12/7 (0.37)   | 12/7 (0.37)       | 12/7 (0.37)     | 12/7 (0.37)   | 4/1088 (1.00)   | A                | 2/15/16                     | 3/4/7                        |
| rs3187964 | G>C       |        0    | 36/0 (0.00)   | 36/0 (0.00)       | 36/0 (0.00)     | 36/0 (0.00)   | 36/0 (0.00)       | 36/0 (0.00)     | 36/0 (0.00)   | 1222/0 (0.00)   | G                | 17/0/17                     | 6/0/6                        |
| rs1047985 | G>A       |        1    | 53/45 (0.46)  | 53/45 (0.46)      | 53/45 (0.46)    | 53/45 (0.46)  | 53/45 (0.46)      | 53/45 (0.46)    | 53/45 (0.46)  | 8/1279 (0.99)   | A                | 3/15/17                     | 6/6/11                       |
| rs1047989 | C>A       |        1    | 6/293 (0.98)  | 6/293 (0.98)      | 6/293 (0.98)    | 6/293 (0.98)  | 6/293 (0.98)      | 6/293 (0.98)    | 6/293 (0.98)  | 0/903 (1.00)    | A                | 0/20/20                     | 1/14/14                      |
| rs1047993 | C>T       |        1    | 64/232 (0.78) | 64/232 (0.78)     | 64/232 (0.78)   | 64/232 (0.78) | 64/232 (0.78)     | 64/232 (0.78)   | 64/232 (0.78) | 26/623 (0.96)   | T                | 5/18/19                     | 6/11/14                      |
| rs10093   | G>C       |        0.89 | 0/435 (1.00)  | 0/435 (1.00)      | 0/435 (1.00)    | 0/435 (1.00)  | 0/435 (1.00)      | 0/435 (1.00)    | 0/435 (1.00)  | 0/1257 (1.00)   | C                | 0/15/15                     | 0/13/13                      |
| rs1129765 | T>C       |        0.84 | 10/444 (0.98) | 10/444 (0.98)     | 10/444 (0.98)   | 10/444 (0.98) | 10/444 (0.98)     | 10/444 (0.98)   | 10/444 (0.98) | 33/1405 (0.98)  | C                | 2/14/14                     | 1/12/12                      |
| rs1142323 | A>G       |        0.77 | 11/326 (0.97) | 11/326 (0.97)     | 11/326 (0.97)   | 11/326 (0.97) | 11/326 (0.97)     | 11/326 (0.97)   | 11/326 (0.97) | 104/1225 (0.92) | G                | 2/15/15                     | 2/12/12                      |

**No mapping-quality filter (BQ ≥ 20, duplicates kept):**

| SNP       | anc>der   |   paper PRH | hs37d5         | chm13_to_hs37d5   | cn1_to_hs37d5   | grch38         | chm13_to_grch38   | cn1_to_grch38   | cn1            | chm13           | CHM13 ref base   | libs anc/der/any on chm13   | libs anc/der/any on hs37d5   |
|:----------|:----------|------------:|:---------------|:------------------|:----------------|:---------------|:------------------|:----------------|:---------------|:----------------|:-----------------|:----------------------------|:-----------------------------|
| rs9272426 | A>G       |        1    | 0/236 (1.00)   | 0/236 (1.00)      | 0/236 (1.00)    | 0/238 (1.00)   | 0/238 (1.00)      | 0/238 (1.00)    | 0/252 (1.00)   | 0/919 (1.00)    | G                | 0/16/16                     | 0/13/13                      |
| rs3207966 | G>A       |        1    | 157/234 (0.60) | 157/234 (0.60)    | 157/234 (0.60)  | 157/232 (0.60) | 156/232 (0.60)    | 157/232 (0.60)  | 157/248 (0.61) | 55/1089 (0.95)  | A                | 6/15/17                     | 5/14/15                      |
| rs3187964 | G>C       |        0    | 537/0 (0.00)   | 537/0 (0.00)      | 537/0 (0.00)    | 534/0 (0.00)   | 533/0 (0.00)      | 534/0 (0.00)    | 550/0 (0.00)   | 1293/0 (0.00)   | G                | 18/0/18                     | 17/0/17                      |
| rs1047985 | G>A       |        1    | 231/412 (0.64) | 231/412 (0.64)    | 231/412 (0.64)  | 229/412 (0.64) | 222/412 (0.65)    | 229/412 (0.64)  | 231/426 (0.65) | 120/1279 (0.91) | A                | 7/15/18                     | 8/14/17                      |
| rs1047989 | C>A       |        1    | 20/712 (0.97)  | 20/712 (0.97)     | 20/712 (0.97)   | 19/712 (0.97)  | 13/711 (0.98)     | 19/712 (0.97)   | 19/716 (0.97)  | 7/1038 (0.99)   | A                | 1/20/20                     | 2/19/19                      |
| rs1047993 | C>T       |        1    | 101/394 (0.80) | 101/394 (0.80)    | 101/394 (0.80)  | 101/395 (0.80) | 101/395 (0.80)    | 101/395 (0.80)  | 101/394 (0.80) | 86/646 (0.88)   | T                | 6/18/19                     | 6/15/17                      |
| rs10093   | G>C       |        0.89 | 2/562 (1.00)   | 2/562 (1.00)      | 2/562 (1.00)    | 4/562 (0.99)   | 4/562 (0.99)      | 4/562 (0.99)    | 3/562 (0.99)   | 3/1261 (1.00)   | C                | 2/15/15                     | 2/13/13                      |
| rs1129765 | T>C       |        0.84 | 13/589 (0.98)  | 13/589 (0.98)     | 13/589 (0.98)   | 13/589 (0.98)  | 13/589 (0.98)     | 13/589 (0.98)   | 12/589 (0.98)  | 35/1410 (0.98)  | C                | 3/14/14                     | 2/12/12                      |
| rs1142323 | A>G       |        0.77 | 15/466 (0.97)  | 15/466 (0.97)     | 15/466 (0.97)   | 15/466 (0.97)  | 15/466 (0.97)     | 15/466 (0.97)   | 14/466 (0.97)  | 106/1226 (0.92) | G                | 2/15/15                     | 2/13/13                      |

Findings. (i) The three hs37d5-coordinate arms give identical counts at all nine sites under every filter: the lift cannot change this locus (defer BED), and the earlier statement that reference choice is not the cause was true only for *lifted* references. (ii) Native CN1 also gives the hs37d5 counts (its DQA1 allele is GRC-like). (iii) Native CHM13 changes the picture: 1.7–8.9× more confident deduplicated reads cover each site, and at the two discordant 5′UTR SNPs the derived fraction rises from 0.37/0.46 (replication filter) or 0.60/0.61 (track filter) on hs37d5 to 0.996/0.994 and 0.99/0.98 on CHM13. (iv) The cause is visible in the MAPQ<25 reads: on hs37d5 the derived-allele reads at these two sites are mostly multi-mapped with HLA-DQA2 and filtered out (rs3207966 76 anc / 194 der; rs1047985 102 / 314 at MAPQ<25), whereas on CHM13 it is the ancestral-allele reads that are filtered (51 / 1 and 103 / 0). Each reference favours its own DQA1 lineage. (v) Without any MAPQ filter the derived fraction is 0.60/0.64 on hs37d5 and 0.95/0.91 on CHM13 (6 and 7 of 17/18 covered libraries have at least one ancestral read).

**Conclusion for D.** Reference choice does change the conclusion, but only when the reads are mapped to and counted on CHM13 natively; lifting to hs37d5 (either T2T source) reproduces the hs37d5 result. On CHM13 all nine SNPs agree in direction with Table 4, and the two 5′UTR SNPs previously reported as *not replicated* show derived read fractions of 0.98–0.99 (0.91–0.95 without a MAPQ filter) against the paper's 1.0. The earlier discordance is therefore mainly reference bias of GRC against the PRH DQA1 haplotype, not a failure of the paper's result. Ancestral-allele reads remain in a minority of libraries on every reference, so strict fixation is not demonstrated; these are pooled read fractions weighted by library depth, not allele frequencies, and CHM13 has the mirror-image bias against GRC-like haplotypes. Both discordant SNPs are G>A (damage-type) changes; the libraries are UDG-treated with 0.4–5.4% terminal C>T, far too little to produce these fractions.

## 8. Sensitivity arm: Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports; not in any statistic above)

| library   | region   |   hs37d5 |   chm13_to_hs37d5 |   cn1_to_hs37d5 |   grch38 |   chm13_to_grch38 |   cn1_to_grch38 |   chm13 |   cn1 |
|:----------|:---------|---------:|------------------:|----------------:|---------:|------------------:|----------------:|--------:|------:|
| Brazil12  | MHC      |     3005 |              3002 |            2998 |     3008 |              3045 |            3038 |    2979 |  2983 |
| Brazil12  | MHC_CDS  |     1965 |              1967 |            1964 |     1965 |              1976 |            1978 |    1948 |  1969 |
| Brazil2   | MHC      |    19574 |             19560 |           19589 |    19575 |             19676 |           19709 |   19594 | 19577 |
| Brazil2   | MHC_CDS  |     1604 |              1606 |            1602 |     1602 |              1609 |            1604 |    1609 |  1592 |

Non-damage mismatch rate per aligned base (all confident deduplicated reads, MHC):

| library   |   hs37d5 |   chm13_to_hs37d5 |   cn1_to_hs37d5 |   grch38 |   chm13_to_grch38 |   cn1_to_grch38 |   chm13 |     cn1 |
|:----------|---------:|------------------:|----------------:|---------:|------------------:|----------------:|--------:|--------:|
| Brazil12  |  0.03583 |           0.03582 |         0.03585 |  0.03581 |           0.03606 |         0.03612 | 0.03583 | 0.0357  |
| Brazil2   |  0.00312 |           0.00311 |         0.00304 |  0.00312 |           0.00319 |         0.00312 | 0.00302 | 0.00326 |

These exports contain only reads the original authors had aligned to GRCh37. Brazil12's non-damage mismatch rate (3.6%) is 15× the primary-library median (0.24%); Brazil2's (0.31%) is similar to it. Lifted minus direct MHC reads: Brazil12 chm13_to_hs37d5 -3 (-0.10%), cn1_to_hs37d5 -7 (-0.23%), chm13_to_grch38 +37 (+1.23%), cn1_to_grch38 +30 (+1.00%); Brazil2 chm13_to_hs37d5 -14 (-0.07%), cn1_to_hs37d5 +15 (+0.08%), chm13_to_grch38 +101 (+0.52%), cn1_to_grch38 +134 (+0.68%). All values in this section are **provisional** (subsampled, pre-aligned input) and carry no weight in the verdict.

## 9. Null and negative results, stated plainly

* CHM13→hs37d5 versus direct hs37d5: null (+0.021% reads; 286 reads gained, 113 lost out of 895,368).
* CN1→hs37d5 versus direct hs37d5: negative (-0.287% reads, 23/24 libraries; class II -1.11%).
* CN1→GRCh38 versus direct GRCh38: null overall (-0.005%, p=0.153), negative over CDS (-0.092%, 18/24 libraries) and in class II (-0.95%).
* CHM13→GRCh38 versus direct GRCh38: small positive (+0.294% reads, +0.170% CDS reads), but with a higher mismatch rate (+1.31%), and negative in class II (-0.12%).
* CN1 versus CHM13 natively: negative for CN1 on every whole-interval metric (reads -0.72%, CDS reads -0.96%, bases ≥1× -0.48%, MAPQ<25 fraction +3.3%, mismatch rate +15.7%).
* C4A, C4B: no arm resolves them. Confident deduplicated CDS reads pooled over 24 libraries: C4A 3/3/4/3/3/4/2/4, C4B 8/8/8/8/8/8/8/8 (arm order as in §2). Over the whole C4A gene (CDS + introns) the CN1→GRCh38 lift has 83 reads against 3 direct; 79 of the 80 gained come from reads that are MAPQ<25 on GRCh38 (split between C4A and C4B), so their assignment to C4A rests on the CN1 haplotype and is not validated.
* HLA-DRB4: not represented in any reference; nothing can be said.

## Files

`mhc_region_by_arm.tsv`, `mhc_gene_by_arm.tsv`, `mhc_mismatch_by_arm.tsv`, `mhc_paired_stats.tsv`, `mhc_read_moves.tsv`, `mhc_read_moves_gene_summary.tsv`, `mhc_read_moves_by_library.tsv`, `mhc_read_moves_quality.tsv`, `mhc_dqa1_table4_by_arm.tsv`, `mhc_lift_bed_overlap.tsv`, `mhc_reference_gene_content.tsv`, `mhc_drb_c4_paralogue_evidence.tsv`, `mhc_hlaA_like_copies.tsv`, `mhc_cn1_hlaA_insertion_reads.tsv`, `mhc_read_lookup_qc.tsv`, `mhc_annotation.tar.gz` (per-build gene/CDS/sub-region models, Liftoff GFFs, DQA1 site maps); methods in `mhc_METHODS.md`; code in `mhc_code.tar.gz`.

## 10. Follow-up experiment: re-lift of the CHM13 MHC reads without the defer-target BED

Question from the lead: can the native CHM13 gain be carried into GRC coordinates if the levioSAM2 defer-target BED is removed, and at what cost? levioSAM2 0.5.0 runs this configuration as such (`-D` simply omitted); no other tool was substituted. For every library the reads of the CHM13 MHC window ± 1 Mb were re-lifted to hs37d5 and to GRCh38 with the same chains, `-G 0`, the same commit-source BED and the same commit rules (`mapq:25`, `hdist:5`), and separately with the edit-distance rule relaxed to **`hdist:15`** (the largest post-lift NM of any MAPQ ≥ 25 lifted read was 14 in the test library; at hdist:15, 0 confident CHM13 MHC reads were deferred for edit distance in the 26 libraries, against 28,044 at hdist:5 on GRCh38). As in `04_leviosam2_adna.sh`, committed records are kept where the chain puts them and deferred reads (source MAPQ < 25, post-lift NM above the cut-off, or not liftable) take their direct-GRC record. `*_strict` arms are identical except that reads the chain could not lift are left unmapped instead of taking the direct-GRC record. Reads outside the CHM13 window keep their standard-lift record. Filters, duplicate removal, gene models and statistics are those of §2–§6 (24 primary libraries; Brazil2/Brazil12 flagged and excluded).

**Control.** The same procedure run *with* the defer BED reproduces the standard lifted arm: confident reads, deduplicated reads and bases ≥1× are identical in 104 of 104 library × target × region rows (MHC and MHC CDS, 26 libraries); the non-damage mismatch count differs by 1 in 5 rows (a different, equally scored duplicate representative).

### 10.1 Confident deduplicated reads (sum over 24 primary libraries)

| coordinates   | unit         |   direct |   standard_lift |   nodefer_hd5 |   nodefer_hd15 |   nodefer_hd5_strict |   nodefer_hd15_strict |   native CHM13 |   nodefer_hd5: gain vs direct |   nodefer_hd15: gain vs direct |   native gain vs direct |
|:--------------|:-------------|---------:|----------------:|--------------:|---------------:|---------------------:|----------------------:|---------------:|------------------------------:|-------------------------------:|------------------------:|
| hs37d5        | MHC          |  895,368 |         895,539 |       904,237 |        906,174 |              899,251 |               901,185 |        903,704 |                        +8,869 |                        +10,806 |                  +8,336 |
| hs37d5        | MHC_CDS      |  567,135 |         567,270 |       571,887 |        572,906 |              570,764 |               571,782 |        571,853 |                        +4,752 |                         +5,771 |                  +4,718 |
| hs37d5        | HLA-DQA1 CDS |      275 |             275 |           707 |            887 |                  707 |                   887 |            937 |                          +432 |                           +612 |                    +662 |
| hs37d5        | HLA-DQB1 CDS |      837 |             837 |         1,115 |          1,354 |                1,053 |                 1,293 |          1,435 |                          +278 |                           +517 |                    +598 |
| hs37d5        | HLA-C CDS    |    1,507 |           1,507 |         2,156 |          2,428 |                2,154 |                 2,426 |          2,392 |                          +649 |                           +921 |                    +885 |
| hs37d5        | HLA-A CDS    |    2,048 |           2,095 |         2,700 |          2,719 |                2,651 |                 2,670 |          2,421 |                          +652 |                           +671 |                    +373 |
| hs37d5        | HLA-B CDS    |    2,698 |           2,700 |         2,812 |          2,905 |                2,784 |                 2,876 |          2,385 |                          +114 |                           +207 |                    -313 |
| hs37d5        | HLA-DRB1 CDS |    1,446 |           1,443 |         2,003 |          2,061 |                1,729 |                 1,787 |          1,499 |                          +557 |                           +615 |                     +53 |
| grch38        | MHC          |  895,369 |         897,871 |       903,552 |        905,491 |              899,248 |               901,182 |        903,704 |                        +8,183 |                        +10,122 |                  +8,335 |
| grch38        | MHC_CDS      |  566,859 |         567,819 |       571,352 |        572,373 |              570,489 |               571,507 |        571,853 |                        +4,493 |                         +5,514 |                  +4,994 |
| grch38        | HLA-DQA1 CDS |      275 |             275 |           707 |            887 |                  707 |                   887 |            937 |                          +432 |                           +612 |                    +662 |
| grch38        | HLA-DQB1 CDS |      837 |             830 |         1,108 |          1,348 |                1,053 |                 1,293 |          1,435 |                          +271 |                           +511 |                    +598 |
| grch38        | HLA-C CDS    |    1,507 |           1,618 |         2,156 |          2,428 |                2,154 |                 2,426 |          2,392 |                          +649 |                           +921 |                    +885 |
| grch38        | HLA-A CDS    |    2,048 |           2,447 |         2,700 |          2,719 |                2,651 |                 2,670 |          2,421 |                          +652 |                           +671 |                    +373 |
| grch38        | HLA-B CDS    |    2,698 |           2,695 |         2,812 |          2,905 |                2,784 |                 2,876 |          2,385 |                          +114 |                           +207 |                    -313 |
| grch38        | HLA-DRB1 CDS |    1,446 |           1,229 |         1,809 |          1,869 |                1,729 |                 1,787 |          1,499 |                          +363 |                           +423 |                     +53 |

Paired per-library statistics (median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries higher/lower/tied):

| coordinates   | unit         | standard lift vs direct                     | nodefer_hd5 vs direct                          | nodefer_hd5 vs standard lift                   | nodefer_hd15 vs direct                         | nodefer_hd15 vs standard lift                  | native CHM13 vs direct                         |
|:--------------|:-------------|:--------------------------------------------|:-----------------------------------------------|:-----------------------------------------------|:-----------------------------------------------|:-----------------------------------------------|:-----------------------------------------------|
| hs37d5        | MHC          | +0.02% [+0.00, +0.03]; p=0.003; 16/2/6      | +0.96% [+0.92, +1.06]; p=2.7e-05; 23/0/1       | +0.92% [+0.89, +1.03]; p=2.7e-05; 23/0/1       | +1.18% [+1.09, +1.31]; p=1.2e-07; 24/0/0       | +1.17% [+1.09, +1.23]; p=1.2e-07; 24/0/0       | +0.84% [+0.75, +0.91]; p=2.7e-05; 23/0/1       |
| hs37d5        | MHC_CDS      | +0.02% [+0.01, +0.03]; p=2.9e-04; 17/1/6    | +0.77% [+0.73, +0.87]; p=2.7e-05; 23/0/1       | +0.74% [+0.71, +0.84]; p=2.7e-05; 23/0/1       | +0.92% [+0.85, +1.10]; p=2.7e-05; 23/0/1       | +0.88% [+0.82, +1.06]; p=2.7e-05; 23/0/1       | +0.76% [+0.64, +0.82]; p=3.1e-05; 22/1/1       |
| hs37d5        | classI       | +0.03% [+0.00, +0.04]; p=0.003; 16/2/6      | +0.97% [+0.87, +1.13]; p=2.7e-05; 23/0/1       | +0.95% [+0.87, +1.11]; p=2.7e-05; 23/0/1       | +1.15% [+1.00, +1.28]; p=2.7e-05; 23/0/1       | +1.08% [+1.01, +1.24]; p=2.7e-05; 23/0/1       | +0.31% [+0.22, +0.41]; p=1.1e-04; 20/3/1       |
| hs37d5        | classIII     | +0.04% [+0.02, +0.06]; p=1.3e-04; 19/0/5    | +0.74% [+0.67, +0.84]; p=2.7e-05; 23/0/1       | +0.71% [+0.62, +0.80]; p=2.7e-05; 23/0/1       | +0.75% [+0.69, +0.84]; p=2.7e-05; 23/0/1       | +0.73% [+0.63, +0.80]; p=2.7e-05; 23/0/1       | +0.60% [+0.47, +0.68]; p=4.0e-05; 22/0/2       |
| hs37d5        | classII      | -0.03% [-0.04, -0.01]; p=1.8e-04; 0/18/6    | +1.23% [+0.92, +1.33]; p=2.7e-05; 23/0/1       | +1.26% [+0.96, +1.33]; p=2.7e-05; 23/0/1       | +1.76% [+1.65, +1.93]; p=1.8e-05; 24/0/0       | +1.76% [+1.70, +1.96]; p=1.8e-05; 24/0/0       | +2.22% [+1.90, +2.48]; p=4.3e-05; 22/1/1       |
| hs37d5        | HLA-DQA1 CDS | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24        | +133.33% [+100.00, +188.37]; p=3.9e-05; 22/0/2 | +133.33% [+100.00, +188.37]; p=3.9e-05; 22/0/2 | +207.14% [+133.33, +250.00]; p=3.9e-05; 22/0/2 | +207.14% [+133.33, +250.00]; p=3.9e-05; 22/0/2 | +221.74% [+133.33, +265.12]; p=5.5e-05; 22/1/1 |
| hs37d5        | HLA-DQB1 CDS | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24        | +27.27% [+22.11, +40.30]; p=5.6e-05; 21/0/3    | +27.27% [+22.11, +40.30]; p=5.6e-05; 21/0/3    | +58.33% [+50.00, +71.70]; p=4.0e-05; 22/0/2    | +58.33% [+50.00, +71.70]; p=4.0e-05; 22/0/2    | +72.38% [+50.00, +84.91]; p=4.0e-05; 22/0/2    |
| hs37d5        | HLA-C CDS    | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24        | +33.33% [+25.00, +41.18]; p=8.7e-05; 20/0/4    | +33.33% [+25.00, +41.18]; p=8.7e-05; 20/0/4    | +52.29% [+41.67, +63.89]; p=5.9e-05; 21/0/3    | +52.29% [+41.67, +63.92]; p=5.9e-05; 21/0/3    | +50.00% [+33.33, +58.76]; p=8.8e-05; 20/0/4    |
| hs37d5        | HLA-A CDS    | +1.20% [+0.00, +2.77]; p=9.2e-04; 14/0/10   | +33.33% [+26.09, +40.91]; p=4.0e-05; 22/0/2    | +30.43% [+22.36, +37.50]; p=4.0e-05; 22/0/2    | +33.33% [+24.57, +43.53]; p=4.0e-05; 22/0/2    | +30.43% [+22.47, +35.71]; p=4.0e-05; 22/0/2    | +18.64% [+8.33, +28.24]; p=2.0e-04; 19/3/2     |
| hs37d5        | HLA-B CDS    | +0.00% [+0.00, +0.00]; p=0.157; 2/0/22      | +5.03% [+0.00, +6.51]; p=0.001; 16/3/5         | +4.86% [+0.00, +6.51]; p=0.001; 16/3/5         | +8.96% [+2.73, +10.56]; p=3.1e-04; 18/2/4      | +8.96% [+2.33, +10.42]; p=3.1e-04; 18/2/4      | -11.30% [-14.22, -4.67]; p=1.6e-04; 2/20/2     |
| hs37d5        | HLA-DRB1 CDS | +0.00% [+0.00, +0.00]; p=0.083; 0/3/21      | +38.42% [+30.30, +44.44]; p=5.9e-05; 21/0/3    | +38.42% [+30.30, +44.44]; p=5.9e-05; 21/0/3    | +45.71% [+35.64, +51.61]; p=8.8e-05; 20/0/4    | +46.09% [+36.20, +51.61]; p=5.9e-05; 21/0/3    | +3.69% [-11.09, +14.29]; p=0.497; 11/10/3      |
| grch38        | MHC          | +0.29% [+0.26, +0.34]; p=2.7e-05; 23/0/1    | +0.87% [+0.84, +0.99]; p=2.7e-05; 23/0/1       | +0.61% [+0.60, +0.65]; p=2.7e-05; 23/0/1       | +1.10% [+1.06, +1.21]; p=1.2e-07; 24/0/0       | +0.81% [+0.74, +0.90]; p=1.8e-05; 24/0/0       | +0.83% [+0.75, +0.91]; p=2.7e-05; 23/0/1       |
| grch38        | MHC_CDS      | +0.17% [+0.15, +0.19]; p=4.0e-05; 22/0/2    | +0.73% [+0.68, +0.83]; p=2.7e-05; 23/0/1       | +0.57% [+0.52, +0.65]; p=2.7e-05; 23/0/1       | +0.87% [+0.83, +1.06]; p=2.7e-05; 23/0/1       | +0.72% [+0.66, +0.81]; p=2.7e-05; 23/0/1       | +0.80% [+0.66, +0.88]; p=3.1e-05; 22/1/1       |
| grch38        | classI       | +0.58% [+0.53, +0.64]; p=2.7e-05; 23/0/1    | +0.97% [+0.87, +1.13]; p=2.7e-05; 23/0/1       | +0.44% [+0.31, +0.51]; p=2.7e-05; 23/0/1       | +1.15% [+1.00, +1.28]; p=2.7e-05; 23/0/1       | +0.56% [+0.44, +0.65]; p=2.7e-05; 23/0/1       | +0.31% [+0.21, +0.42]; p=1.1e-04; 20/3/1       |
| grch38        | classIII     | +0.16% [+0.14, +0.18]; p=3.9e-05; 22/0/2    | +0.74% [+0.69, +0.84]; p=2.7e-05; 23/0/1       | +0.60% [+0.51, +0.72]; p=2.7e-05; 23/0/1       | +0.75% [+0.69, +0.84]; p=2.7e-05; 23/0/1       | +0.62% [+0.53, +0.75]; p=2.7e-05; 23/0/1       | +0.60% [+0.47, +0.68]; p=4.0e-05; 22/0/2       |
| grch38        | classII      | -0.12% [-0.20, -0.06]; p=4.7e-04; 3/18/3    | +0.84% [+0.72, +1.07]; p=4.0e-05; 22/0/2       | +0.98% [+0.80, +1.18]; p=2.7e-05; 23/0/1       | +1.52% [+1.39, +1.69]; p=1.8e-05; 24/0/0       | +1.64% [+1.45, +1.78]; p=1.2e-07; 24/0/0       | +2.22% [+1.90, +2.47]; p=4.3e-05; 22/1/1       |
| grch38        | HLA-DQA1 CDS | +0.00% [+0.00, +0.00]; p=n/a; 0/0/24        | +133.33% [+100.00, +188.37]; p=3.9e-05; 22/0/2 | +133.33% [+100.00, +188.37]; p=3.9e-05; 22/0/2 | +207.14% [+133.33, +250.00]; p=3.9e-05; 22/0/2 | +207.14% [+133.33, +250.00]; p=3.9e-05; 22/0/2 | +221.74% [+133.33, +265.12]; p=5.5e-05; 22/1/1 |
| grch38        | HLA-DQB1 CDS | +0.00% [+0.00, +0.00]; p=0.034; 0/5/19      | +27.27% [+21.43, +47.76]; p=5.5e-05; 21/0/3    | +28.57% [+21.43, +41.22]; p=5.6e-05; 21/0/3    | +57.14% [+50.00, +71.70]; p=4.0e-05; 22/0/2    | +58.65% [+41.05, +71.70]; p=4.0e-05; 22/0/2    | +72.38% [+50.00, +84.91]; p=4.0e-05; 22/0/2    |
| grch38        | HLA-C CDS    | +6.88% [+0.00, +8.50]; p=6.5e-04; 15/0/9    | +33.33% [+25.00, +41.18]; p=8.7e-05; 20/0/4    | +20.00% [+15.65, +31.17]; p=2.0e-04; 18/0/6    | +52.29% [+33.33, +63.89]; p=5.9e-05; 21/0/3    | +42.86% [+32.80, +50.00]; p=1.3e-04; 19/0/5    | +50.00% [+39.13, +58.75]; p=8.8e-05; 20/0/4    |
| grch38        | HLA-A CDS    | +18.18% [+13.14, +25.00]; p=8.8e-05; 20/0/4 | +33.33% [+26.09, +40.91]; p=4.0e-05; 22/0/2    | +10.81% [+8.59, +13.08]; p=1.3e-04; 19/0/5     | +33.33% [+24.57, +42.86]; p=4.0e-05; 22/0/2    | +11.05% [+9.71, +13.99]; p=8.7e-05; 20/0/4     | +18.64% [+5.98, +28.22]; p=2.0e-04; 19/3/2     |
| grch38        | HLA-B CDS    | +0.00% [+0.00, +0.00]; p=0.490; 4/6/14      | +5.03% [+0.00, +6.51]; p=0.001; 16/3/5         | +5.01% [+0.00, +7.24]; p=0.001; 16/3/5         | +8.96% [+2.73, +10.56]; p=3.1e-04; 18/2/4      | +9.22% [+3.30, +11.20]; p=4.9e-04; 17/2/5      | -11.30% [-14.58, -4.67]; p=1.6e-04; 2/20/2     |
| grch38        | HLA-DRB1 CDS | -15.71% [-16.67, -12.17]; p=1.3e-04; 0/19/5 | +25.83% [+18.18, +33.33]; p=1.3e-04; 19/2/3    | +48.28% [+37.21, +56.19]; p=5.9e-05; 21/0/3    | +31.17% [+22.58, +44.01]; p=1.3e-04; 19/2/3    | +55.60% [+44.19, +69.22]; p=5.9e-05; 21/0/3    | +3.69% [-10.90, +14.29]; p=0.497; 11/10/3      |

Breadth, and the strict variants:

| coordinates   | unit    | metric                | nodefer_hd5 vs direct                    | nodefer_hd15 vs direct                   | nodefer_hd5_strict vs direct             | nodefer_hd15_strict vs direct            |
|:--------------|:--------|:----------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|:-----------------------------------------|
| hs37d5        | MHC     | bases ≥1×             | +0.75% [+0.62, +0.89]; p=2.7e-05; 23/0/1 | +0.99% [+0.88, +1.13]; p=1.2e-07; 24/0/0 | +0.01% [-0.12, +0.13]; p=0.503; 12/11/1  | +0.21% [+0.11, +0.46]; p=0.009; 18/6/0   |
| hs37d5        | MHC_CDS | bases ≥1×             | +0.74% [+0.69, +0.78]; p=2.7e-05; 23/0/1 | +0.86% [+0.80, +0.91]; p=1.2e-07; 24/0/0 | +0.61% [+0.55, +0.67]; p=2.7e-05; 23/0/1 | +0.74% [+0.67, +0.83]; p=1.2e-07; 24/0/0 |
| hs37d5        | MHC     | confident dedup reads | +0.96% [+0.92, +1.06]; p=2.7e-05; 23/0/1 | +1.18% [+1.09, +1.31]; p=1.2e-07; 24/0/0 | +0.45% [+0.39, +0.53]; p=2.7e-05; 23/0/1 | +0.62% [+0.52, +0.76]; p=1.2e-07; 24/0/0 |
| grch38        | MHC     | bases ≥1×             | +0.68% [+0.59, +0.80]; p=2.7e-05; 23/0/1 | +0.95% [+0.83, +1.11]; p=1.2e-07; 24/0/0 | +0.01% [-0.12, +0.13]; p=0.447; 12/11/1  | +0.21% [+0.10, +0.46]; p=0.008; 18/6/0   |
| grch38        | MHC_CDS | bases ≥1×             | +0.67% [+0.64, +0.76]; p=2.7e-05; 23/0/1 | +0.82% [+0.75, +0.88]; p=1.2e-07; 24/0/0 | +0.61% [+0.55, +0.67]; p=2.7e-05; 23/0/1 | +0.74% [+0.67, +0.83]; p=1.2e-07; 24/0/0 |
| grch38        | MHC     | confident dedup reads | +0.87% [+0.84, +0.99]; p=2.7e-05; 23/0/1 | +1.10% [+1.06, +1.21]; p=1.2e-07; 24/0/0 | +0.45% [+0.39, +0.53]; p=2.7e-05; 23/0/1 | +0.62% [+0.53, +0.76]; p=1.2e-07; 24/0/0 |

Share of the native CHM13 gain (native CHM13 minus direct GRC, pooled CDS reads) that reaches GRC coordinates: HLA-DQA1 65% (hd5) / 92% (hd15); HLA-DQB1 45% (hd5) / 85% (hd15); HLA-C 73% (hd5) / 104% (hd15); HLA-A 175% (hd5) / 180% (hd15) on GRCh38 (hs37d5: HLA-DQA1 65% / 92%; HLA-DQB1 46% / 86%; HLA-C 73% / 104%; HLA-A 175% / 180%). Values above 100% and the gains at HLA-B and HLA-DRB1 (where native CHM13 has 2,385 and 1,499 reads against 2,698 and 1,446 direct) arise because a no-defer arm is a union: it keeps the direct-GRC record of every read CHM13 could not place or lift, and adds the reads only CHM13 places.

### 10.2 Reads the chain cannot lift

Fate in levioSAM2 of the reads CHM13 places confidently in its MHC (deduplicated on CHM13, pooled), and what direct GRC mapping does with the same reads:

| coordinates   | levioSAM2 outcome (hdist:5)   |   confident dedup CHM13 MHC reads |   % of all |   direct GRC: confident in MHC |   direct GRC: MAPQ<25 |   direct GRC: unmapped |   direct GRC: confident outside MHC |
|:--------------|:------------------------------|----------------------------------:|-----------:|-------------------------------:|----------------------:|-----------------------:|------------------------------------:|
| hs37d5        | committed_lifted              |                           890,090 |      98.49 |                        881,118 |                 7,719 |                  1,237 |                                  16 |
| hs37d5        | deferred_hdist                |                             4,613 |       0.51 |                          2,152 |                   122 |                  2,331 |                                   8 |
| hs37d5        | deferred_unlifted             |                             8,473 |       0.94 |                          5,274 |                   747 |                  2,426 |                                  26 |
| hs37d5        | committed_unliftable          |                               528 |       0.06 |                             65 |                    58 |                    394 |                                  11 |
| grch38        | committed_lifted              |                           890,090 |      98.49 |                        881,121 |                 7,718 |                  1,237 |                                  14 |
| grch38        | deferred_hdist                |                             4,613 |       0.51 |                          2,152 |                   122 |                  2,331 |                                   8 |
| grch38        | deferred_unlifted             |                             6,960 |       0.77 |                          4,741 |                   293 |                  1,900 |                                  26 |
| grch38        | committed_unliftable          |                             2,041 |       0.23 |                            598 |                   512 |                    920 |                                  11 |

`deferred_unlifted` = the chain has no block for the read, or lifting would change its CIGAR (`-G 0`); `committed_unliftable` = the read lies in the commit-source BED (CHM13 sequence without GRC counterpart). Together 9,001 (GRCh38) and 9,001 (hs37d5) confident CHM13 MHC reads cannot be lifted. Most are not lost in the standard workflow because direct GRC places them confidently (4,741 of the 6,960 deferred-unlifted on GRCh38), but 2,820 (GRCh38) / 2,820 (hs37d5) are placed by CHM13 only and can reach GRC coordinates by neither route. With `hdist:5`, a further 2,331 reads lift but are deferred for edit distance and are unmapped on direct GRC; `hdist:15` commits them.

### 10.3 Cost: mismatches and conflicting placements

| arm                          | MHC non-damage mismatch rate vs direct (all reads)   | MHC CDS                                    |   gained reads (pooled) | mismatch % gained / retained (pooled)   | gained vs retained, per library         | gained reads with ≥3 non-damage mismatches   |
|:-----------------------------|:-----------------------------------------------------|:-------------------------------------------|------------------------:|:----------------------------------------|:----------------------------------------|:---------------------------------------------|
| chm13_to_hs37d5_nodefer_hd5  | +6.68% [+5.69, +7.55]; p=2.7e-05; 0/23/1             | +6.33% [+5.13, +9.05]; p=2.7e-05; 0/23/1   |                  10,264 | 1.87 / 0.21                             | +695% [+669, +811]; p=2.4e-07; 0/23/0   | 18% (retained 0.8%)                          |
| chm13_to_hs37d5_nodefer_hd15 | +12.35% [+10.49, +15.46]; p=1.2e-07; 0/24/0          | +13.52% [+8.93, +15.88]; p=1.2e-07; 0/24/0 |                  12,828 | 2.78 / 0.21                             | +1039% [+910, +1193]; p=1.2e-07; 0/24/0 | 34% (retained 0.8%)                          |
| chm13_to_grch38_nodefer_hd5  | +6.19% [+5.10, +6.77]; p=2.7e-05; 0/23/1             | +5.56% [+4.06, +8.35]; p=2.7e-05; 0/23/1   |                  10,267 | 1.87 / 0.21                             | +700% [+672, +814]; p=2.4e-07; 0/23/0   | 18% (retained 0.8%)                          |
| chm13_to_grch38_nodefer_hd15 | +12.00% [+10.04, +14.54]; p=1.2e-07; 0/24/0          | +12.49% [+8.32, +14.89]; p=1.2e-07; 0/24/0 |                  12,832 | 2.78 / 0.21                             | +1043% [+912, +1213]; p=1.2e-07; 0/24/0 | 34% (retained 0.8%)                          |

Where the gained reads were on direct GRC (reads; mismatch rate of those reads against the GRC target in brackets), and what is lost:

| arm                          | gained: direct MAPQ<25   | gained: direct unmapped   | gained: direct confident at another MHC locus   | gained: direct confident outside MHC   |   lost: moved to another MHC locus |   lost: unliftable (commit-source) |   lost: other |   net vs direct |
|:-----------------------------|:-------------------------|:--------------------------|:------------------------------------------------|:---------------------------------------|-----------------------------------:|-----------------------------------:|--------------:|----------------:|
| chm13_to_hs37d5_nodefer_hd5  | 7,811 (1.40%)            | 1,397 (3.93%)             | 1,039 (2.89%)                                   | 17 (4.30%)                             |                                990 |                                 69 |            33 |          +8,869 |
| chm13_to_hs37d5_nodefer_hd15 | 7,834 (1.42%)            | 3,569 (5.20%)             | 1,401 (3.76%)                                   | 24 (3.75%)                             |                              1,418 |                                 69 |            33 |         +10,806 |
| chm13_to_grch38_nodefer_hd5  | 7,813 (1.40%)            | 1,399 (3.93%)             | 1,040 (2.89%)                                   | 15 (4.64%)                             |                                990 |                                836 |            33 |          +8,183 |
| chm13_to_grch38_nodefer_hd15 | 7,836 (1.42%)            | 3,572 (5.20%)             | 1,402 (3.76%)                                   | 22 (3.89%)                             |                              1,418 |                                836 |            33 |         +10,122 |

Gained reads by gene (GRCh38 coordinates; hs37d5 is within a few reads of this, `mhc_nodefer_read_moves.tsv`):

| gene (CDS + introns) on GRCh38   |   hd5: gained reads |   hd5: mismatch % gained |   hd5: mismatch % retained |   hd5: gained that conflict with a confident direct placement |   hd15: gained reads |   hd15: mismatch % gained |   hd15: mismatch % retained |   hd15: gained that conflict with a confident direct placement |
|:---------------------------------|--------------------:|-------------------------:|---------------------------:|--------------------------------------------------------------:|---------------------:|--------------------------:|----------------------------:|---------------------------------------------------------------:|
| HLA-DQA1                         |                 452 |                     3.15 |                       2.53 |                                                            17 |                  652 |                      4.19 |                        2.5  |                                                             28 |
| HLA-DQB1                         |                 338 |                     3.51 |                       2.6  |                                                            84 |                  614 |                      4.22 |                        2.57 |                                                            112 |
| HLA-C                            |                 737 |                     2.71 |                       1.89 |                                                           191 |                1,049 |                      3.94 |                        1.85 |                                                            261 |
| HLA-A                            |                 730 |                     1.17 |                       1.62 |                                                            16 |                  772 |                      1.38 |                        1.61 |                                                             19 |
| HLA-B                            |                 301 |                     4.28 |                       1.32 |                                                            33 |                  487 |                      5.25 |                        1.24 |                                                             35 |
| HLA-DRB1                         |                 674 |                     3.19 |                       2.46 |                                                           140 |                  871 |                      3.93 |                        2.32 |                                                            181 |
| HLA-DRB5                         |                 128 |                     4.65 |                       3.07 |                                                            21 |                  321 |                      7.45 |                        2.81 |                                                             92 |
| CYP21A2                          |                 219 |                     0.43 |                       0.21 |                                                           138 |                  226 |                      0.46 |                        0.21 |                                                            141 |
| TNXB                             |                 689 |                     0.4  |                       0.13 |                                                             0 |                  704 |                      0.43 |                        0.13 |                                                              0 |
| intergenic                       |               1,289 |                     2.13 |                       0.24 |                                                            87 |                1,770 |                      3.34 |                        0.24 |                                                            155 |
| other_gene                       |               4,135 |                     1.51 |                       0.18 |                                                           259 |                4,774 |                      2.04 |                        0.18 |                                                            322 |

**Conflicting placements.** 1,040 (hd5) and 1,402 (hd15) of the gained reads are reads that direct GRCh38 also places confidently, but at a different MHC locus — one of the two placements is wrong. Largest pairs at hd15 (no-defer locus ← direct locus): HLA-C ← HLA-B 230; CYP21A2 ← CYP21A1P 141; HLA-DQB1 ← HLA-DQB2 112; HLA-DRB1 ← HLA-DRB5 111; HLA-DRB5 ← HLA-DRB1 84; HLA-DQB2 ← HLA-DQB1 40; HLA-DRB1 ← HLA-DPB1 37; HLA-DQA1 ← HLA-DQA2 28. These are the paralogue pairs of §6 (HLA-C/HLA-B, CYP21A2/CYP21A1P, DQB1/DQB2, DRB1/DRB5, DQA1/DQA2): the no-defer lift imports CHM13's choice between paralogues.

**Reads lifted onto a differently named gene.** Of 890,355 (hd5) / 894,466 (hd15) committed-lifted confident reads in the GRCh38 MHC, 3,098 / 3,637 land on a gene whose name differs from the CHM13 gene they were mapped to (most are annotation differences between builds, `mhc_nodefer_gene_crosswalk.tsv`). The clear misplacements are CHM13 **HLA-DRB3 reads lifted onto GRC HLA-DRB5**: 178 reads at 4.2% non-damage mismatch (hd5) and 364 at 7.0% (hd15), and reads from the CHM13 pseudogene at the HLA-DRB6 position lifted onto GRC HLA-DRB6 (954 at 3.0% / 1,300 at 3.7%). The chain maps the DR52 haplotype segment of CHM13 onto the DR51 segment of GRC, so reads of one paralogue are written onto another.

### 10.4 Lindo 2016 Table 4 HLA-DQA1 SNPs on the no-defer arms (pooled over the 23 Lindo libraries; aggregate only)

Ancestral/derived reads (derived fraction); MAPQ ≥ 25, BQ ≥ 20, duplicates removed. `→hs37d5` = standard lift; `chm13` = native CHM13:

| SNP       | anc>der   |   paper PRH | hs37d5       | →hs37d5      | →hs37d5 no-defer hd5   | →hs37d5 no-defer hd15   | grch38       | →grch38      | →grch38 no-defer hd5   | →grch38 no-defer hd15   | chm13        |
|:----------|:----------|------------:|:-------------|:-------------|:-----------------------|:------------------------|:-------------|:-------------|:-----------------------|:------------------------|:-------------|
| rs9272426 | A>G       |        1    | 0/15 (1.00)  | 0/15 (1.00)  | 0/65 (1.00)            | 0/141 (1.00)            | 0/15 (1.00)  | 0/15 (1.00)  | 0/65 (1.00)            | 0/141 (1.00)            | 0/134 (1.00) |
| rs3207966 | G>A       |        1    | 10/15 (0.60) | 10/15 (0.60) | 10/82 (0.89)           | 10/163 (0.94)           | 10/15 (0.60) | 10/15 (0.60) | 10/82 (0.89)           | 10/163 (0.94)           | 2/163 (0.99) |
| rs3187964 | G>C       |        0    | 30/0 (0.00)  | 30/0 (0.00)  | 115/0 (0.00)           | 193/0 (0.00)            | 30/0 (0.00)  | 30/0 (0.00)  | 115/0 (0.00)           | 193/0 (0.00)            | 186/0 (0.00) |
| rs1047985 | G>A       |        1    | 17/27 (0.61) | 17/27 (0.61) | 17/118 (0.87)          | 16/199 (0.93)           | 17/27 (0.61) | 17/27 (0.61) | 17/118 (0.87)          | 16/199 (0.93)           | 4/199 (0.98) |
| rs1047989 | C>A       |        1    | 1/87 (0.99)  | 1/87 (0.99)  | 1/153 (0.99)           | 1/185 (0.99)            | 1/87 (0.99)  | 1/87 (0.99)  | 1/153 (0.99)           | 1/185 (0.99)            | 0/181 (1.00) |
| rs1047993 | C>T       |        1    | 11/72 (0.87) | 11/72 (0.87) | 11/108 (0.91)          | 11/131 (0.92)           | 11/72 (0.87) | 11/72 (0.87) | 11/108 (0.91)          | 11/131 (0.92)           | 8/130 (0.94) |
| rs10093   | G>C       |        0.89 | 1/93 (0.99)  | 1/93 (0.99)  | 1/112 (0.99)           | 1/159 (0.99)            | 1/93 (0.99)  | 1/93 (0.99)  | 1/112 (0.99)           | 1/159 (0.99)            | 1/190 (0.99) |
| rs1129765 | T>C       |        0.84 | 4/96 (0.96)  | 4/96 (0.96)  | 4/115 (0.97)           | 8/166 (0.95)            | 4/96 (0.96)  | 4/96 (0.96)  | 4/115 (0.97)           | 8/166 (0.95)            | 6/209 (0.97) |
| rs1142323 | A>G       |        0.77 | 4/73 (0.95)  | 4/73 (0.95)  | 4/93 (0.96)            | 7/147 (0.95)            | 4/73 (0.95)  | 4/73 (0.95)  | 4/93 (0.96)            | 7/147 (0.95)            | 6/193 (0.97) |

Same with the earlier replication filter (MAPQ ≥ 30, BQ ≥ 20, duplicates kept):

| SNP       | anc>der   |   paper PRH | hs37d5        | →hs37d5       | →hs37d5 no-defer hd5   | →hs37d5 no-defer hd15   | grch38        | →grch38       | →grch38 no-defer hd5   | →grch38 no-defer hd15   | chm13           |
|:----------|:----------|------------:|:--------------|:--------------|:-----------------------|:------------------------|:--------------|:--------------|:-----------------------|:------------------------|:----------------|
| rs9272426 | A>G       |        1    | 0/15 (1.00)   | 0/15 (1.00)   | 0/340 (1.00)           | 0/916 (1.00)            | 0/15 (1.00)   | 0/15 (1.00)   | 0/340 (1.00)           | 0/916 (1.00)            | 0/907 (1.00)    |
| rs3207966 | G>A       |        1    | 12/7 (0.37)   | 12/7 (0.37)   | 12/465 (0.97)          | 15/1088 (0.99)          | 12/7 (0.37)   | 12/7 (0.37)   | 12/465 (0.97)          | 15/1088 (0.99)          | 4/1088 (1.00)   |
| rs3187964 | G>C       |        0    | 36/0 (0.00)   | 36/0 (0.00)   | 600/0 (0.00)           | 1232/0 (0.00)           | 36/0 (0.00)   | 36/0 (0.00)   | 600/0 (0.00)           | 1232/0 (0.00)           | 1222/0 (0.00)   |
| rs1047985 | G>A       |        1    | 53/45 (0.46)  | 53/45 (0.46)  | 44/654 (0.94)          | 51/1279 (0.96)          | 53/45 (0.46)  | 53/45 (0.46)  | 44/654 (0.94)          | 51/1279 (0.96)          | 8/1279 (0.99)   |
| rs1047989 | C>A       |        1    | 6/293 (0.98)  | 6/293 (0.98)  | 6/726 (0.99)           | 6/932 (0.99)            | 6/293 (0.98)  | 6/293 (0.98)  | 6/726 (0.99)           | 6/932 (0.99)            | 0/903 (1.00)    |
| rs1047993 | C>T       |        1    | 64/232 (0.78) | 64/232 (0.78) | 54/474 (0.90)          | 54/629 (0.92)           | 64/232 (0.78) | 64/232 (0.78) | 54/474 (0.90)          | 54/629 (0.92)           | 26/623 (0.96)   |
| rs10093   | G>C       |        0.89 | 0/435 (1.00)  | 0/435 (1.00)  | 0/649 (1.00)           | 0/1106 (1.00)           | 0/435 (1.00)  | 0/435 (1.00)  | 0/649 (1.00)           | 0/1106 (1.00)           | 0/1257 (1.00)   |
| rs1129765 | T>C       |        0.84 | 10/444 (0.98) | 10/444 (0.98) | 10/699 (0.99)          | 33/1198 (0.97)          | 10/444 (0.98) | 10/444 (0.98) | 10/699 (0.99)          | 33/1198 (0.97)          | 33/1405 (0.98)  |
| rs1142323 | A>G       |        0.77 | 11/326 (0.97) | 11/326 (0.97) | 12/581 (0.98)          | 104/1007 (0.91)         | 11/326 (0.97) | 11/326 (0.97) | 12/581 (0.98)          | 104/1007 (0.91)         | 104/1225 (0.92) |

At the two 5′UTR SNPs that did not replicate on direct GRC (rs3207966, rs1047985) the pooled derived-read fraction moves from 0.60/0.61 (direct and standard lift) to 0.89/0.87 without the defer BED at hdist:5 and 0.94/0.93 at hdist:15 (native CHM13 0.99/0.98; paper 1.0). The derived-allele reads are the ones transferred (rs1047985: 27 → 118 → 199; native 199), while the ancestral-allele reads of the direct-GRC records stay (17 → 17 → 16; native CHM13 keeps only 4). The no-defer arm therefore holds both DQA1 lineages, which neither single reference does. Counts on hs37d5 and GRCh38 coordinates are identical at all nine sites, and the strict variants give the same counts.

### 10.5 Sensitivity arm (Brazil2, Brazil12; 10% subsample of pre-aligned exports; provisional, not in any statistic)

| library   | coordinate_build   |   direct |   standard_lift |   nodefer_hd5 |   nodefer_hd15 |   nodefer_hd5_strict |   nodefer_hd15_strict |
|:----------|:-------------------|---------:|----------------:|--------------:|---------------:|---------------------:|----------------------:|
| Brazil12  | grch38             |     3008 |            3045 |          3056 |           3059 |                 3039 |                  3042 |
| Brazil12  | hs37d5             |     3005 |            3002 |          3057 |           3060 |                 3037 |                  3040 |
| Brazil2   | grch38             |    19575 |           19676 |         19756 |          19775 |                19508 |                 19527 |
| Brazil2   | hs37d5             |    19574 |           19560 |         19769 |          19788 |                19510 |                 19529 |

### 10.6 Answer

1. **Yes, removing the defer rule transfers the gain.** Without the defer-target BED and with unchanged commit rules, confident deduplicated MHC reads rise by +0.87% over direct GRCh38 (23/24 libraries; +0.96% on hs37d5), the size of the native CHM13 gain (+0.83%); with hdist:15 the rise is +1.10% (24/24; +1.18% on hs37d5). HLA-DQA1 CDS reads go from 275 to 707 (hd5) and 887 (hd15) against 937 natively; HLA-DQB1 837 → 1,108 / 1,348 (native 1,435); HLA-C 1,507 → 2,156 / 2,428 (native 2,392). The standard lift transfers none of this on hs37d5.
2. **The edit-distance rule matters as much as the BED for the divergent genes.** At hdist:5 only 65% of the native HLA-DQA1 gain and 45% of the HLA-DQB1 gain arrive; hdist:15 brings 92% and 85%.
3. **Cost in mismatches.** The gained reads are placed on a GRC haplotype they do not match: their non-damage mismatch rate against GRCh38 is 1.9% (hd5) and 2.8% (hd15) against 0.21% for retained reads (per-library median ratio 8.0× and 11.4×, worse in 23 and 24 libraries), and 18% / 34% of them carry three or more non-damage mismatches. The whole-MHC rate rises by +6.2% (hd5; 23/24 libraries) and +12.0% (hd15; 24/24). In GRC coordinates these reads will appear as dense clusters of non-reference alleles at HLA-DQA1, -DQB1, -C, -B and -DRB1.
4. **Cost in placement.** 1,040 (hd5) / 1,402 (hd15) gained reads contradict a confident direct-GRC placement at another MHC locus, 990 / 1,418 direct-GRC reads are moved to another locus, 836 direct-GRCh38 reads are lost as unliftable, and 178 / 364 HLA-DRB3 reads are written onto HLA-DRB5. Which of two conflicting placements is right cannot be decided without typing each library.
5. **HLA-DQA1 Table 4.** In GRC coordinates the no-defer lift moves the two discordant 5′UTR SNPs most of the way to the native CHM13 result (0.89/0.87 at hd5, 0.94/0.93 at hd15, native 0.99/0.98) while keeping the ancestral-allele reads that native CHM13 filters out.
6. **Not tested:** `-G` > 0 (lifting reads across chain gaps), other hdist values, a defer BED with only the HLA genes removed, and any variant calling on the no-defer arms. The experiment covers reads of the CHM13 MHC window only; it says nothing about removing the defer BED genome-wide.

Files of this section: `mhc_nodefer_region_gene.tsv`, `mhc_nodefer_paired_stats.tsv`, `mhc_nodefer_dqa1_table4.tsv`, `mhc_nodefer_read_moves.tsv`, `mhc_nodefer_lift_status.tsv`, `mhc_nodefer_gene_crosswalk.tsv`, `mhc_nodefer_control_check.tsv`; code `mhc_11_nodefer_lift.sh`, `mhc_12_nodefer_metrics.py`, `mhc_13_nodefer_tables.py`, `mhc_14_nodefer_report.py`.

