# Simulation track — results (`sim_RESULTS.md`)

All numbers are read from the tables named in brackets. Methods, commands and deviations: `sim_METHODS.md`.
Primary simulator: gargammel 1.1.4; cross-check: the project's own simulator/ancientiser. Mapping:
`bwa aln -l 32 -n 0.01 -o 2` + samse; lift: project wrapper `04_leviosam2_adna.sh` (mapq:25 + hdist:5, deferred reads
from the direct target BAM).

## Summary

1. **Mapping accuracy (S1), USER-like damage, hs37d5 coordinates.** Lifting causes no net loss of correctly placed reads
   on the chromosomes: at MAPQ≥25 the T2T-first arms place slightly *more* reads correctly on chromosomes 1–22 and X
   (CHM13→hs37d5 +0.073 pp, CN1→hs37d5 +0.108 pp of 5.87 M reads) but with a higher error rate
   (0.016% direct, 0.036% via CHM13, 0.069% via CN1). Over all contigs sensitivity is lower after lifting
   (−0.35 pp via CHM13, −0.30 pp via CN1) and this loss comes from reads of the hs37d5 decoy and GL contigs, which map
   confidently to T2T sequence that has no GRCh37 counterpart and are suppressed by design.
2. **Variant accuracy (S2), real HG002 exome reads with USER-like damage.** The T2T-first arms are neutral to
   slightly better than direct mapping. With the project genotype QC minus its depth rule, errors (FP+FN) change by
   −0.60% (95% CI −1.03 to −0.19) via CHM13 and −0.72% (−1.07 to −0.34) via CN1 on hs37d5 at 46.6× and by −0.96%
   (−1.55 to −0.42) and −1.05% (−1.67 to −0.45) on GRCh38; the gain is concentrated in low-mappability and
   segmental-duplication CDS (−3% to −7%). The reductions are FN; FP rise by 7–53 calls in that call set (up to 178 with QUAL≥30 calls). The literal project QC
   shows no difference on hs37d5 (+0.02% and −0.04%), because its depth rule removes most well-covered sites.
3. **Untreated damage and short fragments.** With Enoque65-like reads (mean 43 bp, untreated damage, 6.9×) the
   lifted arms have 1.5–1.7% fewer errors than direct hs37d5 mapping with QUAL≥30 calls (CHM13 −1.65% [−2.01, −1.29];
   CN1 −1.53% [−1.89, −1.18]) and 0.3–0.6% fewer with the project QC; without damage the difference is −0.2% and not
   significant at ≥10×.
4. **Depth.** Recall falls from 0.89 (46.6×) to 0.21 (2×) for QUAL≥30 calls; the relative advantage of lifting shrinks
   with depth (−0.06% to −0.25% of errors at 2×); at ≤10× every lifted arm has a point estimate ≤0 (allele-level
   matching).
5. **Cost (S3).** The lift step costs 8–9% of the CPU time of mapping the same reads to the T2T reference when the
   direct target BAM already exists, and 30–32% when deferred reads are re-aligned; the complete T2T-first route costs
   2.2–2.3× (default wrapper, needs both mappings) or 1.5–1.6× (re-alignment) the CPU time of direct mapping.

Negative and null results are listed in section 5.

## 1. S1 — mapping accuracy with known origin

Donor: 1000 Genomes PEL female HG01566 on hs37d5 (diploid). **Reads come from a GRCh37 backbone, so direct hs37d5
mapping is the favoured arm; this experiment can only show whether lifting loses accuracy.**

### 1.1 Genome-wide reads, hs37d5 coordinates, all contigs [`sim_mapping_accuracy.tsv`, gargammel]

| Damage level (lengths) | Arm | Sensitivity MAPQ≥0 | MAPQ≥10 | MAPQ≥25 | MAPQ≥30 | Error rate MAPQ≥0 | MAPQ≥10 | MAPQ≥25 | MAPQ≥30 |
|---|---|---|---|---|---|---|---|---|---|
| none (Lindo300) | direct hs37d5 | 95.32 | 93.31 | 90.61 | 90.60 | 4.557 | 0.067 | 0.015 | 0.012 |
| | CHM13→hs37d5 | 94.45 | 92.69 | 90.25 | 90.24 | 4.188 | 0.101 | 0.052 | 0.046 |
| | CN1→hs37d5 | 94.55 | 92.77 | 90.30 | 90.29 | 4.324 | 0.160 | 0.113 | 0.107 |
| USER-like (Lindo300) | direct hs37d5 | 95.17 | 93.18 | 90.46 | 90.44 | 4.691 | 0.094 | 0.016 | 0.012 |
| | CHM13→hs37d5 | 94.30 | 92.56 | 90.11 | 90.09 | 4.322 | 0.127 | 0.053 | 0.046 |
| | CN1→hs37d5 | 94.41 | 92.64 | 90.16 | 90.14 | 4.459 | 0.186 | 0.113 | 0.106 |
| untreated (Enoque65) | direct hs37d5 | 89.55 | 86.45 | 81.85 | 81.64 | 10.257 | 0.244 | 0.026 | 0.016 |
| | CHM13→hs37d5 | 88.86 | 86.04 | 81.74 | 81.53 | 9.739 | 0.278 | 0.069 | 0.051 |
| | CN1→hs37d5 | 88.95 | 86.09 | 81.75 | 81.54 | 9.907 | 0.319 | 0.111 | 0.093 |

Values in %; 5,998,782 / 5,998,732 / 5,988,595 reads. Counts at MAPQ≥25, USER-like: direct 5,426,563 correct and 853
incorrect; CHM13→hs37d5 5,405,546 and 2,878; CN1→hs37d5 5,408,268 and 6,120.

### 1.2 Where the difference is [`sim_mapping_paired.tsv`, gargammel, USER-like, genome-wide, MAPQ≥25]

Δ = sensitivity of the lifted arm minus direct, percentage points, 95% CI for paired proportions.

| Stratum (true origin) | Reads | Direct sens. % | Δ CHM13→hs37d5 | Δ CN1→hs37d5 | Error rate % direct / CHM13 / CN1 |
|---|---|---|---|---|---|
| all contigs | 5,998,732 | 90.46 | −0.350 [−0.357, −0.344] | −0.305 [−0.311, −0.299] | 0.016 / 0.053 / 0.113 |
| chromosomes 1–22, X | 5,866,763 | 91.50 | +0.073 [+0.069, +0.076] | +0.108 [+0.104, +0.112] | 0.016 / 0.036 / 0.069 |
| hs37d5 decoy contig | 71,855 | 42.76 | −34.54 [−34.89, −34.19] | −31.50 [−31.84, −31.16] | 0.003 / 12.09 / 20.36 |
| GL unplaced contigs | 12,711 | 23.88 | −2.76 [−3.10, −2.42] | −14.62 [−15.23, −14.00] | 0.000 / 4.62 / 19.71 |
| GIAB not-difficult | 5,121,081 | 96.26 | +0.081 [+0.078, +0.084] | +0.076 [+0.073, +0.079] | 0.009 / 0.013 / 0.013 |
| GIAB all-difficult | 1,836,261 | 78.45 | +0.067 [+0.058, +0.076] | +0.189 [+0.179, +0.199] | 0.050 / 0.120 / 0.246 |
| low mappability | 478,896 | 27.68 | +0.250 [+0.226, +0.275] | +0.769 [+0.739, +0.800] | 0.193 / 0.674 / 1.971 |
| segmental duplications | 329,072 | 37.68 | −0.108 [−0.141, −0.074] | +0.468 [+0.426, +0.510] | 0.184 / 0.691 / 2.014 |
| tandem repeats / homopolymers | 1,070,663 | 90.82 | +0.032 [+0.021, +0.042] | +0.076 [+0.065, +0.087] | 0.053 / 0.117 / 0.155 |
| GC <25% or >65% | 487,979 | 92.70 | +0.048 [+0.036, +0.059] | +0.072 [+0.059, +0.086] | 0.023 / 0.064 / 0.103 |
| MHC | 10,098 | 89.29 | −0.089 [−0.153, −0.025] | −0.495 [−0.671, −0.320] | 0.177 / 0.244 / 0.333 |
| KIR | 299 | 17.39 | +1.67 [+0.22, +3.13] | +1.00 [−0.73, +2.73] | 0 / 0 / 8.33 (5 reads) |
| VDJ | 9,471 | 76.36 | −0.095 [−0.325, +0.134] | −0.433 [−0.776, −0.090] | 0.097 / 0.235 / 1.574 |
| chrX PAR | 5,642 | 81.57 | +1.44 [+1.09, +1.78] | −6.82 [−7.64, −6.00] | 0.260 / 1.865 / 1.885 |
| CDS (GENCODE v35) | 106,915 | 94.99 | +0.013 [−0.005, +0.031] | +0.057 [+0.033, +0.081] | 0.014 / 0.019 / 0.050 |
| CMRG genes (gene spans) | 25,486 | 84.79 | +0.200 [+0.138, +0.262] | +0.263 [+0.195, +0.331] | 0.037 / 0.078 / 0.134 |
| CDS of CMRG genes | 1,989 | 88.79 | +0.101 [−0.039, +0.240] | +0.201 [+0.004, +0.398] | 0.057 / 0 / 0.056 |
| ClinVar 2-star P/LP sites | 5,089 | 98.64 | 0 (no discordant read) | 0 (no discordant read) | 0 / 0 / 0 |
| not liftable from CHM13 (hs37d5 outside chain blocks) | 167,355 | 50.69 | −15.41 [−15.58, −15.23] | −13.91 [−14.08, −13.74] | 0.283 / 3.263 / 4.914 |
| liftable from CHM13 | 5,887,095 | 91.55 | +0.076 [+0.073, +0.079] | +0.082 [+0.079, +0.086] | 0.015 / 0.025 / 0.062 |

* **Mechanism of the all-contig loss** (diagnostic on 200,000 reads, `sim/_test_slifted.sh`): every read that the
  lifted BAM leaves unaligned (2,563 = 1.3%) was mapped on CHM13 inside the chain's source-only regions
  (`commit_source.bed`), which the wrapper always commits without a GRCh37 position; of the 1,049 with CHM13 MAPQ≥25,
  1,036 originate from the hs37d5 decoy, 1 from a GL contig and 12 from chromosomes. Direct mapping places the same
  reads on the decoy; in both routes they are removed from the chromosomes.
* **`-S lifted` has no effect**: the sensitivity arm with this levioSAM2 rule gives identical counts of aligned and
  correct reads in every row of both tables (gargammel 5,360 of 5,360 rows per source reference; project simulator
  6,792 of 6,792) and identical committed BAMs in the diagnostic.
* **CN1 lift, chrX PAR and GL contigs**: the CN1→hs37d5 arm loses 6.8 pp in the chrX PAR and 14.6 pp on GL contigs,
  where the CHM13 arm gains 1.4 pp and loses 2.8 pp (CN1 chain is self-built).
* MAPQ threshold on chromosomes 1–22, X: the lifted arms are below direct at MAPQ≥0 (−0.115 / −0.079 pp) and MAPQ≥10
  (−0.049 / −0.014 pp) and above it at MAPQ≥25 and ≥30 (+0.072 / +0.107 pp at MAPQ≥30).

### 1.3 Read length and damage [`sim_mapping_accuracy.tsv`, gargammel, genome-wide, MAPQ≥25, all contigs]

| Trimmed read length | USER-like: direct / CHM13 / CN1 sensitivity % | untreated: direct / CHM13 / CN1 sensitivity % |
|---|---|---|
| 30–39 bp | 78.65 / 78.58 / 78.59 | 78.13 / 78.07 / 78.08 |
| 40–49 bp | 83.65 / 83.51 / 83.53 | 82.84 / 82.72 / 82.74 |
| 50–59 bp | 87.13 / 86.92 / 86.93 | 86.50 / 86.32 / 86.33 |
| 60–79 bp | 90.52 / 90.20 / 90.24 | 89.53 / 89.26 / 89.29 |
| 80–99 bp | 93.19 / 92.75 / 92.82 | 92.73 / 92.34 / 92.38 |
| ≥100 bp | 93.84 / 93.36 / 93.42 | 93.28 / 92.83 / 92.97 |

Reads per bin: USER-like 317,176 / 500,036 / 627,723 / 1,506,968 / 1,743,764 / 1,303,065; untreated 2,544,479 /
2,182,867 / 847,821 / 359,897 / 41,345 / 12,186.

* Length dominates sensitivity (no-damage control: 78.95% at 30–39 bp to 93.91% at ≥100 bp for direct mapping); the
  direct-minus-lifted gap on all contigs grows with length (no damage: 0.08 pp at 30–39 bp, 0.49 pp at ≥100 bp for
  CHM13), because longer decoy-derived reads are placed on the decoy more often.
* Damage costs little: direct sensitivity at MAPQ≥25 is 90.61% without damage and 90.46% with USER-like damage (same
  fragments); with the Enoque65 lengths it is 82.54% without and 81.86% with untreated damage (own simulator, same
  fragments). The lifted-minus-direct difference is the same with and without damage (USER-like −0.350 vs −0.358 pp
  via CHM13; −0.305 vs −0.312 pp via CN1).
* Error rate at MAPQ≥25 across the length bins of the three levels is 0.009–0.037% (direct), 0.027–0.072% (CHM13) and
  0.097–0.120% (CN1). For direct mapping the 30–39 bp bin has the highest error rate at the no-damage and USER-like
  levels (0.018% and 0.021%, against 0.014–0.015% and 0.015–0.018% in the longer bins); at the untreated level the
  highest is the 80–99 bp bin (0.037%; 41,345 reads). The lifted arms show no consistent trend with length.

### 1.4 Capture-like reads (fragments from CDS ±100 bp) [`sim_mapping_paired.tsv`, gargammel, MAPQ≥25]

| Level | Reads | Direct sens. % | Δ CHM13→hs37d5 (pp) | Δ CN1→hs37d5 (pp) | Incorrect reads direct / CHM13 / CN1 |
|---|---|---|---|---|---|
| none | 1,999,555 | 95.17 | +0.013 [+0.009, +0.016] | +0.042 [+0.037, +0.047] | 153 / 343 / 1,099 |
| USER-like | 1,999,561 | 95.13 | +0.016 [+0.012, +0.020] | +0.046 [+0.041, +0.051] | 157 / 350 / 1,099 |
| untreated | 1,996,049 | 93.06 | +0.060 [+0.056, +0.064] | +0.079 [+0.074, +0.084] | 183 / 400 / 979 |

USER-like, by stratum (direct sens. %, Δ CHM13, Δ CN1): low mappability 25.13, +0.151, +0.946; segdups 38.67,
+0.030 (CI −0.013 to +0.072), +0.518; CMRG genes 88.86, +0.149, +0.187; CDS of CMRG genes 88.74, +0.130, +0.175;
MHC 90.77, 0.000, −0.185; not-difficult 99.26, +0.011, +0.012. Error rate in low-mappability capture reads: 0.27%
direct, 0.63% CHM13, 3.21% CN1.

### 1.5 GRCh38 coordinates [`sim_mapping_paired.tsv`, gargammel, MAPQ≥25; reads whose origin lifts to GRCh38]

| Level | Set | Reads | Direct GRCh38 sens. % | Δ CHM13→GRCh38 (pp) | Δ CN1→GRCh38 (pp) | Error rate % direct / CHM13 / CN1 |
|---|---|---|---|---|---|---|
| none | genome-wide | 5,878,620 | 91.72 | +0.056 [+0.052, +0.059] | +0.105 [+0.102, +0.109] | 0.025 / 0.041 / 0.073 |
| USER-like | genome-wide | 5,878,577 | 91.57 | +0.060 [+0.057, +0.063] | +0.109 [+0.106, +0.113] | 0.026 / 0.042 / 0.074 |
| untreated | genome-wide | 5,868,360 | 83.06 | +0.122 [+0.118, +0.125] | +0.155 [+0.151, +0.158] | 0.031 / 0.054 / 0.078 |
| USER-like | capture-like | 1,985,809 | 95.56 | −0.007 [−0.011, −0.003] | +0.045 [+0.040, +0.050] | 0.014 / 0.025 / 0.065 |

USER-like genome-wide, GRCh38, by stratum (Δ CHM13 / Δ CN1): segdups −0.452 / +0.567; low mappability +0.198 /
+0.648; MHC −0.020 (n.s.) / −0.257; CMRG genes +0.099 / +0.201; CDS −0.011 (n.s.) / +0.052.
Caveat: the truth for GRCh38 is the hs37d5 origin lifted with the Ensembl GRCh37→GRCh38 chain; 2.0% of reads are
not evaluable.

### 1.6 Simulator cross-check [`sim_mapping_accuracy.tsv`, genome-wide, MAPQ≥25, all contigs]

| Level | Arm | gargammel sens. % / error % | project simulator sens. % / error % |
|---|---|---|---|
| none (Lindo300) | direct | 90.609 / 0.0148 | 90.625 / 0.0150 |
| | CHM13→hs37d5 | 90.251 / 0.0524 | 90.266 / 0.0526 |
| | CN1→hs37d5 | 90.297 / 0.1132 | 90.311 / 0.1149 |
| USER-like | direct | 90.462 / 0.0157 | 90.430 / 0.0163 |
| | CHM13→hs37d5 | 90.112 / 0.0532 | 90.084 / 0.0536 |
| | CN1→hs37d5 | 90.157 / 0.1130 | 90.129 / 0.1147 |
| untreated | direct | 81.848 / 0.0257 | 81.859 / 0.0251 |
| | CHM13→hs37d5 | 81.735 / 0.0689 | 81.750 / 0.0649 |
| | CN1→hs37d5 | 81.748 / 0.1108 | 81.759 / 0.1090 |

The two simulators differ by ≤0.04 pp in sensitivity and ≤0.004 pp in error rate; lifted-minus-direct differences
agree to about 0.005 pp (e.g. USER-like CHM13: −0.350 vs −0.347 pp; chromosomes 1–22, X: +0.073 vs +0.078 pp). The gargammel
reads additionally carry ART indel errors, adapter read-through and AdapterRemoval trimming (trimmed at the 3′ end:
257,832 of 5,998,732 USER-like reads; adapter remnant: 304 reads).

## 2. S2 — variant accuracy of ancientised real HG002 exome reads

Reads: read 1 of **all 75,193,388 pairs** of the GIAB Oslo HG002 exome for the USER-like level (cut and damaged with
gargammel; 37,593,018 + 37,600,370 reads in two halves; 1.93 M + 1.94 M C>T and 6.02 M + 6.02 M G>A substitutions
applied). MAPQ≥25 reads: 70,337,288 (direct hs37d5), 70,179,257 (CHM13→hs37d5), 70,269,498 (CN1→hs37d5). Mean CDS
depth after duplicate removal: 46.6× in every arm (46.59–46.66). Truth: GIAB v4.2.1 inside confident regions ∩ CDS
±50 bp (45,983 variants on hs37d5: 42,034 SNV, 3,949 indel; 45,801 on GRCh38).

**Three call sets** are reported because the project QC behaves differently on a deep modern exome than on shallow
ancient ones: `projectqc` (literal project genotype QC), `projectqc_nodepth` (same without the depth-outlier rule) and
`qual30` (QUAL≥30 only). The depth rule accepts 0.5–2× the median depth of all records with DP≥3; with HG002 that median
is 11–12 at 46.6× (most records are off-target), so sites deeper than 22–24 reads are rejected and recall *falls*
from 0.37 at 20× to 0.17 at 46.6×.

### 2.1 USER-like damage, full depth (46.6×), SNV + indel [`sim_variant_accuracy.tsv`, ancientiser gargammel]

Genotype-level matching (hap.py-like); "Δ errors" = relative change in FP+FN versus direct, 95% bootstrap CI over
chromosomes.

| Coordinates | Call set | Arm | TP | FN | FP | Precision | Recall | F1 | Δ errors % [95% CI] |
|---|---|---|---|---|---|---|---|---|---|
| hs37d5 | projectqc | direct | 7,708 | 38,275 | 166 | 0.9789 | 0.1676 | 0.2862 | — |
| | | CHM13→hs37d5 | 7,703 | 38,280 | 173 | 0.9780 | 0.1675 | 0.2860 | +0.03 [−0.05, +0.11] |
| | | CN1→hs37d5 | 7,712 | 38,271 | 186 | 0.9764 | 0.1677 | 0.2863 | +0.04 [−0.01, +0.10] |
| hs37d5 | projectqc_nodepth | direct | 35,127 | 10,856 | 285 | 0.9920 | 0.7639 | 0.8631 | — |
| | | CHM13→hs37d5 | 35,225 | 10,758 | 334 | 0.9906 | 0.7660 | 0.8640 | −0.44 [−0.79, −0.06] |
| | | CN1→hs37d5 | 35,230 | 10,753 | 366 | 0.9897 | 0.7662 | 0.8637 | −0.20 [−0.50, +0.16] |
| hs37d5 | qual30 | direct | 40,494 | 5,489 | 648 | 0.9842 | 0.8806 | 0.9296 | — |
| | | CHM13→hs37d5 | 40,590 | 5,393 | 772 | 0.9813 | 0.8827 | 0.9294 | +0.46 [−0.66, +1.76] |
| | | CN1→hs37d5 | 40,595 | 5,388 | 826 | 0.9801 | 0.8828 | 0.9289 | +1.25 [+0.08, +2.52] |
| GRCh38 | projectqc | direct | 6,428 | 39,373 | 160 | 0.9757 | 0.1403 | 0.2454 | — |
| | | CHM13→GRCh38 | 7,604 | 38,197 | 168 | 0.9784 | 0.1660 | 0.2839 | −2.95 [−3.17, −2.75] (artefact, see text) |
| | | CN1→GRCh38 | 7,605 | 38,196 | 198 | 0.9746 | 0.1660 | 0.2837 | −2.88 [−3.08, −2.68] (artefact) |
| GRCh38 | projectqc_nodepth | direct | 34,788 | 11,013 | 317 | 0.9910 | 0.7595 | 0.8600 | — |
| | | CHM13→GRCh38 | 34,897 | 10,904 | 328 | 0.9907 | 0.7619 | 0.8614 | −0.86 [−1.50, −0.29] |
| | | CN1→GRCh38 | 34,895 | 10,906 | 381 | 0.9892 | 0.7619 | 0.8608 | −0.38 [−0.79, +0.09] |
| GRCh38 | qual30 | direct | 40,173 | 5,628 | 761 | 0.9814 | 0.8771 | 0.9263 | — |
| | | CHM13→GRCh38 | 40,282 | 5,519 | 783 | 0.9809 | 0.8795 | 0.9275 | −1.36 [−3.52, +0.62] |
| | | CN1→GRCh38 | 40,283 | 5,518 | 881 | 0.9786 | 0.8795 | 0.9264 | +0.16 [−1.36, +1.76] |

* The GRCh38 `projectqc` difference at full depth is produced by the depth rule, not by mapping: the median depth is
  11 in the direct GRCh38 arm and 12 in the lifted arms, which moves the accepted window from 5.5–22 to 6–24 reads. At
  20× and below the medians are equal in all arms (10, 7, 5, 4) and the difference disappears (section 2.3).
* Allele-level matching (zygosity errors not counted) with `projectqc_nodepth`: hs37d5 −0.60% [−1.03, −0.19] (CHM13)
  and −0.72% [−1.07, −0.34] (CN1); GRCh38 −0.96% [−1.55, −0.42] and −1.05% [−1.67, −0.45]. With `qual30`: hs37d5
  0.00% [−1.31, +1.55] and +0.28% [−0.81, +1.35]; GRCh38 −1.78% [−4.22, +0.46] and −1.09% [−2.80, +0.77].
* What changes: in the two call sets without the depth rule the lifted arms recover about 100 more true variants
  (FN −96 to −110 in both builds) and add FP (hs37d5 qual30: +124 via CHM13, +178 via CN1; GRCh38: +22 and +120). The CN1 arm has the most FP in every
  comparison.
* **SNVs vs indels** (genotype level, `projectqc_nodepth`): SNV errors −0.63% [−1.06, −0.15] (CHM13) and −0.26%
  [−0.65, +0.19] (CN1) on hs37d5, −1.18% [−1.96, −0.43] and −0.50% [−1.06, +0.16] on GRCh38; indel errors +0.15%
  [−0.04, +0.39] and 0.00% [−0.21, +0.21] on hs37d5 (same on GRCh38). Indel recall is low in every arm (0.36 with
  `projectqc_nodepth`, 0.50 with `qual30`; precision 0.88–0.92).

### 2.2 By GIAB stratum (CDS ∩ stratum) [`sim_variant_by_stratum.tsv`; USER-like, 46.6×, SNV+indel, allele level, `projectqc_nodepth`]

| Stratum | Truth variants (hs37d5) | Direct recall / precision | Δ errors CHM13→hs37d5 % | Δ errors CN1→hs37d5 % | Δ errors CHM13→GRCh38 % | Δ errors CN1→GRCh38 % |
|---|---|---|---|---|---|---|
| all (CDS ±50 bp) | 45,983 | 0.768 / 0.997 | −0.6 [−1.0, −0.2] | −0.7 [−1.1, −0.3] | −1.0 [−1.6, −0.4] | −1.0 [−1.7, −0.4] |
| not difficult | 15,637 | 0.918 / 0.999 | −0.8 [−2.1, +0.6] | −0.2 [−1.2, +0.9] | −0.8 [−2.1, +0.6] | −0.6 [−1.8, +0.7] |
| all difficult | 7,353 | 0.749 / 0.988 | −1.7 [−3.1, −0.3] | −2.6 [−4.3, −0.6] | −3.7 [−5.7, −1.7] | −3.7 [−6.1, −1.3] |
| low mappability or segdup | 1,985 | 0.457 / 0.951 | −3.1 [−5.4, −0.3] | −3.9 [−7.4, −0.6] | −6.7 [−10.0, −3.3] | −5.9 [−9.5, −2.0] |
| low mappability | 1,065 | 0.225 / 0.906 | −4.4 [−5.8, −2.7] | −5.8 [−8.4, −3.0] | −6.1 [−9.1, −3.5] | −6.6 [−10.1, −3.3] |
| segmental duplications | 1,760 | 0.467 / 0.947 | −2.7 [−4.9, +0.1] | −3.2 [−6.9, +0.2] | −6.9 [−10.5, −3.2] | −5.7 [−9.7, −1.6] |
| tandem repeats / homopolymers | 975 | 0.672 / 0.968 | −0.3 [−2.9, +2.7] | −2.3 [−4.9, −0.3] | −0.3 [−3.3, +2.9] | −2.8 [−5.5, −0.3] |
| GC <25% or >65% | 5,343 | 0.827 / 0.994 | −0.1 [−1.2, +1.0] | +0.2 [−1.0, +1.8] | −1.3 [−2.9, +0.6] | −1.2 [−3.8, +1.0] |
| MHC (one chromosome, no CI) | 541 | 0.656 / 0.978 | −0.5 | +3.1 | −3.6 | +2.6 |
| CMRG benchmark regions | 524 | 0.838 / 0.996 | −3.4 [−13.2, 0.0] | +1.1 [−4.2, +5.7] | −1.3 [−5.0, 0.0] | 0.0 |

Strata are CDS without padding, so stratum counts do not add up to the CDS ±50 bp total. VDJ (64 truth variants),
KIR and the false-duplication strata have too few variants for a statement (VDJ: 17 FN, 0 FP direct; +23.5% in both
lifted arms on hs37d5 = 4 more errors).

### 2.3 Depth series [`sim_depth_series.tsv`; USER-like, v4.2.1 ∩ CDS ±50 bp, SNV+indel, allele level]

Direct-mapping recall / precision (hs37d5):

| Call set | 46.6× | 20.1× | 10.0× | 5.0× | 2.0× |
|---|---|---|---|---|---|
| projectqc | 0.170 / 0.991 | 0.370 / 0.996 | 0.349 / 0.995 | 0.241 / 0.997 | 0.082 / 0.999 |
| projectqc_nodepth | 0.768 / 0.997 | 0.644 / 0.996 | 0.479 / 0.996 | 0.279 / 0.996 | 0.084 / 0.999 |
| qual30 | 0.888 / 0.993 | 0.804 / 0.994 | 0.659 / 0.992 | 0.458 / 0.989 | 0.215 / 0.982 |

Relative change in errors of the lifted arm versus direct, % [95% CI]:

| Call set | Arm | 46.6× | 20× | 10× | 5× | 2× |
|---|---|---|---|---|---|---|
| projectqc | CHM13→hs37d5 | +0.02 [−0.06, +0.10] | +0.03 [−0.07, +0.15] | −0.12 [−0.20, −0.04] | −0.12 [−0.18, −0.06] | −0.06 [−0.10, −0.02] |
| | CN1→hs37d5 | −0.04 [−0.10, +0.02] | −0.04 [−0.16, +0.11] | −0.09 [−0.21, +0.04] | −0.07 [−0.15, +0.02] | −0.07 [−0.11, −0.03] |
| | CHM13→GRCh38 | −2.99 (artefact) | +0.02 [−0.11, +0.15] | −0.17 [−0.29, −0.06] | −0.19 [−0.28, −0.11] | −0.08 [−0.12, −0.03] |
| | CN1→GRCh38 | −3.00 (artefact) | −0.07 [−0.21, +0.10] | −0.19 [−0.34, −0.04] | −0.12 [−0.22, −0.03] | −0.09 [−0.13, −0.04] |
| projectqc_nodepth | CHM13→hs37d5 | −0.60 [−1.03, −0.19] | −0.29 [−0.53, −0.01] | −0.25 [−0.38, −0.10] | −0.17 [−0.24, −0.09] | −0.06 [−0.10, −0.02] |
| | CN1→hs37d5 | −0.72 [−1.07, −0.34] | −0.26 [−0.55, +0.03] | −0.15 [−0.32, +0.03] | −0.10 [−0.19, −0.01] | −0.08 [−0.12, −0.04] |
| | CHM13→GRCh38 | −0.96 [−1.55, −0.42] | −0.61 [−0.99, −0.26] | −0.46 [−0.72, −0.24] | −0.29 [−0.45, −0.15] | −0.08 [−0.12, −0.03] |
| | CN1→GRCh38 | −1.05 [−1.67, −0.45] | −0.57 [−0.94, −0.18] | −0.39 [−0.65, −0.14] | −0.20 [−0.35, −0.07] | −0.09 [−0.13, −0.04] |
| qual30 | CHM13→hs37d5 | 0.00 [−1.31, +1.55] | −0.18 [−0.76, +0.49] | −0.46 [−0.71, −0.15] | −0.30 [−0.40, −0.17] | −0.20 [−0.27, −0.13] |
| | CN1→hs37d5 | +0.28 [−0.81, +1.35] | −0.21 [−0.87, +0.49] | −0.33 [−0.67, −0.01] | −0.29 [−0.45, −0.14] | −0.17 [−0.25, −0.09] |
| | CHM13→GRCh38 | −1.78 [−4.22, +0.46] | −1.10 [−2.26, 0.00] | −0.81 [−1.39, −0.31] | −0.44 [−0.70, −0.22] | −0.25 [−0.34, −0.17] |
| | CN1→GRCh38 | −1.09 [−2.80, +0.77] | −0.94 [−2.01, +0.10] | −0.78 [−1.32, −0.25] | −0.46 [−0.71, −0.22] | −0.22 [−0.30, −0.12] |

At the depths typical of the ancient exomes (≤10×) every lifted arm has fewer errors than direct mapping or is
indistinguishable from it; the absolute size is at most 0.8% of the errors, because at these depths errors are almost
all FN caused by missing coverage, which no mapping route changes.

### 2.4 CMRG benchmark [`sim_cmrg_accuracy.tsv`; CMRG v1.00 ∩ CDS ±50 bp, USER-like, SNV+indel, allele level]

| Coordinates | Call set, depth | Direct TP / FN / FP | CHM13 lift TP / FN / FP | CN1 lift TP / FN / FP | Δ errors CHM13 % | Δ errors CN1 % |
|---|---|---|---|---|---|---|
| hs37d5 (1,257 truth) | projectqc_nodepth, 46.6× | 884 / 373 / 5 | 893 / 364 / 3 | 901 / 356 / 14 | −2.9 [−5.1, −0.4] | −2.1 [−7.4, +6.2] |
| | qual30, 46.6× | 1,010 / 247 / 14 | 1,022 / 235 / 11 | 1,028 / 229 / 29 | −5.7 [−9.7, −1.1] | −1.1 [−11.1, +16.7] |
| | qual30, 10× | 706 / 551 / 11 | 720 / 537 / 8 | 726 / 531 / 20 | −3.0 [−5.2, −0.7] | −2.0 [−5.9, +3.3] |
| | projectqc, 46.6× | 234 / 1,023 / 4 | 238 / 1,019 / 3 | 243 / 1,014 / 8 | −0.5 [−1.4, +0.1] | −0.5 [−1.8, +0.8] |
| GRCh38 (1,205 truth) | projectqc_nodepth, 46.6× | 861 / 344 / 4 | 863 / 342 / 3 | 866 / 339 / 4 | −0.9 [−1.9, 0.0] | −1.4 [−2.4, 0.0] |
| | qual30, 46.6× | 983 / 222 / 8 | 987 / 218 / 7 | 988 / 217 / 8 | −2.2 [−4.9, 0.0] | −2.2 [−4.2, 0.0] |
| | qual30, 10× | 691 / 514 / 5 | 698 / 507 / 4 | 702 / 503 / 8 | −1.5 [−3.0, −0.5] | −1.5 [−3.4, +1.4] |

In CMRG coding sequence the CHM13-lifted arm has fewer FN *and* no more FP than direct mapping in every row; the
CN1-lifted arm finds the most true variants but adds FP on hs37d5 (14 vs 5; 29 vs 14). The full CMRG BED (11.7 Mb,
mostly outside the capture) is in the table as `cmrg_all`.

### 2.5 Other damage levels and ancientiser cross-check

All on hs37d5 coordinates, v4.2.1 ∩ CDS ±50 bp, SNV+indel, allele level [`sim_depth_series.tsv`]. These runs use read
1 of a random 25% of pairs (18,795,099 reads), except the first-half replicate (50%).

**No-damage control** (Lindo300 lengths, no deamination; full depth 14.55×) and **untreated** (Enoque65 lengths, mean
43 bp; 3,331,933 C>T and 3,740,662 G>A applied; 18,486,354 reads after trimming; full depth 6.91×):

| Level | Call set | Depth | Direct TP / FN / FP | Δ errors CHM13→hs37d5 % [95% CI] | Δ errors CN1→hs37d5 % [95% CI] |
|---|---|---|---|---|---|
| none | qual30 | 14.55× | 34,410 / 11,573 / 150 | −0.23 [−0.74, +0.43] | −0.23 [−0.67, +0.20] |
| | | 10× | 30,306 / 15,677 / 107 | −0.19 [−0.46, +0.16] | −0.24 [−0.51, +0.01] |
| | | 5× | 21,053 / 24,930 / 58 | −0.19 [−0.32, −0.03] | −0.24 [−0.35, −0.11] |
| | | 2× | 9,945 / 36,038 / 14 | −0.13 [−0.19, −0.07] | −0.16 [−0.20, −0.10] |
| | projectqc_nodepth | 14.55× | 26,411 / 19,572 / 81 | −0.21 [−0.42, +0.04] | −0.17 [−0.34, +0.01] |
| | projectqc | 14.55× | 16,388 / 29,595 / 48 | −0.06 [−0.12, −0.01] | −0.08 [−0.18, +0.02] |
| untreated | qual30 | 6.91× | 25,512 / 20,471 / 380 | −1.65 [−2.01, −1.29] | −1.53 [−1.89, −1.18] |
| | | 5× | 20,960 / 25,023 / 364 | −1.48 [−1.68, −1.23] | −1.40 [−1.66, −1.13] |
| | | 2× | 9,724 / 36,259 / 367 | −0.84 [−0.99, −0.68] | −0.76 [−0.93, −0.59] |
| | projectqc_nodepth | 6.91× | 14,389 / 31,594 / 116 | −0.59 [−0.79, −0.37] | −0.53 [−0.67, −0.38] |
| | projectqc | 6.91× | 11,935 / 34,048 / 109 | −0.29 [−0.42, −0.14] | −0.29 [−0.39, −0.17] |

* **The untreated, short-fragment level shows the largest and most consistent benefit of T2T-first mapping**: −1.5 to
  −1.7% of errors with QUAL≥30 calls, CI excluding zero in every call set and at every depth, against −0.2 to −0.3%
  with QUAL≥30 calls (CI including zero at ≥10×) without damage. Fragment length and damage are confounded in this level (43 bp vs 77 bp
  mean), so the experiment does not say which of the two drives the difference.
* CMRG ∩ CDS ±50 bp, QUAL≥30, full depth: no damage 842 / 415 / 6 (direct), 854 / 403 / 3 (CHM13; −3.6% [−5.9, −0.7]),
  855 / 402 / 13 (CN1; −1.4% [−5.6, +4.7]); untreated 601 / 656 / 17, 622 / 635 / 14 (−3.6% [−5.4, −1.1]),
  625 / 632 / 19 (−3.3% [−5.8, −0.2]).
* **Effect of damage at matched depth, direct mapping, QUAL≥30** (TP / FP): 10×: none 30,306 / 107, USER-like
  30,280 / 246; 5×: none 21,053 / 58, USER-like 21,064 / 229, untreated 20,960 / 364; 2×: none 9,945 / 14, USER-like
  9,868 / 185, untreated 9,724 / 367. Damage leaves recall almost unchanged and adds false positives that survive the
  3-bp end clip; the project genotype QC removes most of them (5×, `projectqc`: FP 21 / 35 / 71 for none / USER-like /
  untreated).

**Replicate with half of the pairs** (USER-like, gargammel, first 50% of pairs, 26.87×): `projectqc_nodepth` −0.37%
[−0.65, +0.01] (CHM13) and −0.34% [−0.64, −0.06] (CN1); `qual30` −0.53% [−1.29, +0.50] and −0.47% [−1.41, +0.47];
`projectqc` −0.01% [−0.10, +0.08] and −0.09% [−0.16, −0.02]. Same direction and size as the all-pairs run.

**Ancientiser cross-check** (USER-like, project ancientiser `07_ancientise.py`, 25% of pairs, 14.54×) against the
gargammel run at the same nominal depths:

| Call set, depth | gargammel: direct TP / FP; Δ CHM13 %; Δ CN1 % | project ancientiser: direct TP / FP; Δ CHM13 %; Δ CN1 % |
|---|---|---|
| qual30, 10× | 30,280 / 246; −0.46 [−0.71, −0.15]; −0.33 [−0.67, −0.01] | 30,150 / 466; −0.47 [−0.79, −0.09]; −0.39 [−0.72, −0.09] |
| qual30, 5× | 21,064 / 229; −0.30 [−0.40, −0.17]; −0.29 [−0.45, −0.14] | 20,962 / 429; −0.27 [−0.44, −0.08]; −0.31 [−0.41, −0.20] |
| qual30, 2× | 9,868 / 185; −0.20 [−0.27, −0.13]; −0.17 [−0.25, −0.09] | 9,773 / 339; −0.18 [−0.24, −0.12]; −0.18 [−0.23, −0.13] |
| projectqc_nodepth, 10× | 22,011 / 98; −0.25 [−0.38, −0.10]; −0.15 [−0.32, +0.03] | 21,818 / 166; −0.30 [−0.50, −0.06]; −0.18 [−0.33, −0.04] |
| projectqc_nodepth, 5× | 12,849 / 53; −0.17 [−0.24, −0.09]; −0.10 [−0.19, −0.01] | 12,719 / 105; −0.15 [−0.25, −0.02]; −0.11 [−0.16, −0.06] |

The lifted-versus-direct statistic agrees between the two ancientisers within their confidence intervals at every
depth. The absolute numbers differ: the project ancientiser applies more deamination per read (0.064 C>T and 0.224
G>A per read, against 0.051 and 0.160 with deamSim), because it keeps the position-25 frequency of the DamageProfiler
curve for the whole interior of the fragment whereas the mapDamage table used by deamSim keeps decaying; it therefore
yields about twice the false positives (466 vs 246 at 10×) and 0.4–1.0% fewer true positives. `projectqc` rows are not
compared between runs, because the depth rule's median differs (9 vs 8 at 14.5×).

## 3. S3 — cost [`sim_runtime.tsv`; 2,000,000 simulated USER-like reads, 16 threads]

| Step | Wall s | CPU s (user+sys) | Peak RSS GiB |
|---|---|---|---|
| Direct mapping hs37d5 (bwa aln + samse/sort/index) | 157.1 | 805.3 | 4.68 |
| Direct mapping GRCh38 | 159.3 | 853.7 | 4.77 |
| Direct mapping CHM13 | 169.9 | 971.8 | 6.19 |
| Direct mapping CN1 | 172.6 | 993.9 | 6.10 |
| `leviosam2 lift` alone (4 lifts) | 14.6–15.1 | 47.5–55.1 | 6.05–6.08 |
| Lift, project wrapper (deferred reads from the direct BAM) | 21.2–24.4 | 77.5–91.6 | 6.05–6.07 |
| Lift, wrapper re-aligning deferred reads with bwa aln | 52.6–56.1 | 288.3–314.3 | 6.05–6.07 |

* Lift overhead relative to mapping the same reads to the source T2T reference: `leviosam2 lift` alone 4.9–5.5% of the
  CPU time (8.5–8.9% of wall time); project wrapper 8.0–9.2% CPU (12.3–14.2% wall); wrapper with re-alignment
  29.7–31.6% CPU (30.5–32.6% wall). About 10.4–10.7% of reads are deferred (207,561–213,727 of 2,000,000).
* Whole route versus direct mapping to the target: the default wrapper needs the T2T BAM *and* the direct target BAM,
  i.e. 223–235% of the CPU time of direct mapping; with re-alignment of deferred reads instead, 149–162%.
* Mapping to the T2T references costs 14–23% more CPU than to hs37d5/GRCh38 (971.8 and 993.9 vs 805.3 and 853.7 s) and
  the peak memory is 6.1–6.2 GiB instead of 4.7–4.8 GiB.
* Wall times were measured on a shared host while this track's own S2 mapping was running; CPU time is the reliable
  column. The read set is 100% human; libraries with a large non-human fraction spend more time in bwa aln.

## 4. What this means for the project's recommendation

* Mapping to T2T-CHM13 or T2T-CN1 first and lifting to GRCh37/38 with the aDNA wrapper is safe for ancient-DNA-like
  reads: on the chromosomes there is no net loss of correct placements at MAPQ≥25 under no, USER-like or untreated
  damage and for 30–100 bp fragments, and variant calls from real ancientised exome reads are as accurate as, or slightly more
  accurate than, calls from direct mapping, mainly in low-mappability and segmental-duplication coding sequence and
  in CMRG genes, and most clearly for short, untreated-damage reads.
* The price is a 2–7 times higher (but still ≤0.12%) rate of wrong placements at MAPQ≥25, a few tens to ~180 more false
  positive calls exome-wide, and 1.5–2.3 times the mapping CPU time. CN1 gives the larger sensitivity gain and the
  larger error increase; CHM13 is the more conservative of the two.
* The comparison is biased towards direct mapping in S1 (GRCh37-derived donor) and uses a European-ancestry genome in
  S2 (HG002), so neither experiment measures the benefit of a reference that is closer to Indigenous American
  haplotypes.

## 5. Null, negative and unexpected results

1. Over all hs37d5 contigs the lifted arms have **lower** sensitivity than direct mapping (−0.30 to −0.36 pp at
   MAPQ≥25 for 77-bp-mean reads, −0.10 to −0.11 pp for 43-bp-mean reads); reads of the decoy and GL contigs are not
   recoverable through the lift.
2. Error rates at MAPQ≥25 are higher in the lifted arms in every length bin and damage level, 2–7× overall (USER-like:
   0.016% direct; 0.036% / 0.069% on chromosomes 1–22, X and 0.053% / 0.113% over all contigs via CHM13 / CN1), reaching
   0.7–2.0% in low-mappability and segmental-duplication regions and 5–20% for the few decoy/GL reads that are lifted.
3. The CN1→hs37d5 lift loses 6.8 pp sensitivity in the chrX PAR and 14.6 pp on GL contigs; both lifts lose in the MHC
   (−0.09 and −0.50 pp) and, for CHM13, in segmental duplications (−0.11 pp on hs37d5, −0.45 pp on GRCh38).
4. `-S lifted` does not change the wrapper's output.
5. With the literal project QC there is **no** accuracy difference between arms on hs37d5 at 46.6× or 20×, and its
   depth-outlier rule makes recall non-monotonic in depth (0.37 at 20×, 0.17 at 46.6×) and sensitive to a one-read
   change in the median (GRCh38 direct vs lifted at 46.6×).
6. At full depth with QUAL≥30 calls, genotype-level errors on hs37d5 are not reduced by lifting (+0.46% CHM13, n.s.;
   +1.25% [+0.08, +2.52] CN1), because the added FP outweigh the recovered FN.
7. Indel errors are not reduced by lifting in any arm (0.0 to +0.3%).
8. In the not-difficult stratum (the bulk of the exome) no lifted arm differs significantly from direct mapping
   (USER-like, 46.6×, `projectqc_nodepth`: −0.8% to −0.2%, every CI includes zero).
