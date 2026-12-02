# levioSAM2 paper structure mapped to an ancient-DNA version

Source: Chen, Paulin, Sedlazeck et al., "Improved sequence mapping using a complete reference genome and lift-over", *Nature Methods* 21, 41-49 (2024; online 30 Nov 2023), https://doi.org/10.1038/s41592-023-02069-6 (PMID 38036856, PMCID PMC11610747).
Structure was read from the published HTML at https://www.nature.com/articles/s41592-023-02069-6 on 2026-12-02 (section headings, figure titles and legends, Extended Data titles, supplementary inventory, Results text). The `fetch_article_fulltext` call returned only the 2022 bioRxiv preprint PDF (10.1101/2022.04.27.489683), which was not used for the map.

Project numbers quoted in the right-hand column are taken from `docs/FULL_RUN.md` of the existing run (not recomputed in this track) and must be replaced by the values of the other tracks' final tables when the manuscript is assembled.

## 1. Article skeleton

| levioSAM2 (Nature Methods Article) | aDNA version (Nature Genetics Article or Technical Report) |
|---|---|
| Abstract: complete reference + lift-over reduces small-variant errors vs direct GRC mapping | Abstract (<= 150 words, unreferenced): T2T-first mapping with damage-aware lift-over for ancient genomes; which T2T reference fits Indigenous American aDNA; what is gained inside and outside GRC coordinates; governance statement in Methods |
| Main (introduction, no heading): legacy-reference errors (false duplications, collapses), cost of re-mapping, lift-over as a bridge | Introduction (no heading): reference bias in aDNA (Gunther & Nettelblad 2019; Martiniano 2020; Oliva 2021; Koptekin 2025), the GRCh37 lock-in of aDNA resources (AADR, 1240K, MPI-EVA VCFs), T2T-CHM13 and T2T-CN1, the two published archaic re-mappings (Yang 2023; Liang 2025), and the gap: no aDNA pipeline has a CHM13 profile or lift-over stage (pipeline survey) |
| Results, six subsections (below) | Results, same order, with aDNA-specific replacements for the truth-set analyses |
| Discussion (no subheadings) | Discussion (no subheadings): recommendation, limits (no truth set, exome capture, n = 24 primary libraries, one shotgun genome), community governance |
| Methods, seven subsections | Online Methods with topical subheadings + Ethics & Inclusion statement |
| Reporting summary, Data availability, Code availability | Same; data availability must state the First Nations agreement and aggregate-only reporting |
| 6 main figures, 0 main tables, 6 Extended Data figures, Supplementary Notes 1-2, Supplementary Figs 1-9, Supplementary Tables 1-19, Source Data for Figs 2, 3, 4, 6 and Extended Data Fig. 4 | Up to 8 display items (Article) or 5-8 (Technical Report), up to 10 Extended Data items; the user asked for one large multi-panel Fig. 1 plus supplementary figures and an Excel workbook of tables |

## 2. Results subsections

| # | levioSAM2 subsection | What it shows (data, metric, headline) | Display items | aDNA analogue | Existing project evidence / gap |
|---|---|---|---|---|---|
| 1 | Improvements in short-read mapping | Simulated 100-bp paired-end Illumina reads (mason2) from GRCh38 chr20/chr21 with HG001 SNPs, mapped with Bowtie 2 and BWA-MEM; fraction of correctly placed reads. Selective workflow: +0.08% correct mappings (chr20) and +1.37% (chr21) vs direct GRCh38 | Extended Data Fig. 2 | (a) Empirical: MAPQ >= 25 yield, non-damage mismatch and indel rates per read on the same reads across hs37d5, GRCh38, CHM13, CN1 and the four lifted BAMs. (b) Optional simulation with a damage simulator (e.g. gargammel) from a known origin to measure placement accuracy for 30-60 bp deaminated fragments with bwa aln | (a) exists: `results/full/summary_*.tsv`, `pooled_*.tsv`: median non-deamination mismatch vs hs37d5 of -0.32% (GRCh38), -1.62% (CHM13), -2.87% (CN1); CN1 lift gives +0.16 pp confident GRCh37 reads. (b) not done: no simulated aDNA with known origin exists in the project |
| 2 | Improvements in variant calling from short reads | Real 30x Illumina WGS of HG001/HG002/HG005; BWA-MEM + GATK-HaplotypeCaller and DeepVariant; GIAB v4.2.1 and CMRG truth sets. CHM13-to-GRCh37 removed 49,770 small-variant errors (39.5%); CHM13-to-GRCh38 18,308 (23.9%) | Fig. 2 (a-f); Extended Data Fig. 1; Supplementary Tables 3, 7-10; Supplementary Note 1 | No truth set exists for ancient individuals. Replace F1 with: (i) concordance of genotypes between direct and lifted BAMs at covered sites; (ii) site counts and novelty against 1000 Genomes T2T-recall allele frequencies; (iii) transition/transversion and damage-type ratios as an error proxy; (iv) heterozygosity at known false-duplication/collapse loci; (v) damage-aware re-genotyping (ANGSD) agreement | Exists: `results/variants/site_summary_by_tier.tsv`, `cn1_vs_chm13_concordance*.tsv`, ANGSD agreement 99.5-99.7%. Gap: direct-vs-lifted genotype concordance in GRC coordinates and GIAB-region stratified counts (produced by another track) |
| 3 | Improvements in difficult regions | GIAB stratifications (LowMap, SegDups, Tandem&Homo, GC, OtherDifficult, AllDifficult). Error-rate reduction 47.7-48.0% (vs GRCh37) and 27.5-42.4% (vs GRCh38) in LowMap, SegDups and OtherDifficult with GATK | Fig. 3 (a, b); Extended Data Fig. 4; Supplementary Tables 11-13 | Per-stratum read yield (MAPQ >= 25), depth, mismatch rate and callable CDS bases for each reference and each lifted BAM, using the GIAB v3.6 strata of the region pack (Dwarshuis 2024); CDS-restricted versions because 23 of 24 primary libraries are exome captures | Region pack exists (strata/, strata_cds/); per-stratum metrics are produced by another track of this project. CN1 has no GIAB strata, so CN1 can be compared only on CDS/genes/CMRG/MHC |
| 4 | Improvements in variant calling from long reads | 28x PacBio HiFi HG002 with minimap2/Winnowmap2; DeepVariant small variants and SV calling against GIAB Tier 1 and CMRG; ONT example | Fig. 4 (a-d); Extended Data Figs 5, 6; Supplementary Fig. 7; Supplementary Tables 14-19 | No ancient analogue (no long reads). Replace with the aDNA-specific axis: fragment length and damage. Stratify yield and lift outcome (committed / deferred / unliftable) by read length bin (30-39, 40-59, 60-99, >= 100 bp) and by library treatment (USER-treated exomes vs untreated shotgun Enoque65) | Partly exists: QC shows low damage in USER-treated Lindo exomes (0.4-5.4% 5' C>T) vs 27% in Enoque65; read-length-stratified lift outcome not yet tabulated |
| 5 | Reductions in large-scale mapping artifacts | Case studies: KMT2C (collapse in GRCh37, depth up to 296x, resolved after CHM13-first mapping) and MAP2K3 (HiFi) | Fig. 5 (a, b); Supplementary Fig. 9; Supplementary Note 1 | Case studies in CMRG / false-duplication genes on ancient reads: depth and alternate-allele density, direct vs lifted. Candidate loci from the project: all-heterozygous paralogue signatures at CFH/CFHR1 and KRT14; gained gene loci (MUC6, NBPF1, HLA-DRB5, PARG/TIMM23B, MUC16, GSTT4). Health-relevant sites reported in aggregate only | Exists: `results/newregions/*_gained_gene_loci.tsv` (140 CHM13 and 180 CN1 gene loci), `clinvar_plp_aggregate_high.tsv`; KMT2C and MAP2K3 themselves not yet inspected on aDNA |
| 6 | Computational efficiency | levioSAM2-lift vs CrossMap: 20.1% of wall-clock time and 19.9% of peak memory on one thread; workflow 44.7-50.2% faster than re-mapping all reads; about 80% of reads committed | Fig. 6 (a, b); Extended Data Fig. 3; Supplementary Fig. 4; Supplementary Table 6; Supplementary Note 2 | CPU time and peak memory of (i) direct bwa aln to each reference, (ii) lift with the aDNA wrapper, (iii) the deferred-read shortcut (take the record from the direct target BAM); fraction committed / deferred / suppressed per library; effect of seed length (-l 32 vs -l 1024) | Exists: lift time cut from 4.2 h to ~20 min with the direct-BAM shortcut and identical MAPQ >= 25 output (`results/lift_equiv/`); seed test (`results/seed_validation/`): ~5x faster, yield change -0.41 to +0.37%. Gap: CrossMap comparison on aDNA BAMs not run |

Additional Results subsections that the aDNA version needs and levioSAM2 does not have:

1. Which complete reference fits the population (CHM13 vs CN1 vs GRC), with per-library paired comparisons.
2. Reads in sequence absent from GRCh37/GRCh38 and what the GRC references do with them (unplaceable, decoy, paralogue), with authentication of those reads by damage and length.
3. Ancient-DNA authentication after re-mapping (damage, contamination, sex) to show that reference choice does not change QC calls.
4. Validation against the source publications (Lindo 2016; Raghavan 2015).

## 3. Methods subsections

| levioSAM2 Methods subsection | aDNA version |
|---|---|
| Efficient lift-over using succinct data structures | Cite; not re-derived. State levioSAM2 version and that `.clft` indexes were rebuilt against the target `.fai` |
| LevioSAM2 workflow with selective re-mapping (commit / defer / suppress; BWA-MEM: MAPQ 30 or alignment score 100; Bowtie 2: MAPQ 10 or score -10; collate; reconcile) | aDNA wrapper: single-end collapsed reads; commit rules on MAPQ >= 25 and NM <= 5 because bwa aln/samse writes no AS tag; deferred reads re-aligned with bwa aln (or taken from the direct target BAM); source-unliftable reads committed as suppressed; chrM chains dropped (hg19 chrM is not rCRS) |
| Generating chain files | CHM13v2-to-hs37d5 and -GRCh38 chains (renamed to b37 contigs); self-built CN1 chains (minimap2 asm5 + transanno) |
| Lift-over VCF files using picard-LiftoverVcf | Variant lift (CrossMap/bcftools) only for annotation transfer; state why alignments rather than calls are lifted |
| Evaluation using simulated sequencing datasets | Optional damage simulation (not done) |
| Evaluation using real sequencing datasets | Libraries, accessions, trimming (AdapterRemoval), bwa aln -l 32 -n 0.01 -o 2, references, filters, strata, QC tools (DamageProfiler, mapDamage2, ANGSD) |
| Computational efficiency measurement | Host, thread counts, timing method |
| (none) | Ethics & Inclusion; community agreement; aggregate-only reporting rule; Statistics (paired tests across libraries, bootstrap CIs, multiple testing) |

## 4. Display-item map

| levioSAM2 item | Title | Proposed aDNA counterpart |
|---|---|---|
| Fig. 1 | Overview of levioSAM2 (assembly error classes; workflow; chain-gap lifting) | Fig. 1a: study design and aDNA wrapper (references, commit/defer rules without AS) |
| Fig. 2 | Small variant calling performance (GIAB v4.2.1 and CMRG; GATK and DeepVariant) | Fig. 1b-c: per-library mismatch/indel differences vs hs37d5 for GRCh38, CHM13, CN1; yield of direct vs lifted BAMs |
| Fig. 3 | Small variant calling performance in difficult regions | Fig. 1d: stratified yield/depth/mismatch by GIAB stratum (CDS-restricted) |
| Fig. 4 | Small and SV calling using PacBio HiFi reads | Fig. 1e: lift outcome by fragment length and damage class (aDNA-specific axis) |
| Fig. 5 | Resolved large-scale mapping errors in medically relevant genes (KMT2C, MAP2K3) | Fig. 1f: locus case studies (depth and alt-allele density, direct vs lifted), aggregate across libraries |
| Fig. 6 | Runtime of levioSAM2-lift and workflows | Fig. 1g or supplementary: CPU time and committed fraction |
| Extended Data Fig. 1 | Regions unique to T2T-CHM13 and variant calls within | Reads and loci in sequence absent from GRC (new-regions analysis), by repeat class |
| Extended Data Fig. 2 | Mapping accuracy comparison using simulated data | Simulation (not done) or seed-length validation |
| Extended Data Fig. 3 | Peak memory usage comparison | Memory per stage |
| Extended Data Fig. 4 | Small-variant calling performance using DeepVariant (difficult regions) | ANGSD vs bcftools agreement by stratum |
| Extended Data Fig. 5 | A disagreed SV call between GIAB Tier 1 and personalized assemblies | No counterpart (no SV truth) |
| Extended Data Fig. 6 | An example of improved mapping using ONT data | No counterpart (no long reads) |
| Supplementary Notes 1-2 | DeepVariant behaviour in collapsed regions; memory | Notes on the Brazil sensitivity arm, the chrX contamination baseline in XX libraries, and negative results |
| Supplementary Tables 1-19 | Datasets (Table 3), runtime (6), small-variant accuracy (7-10), stratum sizes and accuracy (11-13), long-read small variants and SVs (14-19); Tables 1, 2, 4, 5 were not located in the main-text citations parsed here | One Excel workbook: sample sheet, per-library mapping tables, strata tables, variant tiers, QC, pipeline survey, literature tables |
| Source Data (Figs 2, 3, 4, 6; Extended Data Fig. 4) | XLSX per figure | Statistics source data in Excel, one file per figure, as Nature Genetics requests |

## 5. What cannot be reproduced for aDNA

1. Truth-set accuracy (F1, precision, recall): no benchmark genotypes exist for ancient individuals, so every "error reduction" in levioSAM2 becomes a proxy measurement (mismatch, concordance, novelty, damage-type ratios).
2. Long-read and SV analyses: no ancient long reads.
3. Paired-end collate/reconcile logic: the ancient libraries are single-end or collapsed.
4. Simulation-based placement accuracy: possible in principle but not done in this project.
