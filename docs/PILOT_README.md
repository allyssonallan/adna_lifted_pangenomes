# levioSAM2 for ancient DNA: reference choice and loci missing from GRCh37

Pilot of the levioSAM2 lift-over workflow (Chen et al. 2024, *Nat Methods*, 10.1038/s41592-023-02069-6) on ancient
American DNA from this project. Sources: github.com/milkschen/leviosam2 (v0.5.0, bioconda) and
github.com/milkschen/levioSAM2-experiments (chains and BED resources).
Two T2T source genomes were tested: **T2T-CHM13v2.0** and **T2T-CN1 v1.0.1** (Han Chinese diploid T2T genome,
Yang et al. 2023 *Cell Research*, github.com/T2T-CN1/CN1).

The reasoning on reference choice (cohort studies, Heng Li's 2017 post, nf-core/eager, levioSAM2) is in
`docs/REFERENCE_CHOICE.md`.

**Full run (Dec 2026): `docs/FULL_RUN.md`** — all 24 raw American libraries in `adna_clinical/raw` (23 Lindo 2016
exomes + Enoque65) at full depth against CN1, CHM13, GRCh38 and hs37d5 with levioSAM2 lifts, new-region
localisation and damage-aware variant calling. Summary figure `results/full_run_summary.png`.

**Correction to the pilot below:** the sample labelled "Lindo302WG" (SRR5436317) has the same read content as
SRR5031471, the Lindo **939** exome, and it is a coordinate-sorted GRCh37 BAM export, not a raw whole-genome library.
Its pilot numbers describe an export; the raw-library conclusions rest on Lindo470 and Patagonia1, and now on the
full run.

## Layout

**Not in this folder** (the shared folder accepts only data file types): the BWA index files
(`.amb/.ann/.bwt/.pac/.sa`) of all four references, all `.chain`/`.net` files and levioSAM2 `.clft` indexes,
AdapterRemoval `.settings` files and the pipeline scripts. The chains + `.clft` and all scripts are saved as artifacts
in this project. BWA indexes are rebuilt with `01_prepare_refs.sh` / `bwa index` (~1.5 h each), or for GRCh38 by
re-downloading NCBI's `..._no_alt_analysis_set.fna.bwa_index.tar.gz`.

| Path | Contents |
|---|---|
| `refs/hs37d5/` | hs37d5 (1000G phase 2): FASTA, .fai, BWA index |
| `refs/grch38_noalt/` | NCBI GCA_000001405.15 GRCh38 no-alt analysis set + NCBI pre-built BWA index |
| `refs/chm13v2_maskedY_rCRS/` | T2T-CHM13v2.0 analysis set, chrY PARs hard-masked, rCRS chrM (**primary CHM13**) + BWA index |
| `refs/chm13v2/` | CHM13v2.0 unmasked (`chm13v2.0.fa.gz`; sensitivity arm only) |
| `refs/cn1/` | CN1 v1.0.1 combine/mat/pat `.fasta.gz` (CRGD), GRCh38-projected GFF, **CN1v1.0.1_maskedY_rCRS.fa**, derived chrY PAR BED (PAR1 approximate), self-chain PAFs |
| `chains/` | levioSAM2 chains, .clft indexes, commit-source (unliftable) and defer-target BEDs |
| `fastq_subsets/` | 7 pilot subsets + `subset_design.tsv` |
| `annot/` | ClinVar GRCh37 2-star P/LP sites and gene spans (project panel) |
| `bams/` | direct hs37d5 / GRCh38 / CHM13(masked) and CHM13 -> GRC lifted BAMs |
| `bams_cn1/` | CN1 direct and CN1 -> GRC lifted BAMs |
| `bams_unmaskedY/` | CHM13 unmasked arm (sensitivity) |
| `results/` | `SUMMARY_per_sample.tsv`, `reference_comparison_summary.png/pdf`, reference-panel tables; per-arm tables in `results/bams*/` |
| `metadata/` | headers of the author-submitted ENA BAMs (provenance of the "FASTQ" files) |
| `scripts/` | pipeline (below) |
| `repos/` | clones of leviosam2, levioSAM2-experiments, T2T-CN1/CN1 |

## Pipeline

1. `01_prepare_refs.sh`: integrity checks (NCBI md5, S3 ETag/README md5, gzip CRC), faidx, BWA indexes.
2. `02_prepare_chains.sh` + `rename_hg19_to_b37.py`: CHM13v2 -> hg19 chain renamed to hs37d5 names (chrM chains dropped: hg19 chrM is not rCRS); `.clft` rebuilt against our `.fai`.
3. `03_map_bwa_aln.sh`: `bwa aln -l 1024 -n 0.01 -o 2` + samse (nf-core/eager-style aDNA settings).
4. `04_leviosam2_adna.sh`: levioSAM2 lift adapted to aDNA: commit rules `mapq:25` + `hdist:5` (bwa aln writes no AS:i, and the paper's AS >= 100 preset would defer every 30-60 bp read); deferred reads re-aligned with **bwa aln** (the upstream workflow only supports bwa mem / bowtie2 / minimap2); source-unliftable BED always committed, low-mappability target BED always deferred.
5. `05_compare.py`: per arm yield, per-read concordance direct vs lifted, reads in source-only loci, ClinVar panel coverage.
6. `06_prepare_cn1.sh` + `cn1_chain_tools.py`: CN1 chains (see below).
7. `07_run_cn1_arm.sh`: CN1 mapping + lift to hs37d5 / GRCh38.
8. `08_reference_panel.py`: same reads, four references: yield and non-deamination mismatches / indels per read, paired vs hs37d5 with 95% CI.
`run_pilot.sh` runs steps 3-4 for one sample. `compare_chains.py` cross-checks two chains.

## Pilot samples

| Sample | Study | Input | Reads |
|---|---|---|---|
| USR1 | PRJEB20398 | ENA FASTQ derived from author BAM (build 37, MAPQ-filtered, dedup) | 2,527,188 |
| Sumidouro5, Lovelock4 | PRJEB29074 | as above | 2,573,081 / 2,501,949 |
| CpM0506 | PRJEB88222 | as above (hs37d5, MAPQ>=25, 2-bp clipped, >=34 bp) | 2,502,000 |
| Lindo470 | PRJNA288803 | raw SE 100 bp exome capture, AdapterRemoval-trimmed | 2,477,452 |
| Lindo302WG | PRJNA382375 | raw-format SE shotgun, first 3M reads, trimmed | 2,987,436 |
| Patagonia1 | PRJEB24629 | raw-format SE shotgun, first 3M reads trimmed, first 600k kept (bwa aln speed) | 600,000 |

**Critical finding on inputs.** The four shotgun "FASTQ" downloads from PRJEB20398 / PRJEB29074 / PRJEB88222 are ENA
conversions of the authors' final BAMs (see `metadata/*submitted_bam_header.txt`). They contain only reads that already
mapped to GRCh37 with high MAPQ. They therefore cannot reveal sequence GRCh37 misses, and they bias any reference
comparison toward GRCh37. A realign-from-FASTQ calling round on these runs is a re-alignment of GRCh37-selected reads,
not a re-analysis of the library. Truly raw reads exist in this cohort for PRJNA288803, PRJNA382375, PRJEB24629,
part of PRJEB42372, Anzick-1 and Kennewick. Lindo302WG and Patagonia1 have high human content (82% / 73% MAPQ>=25),
so their pre-deposition filtering could not be verified.

## Results (MAPQ >= 25; full numbers in `results/SUMMARY_per_sample.tsv`)

1. **Divergence (same reads, four references).** Non-deamination mismatches per read relative to hs37d5:
   **CN1 -4.4% to -7.6% in 6 of 7 samples**, CHM13 -2.1% to -4.0% in the same 6, GRCh38 no-alt within 0.4% of hs37d5;
   in those 6 samples every CN1 and CHM13 95% CI excludes 0. CN1 also has fewer indels per read in 6 of 7 samples
   (-2.7% to -16.6%; CI excludes 0 in 5). Sumidouro5 (most damaged, 0.63 deamination mismatches/read, 42 bp mean,
   GRCh37-selected) is the exception: CN1 +0.5% (CI includes 0), CHM13 +3.0% (CI 1.2-4.8%).
   Reading: T2T completeness accounts for about 2-4%; CN1's further improvement over CHM13 is consistent with the
   closer East Asian-related ancestry of Indigenous Americans. Both are single haplotype sets.
2. **Loci missing from GRCh37.** Among confident CHM13 reads, the share placed in CHM13 sequence absent from hg19
   (levioSAM2-experiments unliftable BED, 251.6 Mb) is **0.21-0.67% in raw-format libraries**
   (Patagonia1 0.67%, Lindo470 0.29%, Lindo302WG 0.21%) and **0.011-0.025% in GRCh37-filtered deposits**.
   CpM0506 (0.22%) is the exception: in the unmasked-CHM13 run, 5,239 of its 5,450 such reads sat on the hs37d5 *decoy* contig, and CHM13
   gives them real coordinates, mostly centromeric/pericentromeric satellites (chr3, chr9, chr10, chr15p, chr17, chr20).
   CN1 gives similar fractions (0.26-0.63% raw).
3. **levioSAM2 lift to GRCh37.** Collapsed shotgun reads: 1.8-2.6% deferred. Raw-format libraries: 14-22% deferred,
   mostly low-MAPQ / non-human reads. Net confident GRCh37 reads from lifting vs direct hs37d5:
   **CN1 positive in all three raw-format libraries** (Lindo470 +5,235, Lindo302WG +1,770, Patagonia1 +637), CHM13
   mixed (-1,231 / +1,484 / -16). Both are negative on GRCh37-filtered inputs, as expected from the selection.
   Per sample, 23-563 reads are confidently placed at a *different* GRCh37 locus after lifting. These are candidate
   GRCh37 mis-placements, the class of artefact behind the PRSS1/ABCD1 paralogue false positives seen earlier.
4. **ClinVar panel.** Reads on the 61,594 GRCh37 P/LP sites change little at this depth
   (Lindo470: 66,643 direct -> 66,700 CHM13 lift / 66,677 CN1 lift; gene spans +152 / +195).
5. **Yield.** On raw-format data CHM13 gives the most MAPQ>=25 reads, GRCh38 and CN1 are within 0.07 percentage points
   of it, and hs37d5 is lowest (Patagonia1: CHM13 72.97, GRCh38 72.96, CN1 72.96, hs37d5 72.50%).
   On GRCh37-filtered data hs37d5 is highest (circular).

## How to handle the reference problem (recommendation)

* Keep **hs37d5** only where data must merge with existing GRCh37 aDNA resources (AADR/1240K, MPI-EVA VCFs).
* For new clinical work, map raw reads with aDNA settings to a **T2T genome** (CN1 maskedY-rCRS was the closest to
  these ancient Americans; CHM13 maskedY-rCRS is the standard). Keep that BAM as the primary record, and analyse
  loci absent from GRCh37 in T2T coordinates.
* Use **levioSAM2 with the aDNA wrapper** to produce GRCh37/GRCh38 BAMs for ClinVar/gnomAD. Reads in source-unliftable
  regions are committed, not force-placed onto GRC paralogues. Flag reads that move locus versus direct GRC mapping.
* Always start from **raw reads**: ENA FASTQs regenerated from author BAMs are GRCh37-selected.
* mtDNA is analysed against rCRS directly and never lifted.

## Caveats

Pilot depth (0.6-3M reads per sample, ~0.01-0.05x). Lindo302WG and Patagonia1 subsets are the *first* reads of the
run (flowcell-tile order), and the others are uniform random. Defer-target BEDs for CN1 reuse the CHM13-derived target
low-mappability BEDs. CN1 v1.0.1 chains are self-built (minimap2 asm5 -> transanno -> rescored -> chainNet). The
official CRGD v1.0 chain agrees for 98.84% of jointly liftable positions, but it is for v1.0 (chr15 differs from
v1.0.1) and has no GRCh37 version. No variant calling was performed.
