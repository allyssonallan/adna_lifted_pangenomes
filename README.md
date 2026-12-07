# adna_lifted_pangenomes

Code for **"Reference choice and lift-over for ancient human DNA: four assemblies tested on Indigenous American libraries"**: the levioSAM2 experiments (Chen et al. 2024, *Nat. Methods* 21, 41-49) repeated under ancient-DNA conditions. The same reads of 24 ancient Indigenous American libraries are mapped to GRCh37 (hs37d5), GRCh38, T2T-CHM13v2.0 and T2T-CN1 v1.0.1; the T2T alignments are lifted into GRC coordinates with levioSAM2 rules adapted to short, deaminated reads; and the routes are compared for divergence, breadth and depth, accuracy on simulated and benchmark data, variant calls, the MHC, and support in current ancient-DNA pipelines.

## Main results

* T2T-CN1 (Han Chinese) is the least divergent of the four references for these libraries: on deduplicated reads placed confidently by all four references, non-damage mismatches per read change by −3.35% relative to GRCh37 (CI below zero in 24 of 24 libraries; 1-Mb block bootstrap), against −1.78% for CHM13; CN1 is lower than CHM13 in 24 of 24 (CI below zero in 23).
* The advantage belongs to East Asian assemblies and depends on the ancestry of the reads. With 12 ancient control genomes and two further references (T2T-YAO, HG002), the East Asian assemblies were less divergent than CHM13 and HG002 for American (−1.73%) and East Asian (−3.54%) libraries and more divergent for European libraries (+2.45%).
* Lifting changes genome-wide breadth by less than 0.3% (+0.276% for CN1 into GRCh37) and coding sequence of low mappability by +2.1% (CHM13) to +9.2% (CN1); after the CN1 lift these gains are reads that no other reference places confidently (the net gain of +2.82 M confident reads falls to +0.13 M when such reads are removed on both sides, and to +0.06 M with deferral regions derived from CN1). Chromosome Y loses breadth in every lifted arm.
* On simulated reads the lifted arms keep sensitivity on chromosomes and misplace slightly more reads, mostly in segmental duplications; the self-built CN1 chains perform like the published chain where both have blocks. On ancientised benchmark reads variant errors fall by 0.2-1.7% depending on depth and call set, with more false positives in every lifted GRCh37 condition. BWA aln seeding (-l 32) drops 0.5% of the reads of the untreated library, the most damaged ones.
* Lifting shifts allele balance at 1240K transversions by less than 0.1 percentage points and leaves pseudo-haploid concordance and heterozygosity unchanged.
* Reference choice creates paralogue-artefact calls (*CFH*, *KRT14* on CHM13; 2,505 in a genome-wide screen of 23,933 reference-private sites) and moves pooled *HLA-DQA1* read fractions from 0.60 to 0.99; in the MHC, CHM13 is better and CN1 worse than GRCh38.
* None of 13 ancient-DNA pipelines and conventions ships and tests CHM13 or has a lift-over stage.

All numbers, with confidence intervals and the negative results, are in each `analysis/*/RESULTS.md`, in `analysis/revision/` (referee-revision tracks B–H) and in the Supplementary Tables workbook.

## One-click reproduction

```
git clone https://github.com/allyssonallan/adna_lifted_pangenomes && cd adna_lifted_pangenomes
./run_all.sh            # paper level
```

| Level | Command | What it does | Time |
|---|---|---|---|
| Paper | `./run_all.sh` (or `make paper`) | creates the conda environment `l2a-paper` (`envs/paper.yml`), derives figure data, workbook sheets and manuscript numbers from `tables/`, draws Figures 1-4 and the Supplementary Figures in R, writes the Excel workbook, builds the manuscript and Supplementary Information (Markdown, DOCX, PDF), and checks the outputs against the checksums of the submitted versions | minutes |
| Full | `./run_all.sh full` | creates all environments and re-runs the pipeline from raw reads (`workflow/README.md` lists the manual prerequisites) | days of CPU, about 1.3 TB |

Requirements: Linux, and conda, mamba or micromamba. What is deterministic, what is seeded and what had to be deposited is listed in `docs/REPRODUCIBILITY.md`.

## Layout

| Directory | Content |
|---|---|
| `scripts/` | core pipeline: references, chains, mapping, ancient-DNA lift-over, QC, reference comparison, new sequence, variant calling |
| `analysis/` | five analysis tracks: `coverage/`, `simulation/`, `variants/`, `mhc/`, `pipeline_survey/` (methods as run, results, code), `review_checks/` (tests of an external critique) and `revision/` (referee-revision tracks B–G) |
| `workflow/` | read download and the driver of the full re-run |
| `config/` | sample sheet, read manifest with checksums, reference sources, settings |
| `envs/` | conda environments (`paper.yml`, exports and exact lock files of the environments used) |
| `regions/` | builder and manifest of the region resource pack |
| `tables/` | result tables read by the paper level |
| `derive/` | tables to figure data, workbook sheets and manuscript numbers |
| `R/` | figure and workbook scripts (ggplot2, ggstatsplot) |
| `ms/` | manuscript and Supplementary Information sources and build chain |
| `numbers/` | manuscript numbers (generated) and reference metadata |
| `fig/` | figures |
| `tests/` | reproduction check |
| `docs/` | full-run report, literature validation, reference choice, reproducibility audit, data governance, data deposit |

Every directory has its own `README.md`.

## Data

Raw reads are public and are not redistributed here: PRJNA288803 (Lindo et al. 2016), PRJEB9733 (Raghavan et al. 2015), PRJNA883375 (Campelo dos Santos et al. 2022); URLs and md5 sums are in `config/raw_reads_manifest.tsv`. Derived files that cannot be regenerated bit for bit (self-built T2T-CN1 chains, the region pack, the full set of result tables) are in the data deposit described in `docs/DRYAD.md` [Dryad DOI to be added].

The study makes no health-related inference, and no per-individual genotype is distributed (`docs/DATA_GOVERNANCE.md`).

## Citation and licence

Citation: see `CITATION.cff` [to be completed on publication]. Licence: to be chosen by the authors; no `LICENSE` file has been added yet.
