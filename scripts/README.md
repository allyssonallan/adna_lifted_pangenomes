# scripts/ — core pipeline (mapping, lift-over, QC, comparison, variant calling)


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

These are the scripts as they were run, with one change: absolute paths of the original machine were replaced by the environment variables `LEVIOSAM2_ADNA_ROOT` and `CONDA_ENVS_DIR` (`config/config.env`). Every script changes to the directory above `scripts/` and reads and writes `refs/`, `chains/`, `chains_full/`, `annot/`, `full/` and `results/` there. Conda environment: `leviosam` (mapping, lift, calling) and `adnaqc` (DamageProfiler, mapDamage, ANGSD); see `envs/`.

## Order of use

1. References and chains: `01_prepare_refs.sh`, `02_prepare_chains.sh` (+ `rename_hg19_to_b37.py`), `06_prepare_cn1.sh` (+ `cn1_chain_tools.py`, `compare_chains.py`), `09_cn1_chm13_chain.sh`.
2. Full run: `run_full.py full/samples.tsv full <cores> 32` (AdapterRemoval, chunked `bwa aln -l 32 -n 0.01 -o 2`, `samse`, merge, then `04_leviosam2_adna.sh` for the four lifts), `trim_summary.py`.
3. Authentication: `run_qc_chain.sh` (`16_adna_qc.sh`, `16b_damage_fixup.sh`, `17_mt_contamination.py`, `18_angsd_calls.sh`), `19_qc_summary.py`.
4. Reference comparison: `10_full_compare.py` per library, `15_pool_compare.py`.
5. Sequence absent from GRC: `11_new_regions.py extract|pool`, `14_newregion_summary.py`.
6. Variant calling on T2T coordinates: `12_call_variants.py prep|call|filter`, `13_annotate_variants.py`.
7. Input audit: `audit_raw_fastqs.py`, `fastq_duplicates.py`.

`workflow/full_pipeline.sh` calls these stages in order. `03_map_bwa_aln.sh`, `05_compare.py`, `07_run_cn1_arm.sh`, `08_reference_panel.py` and `run_pilot.sh` belong to the pilot on read subsets (`docs/PILOT_README.md`).

## Files

| File | Purpose |
|---|---|
| `01_prepare_refs.sh` | Decompress, verify and index the three references used in the leviosam2 aDNA experiments. |
| `02_prepare_chains.sh` | Adapt the levioSAM2-experiments chain resources (CHM13v2 -> hg19 / GRCh38) to the references used here. |
| `rename_hg19_to_b37.py` | Rename UCSC hg19 contigs to 1000 Genomes b37/hs37d5 names in a chain file and a target-coordinate BED, and check chain contig names/lengths against FASTA indexes. |
| `03_map_bwa_aln.sh` | Map a single-end / collapsed ancient-DNA FASTQ with the nf-core/eager-style BWA aln settings. |
| `04_leviosam2_adna.sh` | levioSAM2 T2T -> GRC lift-over adapted to ancient DNA (single-end / collapsed reads mapped with bwa aln). |
| `05_compare.py` | Compare direct-to-GRC vs CHM13 vs levioSAM2 CHM13->GRC alignments for ancient-DNA subsets. |
| `06_prepare_cn1.sh` | Prepare CN1 (T2T Han Chinese diploid genome, CRGD v1.0.1 'combine') as an alternative levioSAM2 source genome. |
| `cn1_chain_tools.py` | Chain utilities for using CN1 (T2T Han Chinese, CRGD v1.0.1) as the levioSAM2 source genome. |
| `compare_chains.py` | Lift random source positions through two chains with the same source/target and report concordance. |
| `07_run_cn1_arm.sh` | CN1 arm for one sample: bwa aln -> CN1 v1.0.1 (maskedY, rCRS), then levioSAM2 lift CN1 -> hs37d5 and CN1 -> GRCh38 |
| `08_reference_panel.py` | Head-to-head comparison of linear references for ancient-DNA reads (same reads, four references). |
| `09_cn1_chm13_chain.sh` | Self-built CN1 v1.0.1 -> CHM13 v2.0 chain (same recipe as the CN1 -> GRC chains in 06_prepare_cn1.sh): |
| `run_full.py` | Full-scale levioSAM2 aDNA run: trim -> chunked bwa aln to 4 references -> merge -> levioSAM2 lifts. |
| `trim_summary.py` | Collect AdapterRemoval .settings reports (full/trim/) into one TSV. |
| `10_full_compare.py` | Full-scale four-reference + levioSAM2 comparison (CN1, CHM13, GRCh38, GRCh37/hs37d5) for one sample. |
| `15_pool_compare.py` | Pool per-sample 10_full_compare.py outputs (results/full/<sample>/*.tsv) into cohort tables. |
| `11_new_regions.py` | Localise and test reads in reference sequence that GRCh37 / GRCh38 (or the other T2T assembly) lack. |
| `14_newregion_summary.py` | Classify pooled new-region loci (11_new_regions.py pool output) by sequence class and by what GRC does with the same reads, and list gene loci that are genuinely gained. |
| `12_call_variants.py` | Damage-aware joint variant calling on T2T coordinates (CHM13 or CN1) for the raw American aDNA libraries. |
| `13_annotate_variants.py` | Annotate the QC-passing T2T calls and compare CN1 vs CHM13 call sets. |
| `16_adna_qc.sh` | Standard ancient-DNA authentication / QC on the full-run BAMs (one library per call). |
| `16b_damage_fixup.sh` | Re-run DamageProfiler (where the first pass failed) and mapDamage2 Bayesian damage estimation (needs R libs that were |
| `17_mt_contamination.py` | mtDNA contamination from haplogroup-diagnostic positions (consensus-based; cf. |
| `18_angsd_calls.sh` | Damage-aware re-genotyping with ANGSD at the bcftools candidate sites (CN1 v1.0.1 coordinates). |
| `19_qc_summary.py` | Collect per-library aDNA QC (16_adna_qc.sh, 16b_damage_fixup.sh, ANGSD chrX contamination, 17_mt_contamination.py) into results/adna_qc/adna_qc_summary.tsv. |
| `run_qc_chain.sh` | Resumable aDNA QC chain: 16_adna_qc (unfinished libraries) -> 16b damage fix-up -> 17 mtDNA contamination -> 18 ANGSD |
| `run_pilot.sh` | Run all five arms for one subset sample. Requires 01_prepare_refs.sh and 02_prepare_chains.sh to have run. |
| `audit_raw_fastqs.py` | Audit every FASTQ under <raw read directory>: duplicates and pre-mapping/filtering status. |
| `fastq_duplicates.py` | Duplicate check across all FASTQs in a tree: |

## The ancient-DNA lift-over (`04_leviosam2_adna.sh`)

levioSAM2 v0.5.0 is used with commit rules `mapq:25` and `hdist:5`, because `bwa aln` writes no alignment score and the published score threshold would defer every 30-60 bp read. A read in source sequence with no counterpart in the target (chain gaps of 5 kb or more) is committed unlifted and never forced onto a paralogue. A deferred read takes its record from the direct alignment of the same read to the target. Notes from the pilot:

1. `01_prepare_refs.sh`: integrity checks (NCBI md5, S3 ETag/README md5, gzip CRC), faidx, BWA indexes.
2. `02_prepare_chains.sh` + `rename_hg19_to_b37.py`: CHM13v2 -> hg19 chain renamed to hs37d5 names (chrM chains dropped: hg19 chrM is not rCRS); `.clft` rebuilt against our `.fai`.
3. `03_map_bwa_aln.sh`: `bwa aln -l 1024 -n 0.01 -o 2` + samse (nf-core/eager-style aDNA settings).
4. `04_leviosam2_adna.sh`: levioSAM2 lift adapted to aDNA: commit rules `mapq:25` + `hdist:5` (bwa aln writes no AS:i, and the paper's AS >= 100 preset would defer every 30-60 bp read); deferred reads re-aligned with **bwa aln** (the upstream workflow only supports bwa mem / bowtie2 / minimap2); source-unliftable BED always committed, low-mappability target BED always deferred.
5. `05_compare.py`: per arm yield, per-read concordance direct vs lifted, reads in source-only loci.
6. `06_prepare_cn1.sh` + `cn1_chain_tools.py`: CN1 chains (see below).
7. `07_run_cn1_arm.sh`: CN1 mapping + lift to hs37d5 / GRCh38.
8. `08_reference_panel.py`: same reads, four references: yield and non-deamination mismatches / indels per read, paired vs hs37d5 with 95% CI. `run_pilot.sh` runs steps 3-4 for one sample. `compare_chains.py` cross-checks two chains.

The full report of the 26-library run is `docs/FULL_RUN.md`.
