# Track G: data hygiene (Enoque65 seed check, transversion-only, 10-bp clip, effective number of individuals)

> Public copy. The library-to-individual table, the pairwise genetic identity test and its follow-up are kept off the repository: they concern relationships among ancestors of living communities and are for internal data-quality use only. Only their methodological consequence for statistics over the 24 libraries is reported here (`tables/G_effective_n_sensitivity.tsv`, no library names). The code that produced it is not included for the same reason.

## Environments and versions
- `leviosam` conda env (`/home/test1/.claude-science/conda/envs/leviosam`, the repository env spec `envs/leviosam.yml`, already installed; versions checked against the spec): bwa 0.7.18-r1243-dirty, samtools 1.21, levioSAM2 0.5.0, pysam 0.22.1, bamUtil (`bam trimBam`), bcftools 1.21, bedtools.
- `adnaqc` env: DamageProfiler, mapDamage 2, ANGSD 0.940 (`angsd`, `contamination`).
- `python` env (pandas, numpy, scipy 1.17.1) for the variant-comparison scripts.
- No environment was created or solved.

## Findings before any computing (read these first)
1. **All 26 libraries, Enoque65 included, were mapped with `bwa aln -l 32`.** This is not specific to Enoque65. Evidence: `scripts/run_full.py` was called with seed 32 (`docs/FULL_RUN.md`, `config/config.env` BWA_SEED=32), and every chunk log in the original workspace (`.../c765f68b.../leviosam2_adna/full/logs/*.map.log`) shows `bwa aln -t 8 -l 32 -n 0.01 -o 2`. No library was mapped with `-l 1024`. So "re-map Enoque65 with -l 1024 like the others" rests on a false premise: Enoque65 was not mapped differently, and nothing needs correcting. **The Enoque65 work is therefore a re-map check**: how much the Enoque65 values change under `-l 1024 -n 0.01 -o 2`, the nf-core/eager setting of `scripts/03_map_bwa_aln.sh`. It is not a fix for an inconsistency. Whether the `-l 1024` values then replace the published ones is for the coordinator to decide. Replacing them would make Enoque65 the only library mapped with `-l 1024`, and Methods would have to say so. The case for it is the untreated seed test (T40: `-l 32` loses 0.46–0.53% of confident Enoque65 reads, and the lost reads are the most damaged ones). Keeping `-l 32` keeps all 26 libraries consistent. `G_diff_enoque65.tsv` gives the size of every change. The exomes keep `-l 32` (T34).
2. **T01 and T04 terminal damage differ because they are different measurements, not because they come from different alignments.** T01 is DamageProfiler on the deduplicated MAPQ>=25 CN1 BAM (`16_adna_qc.sh`, at most 5 M reads, base-quality aware). T04 `CtoT_5p_pos1/GtoA_3p_pos1` is computed by `10_full_compare.py` on at most 300,000 shared confident reads with duplicates kept, on the CHM13 BAM, and with its own position counter. Track A already drops these rows from T04 (derive filter), and that filter is kept here.
3. The repository has no script for the chrX contamination and sex-call step. The commands were reconstructed from the original `xcontam/*.arg` and `.angsd.log` files and reproduce the published Enoque65 values exactly (MoM -0.004337, SE 0.004539, 30 sites). The sex call is the chrX/chrY read density relative to autosomes from `samtools idxstats` of the deduplicated CN1 BAM, and reproduces 0.4985/0.1008.

## Validation that the project code reproduces the published tables (old Enoque65)
| Table | Check | Result |
|---|---|---|
| T01 | `19_qc_summary.py` on the original QC folder (symlinked into `work/qc_old`) | identical to `tables/existing/adna_qc__adna_qc_summary.tsv` (26 x 20 cells) |
| T02, T04, T25 | `15_pool_compare.py` on the original per-library outputs (`work/full_old`) | pooled_yield, pooled_newseq, pooled_paired, pooled_damage, summary_cohort, summary_per_sample byte-identical |
| T03 | per-read arrays from `scripts/G20_extract_clip.py` (my extractor), then the original `join_div.py` | Lindo125 and Enoque65: every value identical to wb/T03 at the printed precision. On Lindo125 cn1 group 5, G20 reproduces every field of the original `extract.py` exactly (129,774 reads) |
| T14–T17 | copied `var_20_compare_arms.py` (ClinVar flag removed) + `var_22_contig_scope.py` on the original genotype tables (`work/var_all`) | `var_arm_site_summary_by_contig_scope`, `var_private_sites_by_contig_class`, `var_library_paired_stats_primary_chromosomes`, `var_arm_pairwise` byte-identical |

## Steps and commands
### 1. Enoque65 re-mapping and lifts (`scripts/G01_split_chunks.sh`, `G02_map_lift.sh`, `G03_restart_split_map.sh`)
- Pipeline root `G/root/`: `refs -> leviosam2_experiments/refs`, `chains -> leviosam2_experiments/chains_full` (md5 of the clft/BEDs equal to the original `chains/`). `scripts/run_full.py` and `04_leviosam2_adna.sh` are copied unchanged (diffed against HEAD 2220436).
- The input is the same AdapterRemoval-trimmed FASTQ as the paper run (`leviosam2_experiments/full/trim/Enoque65.trim.fq.gz`, 325,494,602 reads). Trimming is not repeated. It is split into 10 M-read chunks exactly as `trim_fn` does.
- `python3 scripts/run_full.py full/samples.tsv full 160 1024` (nice 10) runs `bwa aln -t 8 -l 1024 -n 0.01 -o 2` + `samse` per chunk, merges to four direct BAMs, then the four levioSAM2 lifts (`04_leviosam2_adna.sh`, MAPQ 25, hdist 5; deferred reads take the direct `-l 1024` record).
- Benchmark (500 k Enoque65 reads, hs37d5, 40 threads): `-l 32` 465 CPU-s, `-l 1024` 2,585 CPU-s (5.6x).

### 2. Post-processing for T01–T04/T25 (`scripts/G50_post_enoque65.sh`)
`10_full_compare.py` -> `15_pool_compare.py` (other 25 libraries symlinked from the original outputs) -> T02, T04, T25. `16_adna_qc.sh`, `16b_damage_fixup.sh`, `17_mt_contamination.py`, ANGSD chrX contamination, idxstats sex, then `19_qc_summary.py` -> T01. G20/G21 arrays + `join_div.py` -> T03 rows. Note that preseq was not installed in the original run either (`preseq: command not found` in its log), so no complexity extrapolation is made in either run.

### 3. Transversion-only variant comparisons (`scripts/G10_tv_filter.py`; `work/tv/code/var_20_compare_arms.py`, `var_22_contig_scope.py`)
The per-genotype QC tables of the six arms (original `vc/<arm>/<arm>.genotypes.filtered.tsv.gz`) are restricted to biallelic transversion SNVs. The original pass flags are unchanged, so tiers and QC are as published. The comparison scripts are then rerun unchanged except that the health-related ClinVar panel flag is removed.

### 4. 10-bp clip sensitivity
- Divergence (T03 metric): `G20_extract_clip.py` stores, next to the T03 fields, damage-type mismatches, other mismatches and indels counted only at query positions 10..L-11. `G21_drive_extract.py` covers 24 libraries x 4 direct arms on the paper BAMs (576 tasks, 55 GB of arrays). `G22_join_clip.py` gives T03-style relative differences with the 1-Mb block bootstrap, for clip 0 and clip 10, on all shared reads and after 5′ deduplication on hs37d5.
- Variants (`G30_clip10_calls.sh`): the GRCh37 calling BAMs of the three arms (MAPQ>=25, deduplicated, 3-bp soft-clipped) are re-clipped with `bam trimBam <in> - 10 --clip`. trimBam counts existing soft clips, so this gives 10 bp at each end, the same as running prep with 10 instead of 3 (checked on chr22 of Lindo125: 3S94M3S -> 10S80M10S). Then the unchanged `var_12_call_arms.py call` and `filter`, followed by var_20/var_22 (var_22 restricted to hs37d5). GRCh38 arms were not re-called. To isolate the clip effect, the clip comparison uses the paper BAMs (Enoque65 with `-l 32`).

### 5. Library protocol (`tables/G_protocol_note.md`)

## Results so far
### Transversion-only variant comparison (`scripts/G15_assemble_tv.py`; tables `G_tv_*`)
Same QC and tiers as published; only biallelic transversion SNVs kept (about 27% of high-tier chr1-22,X,Y sites). `tables/G_tv_vs_all_key_comparisons.tsv` puts the reproduced published value (all variants) beside the transversion-only value for every key number of T14-T17. hs37d5, high tier, primary24, chr1-22,X,Y:

| | all variants | transversions only |
|---|---|---|
| sites direct / from_chm13 / from_cn1 | 64,165 / 65,060 / 68,129 | 17,186 / 17,446 / 18,558 |
| % known in 1000G, direct / from_chm13 / from_cn1 | 95.5 / 95.2 / 91.5 | 95.0 / 94.7 / 89.7 |
| sites added by CN1 lift (n; % known) | 4,432; 30.4 | 1,531; 25.9 |
| sites added by CHM13 lift (n; % known) | 1,453; 60.6 | 439; 57.6 |
| Jaccard direct vs from_cn1 (all contigs) | 0.914 | 0.890 |
| genotype concordance direct vs from_cn1, % | 99.89 | 99.88 |

GRCh38 behaves the same way (`G_tv_vs_all_key_comparisons.tsv`). So the extra CN1-lift sites are not a C->T/G->A damage artefact. They remain at the same relative excess and have an even lower known fraction when damage-compatible transitions are removed.

### Clip-10 extractor and join checks
`G22_join_clip.py` with clip 0 reproduces T03 n exactly and base_mean/rel to the printed precision for every completed library. Block-bootstrap bounds differ only by Monte Carlo noise, because G22 draws its replicates in a different order (several more comparisons share one RNG stream). Of 272 bounds compared on 17 libraries, one classification flips: Lindo167 dedup_5p_hs37d5 CN1 vs CHM13 indels, lower bound +0.09 in T03 vs -0.07 here. Cohort counts in `clip_sensitivity.tsv` therefore compare clip 0 and clip 10 within one run.

### 10-bp clip: divergence (finished; `tables/clip_sensitivity.tsv`, `clip_sensitivity_divergence_per_library.tsv`)
24 libraries, paper BAMs, read set dedup_5p_hs37d5 (the manuscript's set). Relative change in mean non-damage mismatches (other_mm) or indels per read; "CI<0" counts libraries whose 1-Mb block-bootstrap CI lies wholly below 0. The clip-0 medians and CI<0 counts equal the published T03 exactly.

| comparison | other_mm clip 0 | other_mm clip 10 | indels clip 0 | indels clip 10 |
|---|---|---|---|---|
| CN1 vs hs37d5 | -3.35% (24/24 CI<0) | -4.15% (24/24) | -9.60% (23/24) | -10.96% (23/24) |
| CHM13 vs hs37d5 | -1.78% (23/24) | -2.37% (23/24) | -7.45% (23/24) | -9.36% (23/24) |
| CN1 vs CHM13 | -1.45% (23/24) | -1.83% (23/24) | -1.58% (9/24) | -1.60% (9/24) |
| GRCh38 vs hs37d5 | -0.33% (24/24) | -0.40% (24/24) | -2.35% (24/24) | -2.56% (24/24) |

Clipping 10 bp removes a median 42% (range 29–54%) of the non-damage mismatches per read on hs37d5 (per-library base_mean in the detail table) and nearly all damage-type mismatches (Enoque65: 0.34 to 0.04 per read). The relative reductions with T2T references get slightly larger, not smaller. The divergence result is therefore not driven by read ends, where damage, adapter remnants and soft-clip artefacts concentrate.

### 10-bp clip: variants (finished 5 Dec 2026 17:52; `variants_*` sections of `tables/clip_sensitivity.tsv`)
The three GRCh37 arms were re-called from the paper calling BAMs re-clipped to 10 bp at each end (G30). Calling, QC and tiers were otherwise unchanged; var_20/var_22 were rerun on the clip-10 genotype tables (`work/clip10/out`). Baseline = published 3-bp clip. Values are for hs37d5, high tier, primary24, chr1-22,X,Y (pairwise values on all contigs):

| | 3-bp clip (published) | 10-bp clip |
|---|---|---|
| sites direct / from_chm13 / from_cn1 | 64,165 / 65,060 / 68,129 | 58,892 / 59,735 / 62,599 |
| from_cn1 / direct site ratio | 1.062 | 1.063 |
| % known in 1000G, direct / from_chm13 / from_cn1 | 95.5 / 95.2 / 91.5 | 95.8 / 95.6 / 91.9 |
| sites added by CN1 lift (n; % known) | 4,432; 30.4 | 4,120; 30.6 |
| sites added by CHM13 lift (n; % known) | 1,453; 60.6 | 1,339; 62.2 |
| sites removed by CN1 / CHM13 lift | 468 / 558 | 413 / 496 |
| Jaccard direct vs from_cn1 / vs from_chm13 | 0.914 / 0.948 | 0.913 / 0.949 |
| genotype concordance direct vs from_cn1, % | 99.89 | 99.89 |
| per library, CN1 lift minus direct, passing high-tier genotypes: median [95% CI]; libraries up | +579 [364, 1227]; 23/24 | +444 [281, 1139]; 23/24 |
| per library, CN1 lift minus direct, % known: median [95% CI] | -3.86 [-4.15, -3.29] | -3.79 [-4.21, -3.43] |
| per library, CHM13 lift minus direct, % known: median [95% CI] | -0.11 [-0.19, +0.17] | -0.17 [-0.22, +0.35] |

The 10-bp clip removes about 8% of high-tier sites in every arm. The relative excess of the CN1-lifted arm, the low known fraction of the sites the CN1 lift adds, and the concordance all stay the same. Together with the transversion-only result, this shows that the extra CN1-lift sites are not caused by read-end damage or read-end alignment artefacts. GRCh38 arms were not re-called (as planned).

### Assembly of updated tables (`scripts/G60_assemble_enoque65.py`)
This builds T01, T02, T03, T04 and T23 (wb numbering; T23 = `pooled_newseq`) with the wb columns and row order. It applies the derive-script transformations (T01 flag rename, T04 row filter, T03 at 6 decimals) and asserts that every non-Enoque65 row is unchanged. It writes `G_diff_enoque65.tsv` and also recomputes the cohort divergence summary (`summarize_div.py` logic) old vs new. Dry run on the old (validation) inputs: 0 differences in 1,001 compared values.

## Effective number of independent libraries

Pairwise genetic comparison showed that the 24 libraries are not all independent: they represent at most 21 distinct individuals, and 18 libraries remain if those that share DNA molecules are also collapsed (the smaller library of each pair dropped). The cohort statistics were repeated on these library sets (`tables/G_effective_n_sensitivity.tsv`).

| statistic | all 24 | 21 | 18 |
|---|---|---|---|
| T03 other_mm, CN1 vs hs37d5: median rel. change; libraries with block CI < 0 | -3.35%; 24/24 | -3.53%; 21/21 | -3.55%; 18/18 |
| T03 other_mm, CHM13 vs hs37d5 | -1.78%; 23/24 | -1.85%; 20/21 | -1.96%; 17/18 |
| T03 other_mm, CN1 vs CHM13 | -1.45%; 23/24 | -1.45%; 20/21 | -1.50%; 17/18 |
| T03 other_mm, GRCh38 vs hs37d5 | -0.33%; 24/24 | -0.33%; 21/21 | -0.30%; 18/18 |
| T03 indels, CN1 vs CHM13 (CI<0 / CI>0) | -1.58%; 9 / 1 | -1.57%; 8 / 1 | -1.68%; 8 / 0 |
| high-tier sites chr1-22,X,Y, direct / from_chm13 / from_cn1 | 64,165 / 65,060 / 68,129 | 64,124 / 65,019 / 68,087 | 63,768 / 64,660 / 67,716 |
| sites added by CN1 lift (n; % known) | 4,432; 30.4 | 4,431; 30.4 | 4,410; 30.4 |
| sites added by CHM13 lift (n; % known) | 1,453; 60.6 | 1,453; 60.6 | 1,443; 61.1 |
| T16 per library, CN1 lift minus direct, passing high-tier genotypes: median [95% CI]; libraries up/down | +579 [364, 1227]; 23/1 | +669 [504, 1338]; 20/1 | +813 [538, 1477]; 17/1 |
| T16 per library, CN1 lift minus direct, % known: median [95% CI] | -3.86 [-4.15, -3.29] | -3.82 [-4.01, -3.27] | -3.86 [-4.09, -3.07] |
| T16 per library, CHM13 lift minus direct, % known: median [95% CI] | -0.11 [-0.19, +0.17] | -0.14 [-0.22, +0.03] | -0.15 [-0.22, -0.04] |


No cohort-level conclusion changes. The CHM13-lift % known difference (T16) has a CI that includes 0 with 24 and 21 libraries and lies just below 0 with 18; it is small (-0.15 percentage points).

## Enoque65 re-map: cancelled (author decision, 5 Dec 2026, about 18:03)
All 26 libraries were mapped with `bwa aln -l 32`, so Enoque65 was never mapped differently. The author chose to keep
`-l 32` for every library (consistency) and stopped `rt-G-remap` (`systemctl --user stop rt-G-remap`) about 1 h 10 min
after launch, while chunk mapping was running (no chunk BAM finished). No `G_diff_enoque65.tsv` or G_T01-T04/T23
replacement tables exist and none are needed; `clip_sensitivity.tsv` is complete for the 24 published libraries (only
optional `-l 1024` rows were planned). Intermediates left on disk, not deleted (author's call): `root/full/chunks/`
11 GB, `root/full/chunks_partial_2026-12-04/` 9.4 GB, `root/full/chunkbam/` 54 MB. The original plan follows for the record.

