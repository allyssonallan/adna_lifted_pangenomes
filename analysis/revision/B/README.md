# Track B (B1 + B2): ancient non-American control and two more references

Working folder: `/home/test1/adna_clinical/revision_tracks/B/` (only folder written). Prefixes `anc_` / `B_`.
Tools: conda env `leviosam` at `/home/test1/.claude-science/conda/envs/leviosam` (bwa 0.7.18-r1243-dirty,
samtools 1.21, AdapterRemoval 2.3.4, minimap2, pysam 0.22.1, numpy 1.26.4, pandas 2.3.3) - the same binaries
that wrote the full-run BAMs (their @PG lines show bwa 0.7.18-r1243-dirty and samtools 1.21).
Every BAM/FASTQ-scale command runs through `/home/test1/adna_clinical/revision_tracks/io_slot.sh`.

## 0. Decision rule and analysis plan (written before any divergence number was computed)

* Metric: the paper's divergence metric, reused as code: `analysis/review_checks/code/extract.py` (per-read
  records; imported unchanged by `scripts/B_extract.py`) and `stats()` of `analysis/review_checks/code/join_div.py`
  (imported unchanged by `scripts/B_join_div.py`). Non-damage mismatches per read (`other_mm`: mismatches that are not
  ref C->read T or ref G->read A, from MD/CIGAR) and indels per read, on reads with MAPQ >= 25 in every reference
  compared, deduplicated on the hs37d5 5' position + strand (read set `dedup_5p_hs37d5`, the manuscript's set),
  relative difference test vs baseline with the 1-Mb block bootstrap (2,000 replicates, seed 11).
* Contrast for the interaction: per library, `cn1+yao vs chm13+hg002` = relative difference of the summed per-read
  rates of the two East Asian assemblies against the summed rates of CHM13 and HG002 (block bootstrap as above).
  Also each of CN1 and YAO vs each of CHM13 and HG002.
* Interaction verdict (fixed in advance): an interaction is declared if (a) the American libraries have a negative
  `cn1+yao vs chm13+hg002` contrast (cohort median < 0 with the bootstrap CI of the median below 0), and (b) the
  non-American (European + African) libraries have a contrast that is reversed (median > 0) or flattened (the CI of
  the difference American minus European/African excludes 0 in the direction of a weaker East Asian advantage
  outside the Americas). If (a) fails, or if the European/African contrast is as negative as the American one
  (difference CI includes 0), there is no interaction and, by the author's rule, the ancestry framing is removed.
  East Asian ancient libraries are reported as a positive control (expected: CN1/YAO advantage at least as large).
* Group summaries: median of per-library relative differences, percentile bootstrap CI over libraries (10,000
  resamples, seed 20261201, the definition of `analysis/coverage/code/cov_statfun.py`); groups of one library are
  reported with that library's block-bootstrap CI.

## 1. Restart log

* 2026-12-04 ~14:15-14:50: first session (reference downloads, candidate search, probes, start of the array
  extraction). The session exited; all background jobs died (last I/O-slot use 14:45).
* 2026-12-05 15:24: restart. Inventory:
  - `downloads/refs_raw/hg002/hg002v1.1.mat_Y_EBV_MT.fasta.gz`: complete; verified on 4 Dec against the S3
    multipart ETag (`1ab2fd465678bdc66892b236202065ff-110`, recomputed locally with 8 MiB parts; plain md5
    78d0b44db37fac53a6d1c6d665a9f7cc); gzip -t OK. Kept.
  - `refs/hg002/hg002v1.1_maskedY_rCRS.fa` (build log stopped at chr5) and the unmasked intermediate: truncated,
    deleted, rebuilt by `scripts/B_build_hg002.sh` (build + faidx + bwa index, detached).
  - YAO: four range segments (`downloads/refs_raw/yao/*.parts/p0..p3`, 176 MB of 872 MB) are byte ranges of the
    same file and are resumed by `scripts/B_fetch_segmented.sh` (appends from the current size); the assembled file
    is checked against the GWH md5 before use.
  - `work/arr/`: 51 of 576 extract tasks complete (extract.py writes `*.tmp.npz` and renames on completion; no
    `.tmp` files were left, so the 51 files are complete). The driver skips existing outputs and was relaunched.
  - Probes: 19 records written; 3 candidates never probed (EBI connection refusals) were re-probed.
  - No BAMs or FASTQs of reads had been downloaded or written yet.
* All long jobs are now launched as `setsid nohup <cmd> > log 2>&1 < /dev/null &`.
* 2026-12-05 ~16:40: Claude app restart; every job above was killed (setsid/nohup do not leave the app cgroup).

### Restart (5 Dec 2026, second)

Inventory at 16:48:
- **Kept, complete**: `work/arr/` 576/576 extract tasks for the 24 primary libraries x hs37d5/grch38/chm13/cn1
  (`logs/extract_primary4_resume.log` ends `ALLDONE`, 15:59; no `.tmp` files). YAO and HG002 FASTAs + `.fai`
  (25 sequences each; file sizes equal the size implied by the last `.fai` record, so not truncated); YAO assembled
  file md5 = GWH. `work/div4_primary/`: 22/24 libraries complete (33 lines each); missing Lindo470, Lindo525.
  Check of the kept tables: for the 22 libraries, `n` and `rel` of every comparison in `all_reads_no_dedup` and
  `dedup_5p_hs37d5` equal `analysis/review_checks/tables/review_divergence_per_library.tsv` (max |difference|
  5e-7 percentage points, n identical); the block-bootstrap bounds differ only by bootstrap random stream (the
  comparison order differs from join_div.py), e.g. at most 1.3 points for small indel counts.
- **Incomplete, relaunched**: bwa index of YAO and HG002 (no `.bwt/.sa`, log stopped mid-way); read downloads
  (four EUR files partial, 5.3 GB of 96 GB; ENA HTTPS streams run at ~0.4 MB/s each); div4 for Lindo470/Lindo525;
  B2 (nothing pulled or mapped yet); B1 (no library trimmed yet).
- Repository hygiene: importing extract.py/join_div.py wrote `analysis/review_checks/code/__pycache__` (git-ignored)
  into the repository; removed, and every B script that imports repository code now sets `sys.dont_write_bytecode`.

Changes made at this restart (none changes a result):
- `B_join_div.py` and `B_summarize.py` write `<out>.partial` and rename; `B_summarize.py` reads the four-reference
  tables from `work/div4_primary` + `work/div4_b1` and the six-reference tables from `work/div6`; the interaction
  table also gives the bootstrap CI of the pooled American median and of the comparison-group median (needed for
  condition (a) of the rule).
- New `scripts/B_index_ref.sh` (bwa index under a `.idxpartial` prefix, renamed when complete, then `INDEX_DONE`).
- New `scripts/B_download_segmented.py` replaces `B_download_reads.sh`: 512 MB byte-range segments, 12 connections,
  the earlier partial file kept as segment 0, assembled, md5-checked against ENA, `VERIFIED <file>` logged to
  `logs/download_reads.log` (the line `B1_driver.sh` waits for). (Aspera from fasp.sra.ebi.ac.uk was tried and
  did not connect.) Finding at 17:18: the partial files of the first sessions were bad. `B_download_reads.sh` ran
  curl without `-f`; ENA intermittently answers `403 Forbidden`, the HTML error page was written to the output file
  and `curl -C -` then resumed from its length, so every old partial began with a 403 page (BA64, RM127 md5
  mismatch on assembly; LugarCanto42 and PEI2_1 prefixes checked: HTML header). All four prefixes were discarded
  and fetched again; curl now runs with `-f`, over-long segments are discarded, md5 against ENA is the final check.
  The downloader was restarted at 17:22 with 12 connections (from 16) after connection refusals from ENA.
  BA64 (17:41) and RM127 (17:57) failed md5 once more: their re-fetches had started under the version without `-f`
  (17:18-17:21) and were resumed. At 18:02 the downloader was restarted with a stricter segment fetch: each attempt
  goes to `<part>.attempt` and is appended only if the answer is `206 Partial Content` (so neither error pages nor a
  range-ignoring `200` can enter a part); all remaining parts were checked (no HTML; no gzip header except at
  byte 0).
- `work/div4_primary/` completed at 17:20 (Lindo470, Lindo525 added; 24/24 libraries).
- `B2_pipeline.sh` got a `pull` mode; new `B2_driver.sh` pulls all 24 libraries first (while indexes build), then maps.
- All new mappings (B2 and B1) use `B_map.sh ... 10 4` (10 chunks x 4 threads) instead of 5 x 8: same 40 threads,
  twice the parallel `samse`. bwa aln/samse place each read independently; only the random choice among equally
  good hits (MAPQ 0, never in the MAPQ >= 25 sets) depends on chunk order.
- New `scripts/B_div.sh` (runs B_join_div.py for libraries whose table is missing) and `scripts/B_post.sh`
  (waits for a driver, extracts the new BAMs, runs divergence, summarizes).

Launch commands (from `/home/test1/adna_clinical/revision_tracks/B`; logs in `revision_tracks/_logs/<name>.log`;
every step skips finished outputs, so after another restart re-issue the same commands for units that are not
`active` and have no `END ... rc=0` line in `_logs/launch.log`):
```
../_maint/launch.sh B-index-yao    scripts/B_index_ref.sh yao
../_maint/launch.sh B-index-hg002  scripts/B_index_ref.sh hg002
../_maint/launch.sh B-download     /home/test1/.claude-science/conda/envs/leviosam/bin/python -I scripts/B_download_segmented.py 12 512
../_maint/launch.sh B-div4-primary scripts/B_div.sh work/div4_primary hs37d5,grch38,chm13,cn1 work/arr - 2 Lindo470 Lindo525
../_maint/launch.sh B-b2           scripts/B2_driver.sh 4   # relaunched 20:12 with 4 (was 2) when the slot count went to 8
../_maint/launch.sh B-b1           scripts/B1_driver.sh 2
../_maint/launch.sh B-b1rev        scripts/B1_driver_rev.sh 2   # added 22:15: second B1 driver (EAS+AMR, reverse order); B1_pipeline.sh now takes a per-library flock
../_maint/launch.sh B-post-b2      scripts/B_post.sh b2
../_maint/launch.sh B-post-b1      scripts/B_post.sh b1
```
Note: `B_post.sh` waits for `B2_DRIVER_DONE` / `B1_DRIVER_DONE` in `_logs/B-b2.log` / `_logs/B-b1.log` (logs are
appended to, so a relaunched driver's DONE line is picked up by a waiting post unit).
Completion (6 Dec): downloads all 18 files VERIFIED 22:25; B2 driver done 01:00 (24/24 libraries, YAO and HG002
input read counts = shared-in-four counts); B1 drivers done 02:18 (12/12 libraries); extraction and divergence done
02:36 (`work/div4_primary` 24, `work/div4_b1` 12, `work/div6` 36 tables, no DIV_FAIL). Both post units then exited
rc=1 at the summary step: `cov_statfun.py` imports scipy, which is not in the leviosam env. The summary and the plot
were run with conda env `python` (`/home/test1/.claude-science/conda/envs/python/bin/python -I -B
scripts/B_summarize.py`, then `scripts/B_plot.py`); `B_post.sh` now uses that env for these two steps.
To redo only the aggregation: run those two commands (seconds).

## 2. B1: selection and verification of the ancient libraries (before download)

Search (ENA portal API, `meta/ena_*.tsv`): human studies with `submitted_format=FASTQ` and ancient-DNA titles, plus
known high-coverage ancient genomes (SRA runs: original submitted files checked in the SRA run XML, field
`SRAFile supertype="Original" semantic_name=fastq|bam`). Most African and Siberian ancient genomes are deposited only
as BAM (e.g. PRJEB29700 Sikora 2019, PRJEB22660 Schlebusch 2017, PRJEB31373, PRJEB36063, PRJEB49291, PRJEB15464,
PRJEB24071 all `BAM;BAI`), so the African group is small (Mota, Ethiopia; one 12th-Dynasty Egyptian) and no Siberian
library could be used; Bronze Age central Mongolia (PRJEB83289) is in the East Asian group.

Probe (`scripts/B_probe.py`, results `meta/B_probe_results*.jsonl`): first 6 MB of the gzip by HTTP range (about
20,000 reads): FASTQ header, read-length distribution, adapter rate (AGATCGGAAGAGC), then AdapterRemoval (pipeline
settings) and `bwa aln -l 1024 -n 0.01 -o 2` to hs37d5: fraction mapped, MAPQ >= 25, and the contig spread (a
coordinate-sorted BAM export puts the head reads on chr1; the method of `scripts/audit_raw_fastqs.py`).
Rejected on this evidence: PRJEB22699 IAM.5 and KEB.6 (Fregel 2018; `M_` merged-read names, 30-141 bp, 97-99% of head
reads on chromosome 1, 96-98% MAPQ >= 25: coordinate-sorted, filtered export); Egyptian KNII (0.03% MAPQ >= 25);
Mota SRR2544592 (SRA original is `GB20_sort_merge_dedup_l30_IR_q30_mapDamage.bam`); Takarkori TKH001 (AdapterRemoval
`truncated` files, about 1% endogenous); Lagos PRJEB6056 (trimmed, < 1.5 M reads); Catoctin PRJEB52230 (capture,
`unaligned.fq.gz` = reads that did not align); AKG_10203 (8% MAPQ >= 25); Himalayan R2 (11%); JpIw31 (12%);
PRJEB9733 sample 939 (submitted files named `*_trimmed.fq`; Anzick-1 preferred as the raw American shotgun genome);
Kennewick and the 112 GB Mota SE file (size).
Selected (`B_manifest.tsv`, written before any read download; `meta/B_selection.tsv`): 11 non-American libraries
(Europe 4: Ballynahatty BA64, Rathlin RM127, Lugar do Canto 42, Bell Beaker PEI2; Africa 2: Mota, Egyptian NAII;
East Asia 5: Jomon JpKo2, JpOd181, Gaya AKG_3420, Bronze Age Mongolia MKT008, AMY001) and Anzick-1 (Clovis, raw
SRA FASTQ, fixed 94 bp with adapters in 63% of reads). All selected files: Illumina instrument headers, fixed read
length (or fixed cycles with a minority of shorter reads for PEI2), adapters present, reads on many contigs.
Total download 96.0 GB. Every file is md5-checked against ENA `fastq_md5` (`scripts/B_download_reads.sh`,
log `logs/download_reads.log`).

Mota: only the paired-end part of SRR2534132 (`_1`/`_2`, 6.4 GB; the SRA originals are raw per-lane R1/R2 files of
five libraries) is used; the single-end part is 112 GB.

## 3. B2: references

* HG002: HPRC/T2T Q100 `hg002v1.1.mat_Y_EBV_MT.fasta.gz` (human-pangenomics S3, T2T/HG002/assemblies) = maternal
  haplotype (chr1-22, chrX MATERNAL) + paternal chrY, the haploid layout of CHM13v2.0 (whose chrY is HG002's).
  Verified against the S3 ETag (multipart md5, 110 x 8 MiB parts) and gzip -t. Renamed to chr*, chrEBV dropped
  (the CHM13 and CN1 references have no EBV), chrM replaced by rCRS (from the project's CHM13 maskedY_rCRS FASTA),
  chrY PARs hard-masked. PARs located as for CN1: CHM13v2.0 chrY PAR sequences (from the unmasked
  `chm13v2.0.fa.gz`) aligned to HG002 chrY with minimap2 -x asm5 (`refs/par/par_vs_hg002Y.paf`): PAR1 one block
  query 4,013-2,458,309 -> chrY 1-2,454,188 (99.0% identity), masked chrY:0-2,454,199; PAR2 query 17-333,109 ->
  chrY 62,099,450-62,432,540 (99.6%), masked chrY:62,099,433-62,432,599 (end). `refs/hg002/hg002v1.1_chrY_PAR.derived.bed`.
* T2T-YAO: GWH GWHDQZI00000000 = "T2T-Yao-hp.v1.1", the haploid YAO reference of He et al. 2023 (better-assembled
  haplotype per autosome, X from the maternal and Y from the paternal haplotype; the analogue of the CN1 "combine"
  haploid used for CN1). md5 2bf3378fe9d21ce4e4776a5ac5b60f04 = GWH `GWHDQZI00000000_md5.txt`. The separate v1.1
  maternal/paternal records (GWHDQZJ, GWHDOOG) are not on the GWH download server; v2 haplotypes (2025) were not used
  because the paper cites v1.1. Same preparation (`scripts/B_build_yao.sh`): chr1-22, X, Y renamed from
  GWHDQZI00000001-24, YAO chrM replaced by rCRS, chrY PARs located by the same minimap2 alignment and masked
  (`refs/yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed`, coordinates in section 6).
* bwa index (bwa 0.7.18) for both, as for the other references. The GWH server reset connections every few MB;
  the file was fetched in four byte-range segments (`scripts/B_fetch_segmented.sh`) and assembled; the md5 matched.

## 4. Mapping settings (deviation from the brief, on purpose)

The brief says `bwa aln -l 1024`. The full-run BAMs that the paper's T03 divergence uses were mapped with
`bwa aln -l 32 -n 0.01 -o 2` + samse (`scripts/run_full.py` default, `config/config.env` BWA_SEED=32,
`docs/FULL_RUN.md`). For the six-reference comparison every reference must be mapped identically, so all new
mappings here (YAO and HG002 for the 24 primary libraries; all six references for the B1 libraries) use `-l 32`.
`scripts/B_map.sh` splits a FASTQ into 5 chunks mapped concurrently (8 threads each, one io slot), then merges.

Read sets (exact, not approximations): bwa aln/samse place every read independently, and the divergence set needs
MAPQ >= 25 in every reference. Therefore (i) for the 24 primary libraries only the reads with MAPQ >= 25 in all four
original BAMs (pulled by name hash from `full/trim/<lib>.trim.fq.gz`, `scripts/B2_pull_reads.py`) are mapped to YAO
and HG002; (ii) for B1 libraries the subsample is mapped to hs37d5, and only its primary MAPQ >= 25 reads are mapped to
the other five references. The records of the shared reads are identical to those of a full mapping.

B1 trimming and subsampling: AdapterRemoval 2.3.4 with the full-run options; PE collapsed, collapsed +
collapsed.truncated kept; then `seqtk sample -s11 <trimmed> 20000000` (deterministic; all reads if fewer).

## 6. YAO chrY PAR coordinates (as derived by `scripts/B_build_yao.sh`)

`refs/yao/T2T-YAO-hp.v1.1_chrY_PAR.derived.bed` (minimap2 -x asm5 of the CHM13v2.0 chrY PARs against YAO chrY,
`refs/par/par_vs_yaoY.paf`, longest forward block per PAR): PAR1 query 5,647-2,458,309 -> chrY 5,084-2,458,679
(block identity 0.905 = matches / block length), masked chrY:0-2,458,690 (extended to the telomere); PAR2 query
17-330,814 -> chrY 51,186,264-51,518,440 (0.975), masked chrY:51,186,247-51,523,716 (end). YAO chrY length
51,523,716; N count after masking 2,796,159 (`refs/yao/build_masked.log`).

## 7. Results (6 Dec 2026)

Final tables (aggregate per-library mismatch/indel rates only; no genotypes, no health information):
* `out/anc_divergence_six_refs.tsv` - six references, reads MAPQ >= 25 in all six, `dedup_5p_hs37d5`; rows per library
  (relative difference %, 1-Mb block-bootstrap CI), per group (median, bootstrap CI over libraries) and absolute rates.
* `out/anc_divergence_by_population.tsv` - the same for the four original references (shared-in-four reads).
* `out/anc_interaction_test.tsv` - the pre-specified contrast and the pairwise ones: pooled American median with
  bootstrap CI, comparison-group median with CI, and American minus group difference (bootstrap, seed 20261201).
* `out/anc_interaction_plot.png/.pdf` - the contrast by group (libraries with block CI, group median with CI).

Libraries: Americas 25 (23 Lindo exome-capture libraries, Enoque65 shotgun, Anzick-1 shotgun); Europe 4; Africa 2;
East Asia 5. B1 read sets: 20 M trimmed reads per library mapped to hs37d5, primary MAPQ >= 25 reads (0.59 M for
NAII to 13.1 M for LugarCanto42) mapped to the other five references; deduplicated shared-in-six reads per library
0.55 M (NAII) to 12.6 M (LugarCanto42). Primary libraries: 0.06 M (Lindo163) to 22.9 M (Lindo443) deduplicated reads.

Pre-specified contrast `cn1+yao vs chm13+hg002`, non-damage mismatches per read (other_mm):

| group | n | median % | 95% CI | libraries with block CI < 0 / > 0 |
|---|---|---|---|---|
| Americas, pooled | 25 | -1.73 | -1.90 to -1.07 | 25 / 0 |
|   exome capture | 23 | -1.70 | -1.89 to -1.02 | 23 / 0 |
|   shotgun (Enoque65 -2.35, Anzick-1 -1.88) | 2 | -2.12 | -2.35 to -1.88 | 2 / 0 |
| Europe | 4 | +2.45 | +1.11 to +2.84 | 0 / 4 |
| Africa (Mota -0.25, NAII +1.61) | 2 | +0.68 | -0.25 to +1.61 | 1 / 1 |
| Europe + Africa | 6 | +1.86 | +0.43 to +2.81 | |
| East Asia (positive control) | 5 | -3.54 | -6.21 to -2.69 | 5 / 0 |

American minus Europe+Africa: -3.59 points (95% CI -4.61 to -2.13); minus Europe -4.17 (-4.69 to -2.81); minus
Africa -2.41 (-3.50 to -1.07); minus East Asia +1.81 (+0.89 to +4.51), i.e. the American advantage is about half the
East Asian one. Indels per read give the same pattern: Americas -2.30 (-3.04 to -1.80), Europe+Africa +2.10 (-0.02 to
+2.93), difference -4.40 (-5.42 to -2.32), East Asia -3.49 (-6.40 to -2.67).

Each East Asian assembly against each non-East-Asian one (other_mm, group medians; American / Europe+Africa / East
Asia): CN1 vs CHM13 -1.47 / +1.89 / -3.29; YAO vs CHM13 -1.74 / +2.29 / -3.49; CN1 vs HG002 -1.67 / +1.44 / -3.58;
YAO vs HG002 -1.84 / +1.84 / -3.78; every American minus Europe+Africa difference CI excludes 0 (upper bounds -1.8 to
-2.3). Within assembly origin the differences are small: YAO vs CN1 -0.17 / +0.16 / -0.18; HG002 vs CHM13
+0.26 / +0.41 / +0.14. Four-reference read set, CN1 vs CHM13: Americas exome -1.45, shotgun -1.90, Europe +2.55,
Africa +0.69, East Asia -3.29 (`anc_divergence_by_population.tsv`), and the 24 primary libraries reproduce the
manuscript's per-library values (section 1).

### Verdict under the rule of section 0

(a) American contrast negative: median -1.73, CI -1.90 to -1.07, entirely below 0 - met. (b) European+African contrast
reversed (median +1.86 > 0) and the American minus European/African difference CI (-4.61 to -2.13) excludes 0 in the
direction of a weaker East Asian advantage outside the Americas - met. **An interaction is declared**; by the
author's rule the ancestry framing is not removed. East Asian positive control behaves as expected (larger advantage).

What the data support, for the wording of the paper: both East Asian T2T assemblies (CN1 and T2T-YAO, nearly
identical to each other) give lower non-damage divergence than both non-East-Asian T2Ts (CHM13, HG002) for ancient
Indigenous American reads, by about 1.5-1.8%, and for ancient East Asian reads by about 3.5%, while the order reverses
for ancient Europeans (+2.5%) and flattens for the two African libraries. The effect therefore belongs to East Asian
assembly ancestry, not to CN1 alone, and it is not specific to exome capture (both American shotgun genomes show it).
Not supported: an Indigenous-American-specific reference advantage beyond East Asian assemblies (none was tested),
or any statement about Africa beyond "flattened" (two libraries, CIs including 0 for the group).
Limits to state: American libraries are mostly exome capture (23/25), comparison libraries are all shotgun; UDG
treatment differs (Jomon libraries UDG-treated; others not stated); B1 uses a 20 M-read subsample per library;
Africa n = 2, Europe n = 4; no Siberian library could be used (BAM-only deposits).

### Deviations and notes
* Mapping chunks 10 x 4 threads instead of 5 x 8 (section 1; per-read placement unaffected for MAPQ >= 25).
* Summary/plot run with conda env `python` (scipy needed by the imported `cov_statfun.py`); matplotlib wrote its font
  cache to `~/.cache/matplotlib` (outside B, user cache only).
* The B1 downloads were refetched (403 pages in the old partial files, section 1); all 18 files md5 = ENA fastq_md5.
* Disk: downloads 92 GB, work/bams 143 GB, work/b1 72 GB, work/b2 67 GB, work/arr* 82 GB (all kept; delete
  `downloads/` and `work/b1/*/*.trim.fq.gz` if space is needed - every number above is reproducible from
  `work/arr*` + `scripts/`).
