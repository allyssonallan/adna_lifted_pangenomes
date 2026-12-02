# analysis/coverage/ — Breadth and depth of coverage by reference and lift route

**Question.** What is the performance of a new reference in breadth and depth between the builds? Follow-up: sensitivity to the duplicate-removal rule, and the cause of the chrX PAR and chrY losses after lifting.

**Inputs.** The BAMs of the full run (`full/bams/<library>/`, four direct and four lifted arms), the references and
chains under the data root, and the region resource pack (`regions/`).
**Outputs.** Tables `cov_*.tsv` (14 of them are in `tables/cov/` because the figures and
the manuscript read them; the complete set is in the data deposit, `docs/DRYAD.md`), and `RESULTS.md` in this directory.
**Environments.** `leviosam` (samtools, mosdepth, bedtools) and `python` (`envs/`).
**Code.** `code/` — one line per script in its own `README.md`.
**Random steps and seeds.** `docs/REPRODUCIBILITY.md`.

The text below is the methods record written when the analysis was run (commands, versions, filters, deviations and
what was not done). Paths of the original machine are shown as `$LEVIOSAM2_ADNA_ROOT`.

---

## Coverage track — methods

Question: *What is the performance of a new reference in horizontal coverage (breadth) and depth between the builds?*
Run on 1 December 2026. Code: `cov_code.tar.gz` (directory `code/`). Results: `cov_RESULTS.md`.

### 1. Inputs (read-only)

* BAMs: `$LEVIOSAM2_ADNA_ROOT/full/bams/<LIB>/` — all 26 libraries of `full/samples.tsv`, 8 BAMs each (208 BAMs, 856 GiB):
  direct `<LIB>.{hs37d5,grch38,chm13,cn1}.bam`; lifted `<LIB>.{chm13,cn1}_to_{hs37d5,grch38}-final.bam` (levioSAM2, aDNA wrapper `04_leviosam2_adna.sh`).
  Primary set: 23 Lindo exome captures + shotgun Enoque65 (24 libraries). Sensitivity arm: Brazil2, Brazil12 (10% subsample of GRCh37-ordered exports, made upstream; never in a headline statistic).
* References: hs37d5, GRCh38 no-alt analysis set, CHM13v2.0 maskedY + rCRS, CN1 v1.0.1 maskedY + rCRS (`refs/`), used for contig lengths and the non-N mask.
* Region pack (artifact `28c7803b-f489-4106-8bdd-9ce77107cd35`, `pack/MANIFEST.tsv`): `strata/`, `strata_cds/`, `cds_named.bed`, `cmrg_genes.bed` for each build; lifted BAMs use the BEDs of their target build.
* No read, library or arm was subsampled, capped or skipped in this track.

### 2. Filter and duplicate removal (identical in all 208 BAMs) — `code/cov_one.py`

```
dd if=<BAM> bs=16M iflag=direct status=none \
 | samtools view -@ 1 -u -F 0x904 -q 25 - \
 | samtools markdup -@ 1 -r -f <stats.txt> -T <tmp> --output-fmt-option level=1 - - \
 | dd of=scratch/dedup/<LIB>.<ARM>.dedup.bam bs=16M iflag=fullblock oflag=direct status=none
```
* `-F 0x904`: unmapped, secondary and supplementary records removed (primary alignments only); `-q 25`: MAPQ ≥ 25. This is the filter of `12_call_variants.py` and `16_adna_qc.sh`.
* Duplicate removal: `samtools markdup -r` (samtools 1.21) on the filtered, coordinate-sorted stream. All reads are single-end / collapsed, so a duplicate is a read with the same
  5′ unclipped coordinate and strand as another read of the same library; samtools keeps the read with the highest base-quality score. The same method is used for every library and every arm,
  including Brazil2/Brazil12 (the earlier QC script `16_adna_qc.sh` used DeDup for the two Brazil libraries; this track does not, so that one method applies everywhere).
  Consequence: per-library depth can never exceed 2 × read length (observed maximum 201×).
* Check against the existing QC table (`results/adna_qc/adna_qc_summary.tsv`, CN1 BAMs): the deduplicated MAPQ ≥ 25 read count is identical in 24 of 24 primary libraries;
  Brazil2 and Brazil12 have 30,769 and 24,558 fewer reads here (markdup instead of DeDup).
* Read path. The driver logs record 150 BAMs read with the command above (full sequential scan with O_DIRECT) and 55 BAMs read earlier in the run with
  `samtools view -u -F 0x904 -q 25 <BAM> <all contigs in header order>` (index-based read of the mapped part, buffered I/O) piped into the same `samtools markdup -r`.
  The remaining 3 of the 208 BAMs have a complete, verified output but no completion line in the logs (the drivers were stopped and restarted three times), so which of the two read paths produced them is not recorded;
  the two read paths give the same reads (tested on Lindo163 hs37d5: 862,080 filtered reads and 63,798 deduplicated reads with both).
  Every output was verified afterwards: deduplicated read count = markdup `WRITTEN` = `READ` − `DUPLICATE TOTAL` for all 208 BAMs.

### 3. Depth, breadth and evenness — `code/cov_lib.py`, `code/cov_stageb.py`, `code/cov_resources.py`

* Depth definition: number of deduplicated reads with an aligned base (CIGAR M/=/X) at the position. Deletions (D), reference skips (N) and soft clips are not counted.
  This is the definition of `samtools depth` (defaults, no base-quality filter); the per-base depth computed here was identical to `samtools depth` on
  Lindo163 hs37d5 (3,462,241 covered positions, 4,081,667 aligned bases) and Lindo163 CN1→hs37d5 (3,463,093; 4,063,194) (`code/cov_validate_depth.py`).
* Aligned bases = sum of depth. Mean depth = aligned bases / non-N reference bases of the region. Breadth = non-N bases with depth ≥ 1, ≥ 3, ≥ 10 (absolute bp and % of non-N bases of the region).
* All statistics are restricted to non-N reference bases (the hard-masked chrY PARs of CHM13 and CN1 are N and therefore outside every denominator).
* Evenness statistics, from the exact depth histogram of each region: coefficient of variation of depth (`depth_cv` = SD/mean), Gini coefficient of depth (`depth_gini`), and
  the evenness score E = mean(min(depth, mean depth)) / mean depth (`evenness_E`; Mokry et al. 2010 / Oexle 2016 definition in continuous form). With mean depth < 1, E equals the breadth fraction.
* Implementation. For each build every reference base receives the id of its combination of memberships (bit 0 = non-N; one bit per BED of `strata/`; extra bits: union of CMRG gene spans;
  on hs37d5 the ClinVar 2-star P/LP gene spans and sites). One pass over the covered positions of a BAM gives the depth histogram of every combination; region statistics are sums over combinations.
  `strata_cds` regions are computed as CDS ∩ stratum from the same combinations; the bp of every stratum and of every `strata_cds` BED reproduced the pack manifest exactly for all four builds.
* The GIAB union strata `alldifficult` and `notdifficult` do not overlap, but together they do not cover chrM or part of chrY. CDS therefore is *not* the sum of `cds_x_alldifficult` and
  `cds_x_notdifficult`: the CDS outside both is 11,333 bp on chrM + 23,522 bp on chrY (hs37d5), 11,333 + 23,126 bp (GRCh38), 11,341 + 24,041 bp (CHM13). For every per-library BAM on these three
  builds (182 library × arm combinations) the difference in bp ≥ 1× between `cds` and the two parts equals the covered CDS bases outside both strata (largest value 11,456 bp; `code/cov_validate_partition.py`).
* Genome scopes (`cov_genome.tsv`): all contigs; chr1–22, X, Y; autosomes; chrX; chrY; chrM; other contigs (hs37d5 decoy, unplaced/random, EBV). Per contig: `cov_contigs.tsv`.
* Reads per region (`reads_overlapping` in `cov_strata.tsv`): deduplicated reads with ≥ 1 aligned base inside the region (not computed for the two ClinVar panel rows).
* Genes: CDS intervals of `cds_named.bed` merged per gene name (a name present on several contigs is one gene); bp ≥ 1/3/10× and aligned bases per gene for all 8 arms (`cov_genes_by_build.tsv.gz`).
  CMRG genes: gene span from `cmrg_genes.bed` and the CDS of the same gene name (`cov_cmrg_genes.tsv`). Gene-level denominators are interval lengths (N bases not subtracted).
* Pooled depth (`POOLED_primary24`, `POOLED_exome23`; `code/cov_pool.py`): per-base sum of the deduplicated depths of the member libraries of one arm, then the same statistics.
  Verified: pooled aligned bases and read counts equal the sums over libraries in all 8 arms; pooled breadth lies between the largest single-library breadth and the sum.
* Independent cross-check (`code/cov_validate_regions.py`, `cov_validation.tsv`): `samtools depth -b <BED>` on six deduplicated BAMs (direct and lifted, all four coordinate builds) for
  CDS, segmental duplications, CDS ∩ low mappability, a CN1 stratum and three CMRG gene spans each — 35 of 35 comparisons identical for bp ≥ 1/3/10× and aligned bases.

### 4. Statistics — `code/cov_stats.py`

* Paired by library. Lifted arms are compared with the direct mapping to their target build (same coordinates, same BEDs): CHM13→hs37d5 and CN1→hs37d5 vs hs37d5; CHM13→GRCh38 and CN1→GRCh38 vs GRCh38;
  also CN1-lifted vs CHM13-lifted on each target.
* Direct builds are compared with direct hs37d5 and direct GRCh38 (and CN1 with CHM13) on (a) absolute values of equally named regions (`coordinate_mode = cross_build_same_region_name`;
  interpretable for genome scopes; for strata the region definitions differ between builds), and (b) CDS summed over genes matched by name
  (`cross_build_gene_matched`; two sets: all name-matched genes, and name-matched genes whose merged CDS length agrees within 1% in both builds).
* Per comparison × region × metric × library group: median of test and reference, median paired difference, percentile bootstrap 95% CI of the median difference
  (10,000 resamples of libraries, seed 20261201), median relative difference (% of the reference arm) with its bootstrap CI, two-sided Wilcoxon signed-rank p
  (`scipy.stats.wilcoxon`, zero differences dropped; not reported when n < 2 or all differences are zero), Benjamini–Hochberg q within comparison × group × coordinate mode,
  and the number of libraries with a gain, a loss and a tie.
* Library groups: `primary24`, `exome23`, `shotgun_Enoque65` (n = 1), `sensitivity_Brazil2` (n = 1), `sensitivity_Brazil12` (n = 1). For n = 1 only the difference is given.
* Genes (`cov_gene_gain_loss.tsv.gz`): for each comparison and gene, pooled-24 values in both arms and their difference; over the 24 primary libraries the number with a gain / loss,
  the median difference and Wilcoxon p (BH within comparison) for the % of CDS covered ≥ 1× and for mean CDS depth. `cov_gene_gain_loss_per_library.tsv.gz`: all 26 libraries, rows with a non-zero difference.
* Ranked table (`cov_top_gains_losses.tsv`): top 20 gains and losses for genes (CDS), CMRG genes and strata, for (i) CHM13-lifted vs direct GRC, (ii) CN1-lifted vs direct GRC,
  (iii) CN1 vs CHM13 (lifted on hs37d5 and on GRCh38; direct by gene name restricted to genes with CDS length within 1%).

### 5. Software

samtools 1.21 (htslib 1.21); GNU coreutils dd 9.4; Python 3.11.9, numpy 1.26.4, pandas 2.3.3, pysam 0.22.1 (environment `leviosam`: resources, depth, aggregation);
Python 3.11.18, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1 (environment `python`: statistics, report). bedtools and mosdepth were not used for any reported number.

### 6. Order of commands

```
python code/cov_resources.py <build>              # hs37d5, grch38, chm13, cn1: combination arrays, merged gene CDS, manifest check
python code/cov_run_all.py 48 16 0                # stage a for 208 BAMs: 16 streams (cov_one.py)
python code/cov_stageb.py <build> <workers>       # stage b servers: hs37d5 3, grch38 3, chm13 1, cn1 1 workers
COV_DMAX=8192 python code/cov_pool.py <arm> <primary24|exome23>   # 16 pooled runs
python code/cov_aggregate.py                      # tidy tables in out/
python code/cov_stats.py                          # paired statistics, gene tables, ranked table
python code/cov_validate_regions.py               # samtools depth cross-check
python code/cov_report.py                         # cov_RESULTS.md
```

### 7. Machine use (shared 192-core / 960 GiB host, uncapped ZFS ARC)

* Thread budget 56: 16 dedup streams (3 thread tokens each; the streams were I/O-bound) + 8 single-thread coverage workers; pooled runs 8 single-thread processes; statistics 1 thread.
* MemFree and ARC size were printed before every launch and logged at every task completion (`logs/run_all.log`, `logs/stageb_*.log`, `logs/pool.log`):
  424 entries in the driver and coverage-server logs, MemFree 59–869 GiB (median 201 GiB), ARC 32–841 GiB (median 668 GiB).
* Memory rule. The brief's rule was "wait if MemFree < 120 GiB". At 19:20 MemFree was 150.6 GiB (157,872,564 kB; the question put to the user said 158 GiB, a misreading of the kB value) and falling because the ARC (764 GiB, reclaimable cache) was growing while process memory was small.
  The user was asked and chose: launch while MemAvailable + (ARC size − ARC c_min) ≥ 120 GiB, with at most 16 dedup streams and 8 coverage workers (< 60 GiB of process memory), staggered launches,
  MemFree and ARC still logged. From 19:22 the drivers used that gate. Under it, tasks were launched with MemFree below 120 GiB (minimum logged 59 GiB).
* I/O. With the ARC near 800 GiB, buffered I/O through the ARC slowed to about 1 MB/s (512 MiB read in 518 s) while O_DIRECT reads ran at 59 MB/s. From 20:00 all bulk reads and writes of this track
  (source BAMs, deduplicated BAMs, combination arrays, result files) use O_DIRECT and do not enter the ARC.
* Interruptions. The first driver (5 thread tokens per stream) was stopped and restarted with 3 tokens per stream; the second was stopped to apply the memory gate; the third to switch to direct I/O.
  The session itself was restarted twice by the harness during an I/O stall; completed per-BAM outputs survived and were re-validated, nothing was recomputed.
  After the second restart an orphaned copy of the pooled step was still running; the 8 `primary24` pooled runs were therefore executed twice (same deterministic result), the `exome23` runs once.

### 8. Deviations from the brief and from the pack

1. **Region pack defect, repaired.** In `pack/cn1/cds_named.bed` 86,672 of 196,139 rows carry the mRNA id (`mrna-N`, 7,646 distinct) instead of the gene symbol. The symbols were re-read from the
   `gene=` attribute of the CDS records of `refs/cn1/CN1v1.0.1_combine.GRCh38.gff.gz`; the intervals are unchanged (same 196,139 intervals; 20,204 gene names).
   Repaired file: `cn1_cds_named.repaired.bed`. With the pack file only 133 of 264 CN1 CMRG genes had a CDS; with the repaired file 263.
2. **Memory rule replaced** by the effective-memory gate described in section 7 (user decision).
3. **One duplicate-removal method for all libraries** (samtools markdup), which differs from `16_adna_qc.sh` for Brazil2/Brazil12 (DeDup there).
4. Extra regions not requested: union of CMRG gene spans; ClinVar 2-star P/LP gene spans and sites on hs37d5 (counts of covered positions only; no genotypes or alleles were read).

### 9. Not done

* (Done in the follow-up, section 12: analysis without duplicate removal and with fragment-level duplicate removal.)
* No base-quality filter and no end-clipping in the depth (all aligned bases of confident reads count).
* Per-gene statistics for lifted arms use the target-build annotation only; no native-coordinate re-annotation of CN1 with GENCODE (the CN1 annotation is a RefSeq Liftoff, so
  CN1-vs-other comparisons "by gene name" are confounded by annotation; see results).
* Gene-level per-library tests were run on the 24 primary libraries only; Brazil2/Brazil12 appear in the per-library gene table but in no gene-level test.
* (Done in the follow-up, section 13: cause of the chrX PAR and chrY losses.) The cause of the MHC loss and the correctness of the placement of the extra CN1-lifted reads in
  segmental duplications / low-mappability sequence were not investigated. The alternative `cn1-grch38.official` chain present in `chains_full/` was not evaluated (the lifted BAMs were made with the self-built chains).
* No figures were produced in this track.
* Deduplicated BAMs (87 GiB) and per-read block files (6 GiB) are workspace scratch and were not saved as artifacts.

### 10. Governance

Only technical coverage metrics are reported (per library, per region, per gene). No genotype or allele at any site was read or written by this track; the ClinVar panel rows are counts of covered positions.

### 11. Column dictionary (all tables are tab-separated, one observation per row)

Common keys: `library` (26 libraries, plus `POOLED_primary24`, `POOLED_exome23`); `library_group` (`exome_Lindo`, `shotgun_Enoque65`, `sensitivity_Brazil`, `pooled`);
`analysis_set` (`primary`, `sensitivity`, `pooled_*`); `arm` (hs37d5, grch38, chm13, cn1, chm13_to_hs37d5, cn1_to_hs37d5, chm13_to_grch38, cn1_to_grch38); `arm_kind` (direct | lifted);
`coord_build` (coordinate system of the BAM and of the BEDs used); `source_ref` (reference the reads were mapped to).

Coverage columns (same meaning everywhere): `reads_dedup` / `reads_overlapping` (reads, count); `aligned_bases_bp` (sum of depth over non-N bases, bp); `bp_ge1x`, `bp_ge3x`, `bp_ge10x` (non-N bases at depth ≥ 1/3/10, bp);
`pct_ge1x`, `pct_ge3x`, `pct_ge10x` (% of the non-N bases of the region); `mean_depth_x` (×); `depth_cv`, `depth_gini`, `evenness_E` (unitless).

* `cov_genome.tsv`: + `scope`; `reads_mapq25_before_dedup` (reads; all-contigs rows only); `duplicate_fraction`; `ref_bp`, `ref_nonN_bp` (bp); `aligned_bases_incl_N_positions_bp`; `max_depth` (×); `depth_hist_clipped` (always False).
* `cov_contigs.tsv`: + `contig`, `contig_class`, `contig_bp`, `contig_nonN_bp`, `aligned_bases` (bp, including N positions), `max_depth`.
* `cov_strata.tsv`: + `region_set` (`strata` | `strata_cds` | `extra`), `region` (BED name), `bed_bp`, `nonN_bp`.
* `cov_cmrg_genes.tsv`: + `gene`, `feature` (`gene_span` | `cds`), `feature_bp`.
* `cov_genes_by_build.tsv.gz`: `library`, `arm`, `coord_build`, `gene`, `cds_bp` (merged CDS length of the gene in that build's annotation), coverage columns.
* `cov_paired_stats.tsv`: `test_arm`, `ref_arm`, `coordinate_mode`, `region_set`, `region`, `metric` (`reads` = dedup reads in / overlapping the region), `library_group`, `n_libraries`, `median_test`, `median_ref`,
  `median_diff`, `diff_ci95_low`, `diff_ci95_high`, `mean_diff` (units of the metric), `median_rel_diff_pct`, `rel_ci95_low`, `rel_ci95_high` (% of the reference arm), `wilcoxon_p`, `wilcoxon_p_bh`,
  `n_gain`, `n_loss`, `n_tie` (libraries), `n_genes_matched`, `matched_cds_bp_test`, `matched_cds_bp_ref` (gene-matched rows only).
* `cov_gene_gain_loss.tsv.gz`: `test_arm`, `ref_arm`, `coordinate_mode`, `gene`, `cds_bp_test`, `cds_bp_ref`, `cds_len_within1pct`, `pooled24_<metric>_{test,ref}`, `pooled24_diff_<metric>`
  (bp, percentage points or ×), `n_lib_gain_*`, `n_lib_loss_*` (of 24 primary libraries), `median_lib_diff_pct_ge1x` (percentage points), `median_lib_diff_mean_depth_x` (×), `wilcoxon_p_*`, `bh_q_*`.
* `cov_gene_gain_loss_per_library.tsv.gz`: `library`, comparison keys, `gene`, CDS lengths, `bp_ge1x_{test,ref}`, `aligned_bases_bp_{test,ref}`, `diff_pct_ge1x` (percentage points), `diff_mean_depth_x` (×); rows with a non-zero difference only.
* `cov_top_gains_losses.tsv`: `comparison_family`, `test_arm`, `ref_arm`, `feature_type` (`gene_cds`, `cmrg_gene_cds`, `stratum`, `cds_x_stratum`), `metric` (states what `ranking_value` is and its unit),
  `direction` (gain | loss), `rank` (1–20), `feature`, `ranking_value`, then the supporting columns of the gene table (gene rows) or of the paired-statistics table (stratum rows).
* `cov_validation.tsv`: `samtools depth -b` cross-check (section 3).

---

## Follow-up (2 December 2026): sections 12–14

Inputs, filter (mapped, primary, MAPQ ≥ 25), library sets, region definitions, statistics and governance are those of sections 1–4 and 10. Nothing was subsampled; all 26 libraries × 8 BAMs were read in full.

### 12. Duplicate-rule sensitivity — `code/sens_lib.py`, `code/sens_server.py`, `code/sens_stats.py`

#### 12.1 Rules

All three rules start from the same reads: `samtools view -F 0x904 -q 25` (mapped, primary, not supplementary, MAPQ ≥ 25).

| rule | definition |
|---|---|
| `markdup` | the main analysis: `samtools markdup -r` (single-end reads: same contig, unclipped 5′ coordinate and strand; the read with the highest base-quality sum is kept). Values are those of `cov_strata.tsv`. |
| `nodedup` | every filtered read counts. |
| `fragdedup` | fragment-level rule. A read is *end-known* when its sequence length differs from the sequencing read length of the library (the adapter was reached, so the read ends where the molecule ends) or when it is a collapsed pair (Brazil2/Brazil12). End-known reads are duplicates only if contig, unclipped start, unclipped end and strand are all identical. A *full-length* read (length equal to the sequencing read length; the far end of the molecule was not observed) is a duplicate if contig, unclipped 5′ coordinate and strand are identical. The two classes are never merged. The first record in coordinate order is kept. |

Unclipped coordinates: reference start minus leading soft/hard clip, reference end plus trailing clip (the lifted BAMs contain soft clips introduced by levioSAM2).

Read-length threshold per library (`cov_dedup_readlen.tsv`): the sequencing read length was taken from the read-length distribution of each BAM (the longest length, checked against the pile-up at that length).
22 Lindo exomes: 100 bp. Lindo507: 94 bp (its reads were hard-trimmed; no read is longer than 94 bp and 29.9% of the reads have exactly 94 bp). Enoque65: 101 and 151 bp (two run lengths).
Brazil2/Brazil12: no full-length class — every read is a collapsed pair (`M_`/`MT_` read names), so start + end + strand applies to all reads.

Limit of the rule: a full-length read that lost 1–3 bases to 3′ quality trimming is treated as end-known. Such reads are then compared by start + end, which makes the rule slightly more permissive (fewer duplicates removed) for them.
`fragdedup` therefore lies between `markdup` (strictest) and `nodedup`, as intended.

#### 12.2 Computation

One streaming pass per BAM, source read with O_DIRECT and never through the page cache:

```
dd if=<BAM> bs=16M iflag=direct status=none | tee <fifo> | samtools view -F 0x904 -q 25 - | cut -f2,3,4,6      # flag, contig, position, CIGAR -> Python
samtools view -F 0x900 -N <names of the PAR/chrY reads> <fifo>                                                  # second consumer: records of the traced reads (section 13)
```

The Python consumer builds, per contig, the depth arrays of `nodedup` and `fragdedup` from the CIGAR reference blocks (same block rule as `code/cov_lib.py`: M/=/X consume depth; D and N do not) and evaluates the
same region set as the main analysis (same region-combination arrays, loaded once per build by `sens_server.py`): bp ≥1×, ≥3×, ≥10×, aligned bases, reads. Evenness and depth histograms were not recomputed.
Output: `cov_dedup_sensitivity_values.tsv` (per library × arm × rule × region; the `markdup` rows are copied from `cov_strata.tsv`).

Checks (all in `cov_dedup_readlen.tsv`):

* distinct (contig, unclipped 5′, strand) keys = reads kept by `samtools markdup -r` in 208 of 208 BAMs;
* filtered reads = `markdup` READ count of the main analysis in 208 of 208 BAMs;
* Lindo507 was first run with the 100-bp default; the data showed a maximum read length of 94 bp, the threshold was corrected and its 8 BAMs were run again (first results kept in `scratch/sens_old/`, not used).

#### 12.3 Statistics and verdicts

Headline set: 2 metrics (bp ≥1×; aligned bases) × 10 comparisons (four lifted-vs-direct; GRCh38, CHM13 and CN1 direct vs hs37d5 direct; CN1 vs CHM13 lifted to hs37d5, lifted to GRCh38 and direct) × 11 regions
(chr1–22, X, Y; CDS; notdifficult; lowmappability; segdups; cds_x_lowmappability; cds_x_segdups; MHC; chrX_PAR; chrY; union of CMRG gene spans). The two comparisons with CN1 direct have 5 regions only
(no GIAB strata and no PAR annotation exist in CN1 coordinates), which gives 8 × 11 + 2 × 5 = 98 comparison × region pairs per metric, 196 headlines.
Paired statistics as in section 4 (`code/cov_statfun.py`: median paired difference, bootstrap 95% CI with 10,000 resamples and seed 20261201, relative difference, two-sided Wilcoxon signed-rank p, libraries with gain/loss),
computed separately for `primary24`, `exome23`, and as single-library differences for Enoque65, Brazil2 and Brazil12. Cross-build comparisons use absolute bp (region sizes differ between builds), as in the main analysis.
No correction for multiple testing was applied to these p-values; they are used only to say whether a headline keeps its significance class.

Verdict per headline (`cov_dedup_sensitivity_summary.tsv`, column `verdict`), from the three rules:

1. *sign*: the median relative difference has the same sign under all rules (differences below 0.0005% in absolute value count as zero);
2. *significance*: Wilcoxon p < 0.05 under all rules or under none;
3. *size*: largest/smallest absolute median relative difference ≤ 2, or the largest shift against `markdup` ≤ 0.05 percentage points.

"robust" = 1, 2 and 3; "sign and significance robust; size depends" = 1 and 2; "sign robust; significance depends" = 1 only; "NOT robust" = sign changes. For single libraries only 1 and 3 apply.

### 13. Cause of the chrX PAR and chrY losses — `code/par_*.py`, `code/par_fix_*.sh`

#### 13.1 Regions

* chrX PAR1/PAR2: region pack (`chrX_PAR`), split at the centromere into PAR1 and PAR2. Target coordinates: hs37d5 X PAR1 ends at 2,699,520; GRCh38 chrX PAR1 at 2,781,479.
* chrY categories on the GRC builds: GIAB genome stratifications v3.6, `XY` folder (`GRCh37`/`GRCh38` `chrY_PAR`, `chrY_XTR`, `chrY_ampliconic`), downloaded from the NCBI GIAB FTP (`code/par_fix_prepare.sh`); "other" = chrY outside these three.
* T2T source categories: CHM13 chrX PAR1 0–2,394,410 and chrY PAR/XTR from the GIAB CHM13 XY BEDs (GIAB provides no ampliconic BED for CHM13); CHM13 chrY PAR1 mask 0–2,458,320;
  CN1 chrY PAR1 mask 0–2,404,321 (`refs/cn1/CN1_v1.0.1_chrY_PAR.derived.bed`). CN1 chrX has no published PAR annotation: PAR1 0–2,641,278 and PAR2 157,024,725–157,363,745 are the CN1 intervals that the two CN1 chains map onto the target chrX PAR (approximate).

#### 13.2 Read tracing

1. Names (`par_names.py`): every read with MAPQ ≥ 25 (primary) in chrX PAR or on chrY in any of the six GRC-coordinate BAMs (2 direct + 4 lifted) of a library, by index-based region queries. 3,116,488 names over the 26 libraries.
2. Records (`sens_lib.py`, second consumer of the pass of section 12.2): for each name, the primary record in each of the 8 BAMs (contig, position, MAPQ, CIGAR, flag, `LO` tag).
3. Classification (`par_fate.py`), for each lifted arm against the direct arm of the same build, per read and region (region = category of the read's leftmost aligned position):
   *kept* (confident in the region in both), *lost* (confident in the direct arm only), *gained* (confident in the lifted arm only).
   For lost reads: T2T source record (contig category, MAPQ ≥ 25 or < 25, start inside the chain's commit-source BED or not), levioSAM2 outcome from the `LO` tag of the final record
   (`LO:Z:L` lifted and committed; `LO:Z:UM` unliftable, written unmapped by levioSAM2 into the committed BAM; no tag and record identical to the direct BAM = deferred), and the final record (unmapped / other region / same region with MAPQ < 25).
4. Counts are reads before duplicate removal, with the number of distinct (contig, 5′, strand) positions alongside (`n_distinct_5prime`). Output: `cov_par_chrY_read_fate.tsv` (per library; Brazil2/Brazil12 have `analysis_set = sensitivity`).

The outcome "deferred" versus "committed" is read from the tags of the final BAM, not from levioSAM2's intermediate files (those were not kept by the pipeline). The re-lift of section 13.5 confirms the rule on the PAR1 reads: unliftable reads appear in the committed output as unmapped records.

#### 13.3 Mechanism tests (`par_chain.py`, `par_mech.py`; `cov_par_chrY_chain_content.tsv`, `cov_par_chrY_mechanisms.tsv`)

1. **Chain content.** Each `.chain` was parsed block by block; aligned blocks were intersected with the source and target categories of 13.1 (bp of each source category that have a chain block, and where the blocks go; target bp reached from each source category).
   Reverse-strand chains were converted to forward target coordinates. Target side (`par_chain_target_check.py`; `cov_par_chain_target_side.tsv`): bp of the target chrX PAR1 reached by blocks from the T2T chrX, from the T2T chrY PAR1, from both, or from neither.
2. **T2T PAR masking.** Non-N content of the PAR intervals of the four references; 10-kb window profiles (reads, reads with MAPQ 0, reads with MAPQ ≥ 25; `par_names.py`) of the CHM13 and CN1 direct BAMs over chrX 0–3.2 Mb and chrY 0–6.8 Mb;
   comparison of the 300 kb beyond the chrY PAR1 mask between CN1 and CHM13; MAPQ-0 fraction of the chrX PAR1 on CN1 against CHM13.
3. **BED coverage.** bp of each category inside the commit-source (source-unliftable) BED and the defer-target BED of each chain; share of lost reads whose T2T record starts in the commit-source BED.
4. **MAPQ after lift.** Reads confident in the direct arm whose lifted record is in the same region with MAPQ < 25, and the reverse.

MHC was not examined (excluded by the brief).

#### 13.4 Sex metric (`par_sex.py`; `cov_sex_metrics_by_arm.tsv`)

Per library × arm, from the per-contig counts of deduplicated MAPQ ≥ 25 reads (`cov_contigs.tsv`): Y/(X+Y), Y/autosomes, and the project metric of `12_call_variants.py`:
R_y = (chrY reads / chrY length) / (autosomal reads / autosomal length); M if R_y ≥ 0.03, F if R_y ≤ 0.003, otherwise ambiguous. A variant with non-N lengths is given as a second column. The CN1-direct calls reproduce `results/adna_qc/sex_calls.tsv` for 26 of 26 libraries.

#### 13.5 Fixes tested without re-mapping (`par_fix_prepare.sh`, `par_fix_chain.py`, `par_fix_lift.sh`, `par_fix_test.py`)

* **fix 1 (wrapper rule).** Every read with `LO:Z:UM` takes its record from the direct BAM, as a deferred read does. Evaluated from the traced records: all 26 libraries, four lifts, regions chrX PAR and chrY only.
* **fix 2 (PAR-patched chain).**
  1. The chrX PAR1 of each reference was extracted (`samtools faidx`) and the T2T PAR1 aligned to the target PAR1: `minimap2 -cx asm5 --eqx --secondary=no` (minimap2 2.28-r1209).
  2. Forward-strand alignments with MAPQ ≥ 20 were converted to chain blocks; only source bases that are in no block of the original chain were added, so each source base keeps a single target (`par_fix_chain.py`). The added intervals were removed from the commit-source BED (`bedtools subtract`).
  3. `leviosam2 index -c <patched chain> -p <prefix> -F <target .fai>` (leviosam2 0.5.0).
  4. Per library, the reads aligned to the T2T chrX PAR1 (`samtools view -b -F 0x900 <T2T BAM> chrX:1-<PAR1 end>`) were lifted twice, with the original and with the patched index, using the options of the project wrapper `04_leviosam2_adna.sh`:
     `leviosam2 lift -C <clft> -a <subset.bam> -p <out> -O bam -m -f <target fasta> -G 0 -S mapq:25 -S hdist:5 -r <commit-source BED> -D <defer-target BED>`.
     Reads that levioSAM2 defers take the direct record (the wrapper re-maps deferred reads to the target; the direct BAM is that mapping).

  * CHM13→GRCh38: source chrX PAR1 bp in chain blocks 1,402,930 → 2,326,630 of 2,394,410 (+923,700 bp; 18 chains, 839 blocks from 38 alignments).
  * CN1→hs37d5: source chrX PAR1 bp in chain blocks 2,075,268 → 2,344,015 of 2,641,278 (+268,747 bp; 13 chains, 259 blocks from 30 alignments).
  * CHM13→hs37d5: source chrX PAR1 bp in chain blocks 2,203,940 → 2,210,047 of 2,394,410 (+6,107 bp; 15 chains, 35 blocks from 40 alignments) — patch built, not indexed and not tested (no loss to repair).
  * CN1→GRCh38: source chrX PAR1 bp in chain blocks 2,489,402 → 2,495,832 of 2,641,278 (+6,430 bp; 11 chains, 29 blocks from 27 alignments) — patch built, not indexed and not tested (no loss to repair).

  Run for the two pairs with a PAR loss (CHM13→GRCh38, CN1→hs37d5) on all 26 libraries. Control: with the *original* index the re-lift gives the position of the existing lifted BAM for 2,280,139 of 2,280,139 committed reads (`cov_par_fix_relift_check.tsv`).
  Fix 2 was applied only to reads aligned to the T2T chrX PAR1; every other read keeps its record of the delivered lifted BAM. chrY is therefore unchanged by construction under fix 2.

#### 13.6 Coverage of the fix test

`par_fix_test.py` computes bp ≥1× and aligned bases in chrX PAR and on chrY from the traced records of four read sets (direct; lifted as delivered; fix 1; fix 2): primary, MAPQ ≥ 25, one read per contig + unclipped 5′ coordinate + strand,
keeping the longest alignment (the closest record-level equivalent of `samtools markdup`, which keeps the highest base-quality sum). Statistics as in section 4.

Agreement with the main pipeline (same libraries and arms, chrX PAR): bp ≥1× differs from `cov_strata.tsv` by 0.000–0.097% (median 0.005%) in the 52 direct BAMs and by 0.000–0.094% (median 0.004%) in the 104 lifted BAMs;
aligned bases by 0.000–0.232% (median 0.053%) and 0.000–0.232% (median 0.053%).
The deduplicated chrY read counts equal `cov_contigs.tsv` in 52 of 52 direct and 104 of 104 lifted BAMs.

**Correction made during the work.** The first evaluation kept the *first* record in file order among duplicates. Against the main tables it was 0.2% (median; up to 1.5%) low in bp ≥1× and 2.1% (median; up to 6.2%) low in aligned bases, and it gave
other fix-2 values (CHM13→GRCh38 chrX PAR: +0.22% bp ≥1×, +0.89% aligned bases; CN1→hs37d5: +0.89%, +1.20%); a likely reason, not tested, is that the order of duplicate records differs between the read sets. The rule was changed to "longest alignment kept", which does not depend on record order, and the evaluation was run again; the reported values are from the second run.
The change was made because of the disagreement with the main tables; it moved the fix-2 residuals by a few tenths of a percent (one changed sign: CHM13→GRCh38 aligned bases) and did not change the removal of the losses.

Sex calls under each read set use the chrY count of that read set and the autosomal count of the lifted arm.

### 14. Follow-up: machine use, deviations, not done

#### 14.1 Machine use

* Thread budget 48. The pass of section 12.2 ran 12 streams (hs37d5 4, GRCh38 4, CHM13 2, CN1 2 workers), each a pipeline of `dd`, `tee`, two `samtools view`, `cut` and one Python process; the streams were I/O-bound. It took 72 minutes.
  While it ran, single-thread analysis steps (chain parsing, name collection) and the minimap2 PAR alignments (2 threads, 2.4–2.8 Mb each) were run alongside, so the nominal number of processes was above 48 for short periods; the load was not measured.
  The re-lifts ran 12 at a time with `-t 2` after the pass had finished.
* MemFree and ARC were printed before every launch and logged at every task completion:
  * `08:37:09 launch sens pass; MemFree 331.3 GiB; ARC 600.0 GiB`
  * `09:50:04 rerun Lindo507; MemFree 909.9 GiB; ARC 28.1 GiB`
  * `09:39:57 relift launch; MemFree 865.0 GiB; ARC 27.5 GiB`
  * fix evaluation, second run: 10:21:54, MemFree 937.6 GiB, ARC 12.9 GiB (printed by the launching cell).
  * 450 task entries in `logs/sens_<build>.log`: MemFree 230–903 GiB (median 292 GiB), ARC 27–600 GiB (median 600 GiB). MemFree never fell below 120 GiB during the follow-up.
* During the pass the ARC fell from 600 GiB to about 28 GiB (the kernel released the cache; not caused by a command of this track). All bulk reads of source BAMs used O_DIRECT; index-based region queries (names; PAR1 subsets) and the small outputs used buffered I/O.
* The session was reset by the harness more than once during the follow-up (once while the fix evaluation was running; again while the documents were being written). Workspace files survived; the fix evaluation was run again as a background job. No result depends on kernel state.

#### 14.2 Deviations

1. Lindo507: read-length threshold 94 bp instead of 100 bp, from the data (section 12.1).
2. "Four direct builds versus hs37d5" was implemented as GRCh38, CHM13 and CN1 direct versus hs37d5 direct (hs37d5 is the reference of the comparison).
3. Read tracing counts reads before duplicate removal and assigns a read to the category of its leftmost aligned position; the coverage tables count deduplicated bases inside the region.
4. Fix 2 was tested on all 26 libraries (the brief asked for at least 3), but only for the reads aligned to the T2T chrX PAR1 and only for the two pairs with a PAR loss.
5. The fix-test coverage rule was changed once (section 13.6).

#### 14.3 Not done

* No full re-lift of the libraries with the patched chains: the effect of fix 2 outside chrX PAR1 (none is expected, the chain is unchanged elsewhere) and of fix 1 outside chrX PAR and chrY (every unliftable read genome-wide would take its direct record) was not measured.
* The patch uses forward-strand minimap2 alignments only; inverted segments of the PAR1, if any, stay unliftable (18,192 and 26,006 reads remain unliftable in the two pairs).
* No patch was tested for chrY: the chrY loss is not a chain gap (sections G2, G5 of the results).
* The duplicated segment of the CN1 chrX PAR1 (1.4–1.8 Mb) was not characterised (true duplication of that haplotype or assembly artefact).
* The alternative `cn1-grch38.official` chain was not evaluated.
* Gene-level tables (C, E) were not recomputed under the alternative duplicate rules; evenness was not recomputed; no base-quality filter; no figures.
* `fragdedup` does not model quality-trimmed full-length reads (section 12.1); no third-party tool (DeDup) was run — the rule was implemented in `sens_lib.py` and its 5′-only part validated against `samtools markdup`.
* Brazil2/Brazil12 are the 10% subsample of the upstream track and are reported separately as provisional.

#### 14.4 Column dictionary of the follow-up tables

| file | rows | columns |
|---|---|---|
| `cov_dedup_sensitivity_values.tsv` | library × arm × rule × region | `dedup_rule` (markdup, nodedup, fragdedup), `region_nonN_bp`, `reads`, `bp_ge1x`, `bp_ge3x`, `bp_ge10x`, `aligned_bases_bp`, `pct_ge1x`, `mean_depth_x` |
| `cov_dedup_sensitivity.tsv` | comparison × region × metric × library group × rule | paired statistics as in `cov_paired_stats.tsv` |
| `cov_dedup_sensitivity_summary.tsv` | comparison × region × metric × library group | the three rules side by side (`*_markdup`, `*_nodedup`, `*_fragdedup`), `sign_same_all_rules`, `significance_same_all_rules`, `size_ratio_max_over_min`, `max_abs_shift_vs_markdup_pct_points`, `verdict` |
| `cov_dedup_readlen.tsv` | library × arm | reads per rule, full-length read length(s) and share, the two checks against `samtools markdup`, maximum depth per rule |
| `cov_par_chrY_read_fate.tsv` | library × lifted arm × status × region × fate | `status` (kept, lost, gained), `source_status` (T2T record), `source_in_commit_source_bed`, `leviosam2_outcome`, `final_status`, `direct_status`, `n_reads`, `n_distinct_5prime` |
| `cov_par_chrY_chain_content.tsv` | chain × record × category | `side` (source/target), `source_category`, `target_category`, `bp`, `nonN_bp` |
| `cov_par_chain_target_side.tsv` | chain | bp of the target chrX PAR1 reached from the T2T chrX, from the T2T chrY PAR1, from both, only from the chrY PAR1, from neither | |
| `cov_par_chrY_mechanisms.tsv` | `record = read_fate`: library set × lifted arm × region × mechanism (`n_reads`, `pct_of_direct_confident`, `pct_of_lost_or_gained`); `record = mechanism_test`: `mechanism_id` (1–4), `test`, `value`, `unit`, `denominator`, `pct`, `note` | |
| `cov_sex_metrics_by_arm.tsv` | library × arm | read counts (autosomes, chrX, chrY), `y_over_x_plus_y`, `y_over_autosome_reads`, `R_y_density_ratio`, `sex_call_project_rule`, comparison with the direct arm of the same build and with the CN1-direct call |
| `cov_par_fix_test.tsv` | library × lifted arm × region × read set | `read_set` (direct, lifted_original, fix1_unliftable_reads_take_direct_record, fix2_PAR_patched_chain), `bp_ge1x`, `aligned_bases_bp`, read counts |
| `cov_par_fix_test_summary.tsv` | lifted arm × region × metric × read set × library group | paired statistics against the direct arm |
| `cov_par_fix_relift_check.tsv` | library × pair | control of the re-lift and unliftable counts before/after the patch |
