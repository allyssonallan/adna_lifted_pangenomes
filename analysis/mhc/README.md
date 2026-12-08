# analysis/mhc/ — The MHC and HLA genes by reference and lift route

**Question.** Does a T2T reference gain reads in the MHC, does the lift keep the gain, and what happens to the HLA-DQA1 variants reported as fixed by Lindo et al. 2016?

**Inputs.** The BAMs of the full run (`full/bams/<library>/`, four direct and four lifted arms), the references and
chains under the data root, and the region resource pack (`regions/`).
**Outputs.** Tables `mhc_*.tsv` (11 of them are in `tables/mhc/` because the figures and
the manuscript read them; the complete set is in the data deposit, `docs/ZENODO.md`), and `RESULTS.md` in this directory.
**Environments.** `mhc-py`, `mhc-liftoff`, `leviosam` (`envs/`).
**Code.** `code/` — one line per script in its own `README.md`.
**Random steps and seeds.** `docs/REPRODUCIBILITY.md`.

The text below is the methods record written when the analysis was run (commands, versions, filters, deviations and
what was not done). Paths of the original machine are shown as `$LEVIOSAM2_ADNA_ROOT`.

---

## MHC track — methods

Track question: is there a gain in the chr6 MHC from mapping to T2T-CHM13 / T2T-CN1 first and lifting to GRC (levioSAM2, aDNA wrapper)
versus mapping to GRC directly, and from CN1 versus CHM13. All work used the existing BAMs of the full run (read-only); nothing was
re-mapped or re-lifted. Code: `mhc_code.tar.gz` (scripts named below). Results: `mhc_RESULTS.md`.

### 1. Inputs

* 26 libraries × 8 BAMs (208 BAMs, 856 GiB) in `R/full/bams/<LIB>/` (R = `$LEVIOSAM2_ADNA_ROOT`):
  direct `hs37d5`, `grch38`, `chm13`, `cn1`; lifted `chm13_to_hs37d5`, `cn1_to_hs37d5`, `chm13_to_grch38`, `cn1_to_grch38` (`*-final.bam`).
  Every BAM of a library holds the same reads once (flagstat totals identical across the 8 arms).
* Primary set = 24 libraries (23 Lindo exomes + Enoque65). Brazil2 / Brazil12 = sensitivity arm (10% subsample of GRCh37-ordered exports):
  processed identically, flagged `sensitivity_10pct_subsample`, excluded from every statistic and pooled count.
* **No subsampling, no depth cap, no skipped library or arm** in this track: 208/208 library × arm extractions completed.
* MHC interval per build from the region pack (`<build>/strata/MHC.bed`): hs37d5 6:28477797-33448354, GRCh38 chr6:28510020-33480577,
  CHM13 chr6:28381448-33301940, CN1 chr6:28553374-33539683 (pack projection, approximate).
* References: the four FASTAs of `R/refs/`; levioSAM2 BEDs of `R/chains_full/` (`*.defer_target.bed`, `*.commit_source.bed`).

### 2. Software

| environment | tools |
|---|---|
| `mhc-py` (new) | samtools 1.21 (htslib 1.24), bedtools 2.31.1, Python 3.11.18, pysam 0.24.1, numpy 2.4.6, pandas 3.1.2, scipy 1.17.1, pyarrow 26.0.1, tabulate 0.10.0 |
| `mhc-liftoff` (new) | Liftoff 1.6.3, minimap2 2.31-r1302, samtools 1.25 (faidx only), Python 3.10.22 |
| `leviosam` (existing, unchanged) | samtools 1.21 used for the first file listings and reference chr6 extraction only |

Nothing was installed into `leviosam`, `adnaqc` or `python`.

### 3. Annotation (scripts `mhc_00a` – `mhc_00e`, `mhc_07`)

1. **hs37d5, GRCh38**: pack `genes.bed` + `cds_named.bed` (GENCODE v35). CDS segments of all transcripts are merged per gene.
2. **CHM13**: pack (GENCODE v35 CAT/Liftoff). Four genes whose pack CDS is missing or < 80% of the GRCh38 CDS (HLA-DRB1 100 of 798 bp;
   PRRC2A, VPS52, ZKSCAN8 0 bp) take the Liftoff model of step 3. Validation of step 3 on CHM13: 221 of 222 genes with CDS in both
   sources have a CDS Jaccard ≥ 0.9 between the pack model and my Liftoff model.
3. **CN1 (deviation from the task's "gene models: pack")**: the pack `cds_named.bed` for CN1 names a CDS for only 9 of the requested genes,
   so all CN1 models are a Liftoff projection of the GRCh38 pack models:
   `mhc_00a_make_gff.py pack annot/grch38.mhc_pm1Mb.gff3` (gene → mRNA → exon, exons = merged CDS; 501 genes in MHC ± 1 Mb, 226 with CDS), then
   `liftoff -g grch38.mhc_pm1Mb.gff3 -o lo_cn1/cn1.liftoff.gff3 -u lo_cn1/unmapped.txt -dir lo_cn1/inter -p 8 -copies -sc 0.95 cn1.chr6.fa grch38.chr6.fa`
   (same command for CHM13). 504 features lifted, 0 unmapped, on both targets; low-coverage lifts on CN1: MUC22 (0.65), AL671883.1 (0.51),
   HLA-DRB6 (0.44).
4. **HLA-DRB / C4 paralogue content** (`mhc_00b_paralog_mrna.sh`): RefSeq mRNAs NM_002124.4 (DRB1), NM_022555.4 (DRB3), NM_021983.5 (DRB4),
   NM_002125.4 (DRB5), NM_007293.3 (C4A), NM_001002029.4 (C4B) fetched from NCBI E-utilities and aligned with
   `minimap2 -x splice -N 20 -p 0.5 -c` to each MHC ± 1 Mb window. On this evidence the locus labelled `HLA-DRB5` on CHM13 (pack) and by
   Liftoff on CN1 is renamed **HLA-DRB3**, and the 44%-coverage lift of HLA-DRB6 is labelled `HLA-DRB6(partial_liftover)`.
5. **Gene "body"** = span of the main cluster of merged CDS segments (clusters split at gaps > 30 kb; removes read-through outliers such as
   the 35-bp HLA-B CDS piece inside HLA-C); for non-coding genes the gene span.
6. **Sub-regions** tile the interval: class I = start → *MCCD1* start; class III = *MCCD1* start → *NOTCH4* end; class II = *NOTCH4* end → end.
7. `mhc_07_reference_context.py`: per-base overlap of the MHC, its CDS, sub-regions and every gene's CDS with the defer-target and
   commit-source BEDs; reference gene content table.
8. `mhc_00e_hlaA_like_copies.sh`: `minimap2 -x asm20 -N 20 -p 0.3 -c` of the GRCh38 HLA-A gene (chr6:29941260-29945884) to each window.

### 4. Extraction, filters and per-arm metrics (`mhc_01_extract_metrics.py`; parts A and B)

Per library × arm (same commands in all 8 arms):

```
samtools view -b -F 0x900 -o win/<LIB>.<ARM>.win.bam <BAM> <chrom>:<MHCstart-1Mb+1>-<MHCend+1Mb>     # by index, all MAPQ
samtools view -u -F 0x904 -q 25 win.bam | samtools markdup -s -r - win/<LIB>.<ARM>.dedup.bam        # filter, then duplicate removal
```

This is the `prep` filter of `scripts/12_call_variants.py` (primary, mapped, MAPQ ≥ 25, then `samtools markdup -r`; for these single-end /
collapsed reads markdup keys on unclipped 5′ coordinate + strand and keeps the read with the highest base-quality sum). No end clipping.

* **Read counts** (`mhc_region_by_arm.tsv`, `mhc_gene_by_arm.tsv`): `reads_mapped_raw` = primary mapped reads overlapping the unit, any MAPQ;
  `reads_mapq_lt25_raw`, `reads_mapq0_raw`; `reads_conf_raw` = MAPQ ≥ 25 before duplicate removal; `reads_conf_dedup` = markdup survivors.
  Whole interval: reads overlapping the MHC by ≥ 1 bp. Sub-regions: read midpoint (so the three classes partition the reads).
  Genes: each read is assigned to one gene — the gene with the largest overlap among CDS; else among gene bodies of coding genes (smallest
  body wins where bodies overlap); else among non-coding genes; else `intergenic`. `feature = cds` counts reads assigned through CDS overlap,
  `feature = gene_body` those assigned through CDS or body. `MHC_CDS` = reads touching any CDS in the interval.
* **Breadth / depth**: per-base depth from the deduplicated confident reads (aligned M/=/X positions; deletions not counted);
  `bases_ge1x`, `bases_ge3x`, `mean_depth` over the unit's bases.
* **Multi-mapping fraction** = `reads_mapq_lt25_raw / reads_mapped_raw`.
* **Mismatches** are recomputed against the arm's own reference FASTA (not from MD/NM tags). Per aligned position with A/C/G/T in both read
  and reference: *damage-type* = reference C with read T, or reference G with read A (the two classes excluded in `10_full_compare.py`);
  *other* = every other mismatch. Positions with N in read or reference are ignored (`10_full_compare.py` counts read-N as "other"; with
  `--trimns` these are rare). Indel events = number of I and D CIGAR operations. Rates are per aligned base.
  `readset = all_confident_dedup`: every deduplicated confident read, counted position by position inside the unit.
  `readset = shared_reads_confident_in_all_8_arms`: deduplicated confident MHC reads of the direct hs37d5 arm whose read name is MAPQ ≥ 25
  in the MHC in all 8 arms (878,623 reads pooled, 98.1%); whole-read sums; sub-region/CDS label taken from the hs37d5 arm (`mhc_03_tables.py`).
* **Checks run**: for three library × arm pairs (Lindo470 hs37d5, Lindo300 cn1_to_grch38, Enoque65 chm13) `samtools view -c` and
  `samtools depth` on the same regions reproduce `reads_mapped_raw`, `reads_conf_raw`, `reads_conf_dedup`, `bases_ge1x`, `bases_ge3x` and the
  depth sum exactly; for 20,000 Lindo300 hs37d5 reads, mismatches recomputed from the FASTA equal NM minus indel length for every read.

### 5. Paired statistics (`mhc_05_paired_stats.py`; `mhc_paired_stats.tsv`)

For each unit (MHC, MHC_CDS, class I/III/II and their CDS, every gene's CDS) and metric, per-library value in arm minus baseline for:
each lifted arm vs its direct GRC arm; `chm13`, `cn1` vs `hs37d5` and vs `grch38`; `grch38` vs `hs37d5`; `cn1` vs `chm13`;
`cn1_to_X` vs `chm13_to_X`. Reported: median of arm and baseline, median absolute difference, median relative difference (%; libraries with
baseline > 0), percentile bootstrap 95% CI of that median (10,000 resamples of libraries, seed 20261201), two-sided Wilcoxon signed-rank p on
the paired differences (scipy; not computed when all differences are zero or n < 6), libraries improved / worse / tied (direction set by
`higher_is_better`), pooled sums and pooled relative difference, Benjamini–Hochberg q across all tests of a library set.
Library sets: `primary24` (headline) and `lindo23_exomes`. Brazil2/Brazil12 are never included.

### 6. Read-level tracking (`mhc_02_name_scan.py`, `mhc_04_read_moves.py`, `mhc_04b_read_moves_tables.py`; part C)

1. Per library, U = names of reads with a primary MAPQ ≥ 25 alignment overlapping the MHC in ≥ 1 arm (before duplicate removal).
2. For each arm, names of U absent from that arm's window table were searched genome-wide:
   `samtools view -@1 -F 0x900 -N <names> <BAM> | cut -f1-6` (full scan of all 208 BAMs, unmapped block included).
   514,594 names requested, 514,594 found; no name duplicated or missing in any arm (`mhc_read_lookup_qc.tsv`).
3. For each comparison and each direction, every deduplicated confident MHC read of the source arm gets a fate in the other arm:
   `same_locus` (same build, start within 10 bp), `same_gene` (same gene name), `both_intergenic_MHC` (cross-build only),
   `different_MHC_gene` (other gene named), `conf_flank_1Mb`, `conf_chr6_elsewhere`, `conf_other_chromosome`, `conf_decoy_unplaced_MT`,
   `lowMAPQ_in_MHC`, `lowMAPQ_outside_MHC`, `unmapped`. The first three are "retained"; everything else is a gain (source = arm) or a loss
   (source = baseline). Cross-build comparisons match genes by name. Duplicate status is evaluated in the source arm only, so a read that is
   a duplicate in the other arm still counts as retained there.
4. Comparisons: 4 × lifted vs direct; `cn1` vs `chm13`; `chm13`/`cn1` vs `hs37d5`/`grch38`; each lifted arm vs its native source;
   `cn1_to_X` vs `chm13_to_X`.
5. `mhc_read_moves_quality.tsv`: mismatch rates (in the source arm) of retained, gained and lost reads.
6. `mhc_09_cn1_hlaA_insertion.py`: fate on native CN1 of the reads direct GRCh38 places at HLA-A, relative to the CN1 insertion.

### 7. HLA-DQA1 Table 4 SNPs (`mhc_00d_dqa1_site_map.py`, `mhc_06_dqa1_table4.py`; part D)

* Sites: GRCh37 and GRCh38 positions of the nine rsIDs from dbSNP (NCBI esummary); ancestral/derived alleles and the paper's PRH
  frequencies from `R/results/lit_validation/hla_dqa1_table4_replication.tsv`. CHM13 / CN1 positions by aligning GRCh38
  chr6:32,636,412–32,642,415 to each window (`minimap2 -x asm20 -c --secondary=no`; one alignment per target, block identity 0.906 / 0.993)
  and walking the CIGAR.
* Counts from the window BAMs with pysam, base quality ≥ 20, for four read sets: MAPQ ≥ 30 with duplicates kept (the earlier replication
  filter), MAPQ ≥ 25 deduplicated (this track), MAPQ < 25, and no MAPQ filter. Summed in memory over the 23 Lindo exome libraries.
* **Governance**: only pooled counts, pooled fractions and numbers of libraries are written. No per-library allele count at these sites
  exists in any output file, table, log or figure of this track. Enoque65 and the Brazil libraries are not part of the PRH pool and were not
  counted (a single-library count would be a per-individual genotype).

### 8. Machine log (MemFree from /proc/meminfo; ARC size from /proc/spl/kstat/zfs/arcstats)

| step | when (local) | MemFree GiB | ARC GiB | action |
|---|---|---|---|---|
| start | – | 573.2 | 373.5 | listing only |
| sizing test (one BAM) | – | 552.9 | 395.2 | run |
| Liftoff × 2 (8 threads) | – | 403.2 | 513.1 | launched |
| extraction test (Lindo125, 8 workers) | – | 266.4 | 671.4 | launched |
| extraction, all libraries (12 workers) | – | 256.9 | 679.3 | launched |
| …progress checks | – | 210.0; 193.6 | – | running |
| …end of extraction | – | 115.5 | 816.9 | finished |
| before name scan | 19:32–19:53 | 108.0 → 68.4 | 823 → 847 | **waited** (below 120 GiB) |
| | 19:55 | 871.8 | 30.1 | ARC had been released |
| name scan (7 workers × `samtools -@1`) | 19:59 | 887.6 | 60.7 | launched |
| …progress checks | 20:12 / 20:25 / 20:34 / 21:07 | 516.3 / 360.2 / 268.8 / 63.0 | 355.4 / 473.1 / 580.5 / 791.1 | running |
| …end of scan | 21:10 | 81.1 | 772.6 | finished |
| before read tracking | 21:10–21:17 | 62–104 | 772–804 | **waited** |
| read tracking (8 workers) | 21:18 | 327.7 | 580.3 | launched |
| read tracking re-run (added mismatch sums) | 21:23 | 806.9 | 103.7 | launched |
| cross-checks | – | 719.8 | 166.6 | run |

MemFree fell below 120 GiB twice while a job of this track was already running (end of extraction; last part of the name scan). In both
cases the ARC was 770–820 GiB and the track's processes held a few GiB; no job was launched below the threshold. Single-process table steps
(`mhc_03`, `mhc_05`, `mhc_06`, `mhc_07`) were started while the name scan was running, at MemFree ≥ 268 GiB.

Threads: extraction used 12 worker processes; name scan 7 workers × (samtools main + 1 decompression thread); read tracking 8 workers;
Liftoff `-p 8`. Each extraction worker runs a two-process `samtools view | samtools markdup` pipe for a few seconds while its Python
process is idle, and the scan pipes include a `cut`; counting those, the instantaneous process count could exceed the 16-thread budget
briefly (up to 24 processes during extraction pipes, 14 busy threads + 7 `cut` during the scan, plus one table step).

### 9. Deviations

1. CN1 gene models: own Liftoff projection of GRCh38 GENCODE v35 instead of the pack models (all CN1 genes); 4 CHM13 pack models replaced
   (HLA-DRB1, PRRC2A, VPS52, ZKSCAN8). Per-gene CN1 values are provisional with respect to gene boundaries.
2. `HLA-DRB5` relabelled HLA-DRB3 on CHM13 and CN1 (mRNA evidence).
3. Read-N positions excluded from mismatch numerator and denominator (differs from `10_full_compare.py`, which counts them as "other").
4. Per-gene read counts are by single-gene assignment (largest overlap), not by overlap with each gene, so overlapping genes do not
   double-count.
5. Brief thread-budget excursions as described in §8.

### 10. Not done

* No HLA typing (not requested); the DR haplotype of each library is unknown, so the correct placement of HLA-DRB3/4/5 reads cannot be judged.
* No reference with HLA-DRB4 was available; DRB4 reads were not tracked.
* No re-lift with a modified defer-target BED or relaxed `hdist` rule, so whether the native CHM13 gain (HLA-DQA1, -DQB1, -C) could be
  carried to GRC coordinates was not tested.
* The CN1 HLA-A-like inserted copy was not identified against a named HLA sequence; C4A versus C4B isotype of each module was inferred only
  from mRNA edit distance, not from the isotype-defining residues.
* No genotype calling, no allele-frequency estimation and no per-library reporting at the HLA-DQA1 sites; pooled read fractions only.
* No figure was produced in this track.
* Brazil2/Brazil12 were not analysed beyond the per-library technical metrics (no statistics; n = 2).
* The CN1 MHC interval boundaries were not refined beyond the pack's approximate projection.

### 11. Table columns

Common: `library`; `library_set` (`primary` / `sensitivity_10pct_subsample`); `arm` (one of the 8 BAMs); `arm_type` (`direct` / `lifted`);
`build` (coordinate system of the arm). Counts are reads or bases; rates are per aligned base; fractions are 0–1.

* **mhc_region_by_arm.tsv** (library × arm × region; regions `MHC`, `MHC_CDS`, `classI`, `classIII`, `classII`, `<class>_CDS`): `region_bp`,
  `reads_mapped_raw`, `reads_mapq_lt25_raw`, `reads_mapq0_raw`, `frac_reads_mapq_lt25_raw`, `reads_conf_raw`, `reads_conf_dedup`,
  `duplicate_fraction_conf`, `bases_ge1x`, `bases_ge3x`, `frac_bases_ge1x`, `frac_bases_ge3x`, `mean_depth` (×).
* **mhc_gene_by_arm.tsv** (library × arm × gene × feature; `feature` = `cds` or `gene_body`): `biotype`, `model_source`, `feature_bp`, the read
  and breadth columns above, plus `aligned_bases`, `mm_other`, `mm_deam`, `indel_events` inside the feature (deduplicated confident reads).
* **mhc_mismatch_by_arm.tsv** (library × arm × region × readset): `n_reads`, `aligned_bases`, `mm_other`, `mm_deam`, `indel_events`,
  `mm_other_per_aligned_base`, `mm_deam_per_aligned_base`, `indel_events_per_aligned_base`.
* **mhc_paired_stats.tsv** (unit × metric × arm × baseline × library_set): `n_libraries`, `n_with_baseline_gt0`, `median_arm`,
  `median_baseline`, `median_abs_diff`, `median_rel_diff_pct`, `boot95_low_pct`, `boot95_high_pct`, `wilcoxon_p`, `n_improved`, `n_worse`,
  `n_tied`, `higher_is_better`, `sum_arm`, `sum_baseline`, `pooled_rel_diff_pct`, `bh_q`, `requested_gene`.
* **mhc_read_moves.tsv** (comparison × direction × library_set × gene × fate × other gene): `source_arm`, `other_arm`, `gene_in_source_arm`,
  `fate_in_other_arm`, `gene_or_contig_in_other_arm`, `n_reads` (deduplicated confident reads of the source arm, pooled), `n_reads_on_cds`,
  `n_libraries`, and the summed `aligned_bases_in_source_arm`, `mm_other_in_source_arm`, `mm_deam_in_source_arm`, `indel_events_in_source_arm`.
* **mhc_read_moves_gene_summary.tsv** (comparison × library_set × gene): `n_reads_arm`, `n_reads_baseline`, `retained_*`, `gain_total`,
  `gain_from_{unmapped,lowMAPQ,other_MHC_gene,outside_MHC}`, `loss_total`, `loss_to_{…}`, `net_arm_minus_baseline`,
  `n_libraries_net_positive`, `n_libraries_net_negative`. Gene here = CDS + introns (or the span of a non-coding gene); `intergenic` = none.
* **mhc_read_moves_by_library.tsv**: the same columns per comparison × library over the whole MHC.
* **mhc_read_moves_quality.tsv**: per comparison × direction × fate class, pooled `n_reads`, `aligned_bases`, mismatch and indel rates in the
  source arm.
* **mhc_dqa1_table4_by_arm.tsv** (arm × SNP × filter; pooled over 23 Lindo libraries): `coordinate_build`, `chrom`, `pos_1based`,
  `reference_base`, `ancestral_allele`, `derived_allele`, `paper_PRH_derived_freq`, `n_libraries_pooled`, `n_libraries_with_reads`,
  `n_libraries_with_ancestral_reads`, `n_libraries_with_derived_reads`, `reads_ancestral`, `reads_derived`, `reads_other`,
  `pooled_read_derived_fraction`.
* **mhc_lift_bed_overlap.tsv**: `chain`, `lift`, `bed` (`defer_target` / `commit_source`), `bed_coordinate_build`, `unit`, `unit_bp`,
  `bp_in_bed`, `frac_in_bed`.
* **mhc_reference_gene_content.tsv**, **mhc_drb_c4_paralogue_evidence.tsv**, **mhc_hlaA_like_copies.tsv**,
  **mhc_cn1_hlaA_insertion_reads.tsv**, **mhc_read_lookup_qc.tsv**: self-describing headers (0-based starts where the name ends in `0`).

### 12. Follow-up: re-lift of the CHM13 MHC reads without the defer-target BED

Requested by the lead after the main result. Scripts: `mhc_11_nodefer_lift.sh`, `mhc_12_nodefer_metrics.py`, `mhc_13_nodefer_tables.py`,
`mhc_14_nodefer_report.py`. Scope: CHM13 only (not CN1), all 26 libraries, both GRC targets.

#### 12.1 Re-lift

levioSAM2 0.5.0 (environment `leviosam`, unchanged) accepts the configuration; `-D` is an optional argument and was simply omitted. No
other lift-over tool was used. Per library and target:

```
IN = s1/win/<LIB>.chm13.win.bam          # every primary read of the CHM13 MHC window +/- 1 Mb, any MAPQ (set W)
leviosam2 lift -C R/chains_full/chm13v2-<tgt>.clft -a IN -p P -O bam -t 2 -m -f <target.fa> -G 0 \
               -S mapq:25 -S hdist:<H> -r R/chains_full/chm13v2-<tgt>.commit_source.bed          # no -D
```

* `nodefer_hd5`: H = 5 (the rules of `04_leviosam2_adna.sh`, minus the defer-target BED).
* `nodefer_hd15`: H = 15 (edit-distance rule relaxed). Chosen because the largest post-lift NM of a MAPQ >= 25 lifted read in the test
  library (Lindo470 -> GRCh38) was 14; at 15 no confident CHM13 MHC read is deferred for edit distance in any library.
* `ctrl_defer_hd5`: H = 5 **with** `-D R/chains_full/chm13v2-<tgt>.defer_target.bed` — a control that must reproduce the standard lifted arm.

levioSAM2 writes `P-committed.bam` (lifted records that pass the rules, plus reads in the commit-source BED, which are committed as
unmapped) and `P-deferred.bam` (source MAPQ < 25, post-lift NM > H, or unlifted: no chain block, or a lift that would change the CIGAR
under `-G 0`). Every W read gets a status (`<cfg>.status.tsv`): committed_lifted, committed_unliftable, deferred_lowMAPQ, deferred_hdist,
deferred_unlifted.

#### 12.2 Assembly of the target-coordinate arm (window level)

Same logic as `04_leviosam2_adna.sh`: `samtools merge` of
1. the sorted committed records;
2. for every deferred read, its record in the direct-GRC BAM — taken from the direct **window** BAM (`s1/win/<LIB>.<tgt>.win.bam`,
   `samtools view -N`). A deferred read whose direct record is outside the target MHC +/- 1 Mb, or unmapped, is not carried; it cannot enter
   any MHC metric;
3. for reads that are **not** in W (CHM13 placed them outside its MHC window, or not at all), their record in the standard lifted arm
   (`samtools view -N ^W.names s1/win/<LIB>.chm13_to_<tgt>.win.bam`). The experiment therefore changes the treatment of the CHM13 MHC-window
   reads only.

Arms: `chm13_to_<tgt>_nodefer_hd5`, `_nodefer_hd15` (above), and `_nodefer_hd5_strict`, `_nodefer_hd15_strict`, in which
`deferred_unlifted` reads do **not** take their direct-GRC record (they stay unmapped) — the literal reading of "reads the chain cannot lift
stay unlifted". Lifted records keep the CHM13 MAPQ; direct records keep the GRC MAPQ.

**Validation.** (i) `ctrl_defer_hd5` equals the standard lifted arm in confident reads, deduplicated reads and bases >= 1x in 104/104
library x target x region rows (MHC, MHC CDS); the non-damage mismatch count differs by 1 in 5 rows (ties between equally scored duplicates
resolved by input order). (ii) No read name occurs twice in any of the 260 arm BAMs.
**Bug found and fixed.** In the first build the list of W names was shared by the two target jobs of a library, which ran concurrently;
for Lindo365 the GRCh38 job read the list while the hs37d5 job was writing it, so step 3 kept reads that were also in step 1/2 (338,672 to
339,944 duplicated names in each of its five GRCh38 arms). It was caught by validation (i) and (ii); the list is now written per target, Lindo365/GRCh38
was rebuilt and re-measured, and the checks pass for all arms. No other library was affected (W lists complete, no duplicated names).

#### 12.3 Metrics and statistics

`mhc_12` runs the unchanged `one()` of `mhc_01_extract_metrics.py` on the new arms (window extraction, `-F 0x904 -q 25`,
`samtools markdup -s -r`, mismatches against the target FASTA, same gene models). `mhc_13` builds:

* `mhc_nodefer_region_gene.tsv` — library x arm x unit (8 regions; CDS of the requested genes) for direct, standard lift, the four no-defer
  arms on each target, and native CHM13: columns as `mhc_region_by_arm.tsv` plus `arm_label`, `coordinate_build`, `unit_type`, mismatch
  counts and rates.
* `mhc_nodefer_paired_stats.tsv` — same statistics as §5 (seed 20261202) for each no-defer arm vs direct, vs the standard lift and vs
  native CHM13; standard lift and native CHM13 vs direct; hd15 vs hd5; and, within each no-defer arm, the per-library non-damage mismatch
  rate of gained reads vs retained reads (`arm = <arm>:gained_reads`, `baseline = <arm>:retained_reads`).
* `mhc_nodefer_read_moves.tsv` — pooled read-name tracking of each no-defer arm against direct GRC. *Gained* = confident deduplicated MHC
  read of the no-defer arm that direct GRC does not place confidently within 10 bp; its fate on direct is `direct_MAPQlt25`,
  `direct_unmapped`, `direct_confident_other_MHC_locus` (a conflict), `direct_confident_outside_MHC`, or `not_in_direct_window_not_scanned`
  (reads outside the step-2 name scan; none occurred). *Lost* = confident deduplicated direct read not confidently within 10 bp in the
  no-defer arm. `provenance` says whether the record is a lifted record, a direct record of a deferred read, or a standard-lift record.
  Mismatch sums are those of the read as aligned in its source arm; `n_reads_ge3_other_mm` counts reads with >= 3 non-damage mismatches.
* `mhc_nodefer_lift_status.tsv` — per library x target x config, the levioSAM2 status of the reads CHM13 places confidently in its MHC,
  cross-tabulated with what direct GRC does with them (reads; reads deduplicated on CHM13).
* `mhc_nodefer_gene_crosswalk.tsv` — for committed-lifted confident deduplicated reads, gene on CHM13 vs gene on the target (pooled).
* `mhc_nodefer_dqa1_table4.tsv` — as §7, for direct, standard lift, the four no-defer arms on each target and native CHM13; pooled over
  the 23 Lindo libraries; no per-library allele count is written.
* `mhc_nodefer_control_check.tsv` — validation (i).

#### 12.4 Machine log of the follow-up (MemFree / ARC, GiB)

| step | when (local) | MemFree | ARC | action |
|---|---|---|---|---|
| test lift, one library | 21:52 | 359.7 | 502.5 | run |
| build test (Lindo125) | 21:55 | 341.5 | 518.7 | run |
| re-lift, 52 library x target builds (6 at a time, `leviosam2 -t 2`) | 21:56 | 337.6 | 520.6 | launched |
| ...progress | 21:58 / 21:59 | 326.2 / 328.3 | 526.5 / 528.1 | running |
| ...end | 22:08 | 345.8 | 544.1 | finished |
| metrics on 260 arms (12 workers) | 22:09 | 346.3 | 544.4 | launched (a first launch at 22:08 stopped at once on a Python pickling error) |
| ...progress / end | 22:10 / 22:21 | 335.6 / 320.8 | 547.6 / 559.7 | finished |
| tables (10 workers) | 00:20 | 715.3 | 110.8 | launched (an attempt at 22:21, MemFree 325.7, stopped on a dtype error; two single-library debug runs followed without a memory reading) |
| duplicate-name check (10 at a time) | 00:24 | 501.0 | 247.2 | run |
| rebuild Lindo365/GRCh38, metrics (6 workers), tables (10 workers) | 00:27 | 459.0 | 313.9 | run |

No job was launched below 120 GiB MemFree. Threads: re-lift 6 x (levioSAM2 2 threads, then single-thread samtools); metrics 12 workers
(each with a short two-process samtools pipe, as in §8); tables 10 workers.

#### 12.5 Deviations and limits of the follow-up

1. Window-level re-lift (reads of the CHM13 MHC window +/- 1 Mb), not a genome-wide re-run of levioSAM2; reads outside that window keep
   their standard-lift record. Validated by the control arm.
2. Two treatments of unliftable reads are reported (direct record as in the standard workflow; `_strict` = left unmapped).
3. One relaxed edit-distance value (15). `-G 0` was kept; lifting across chain gaps (`-G` > 0) was not tested.
4. CHM13 only; CN1 was not re-lifted. No variant calling on the new arms. Brazil2/Brazil12 processed and flagged, no statistics.
5. Per-gene values use the hs37d5 / GRCh38 pack gene models (GENCODE v35), so they are not subject to the CN1 annotation caveat.
