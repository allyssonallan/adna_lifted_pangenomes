# tables/existing/ — result tables of the core pipeline (full run, QC, new sequence, literature validation)

File names are `<results sub-directory>__<file>` of the full run. Methods and column dictionaries: `docs/FULL_RUN.md`. All files are tab-separated; one observation per row.
Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the
data deposit (`docs/ZENODO.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `adna_qc__adna_qc_summary.tsv` | Per-library authentication and QC (CN1 BAMs): damage, fragment length, mapDamage, duplication, sex, chrX and mtDNA contamination, flags. Technical metrics only. | sample, CtoT_5p_pos1, GtoA_3p_pos1, median_fragment_len, mapdamage_DeltaD, mapdamage_DeltaS, mapdamage_Lambda, dup_removed_dedup, … (20 columns) |
| `full__pooled_damage.tsv` |  | sample, set, reference, reads, CtoT_5p_pos1, GtoA_3p_pos1, CtoT_interior, mean_len |
| `full__pooled_newseq.tsv` | Confident reads in sequence absent from GRCh37/GRCh38/the other T2T assembly, per library. | sample, set, reference, region_set, region_Mb, reads_mapq25, pct_of_confident, reads_per_Mb |
| `full__pooled_paired.tsv` | Per-library paired non-damage mismatch and indel rate per read on reads confidently placed by all four references (300k reads/library), relative to baseline, with 95% CI. | sample, set, reference, baseline, metric, paired_reads, mean_diff, ci95_low, … (10 columns) |
| `full__pooled_yield.tsv` | MAPQ>=25 nuclear read yield per library and arm (4 direct + 4 lifted). | sample, set, arm, primary_reads, nuclear_mapq25, pct_mapq25 |
| `full__summary_cohort.tsv` | Cohort medians of yield, divergence and new-sequence fractions (24 primary libraries). | metric, n_libraries, median, min, max, n_ci_below_0, n_ci_above_0 |
| `full__summary_per_sample.tsv` |  | sample, set, reads, pct_mapq25_chm13, pct_mapq25_chm13_to_grch38, pct_mapq25_chm13_to_hs37d5, pct_mapq25_cn1, pct_mapq25_cn1_to_grch38, … (39 columns) |
| `lit_validation__lindo2016_per_library_comparison.tsv` |  | sample, paper_seq_sex, our_sex, y_ratio, sex_agreement, mt_agreement, paper_mean_depth, paper_ontarget, … (18 columns) |
| `newregions__chm13_class_summary.tsv` |  | seq_class, status, loci, dedup_reads, Mb, mean_samples, c5_CtoT, g3_GtoA, … (9 columns) |
| `newregions__chm13_gained_gene_loci.tsv` |  | chrom, start, end, length_bp, genes, seq_class, status, dedup_reads, … (18 columns) |
| `newregions__cn1_class_summary.tsv` |  | seq_class, status, loci, dedup_reads, Mb, mean_samples, c5_CtoT, g3_GtoA, … (9 columns) |
| `newregions__cn1_gained_gene_loci.tsv` |  | chrom, start, end, length_bp, genes, seq_class, status, dedup_reads, … (15 columns) |
| `newregions__cn1_specific_loci.tsv` | CN1 sequence absent from CHM13 with read support (332 loci). | chrom, start, end, length_bp, genes, seq_class, status, dedup_reads, … (13 columns) |
| `newregions__gained_loci_by_cohort.tsv` | Gained gene loci counted for the 24-library analysis cohort and for all 26 libraries (CHM13 and CN1; loci gained on both GRC builds). | reference, cohort, status, loci_26_libraries, loci_meeting_criteria_in_cohort |
| `seed_validation__seed_l32_vs_l1024.tsv` |  | sample, ref, reads, q25_l1024, q25_l32, pct_change, lost, gained, … (9 columns) |
