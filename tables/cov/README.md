# tables/cov/ — result tables of the coverage


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Methods and column dictionaries: `analysis/coverage/README.md`. All files are tab-separated; one observation per row. Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the data deposit (`docs/DRYAD.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `cov_dedup_readlen.tsv` |  | library, arm, reads_mapq25_primary, reads_kept_markdup, reads_distinct_5prime_strand, check_distinct_5prime_equals_markdup, check_filtered_equals_markdup_READ, reads_kept_fragdedup, … (15 columns) |
| `cov_dedup_sensitivity_summary.tsv` | Duplicate-rule sensitivity: every headline coverage comparison under samtools markdup (5-prime position and strand), no duplicate removal, and fragment-level removal (start and end); median relative difference, 95% CI, Wilcoxon P and a robustness verdict. | comparison_family, test_arm, ref_arm, region, metric, library_group, median_rel_diff_pct_markdup, rel_ci95_low_markdup, … (36 columns) |
| `cov_gene_gain_loss.tsv.gz` | CMRG and MHC genes whose pooled-24 CDS breadth >=1x changes by >=1 percentage point with >=3 libraries changing in the same direction. | test_arm, ref_arm, coordinate_mode, gene, cds_bp_test, cds_bp_ref, cds_len_within1pct, pooled24_bp_ge1x_test, … (35 columns) |
| `cov_genome.tsv` | Breadth (bp >=1/3/10x) and depth per library x arm x genome scope; MAPQ>=25, primary, duplicates removed (samtools markdup -r). | library, library_group, analysis_set, arm, arm_kind, coord_build, source_ref, scope, … (27 columns) |
| `cov_paired_stats.tsv` | Paired comparisons of breadth/depth per region (genome, CDS, GIAB v3.6 strata, CDS x strata, CMRG): median relative difference, bootstrap 95% CI, Wilcoxon p, BH q, libraries with gain/loss. | test_arm, ref_arm, coordinate_mode, region_set, region, metric, library_group, n_libraries, … (25 columns) |
| `cov_par_chain_target_side.tsv` |  | pair, target_chrX_PAR1_bp, from_T2T_chrX, from_T2T_chrY_PAR1, from_both, only_from_T2T_chrY_PAR1, only_from_T2T_chrX, from_other_T2T_sequence_only, … (9 columns) |
| `cov_par_chrY_chain_content.tsv` | Content of the four lift-over chains in chrX PAR and chrY: source and target bases inside chain blocks by category. | chain, chain_file, record, side, source_category, target_category, bp, nonN_bp, … (9 columns) |
| `cov_par_chrY_mechanisms.tsv` | Read-level fate of reads lost or gained in chrX PAR and chrY after lifting (pooled read counts by library set, arm, region and mechanism) and mechanism tests (chain content, BED coverage). | record, library_set, n_libraries, test_arm, ref_arm, region, mechanism, n_reads, … (18 columns) |
| `cov_par_fix_relift_check.tsv` |  | library, test_arm, reads_compared, relift_original_chain_identical_to_final_bam, reads_in_T2T_chrX_PAR1_subset, unliftable_original_chain, unliftable_patched_chain |
| `cov_par_fix_test_summary.tsv` | Test of two remedies for the chrX PAR and chrY losses: unliftable reads take the direct-target record (fix 1); PAR-patched chain (fix 2); lifted versus direct, median relative difference with 95% CI. | test_arm, ref_arm, region, metric, read_set, library_group, n_libraries, median_test, … (19 columns) |
| `cov_sex_metrics_by_arm.tsv` | Sex-chromosome read metrics per library and arm (technical metrics): X and Y read-density ratios, sex call by the project rule, change against direct mapping to the same build. | library, library_group, analysis_set, arm, arm_kind, coord_build, reads_autosomes, reads_chrX, … (24 columns) |
| `cov_strata.tsv` |  | library, library_group, analysis_set, arm, arm_kind, coord_build, source_ref, region_set, … (23 columns) |
| `cov_top_gains_losses.tsv` | Top-20 gene, CMRG gene and stratum gains and losses per comparison family. | comparison_family, test_arm, ref_arm, feature_type, metric, direction, rank, feature, … (34 columns) |
