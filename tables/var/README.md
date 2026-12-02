# tables/var/ — result tables of the variants

Methods and column dictionaries: `analysis/variants/README.md`. All files are tab-separated; one observation per row.
Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the
data deposit (`docs/DRYAD.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `var_arm_pairwise.tsv` | Pairwise and three-way site sharing and genotype concordance between direct, CHM13-lifted and CN1-lifted arms [artifact version e33e2c49-4851-403f-9db1-aabd85cb3021] | build, library_set, tier, arm_a, arm_b, metric, value |
| `var_arm_site_summary_by_contig_scope.tsv` | High-tier proxies per arm split into chr1-22,X,Y and other contigs (decoy, unplaced) [artifact version 85dde273-11c3-4517-b990-fe64b3361683] | build, arm, library_set, tier, contig_scope, n_sites, pct_known_1kg, ts_tv_ratio, … (11 columns) |
| `var_chm13_vs_hs37d5_classes.tsv` | CHM13-native vs hs37d5-direct high-tier sites by cause class and subclass with consequence classes and ClinVar status (long) [artifact version b0f1bcf9-00a0-45d5-b2f3-c47c76692534] | direction, library_set, class, subclass, metric, value |
| `var_clinvar_by_arm.tsv` | ClinVar 2-star P/LP panel per arm: positions covered, pre-QC and QC-passing carrier counts, failure reasons (aggregate) [artifact version 96ccd3a7-2173-48ee-8009-405df2ce7480] | arm, coordinate_system, library_set, metric, value |
| `var_library_arm_metrics.tsv` | Per-library technical metrics per arm (counts and rates; no genotypes) [artifact version c878ea9d-390f-4520-af89-36c110595cba] | build, arm, library, library_set, sex_call, median_depth_at_covered_called_sites, n_nonref_genotypes_before_QC, n_genotypes_passing_QC, … (18 columns) |
| `var_library_paired_stats_primary_chromosomes.tsv` | Same paired statistics restricted to chr1-22,X,Y [artifact version e0e7762f-623f-4ad0-a356-e8fe27cb74c1] | build, library_subset, metric, arm_reference, arm_test, n_libraries, median_reference, median_test, … (15 columns) |
| `var_prior_findings.tsv` | Earlier findings (CPT1A, CFH x2, KRT14, IL4R, BCS1L, PRSS1, ABCD1, nine HLA-DQA1 SNPs) per arm: coverage, pooled reads, carriers, change vs direct [artifact version 330f61fc-e183-463b-8e82-fc47cb369119] | site_id, category, label, arm, coordinate_system, library_set, position_on_arm, allele_a, … (25 columns) |
| `var_prior_site_read_origin.tsv` | hs37d5 locus of the reads behind the CHM13-native CFH and KRT14 calls (aggregate read counts) [artifact version d5e87aa9-e572-463d-a43c-8a78cee65e2e] | site_id, allele_on_chm13, hs37d5_locus, hs37d5_mapq, n_reads, n_libraries, pct_of_allele_reads |
| `var_private_sites_by_contig_class.tsv` | Sites removed/added by lifting split by contig class with proxies [artifact version d772a1b9-e3e0-4b12-bb09-59b92ffb8473] | build, comparison, site_set, contig_class, n_sites, pct_of_site_set, pct_known_1kg, ts_tv_ratio, … (13 columns) |
