# tables/var/ — result tables of the variants


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Methods and column dictionaries: `analysis/variants/README.md`. All files are tab-separated; one observation per row. Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the data deposit (`docs/DRYAD.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `var_arm_pairwise.tsv` | Pairwise and three-way site sharing and genotype concordance between direct, CHM13-lifted and CN1-lifted arms [artifact version e33e2c49-4851-403f-9db1-aabd85cb3021] | build, library_set, tier, arm_a, arm_b, metric, value |
| `var_arm_site_summary_by_contig_scope.tsv` | High-tier proxies per arm split into chr1-22,X,Y and other contigs (decoy, unplaced) [artifact version 85dde273-11c3-4517-b990-fe64b3361683] | build, arm, library_set, tier, contig_scope, n_sites, pct_known_1kg, ts_tv_ratio, … (11 columns) |
| `var_chm13_vs_hs37d5_classes.tsv` | CHM13-native vs hs37d5-direct high-tier sites by cause class and subclass with consequence classes (long) [artifact version b0f1bcf9-00a0-45d5-b2f3-c47c76692534] | direction, library_set, class, subclass, metric, value |
| `var_library_arm_metrics.tsv` | Per-library technical metrics per arm (counts and rates; no genotypes) [artifact version c878ea9d-390f-4520-af89-36c110595cba] | build, arm, library, library_set, sex_call, median_depth_at_covered_called_sites, n_nonref_genotypes_before_QC, n_genotypes_passing_QC, … (18 columns) |
| `var_library_paired_stats_primary_chromosomes.tsv` | Same paired statistics restricted to chr1-22,X,Y [artifact version e0e7762f-623f-4ad0-a356-e8fe27cb74c1] | build, library_subset, metric, arm_reference, arm_test, n_libraries, median_reference, median_test, … (15 columns) |
| `var_paralogue_artefact_calls.tsv` | Paralogue-artefact loci (CFH GRCh37 1:196716319 and 1:196716337; KRT14 GRCh37 17:39739599): pooled read counts and number of libraries with a filter-passing call per arm (aggregate; written by `code/var_90_assemble.py`) | site, arm, coordinate_system, library_set, position_on_arm, allele_a, allele_b, n_libraries_dp3, pooled_reads_a, pooled_reads_b, pooled_fraction_b, n_libraries_filter_passing_call, n_QC_passing_het, n_QC_passing_hom, all_het_signature |
| `var_paralogue_artefact_read_origin.tsv` | hs37d5 locus and mapping quality of the reads behind the CHM13-native calls at the same three sites (aggregate read counts; `code/var_35_paralogue_site_read_origin.py`) | site, allele_on_chm13, hs37d5_locus, hs37d5_mapq, n_reads, n_libraries, pct_of_allele_reads |
| `var_private_sites_by_contig_class.tsv` | Sites removed/added by lifting split by contig class with proxies [artifact version d772a1b9-e3e0-4b12-bb09-59b92ffb8473] | build, comparison, site_set, contig_class, n_sites, pct_of_site_set, pct_known_1kg, ts_tv_ratio, … (13 columns) |
