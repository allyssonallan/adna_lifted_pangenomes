# tables/sim/ — result tables of the simulation


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Methods and column dictionaries: `analysis/simulation/README.md`. All files are tab-separated; one observation per row. Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the data deposit (`docs/DRYAD.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `sim_depth_series.tsv` | S2: all truth sets, stratum 'all', every depth (46.6x/20x/10x/5x/2x for USER-like; 14.6x-2x no damage; 6.9x-2x untreated), with achieved mean CDS depth. | ancientiser, damage_level, coord, arm, depth_label, callset, truthset, stratum, … (31 columns) |
| `sim_mapping_accuracy.tsv` | S1: sensitivity, error rate, unaligned fraction per simulator (gargammel / project_simulator), length profile, damage level, read set (gw / exome), coordinate system, arm, read-length bin and MAPQ threshold (0/10/25/30); stratum 'all'. | simulator, length_profile, damage_level, read_set, coord, arm, stratum, read_length_bin_bp, … (19 columns) |
| `sim_mapping_by_stratum.tsv` | S1: the same metrics within each GIAB stratum, CDS, CMRG genes, liftable/not-liftable regions, contig class and read flags. | simulator, length_profile, damage_level, read_set, coord, arm, stratum, read_length_bin_bp, … (19 columns) |
| `sim_mapping_paired.tsv` | S1: lifted arm vs direct on the same reads: discordance counts, delta sensitivity with 95% CI, McNemar p, error rates, fate of reads lost by the lift. | simulator, length_profile, damage_level, read_set, coord, lifted_arm, direct_arm, stratum, … (30 columns) |
| `sim_runtime.tsv` | S3: wall time, user/sys/CPU time, peak RSS per step (GNU time) for direct mapping and lift variants on 2,000,000 reads at 16 threads, plus lift overhead percentages. | step, n_reads, threads, wall_s, user_s, sys_s, cpu_s, max_rss_gib, … (14 columns) |
| `sim_variant_accuracy.tsv` | S2: precision, recall, F1, TP/FP/FN per ancientiser, damage level, build, arm, call set (projectqc / projectqc_nodepth / qual30), variant type and match level at full depth, v4.2.1 x CDS+-50bp; relative change in errors vs direct with chromosome-bootstrap CI. | ancientiser, damage_level, coord, arm, depth_label, callset, truthset, stratum, … (31 columns) |
| `sim_variant_by_stratum.tsv` | S2: the same per GIAB stratum x CDS (pack strata_cds), all depths. | ancientiser, damage_level, coord, arm, depth_label, callset, truthset, stratum, … (31 columns) |
