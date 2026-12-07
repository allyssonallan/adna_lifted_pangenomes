# Referee revision tracks (December 2026)

Analyses run for the referee revision on the analysis machine, one folder per track. Each folder holds the code as
run (`code/`), the aggregate result tables (`tables/`), plots (`plots/`) and the track's own notes (`README.md`, which
records commands, versions, restarts and deviations). The numbers quoted in the manuscript are read from `tables/` by
`derive/03_revision_tracks.py`. Intermediate files (BAMs, per-read arrays, downloads) stay on the analysis machine;
paths in the code and notes refer to it.

| Track | Question (referee concern) | Main tables | Manuscript |
|---|---|---|---|
| B | Does the divergence ranking depend on the ancestry of the reads? Ancient European, African and East Asian controls; T2T-YAO and HG002 as further references (1, 2) | `B/tables/anc_interaction_test.tsv`, `anc_divergence_six_refs.tsv`, `anc_divergence_by_population.tsv`, `B_manifest.tsv` | Results "The advantage of East Asian assemblies…", Supplementary Note 11, Supplementary Fig. 13 |
| C | Lift controls: GRC-to-GRC lifts, union of two direct alignments, unmodified levioSAM2 preset, threshold sweep, damage-excluding edit distance (3, 8) | `C/tables/lift_controls*.tsv`, `lift_threshold_sweep.tsv.gz`, `lift_damage_edit_distance.tsv` | Supplementary Note 12, Supplementary Fig. 14 |
| D | Reference bias at 1240K transversions, pseudo-haploid concordance, heterozygosity, the het-to-hom asymmetry of the variant comparison (6) | `D/tables/refbias_*.tsv`, `D_*.tsv` | Results (variant calls), Supplementary Note 14, Supplementary Fig. 16 |
| E | CN1 chain validation with reads of known CN1 origin, published v1.0 chain, CN1-specific defer BED, HLA-DQA1 at the sequence level (5, 7) | `E/tables/cn1_chain_validation*.tsv`, `cn1_real_lift_decomposition_*.tsv`, `cn1_defer_bed_comparison.tsv`, `dqa1/` | Supplementary Note 13, Supplementary Fig. 15 |
| F | Genome-wide screen of calls private to one reference (10) | `F/tables/paralogue_*.tsv` | Results (variant calls), Supplementary Note 15, Supplementary Fig. 17 |
| G | Transversion-only and 10-bp clip sensitivity, seed setting, library protocol, effective number of independent libraries (8, 11) | `G/tables/G_tv_*.tsv`, `clip_sensitivity*.tsv`, `G_effective_n_sensitivity.tsv` | Supplementary Note 16 |
| H | Independent verification: every study-derived number in the revised text recomputed from the tables by auditors without access to the number file | `H/tables/audit_v2.tsv` | Corrections applied throughout |

Not in this repository, by decision of the authors' data-governance rules (`docs/DATA_GOVERNANCE.md`):
the library-to-individual table and the pairwise genetic identity analysis of track G (relationships among ancestors
of living communities; only the resulting library counts are used), and the site-level list of reference-private calls
of track F (`paralogue_screen.tsv`; only aggregate counts are used). No table here contains per-individual genotypes or
health information.
