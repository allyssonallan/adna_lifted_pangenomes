# Reproducibility: what is deterministic, what is seeded, what is deposited


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Two levels are provided (see the top-level `README.md`).

| Level | Command | Input | Status |
|---|---|---|---|
| Paper | `./run_all.sh` or `make paper` | `tables/` in this repository | Tested: a clean run reproduces `fig_data/` (29 files), `wb/` (63 files), the synthesis tables and `numbers/N_all.json` (2,245 numbers) byte for byte (`tests/expected_checksums.tsv`); figures, workbook and manuscript are rebuilt from them. The checksums were regenerated in the referee-revision commit of December 2026 (QC flag wording in T01, terminal-damage rows removed from T04, nf-core/eager counted once, false-positive/false-negative columns in the depth series, nine-site *HLA-DQA1* figure data, revised findings table, and the revision-track sheets T41–T62 and numbers added by `derive/03_revision_tracks.py` from the aggregate tables in `analysis/revision/`); before that commit they matched commit 2220436. |
| Full | `./run_all.sh full` | raw reads (accessions in `config/raw_reads_manifest.tsv`) | Stages were run one by one during the project; the single driver `workflow/full_pipeline.sh` is syntax-checked only. |

## Audit of random steps

Every script in this repository was searched for random number use, sub-sampling and stochastic tools.

| Step | File | Random element | Seed | Reproducible? |
|---|---|---|---|---|
| Sensitivity arm sub-sample | manual step (`config/samples_notes.tsv`) | 10% of trimmed, collapsed reads of Brazil-2 and Brazil-12 | `seqtk sample -s11 0.1` | Yes, with the same seqtk version and input order. The command was run by hand and is not in a script. |
| Divergence read sample | `scripts/10_full_compare.py` | reads drawn by read-name hash; 300,000 shared reads | `samtools view --subsample-seed 11`; `random.seed(7)` on a sorted list | Yes |
| Reference panel (pilot) | `scripts/08_reference_panel.py` | sample of shared reads | `random.seed(7)` | Yes |
| QC sub-samples | `scripts/16_adna_qc.sh`, `16b_damage_fixup.sh` | ≤5 M reads (DamageProfiler), ≤1 M (mapDamage) | `--subsample-seed 3` | Yes |
| mapDamage Bayesian estimates | `scripts/16_adna_qc.sh`, `16b_damage_fixup.sh` | MCMC | none | **No.** `mapdamage_DeltaD`, `DeltaS`, `Lambda` vary between runs; the values used are deposited (`tables/existing/adna_qc__adna_qc_summary.tsv`). |
| ANGSD pseudo-haploid calls | `scripts/18_angsd_calls.sh` | `-doHaploCall 1` draws a random read | none | **No.** Only the aggregate agreement with bcftools is used (`tables/existing/angsd__*.tsv`, deposited). Per-library calls are not released. |
| Chain comparison | `scripts/compare_chains.py` | random source positions | `random.seed(1)` | Yes |
| Simulated reads, S1 | `analysis/simulation/sim/21_gargammel_chain.sh` | fragSim, deamSim, ART | `--seed` / `-rs` = 20261201 + slice offsets | Yes with gargammel 1.1.4 and ART as pinned in `envs/gargammel.yml`; other versions may differ. |
| Simulated reads, S1 cross-check | `analysis/simulation/sim/03_adna_sim.py` | NumPy generator | 20261201 | Yes |
| Ancientised HG002 reads, S2 | `analysis/simulation/sim/23_garg_ancientise.sh`, `07_ancientise.py` | fragSim, deamSim | script argument | Yes with the pinned versions |
| Down-sampling for the depth series | `analysis/simulation/sim/08_call_single.py` | `samtools view -s` | script argument | Yes |
| Bootstrap confidence intervals | `analysis/coverage/code/cov_statfun.py`, `cov_stats.py`; `analysis/mhc/code/mhc_05_paired_stats.py`, `mhc_13_nodefer_tables.py`; `analysis/simulation/sim/12_aggregate_variants.py` | resampling of libraries or autosomes | 20261201, 20261201 / 20261202, 1 | Yes |
| Figure jitter | `R/01_figure1.R`, `R/02_supplementary_figures.R` | point positions | `set.seed(20261202)` | Yes |
| Run-time measurements (S3) | `analysis/simulation/sim/10_time_cost.sh` | wall and CPU time on a shared machine | not applicable | **No.** Deposited (`tables/sim/sim_runtime.tsv`). |

## Files that depend on tool versions or on third-party resources

These are deterministic for fixed inputs and versions, but are deposited because a rebuild with other versions, or after an upstream release, need not give the same bytes.

| File(s) | Why it can change | Where |
|---|---|---|
| Self-built T2T-CN1 chains (to hs37d5, GRCh38, CHM13), commit-source and defer-target BEDs | minimap2, transanno and UCSC chain tools versions; no official CN1 v1.0.1 chain exists | Dryad `chains/` |
| CHM13 chains adapted to hs37d5 names (chrM removed) | derived from the levioSAM2-experiments resources | Dryad `chains/` |
| T2T-CN1 v1.0.1 reference with masked chrY PARs and rCRS | built by hand from the published assembly; PAR1 boundary set manually | PAR BED in Dryad `references/`; the FASTA itself only if the CN1 licence allows |
| PAR-patched chains of the chrX PAR test | minimap2 version; built interactively (`analysis/coverage/code/par_fix_prepare.sh`, `par_fix_chain.py`) | Dryad `chains/` if released; summaries in `tables/cov/cov_par_fix_*` |
| CrossRef records of the cited references | records are edited by publishers | `numbers/crossref_meta.json` |
| Pipeline survey | repositories change; read on 1-2 December 2026 | `analysis/pipeline_survey/` |

## Known gaps

* The masked T2T-CN1 reference was assembled interactively (recipe in the header of `scripts/06_prepare_cn1.sh`); there is no script that rebuilds it from the CRGD download.
* Reference FASTA downloads are not scripted; sources and checksums are in `config/references.tsv`.
* The 10% sub-sample of the two sensitivity libraries was run by hand (command above).
* `derive/01_derive_tables_and_numbers.py` is the ordered record of interactive analysis cells, not a refactored program; it is tested by checksum.
