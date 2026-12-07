# analysis/simulation/sim/ — code of the simulation analysis

Run order, arguments and versions are in `../README.md`.

| File | Purpose |
|---|---|
| `01_build_diploid.sh` | Build a personalised diploid genome on hs37d5 from one phased 1000 Genomes phase 3 individual. |
| `02_profiles.py` | Collect the empirical aDNA profiles used by the simulator / ancientiser from the project's QC outputs. |
| `03_adna_sim.py` | aDNA single-end read simulator with known origin (levioSAM2 Methods 4.4 analogue for ancient DNA). |
| `04_leviosam2_adna.sh` | levioSAM2 T2T -> GRC lift-over adapted to ancient DNA (single-end / collapsed reads mapped with bwa aln). |
| `04b_leviosam2_adna_Slifted.sh` | VARIANT of the project wrapper used only as a sensitivity arm in S1: adds the levioSAM2 split rule `-S lifted`, so that reads |
| `05_map_arms.py` | Map single-end FASTQs with the project settings to the four references and run the project's aDNA levioSAM2 wrapper (same commands as run_full.py: chunked `bwa aln -l 32 -n 0.01 -o 2` + samse + sort, merge, then 04_leviosam2_adna. |
| `06_score_mapping.py` | Score simulated-read placements against their known origin (levioSAM2 Methods 4.4 definition): a read is CORRECT if its leftmost mapped position (POS, first un-clipped base) is within 10 bp of the leftmost base of its simulated or |
| `06a_truth_to_grch38.sh` | Lift the true hs37d5 origin of every simulated read to GRCh38 (Ensembl GRCh37->GRCh38 assembly-mapping chain, |
| `07_ancientise.py` | 'Ancientise' real modern reads in silico so that they keep the real genome's haplotypes and real sequencing errors. |
| `08_call_single.py` | Single-sample variant calling with the project's caller and QC (logic of 12_call_variants.py) on any reference. |
| `09_bench_vcfeval.py` | Benchmark one call set against a GIAB truth set with rtg vcfeval (annotate mode) and count per variant type, chromosome and stratum. |
| `10_time_cost.sh` | S3 (levioSAM2 Methods 4.6 analogue): wall time, CPU time (user+system) and peak RSS (GNU time -v) of direct |
| `11_s2_variants.py` | S2 driver: depth series, project caller, vcfeval benchmarks for every (damage level, arm, depth). |
| `12_aggregate_variants.py` | Aggregate the vcfeval counts of S2 into tidy tables, with the levioSAM2 statistic (relative change in errors, FP+FN, of each lifted arm versus direct mapping) and a chromosome bootstrap CI. |
| `13_aggregate_mapping.py` | Collect the per-sample S1 score tables of both simulators into the deliverable tables. |
| `14_runtime_table.py` | sim_runtime.tsv from the GNU time measurements of 10_time_cost.sh. |
| `15_posthoc_nodepth.py` | Post-hoc call set `projectqc_nodepth` for runs made before 08_call_single.py wrote it: every record of the QUAL>=30 VCF whose recorded project-QC failures (INFO/FAIL) are empty or only `depth_outlier`; then the same vcfeval benchm |
| `16_report_numbers.py` | Print the numbers quoted in sim_RESULTS.md from the deliverable tables (nothing is computed here that is not in the tables). |
| `19_mapdamage_misincorporation.sh` | Regenerate the mapDamage misincorporation.txt of a project library (the project QC kept only the plot and the MCMC |
| `20_make_diploid_fasta.py` | Inputs for gargammel fragSim from the personalised diploid genome. 1. <out>.diploid.fa : every hs37d5 contig except NC_007605, twice (suffix _h1 / _h2); contigs with donor variants come from the bcftools-consensus haplotypes, the  |
| `21_gargammel_chain.sh` | gargammel chain for S1 (one job = one slice of the fragments; run K jobs in parallel with different seeds): |
| `22_garg_truth.py` | Truth table + final FASTQs for the gargammel S1 reads. |
| `23_garg_ancientise.sh` | 'Ancientise' real reads with gargammel (S2 primary): |
| `_check_truth.py` | Sanity check of a truth table: compare the first N reads with hs37d5 at their true interval. |
| `_fix_running_s1.py` | One-off: the own-simulator S1 job was started from an earlier version of run_s1.sh, which was then edited while the job was still inside its mapping step. bash re-reads a script from the byte offset of the last command it parsed,  |
| `_fix_running_s2.py` | One-off (same reason as _fix_running_s1.py): the S2 smoke test was started from the pre-gargammel run_s2.sh, which was edited while the job was inside 11_s2_variants.py. |
| `_make_full_and_tail.py` | One-off: (1) derive sim/run_s2_full.sh from run_s2_chain.sh: maps the COMPLEMENT of the 50% read subsample of the exome-like level and merges its MAPQ>=25 BAMs with those of the first half (kept on the RAM disk), so that the USER-l |
| `_patch_garg.py` | One-off patch: add the gargammel switches to run_s1.sh / run_s2.sh and flag_* strata to the scorer. |
| `_patch_nodepth.py` |  |
| `_test_garg_s1.sh` | small end-to-end test of the gargammel S1 chain + truth builder (not part of the pipeline) |
| `_test_slifted.sh` | Diagnostic (2 threads): what does the levioSAM2 split rule `-S lifted` change, and where do the reads that the |
| `bgzf_scan.py` | Scan a BGZF file block by block; report blocks that fail to inflate / CRC. bgzf_scan.py <file> [stop_after_n_bad] |
| `chain_target_cov.py` | Target (query-side) intervals covered by ungapped chain blocks: chain_target_cov.py <chain> > bed |
| `find_injected.py` | Find proxy error text injected into a download (b'<Error><Code>'): prints offsets. find_injected.py <file> |
| `memgate.sh` | Machine rule (as amended by the user on 1 Dec 2026 for this track): print MemFree and ZFS ARC size at every check; |
| `repair_download.py` | Repair a resumed download in which the proxy wrote its error text into the body ('<Error><Code>ConnectionClosed...'). |
| `run_chain.sh` | Sequential chain of the remaining experiments in ONE background cell (the RAM disk is per cell, and waiting between |
| `run_s1.sh` | S1 end-to-end in one cell. All large intermediates live on a RAM disk (/dev/shm) because the shared ZFS pool |
| `run_s1_garg.sh` | S1 end-to-end in one cell. All large intermediates live on a RAM disk (/dev/shm) because the shared ZFS pool |
| `run_s2.sh` | S2 for ONE damage level, end-to-end in one cell. Large intermediates on a RAM disk (/dev/shm; the shared pool was |
| `run_s2_chain.sh` | S2 for ONE damage level, end-to-end in one cell. Large intermediates on a RAM disk (/dev/shm; the shared pool was |
| `run_s2_full.sh` | S2 for ONE damage level, end-to-end in one cell. Large intermediates on a RAM disk (/dev/shm; the shared pool was |
| `run_s2_garg.sh` | S2 for ONE damage level, end-to-end in one cell. Large intermediates on a RAM disk (/dev/shm; the shared pool was |

## Notes from the run


Order of use (see `sim_METHODS.md` for commands and versions):

| Script | Purpose |
|---|---|
| `memgate.sh` | prints MemFree / ARC size, gates launches on effective memory (machine rule) |
| `bgzf_scan.py`, `find_injected.py`, `repair_download.py` | download integrity (BGZF block CRC scan, repair of byte ranges) |
| `01_build_diploid.sh` | donor VCF subset + `bcftools consensus` haplotypes and chains (per chromosome) |
| `02_profiles.py` | typical Lindo library, fragment-length distributions, DamageProfiler frequencies, quality pools |
| `19_mapdamage_misincorporation.sh` | regenerates mapDamage `misincorporation.txt` (project recipe) |
| `20_make_diploid_fasta.py` | diploid FASTA + CDS±100 bp windows for fragSim |
| `21_gargammel_chain.sh`, `22_garg_truth.py` | **S1 primary simulator**: fragSim → deamSim → adptSim → ART → AdapterRemoval; truth table |
| `03_adna_sim.py` | S1 cross-check: project simulator |
| `05_map_arms.py`, `04_leviosam2_adna.sh` | mapping to 4 references + project aDNA levioSAM2 wrapper (`04` is the project script, unchanged) |
| `04b_leviosam2_adna_Slifted.sh` | sensitivity arm: wrapper + `-S lifted` |
| `06a_truth_to_grch38.sh`, `06_score_mapping.py`, `13_aggregate_mapping.py` | S1 scoring and tables |
| `23_garg_ancientise.sh` | **S2 primary ancientiser**: fragSim `--fq` + deamSim |
| `07_ancientise.py` | S2 cross-check: project ancientiser |
| `08_call_single.py` | project caller + QC, single sample (three call sets) |
| `09_bench_vcfeval.py`, `11_s2_variants.py`, `15_posthoc_nodepth.py`, `12_aggregate_variants.py` | depth series, vcfeval, tables, bootstrap |
| `10_time_cost.sh`, `14_runtime_table.py` | S3 timings |
| `16_report_numbers.py` | prints the numbers quoted in `sim_RESULTS.md` |
| `run_s1.sh` (= `run_s1_garg.sh`), `run_s2.sh` (= `run_s2_chain.sh`, `run_s2_garg.sh`), `run_s2_full.sh`, `run_chain.sh` | end-to-end runners as executed (RAM-disk based) |
| `chain_target_cov.py` | hs37d5 intervals covered by chain blocks (liftable / not liftable strata) |
| `_*.py`, `_*.sh` | one-off helpers kept for transparency: patches applied during the run, small tests (`_test_garg_s1.sh`, `_check_truth.py`, `_test_slifted.sh`), and `_fix_running_s*.py` (a runner script was edited while a job was executing it; the file was rewritten so that the job continued with the intended remaining steps) |

`run_chain.sh` as saved is the final state of the chain (its tail was extended during the run to add the second half of the
exome-like read pairs). The own-simulator S1 run (results in `s1/own`) was started with `run_s1.sh` before the gargammel switch.
