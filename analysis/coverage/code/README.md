# analysis/coverage/code/ — code of the coverage analysis

Run order, arguments and versions are in `../README.md` (section "Order of commands").

| File | Purpose |
|---|---|
| `cov_aggregate.py` | Collect the per-BAM results (scratch/per_bam/*.npz) into tidy tables: out/cov_genome.tsv, out/cov_contigs.tsv, out/cov_strata.tsv, out/cov_cmrg_genes.tsv, out/cov_genes_by_build.tsv.gz All breadth/depth statistics are computed on  |
| `cov_common.py` | Shared constants for the coverage track. |
| `cov_lib.py` | Coverage accumulators shared by the per-BAM worker (cov_one.py) and the pooled worker (cov_pool.py). |
| `cov_methods2.py` | Follow-up: |
| `cov_one.py` | Stage a for one library x arm: confident, deduplicated reads. dd (O_DIRECT, full sequential scan) / samtools view -F 0x904 -q 25 (mapped, primary, MAPQ>=25) / samtools markdup -r (duplicates removed: same 5' unclipped coordinate + |
| `cov_pool.py` | Pooled depth across libraries for one arm: per-base depth = sum of the per-library deduplicated depths (blocks saved by cov_one.py); the same region statistics are then computed on the pooled depth. |
| `cov_report.py` | Builds cov_RESULTS.md from the tidy tables in out/ (every number is read from those tables). |
| `cov_report2.py` | Builds the follow-up sections of cov_RESULTS.md (F: duplicate-rule sensitivity; G: chrX PAR / chrY lift-over losses) from the tables in out/. |
| `cov_resources.py` | Per-build resources for the coverage track (run once per build). * per-base 'combo' id arrays: every base gets the id of its combination of region memberships (bit 0 = non-N reference base; one bit per BED in pack/<build>/strata/; |
| `cov_run_all.py` | Driver for stage a (filter + dedup; I/O-bound, 3 thread tokens per stream) for all libraries x arms (stage b runs in the per-build servers, cov_stageb.py). |
| `cov_stageb.py` | Stage b server for one coordinate build: loads the region resources once (combo arrays via O_DIRECT), forks <n> workers and computes coverage for every library x arm of that build as soon as its deduplicated BAM exists. |
| `cov_statfun.py` | Paired statistics shared by the follow-up scripts (same definitions as cov_stats.py). |
| `cov_stats.py` | Paired statistics and ranked gain/loss tables from the tidy coverage tables. out/cov_paired_stats.tsv per comparison x region x metric x library group out/cov_gene_gain_loss.tsv.gz per comparison x gene (CDS): pooled-24 values, pe |
| `cov_validate_depth.py` | Validation: depth derived from CIGAR blocks (cov_one.py) vs `samtools depth` (default: deletions not counted) and mosdepth on a deduplicated BAM. |
| `cov_validate_partition.py` | Check: |
| `cov_validate_regions.py` | Independent cross-check of the region statistics: `samtools depth -b <BED>` on the deduplicated BAM vs out/cov_strata.tsv and out/cov_cmrg_genes.tsv (bp >=1x, >=3x, >=10x and aligned bases). |
| `par_chain.py` | Part 2, mechanisms 1 and 3: what the lift-over chains and the levioSAM2 commit/defer BEDs contain for chrX PAR and chrY. |
| `par_chain_target_check.py` | Light check (chain files only): how much of the target chrX PAR1 is reached by chain blocks from the T2T chrX, from the T2T chrY PAR1 (hard-masked in the project references), by both, or by neither. |
| `par_common.py` | Shared definitions for the chrX PAR / chrY lift-over loss analysis (follow-up, part 2). |
| `par_fate.py` | Part 2: fate of the reads that direct GRC mapping places confidently (primary, MAPQ >= 25) in chrX PAR1/PAR2 or on chrY and that the lifted arm does not place there (and the reverse), traced by read name through the T2T source BAM |
| `par_fix_chain.py` | Part 2 fix F2: |
| `par_fix_lift.sh` | Part 2 fix test: re-lift (no re-mapping) of the reads aligned to the T2T chrX PAR1 with the original and with the PAR-patched chain, |
| `par_fix_prepare.sh` | Part 2, fix 2: preparation of the PAR-patched chains (leviosam env: samtools 1.21, minimap2 2.28-r1209, leviosam2 0.5.0, bedtools). |
| `par_fix_test.py` | Part 2: test of two fixes for the chrX PAR / chrY lift-over losses, without re-mapping. fix1 wrapper rule: reads that levioSAM2 cannot lift (LO:Z:UM) are treated as deferred, i.e. take their direct-mapping record (evaluated for al |
| `par_mech.py` | Part 2: quantify the candidate mechanisms of the chrX PAR / chrY lift-over losses. |
| `par_names.py` | Part 2, step A (index-based, cheap): per library, names of all primary MAPQ>=25 reads placed in chrX PAR1/PAR2 or on chrY by any of the six GRC-coordinate arms (2 direct + 4 lifted) -> scratch/par/names/<lib>.txt; and 10-kb window |
| `par_sex.py` | Sex-assignment metrics per library x arm from the deduplicated MAPQ>=25 read counts per contig (out/cov_contigs.tsv, samtools markdup -r). |
| `sens_lib.py` | Follow-up part 1: coverage under alternative duplicate rules, one streaming pass per BAM. |
| `sens_server.py` | Server for the duplicate-rule sensitivity pass: loads the region resources of one coordinate build once (combination arrays via O_DIRECT), forks <n> workers; each worker streams one source BAM (dd O_DIRECT) and computes coverage u |
| `sens_stats.py` | Follow-up part 1: headline coverage comparisons under three duplicate rules. markdup samtools markdup -r (5' coordinate + strand) [values from out/cov_genome.tsv / out/cov_strata.tsv] nodedup no duplicate removal [scratch/sens/*.n |
