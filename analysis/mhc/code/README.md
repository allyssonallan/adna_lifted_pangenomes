# analysis/mhc/code/ — code of the mhc analysis

Run order, arguments and versions are in `../README.md`.

| File | Purpose |
|---|---|
| `mhc_00a_make_gff.py` | Build a minimal GFF3 (gene -> mRNA -> exon) for the GRCh38 MHC window +/-1 Mb from the pack BEDs (GENCODE v35 genes.bed + cds_named.bed) so that Liftoff can project the models onto CN1 / CHM13. exon features = merged CDS segments  |
| `mhc_00b_paralog_mrna.sh` | Which HLA-DRB / C4 paralogues does each reference carry? RefSeq mRNAs aligned (minimap2 -x splice) to the MHC +/-1 Mb window. |
| `mhc_00c_build_annotation.py` | Per-build MHC annotation used by every later step. hs37d5 / grch38 : pack genes.bed + cds_named.bed (GENCODE v35). chm13 : pack (GENCODE v35 CAT/Liftoff); a gene whose merged pack CDS is <80% of its GRCh38 merged CDS is replaced b |
| `mhc_00d_dqa1_site_map.py` | Project the nine Lindo 2016 Table 4 HLA-DQA1 SNP positions from GRCh38 onto CHM13 and CN1 by pairwise alignment (minimap2 -x asm20 -c) of GRCh38 chr6:32,636,412-32,642,415 (the two SNP clusters +/- 1 kb) to each MHC window. |
| `mhc_00e_hlaA_like_copies.sh` | Where does the GRCh38 HLA-A gene sequence (chr6:29941260-29945884) align in each MHC window? (minimap2 -x asm20, up to 20 hits) |
| `mhc_01_extract_metrics.py` | MHC track, step 1: per library x arm extraction of the MHC window (+/- 1 Mb, by BAM index) and all per-arm metrics. |
| `mhc_02_name_scan.py` | MHC track, step 2: genome-wide lookup, by read name, of every read that is confidently placed in the MHC by at least one arm but is not present in the MHC +/- 1 Mb window of another arm (so it is unmapped there or mapped elsewhere |
| `mhc_03_tables.py` | MHC track, step 3: assemble mhc_region_by_arm.tsv, mhc_gene_by_arm.tsv, mhc_mismatch_by_arm.tsv from the step-1 outputs. |
| `mhc_04_read_moves.py` | MHC track, step 4: read-level tracking by read name across arms. |
| `mhc_04b_read_moves_tables.py` | MHC track, step 4b: pooled read-move tables from moves/read_moves_by_library.parquet. mhc_read_moves.tsv tidy: comparison x direction x library_set x gene x fate x other_gene -> n_reads (pooled), n_libraries mhc_read_moves_gene_su |
| `mhc_05_paired_stats.py` | MHC track, step 5: paired per-library comparisons between arms (median relative difference, bootstrap 95% CI of the median, Wilcoxon signed-rank p, libraries improved / worse / tied). |
| `mhc_06_dqa1_table4.py` | MHC track, step 6: pooled allele read counts at the nine Lindo 2016 Table 4 HLA-DQA1 SNPs, by arm (AGGREGATE ONLY: counts are summed over the 23 Prince Rupert Harbour exome libraries in memory; no per-library allele count is writt |
| `mhc_07_reference_context.py` | MHC track, step 7: reference context tables. mhc_lift_bed_overlap.tsv how much of the MHC (interval, CDS, sub-regions, each gene's CDS) lies in the levioSAM2 defer-target BED (lifted reads landing there are discarded and replaced  |
| `mhc_08_make_results.py` | MHC track, step 8: write mhc_RESULTS.md and handoff/mhc_key_numbers.json. |
| `mhc_09_cn1_hlaA_insertion.py` | MHC track, step 9: fate on native CN1 of the reads that direct GRCh38 places confidently (deduplicated) at HLA-A, with respect to the 65,744-bp CN1 insertion chr6:30,027,330-30,093,074 (commit-source BED; absent from GRC) that car |
| `mhc_10_submit_payload.py` | Assemble the structured report payload (handoff/mhc_submit.json) from the tables; no number is typed by hand. |
| `mhc_11_nodefer_lift.sh` | MHC follow-up, step 11: re-lift the CHM13 MHC-window reads of one library to one GRC target with levioSAM2, same chain and commit |
| `mhc_12_nodefer_metrics.py` | MHC follow-up, step 12: run the unchanged step-1 extraction / filter / metric code (mhc_01_extract_metrics.one) on the no-defer re-lifted arms built by mhc_11. |
| `mhc_13_nodefer_tables.py` | MHC follow-up, step 13: tables for the no-defer re-lift experiment. mhc_nodefer_region_gene.tsv library x arm x unit (regions and requested-gene CDS): reads, breadth, depth, mismatch counts and rates mhc_nodefer_lift_status.tsv li |
| `mhc_14_nodefer_report.py` | MHC follow-up, step 14: append the no-defer re-lift section to mhc_RESULTS.md (new version) and write handoff/mhc_nodefer_submit.json. |
| `mhc_15_nodefer_methods.py` | Append the follow-up section to mhc_METHODS.md (idempotent). |
