# Data from: The best-fitting complete reference genome for ancient human DNA depends on ancestry

Derived data for the reproduction of the levioSAM2 experiments under ancient-DNA conditions. The deposit holds the files that cannot be regenerated bit for bit from public inputs with the code alone: lift-over chains built for this study, the region resource pack assembled from third-party releases, and the complete set of result tables. Code: https://github.com/allyssonallan/adna_lifted_pangenomes [archived release DOI to be added]. Article: [citation and DOI to be added].

## Why these files are deposited

All sequence data analysed are secondary data: public ancient-DNA libraries (PRJNA288803, PRJEB9733, PRJNA883375), the Genome in a Bottle HG002 exome and the 1000 Genomes phase 3 genotypes. They are not redistributed here; `supplementary/raw_reads_manifest.tsv` gives the URL, size and md5 of every read file.

| Content | Reason for deposit |
|---|---|
| `chains/` | The T2T-CN1 v1.0.1 chains were built for this study (no CN1 chain to GRCh37 and no chain for v1.0.1 exist). The result depends on the versions of minimap2, transanno and the UCSC chain tools. All lifted results depend on these files. |
| `references/` | The chromosome Y pseudo-autosomal mask of T2T-CN1 was set by hand from an alignment; the reference FASTA index files and checksums identify the exact sequences used. |
| `regions/` | The region pack combines GIAB stratifications v3.6, the CMRG benchmark v1.00, GENCODE v35; the sources change with each release. |
| `tables/` | Result tables of every analysis. Some values are not reproducible by re-running: mapDamage Bayesian estimates and ANGSD pseudo-haploid draws use no fixed seed, run times depend on the machine, and the pipeline survey is a dated snapshot. |
| `simulation_inputs/` | Empirical fragment-length and misincorporation profiles used by the simulators (all simulation seeds are fixed in the code). |
| `supplementary/` | Supplementary Tables workbook; sample sheet; read manifest. |

The audit of random steps and seeds is in `docs/REPRODUCIBILITY.md` of the code repository.

## Files

### chains/ (20 files, gzip; 12 more in `par_patched/` and 5 in `cn1_derived_deferral/`)

| File pattern | Content |
|---|---|
| `cn1-hs37d5.selfbuilt.chain.gz`, `cn1-grch38.selfbuilt.chain.gz` | **Primary T2T-CN1 v1.0.1 chains** to hs37d5 and to the GRCh38 no-alt analysis set: minimap2 -cx asm5 --cs, transanno minimap2chain, chains rescored by aligned bases, chainSort, chainNet, netChainSubset; rCRS identity chain added. They agree with the published CN1 v1.0 to GRCh38 chain at 98.84% of jointly liftable positions. |
| `cn1-chm13.selfbuilt.chain.gz` | T2T-CN1 v1.0.1 to T2T-CHM13v2.0, same recipe. |
| `cn1-grch38.official.chain.gz` | The CRGD CN1 v1.0 to GRCh38.p14 chain as adapted for comparison (contigs renamed to the analysis set; ALT and patch targets, chr15 and chrM removed). Third-party derived file. |
| `chm13v2-hs37d5.chain.gz`, `chm13v2-grch38.chain.gz` | T2T-CHM13v2.0 chains of the levioSAM2 experiments, with GRCh37 contig names converted to hs37d5 names and chrM chains removed. Third-party derived files. |
| `*.commit_source.bed.gz` | Source sequence without a chain block over 5 kb or more; reads there are committed unlifted. |
| `*.defer_target.bed.gz` | Low-mappability target regions distributed with levioSAM2; reads lifted there take the direct-target record. Third-party files. |
| `*.chaingaps.bed.gz`, `chm13-cn1.targetgaps.bed.gz` | Sequence of one assembly without a counterpart in the other (used for the new-sequence analysis). |

The levioSAM2 `.clft` indexes are not deposited; they are rebuilt from the chains with `leviosam2 index`. `par_patched/` holds the chains with blocks added over chrX PAR1 (minimap2 asm5 alignment of the T2T PAR1 to the target PAR1), their commit-source BEDs and patch summaries. Only the CHM13 to GRCh38 and CN1 to hs37d5 patched chains were indexed and tested, and only on reads aligned to the T2T chrX PAR1; the other two were built and not tested.

`cn1_derived_deferral/` holds the deferral regions built in the referee revision with the published levioSAM2 recipe (GenMap 1.3.0, 100-mers with one mismatch, mappability threshold 0.98): `cn1-hs37d5.selfbuilt.cn1_defer_target.bed.gz` and `cn1-grch38.selfbuilt.cn1_defer_target.bed.gz` (regions derived from CN1, used for the control lifts of the CN1 alignments), `cn1-grch38.official.cn1_defer_target.bed.gz` (the same for the published chain) and `chm13v2-*.rebuilt_defer_target.bed.gz` (the recipe applied to CHM13, as a check against the distributed files; the recipe does not reproduce them). The main analyses use the distributed regions (`*.defer_target.bed.gz` above), not these.

### references/

| File | Content |
|---|---|
| `CN1_v1.0.1_chrY_PAR.derived.bed` | chrY pseudo-autosomal intervals masked in T2T-CN1 v1.0.1 (PAR1 chrY:0-2404321, boundary approximate; PAR2 chrY:65325839-65662189) |
| `par_vs_cn1Y.paf` | minimap2 alignment of the CHM13 chrY PAR sequences to CN1 chrY from which the mask was set |
| `*.fai` | FASTA indexes of the four references as used (contig names and lengths) |
| `references.tsv` | source, size and md5 of each reference FASTA |

The masked T2T-CN1 FASTA is not deposited [authors: confirm the redistribution terms of the T2T-CN1 assembly; the mask BED and the recipe in `scripts/06_prepare_cn1.sh` rebuild it].

### regions/

| File | Content |
|---|---|
| `region_pack_v1.tar.gz` | BED files per build (hs37d5, GRCh38, CHM13, CN1): GIAB stratifications v3.6, CMRG v1.00, GENCODE v35 CDS and genes (hs37d5), sequence absent from other assemblies |
| `region_pack_MANIFEST.tsv` | every BED with interval count, size and source |
| `cn1_cds_named.repaired.bed.gz` | corrected CN1 CDS-by-gene BED (pack v1 names 86,672 rows by mRNA identifier) |

### tables/

Tab-separated, one observation per row. Sub-directories: `existing/` (full run, QC, new sequence, literature validation), `cov/` (coverage, duplicate-rule sensitivity, chrX PAR and chrY losses), `sim/` (simulation), `var/` (variants), `mhc/` (MHC and HLA), `pipe/` (pipeline survey and verified references), `review/` (additional checks: divergence per library, decomposition of the lift gains, seed length in the untreated library), `revision/` (referee revision, one sub-directory per analysis track B to H, each with its aggregate tables and a `*_METHODS_RESULTS.md`; `revision/README.md` lists the tracks), and four files at the top level (`README.md` and three synthesis tables). Column dictionaries are in the `*_METHODS.md` file of each sub-directory; findings, including null and negative results, in `*_RESULTS.md`.

### simulation_inputs/ and supplementary/

Profiles used by gargammel (`len_freq_*.tsv`, `misincorporation.*.txt`, `profiles.json`); the Supplementary Tables workbook (`leviosam2_aDNA_results_workbook.xlsx`, sheets T01 to T62); `samples.tsv`, `samples_notes.tsv` and `raw_reads_manifest.tsv`.

`MANIFEST.tsv` lists every file with its size and sha256.

## What is not in the deposit, and why

* Alignments (BAM), variant calls (VCF), pile-ups and pseudo-haploid calls of the ancient libraries. The 23 exomes come from ancestors of the Metlakatla and Lax Kw'alaams First Nations; no per-individual genotype is released. Per-library tables hold technical metrics only.
* The table that maps libraries to individuals, the pairwise comparison of libraries behind it, and the site-level table of the screen of reference-private calls. Only library counts and aggregate tables by reference and class are released (`tables/revision/G/`, `tables/revision/F/`).
* Raw reads and reference assemblies (public; see the manifests).
* Simulated reads (regenerated from public inputs with fixed seeds).

## Sharing and access

The deposit is uploaded to Zenodo as one archive per directory (`chains.tar`, `references.tar`, `regions.tar`, `simulation_inputs.tar`, `supplementary.tar`, `tables.tar.gz`) with this README and `MANIFEST.tsv`, which lists every file inside the archives with its size and SHA-256 checksum. Licence: the one stated on the Zenodo record (proposed: CC BY 4.0). Files marked "third-party derived" (chains adapted from levioSAM2-experiments and from CRGD, the levioSAM2 low-mappability BEDs, the region pack built from GIAB and GENCODE releases, and the chains derived from the T2T-CN1 assembly) remain subject to the terms of their sources; the authors must confirm before publication that these terms allow redistribution under the chosen licence, or replace the files by the build scripts and checksums.

## Code and software

Analysis code, conda environments and a one-command reproduction of the figures and tables are in the GitHub repository named above. Software versions are pinned in its `envs/` directory.
