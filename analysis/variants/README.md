# analysis/variants/ — Variant calls and ClinVar sites by route

**Question.** How do call sets differ between direct mapping and the lifted arms, between CHM13-native and GRCh37 calls, and at ClinVar pathogenic positions and earlier findings?

**Inputs.** The BAMs of the full run (`full/bams/<library>/`, four direct and four lifted arms), the references and
chains under the data root, and the region resource pack (`regions/`).
**Outputs.** Tables `var_*.tsv` (10 of them are in `tables/var/` because the figures and
the manuscript read them; the complete set is in the data deposit, `docs/DRYAD.md`), and `RESULTS.md` in this directory.
**Environments.** `leviosam` (bcftools, VEP) and `python` (`envs/`).
**Code.** `code/` — one line per script in its own `README.md`.
**Random steps and seeds.** `docs/REPRODUCIBILITY.md`.

The text below is the methods record written when the analysis was run (commands, versions, filters, deviations and
what was not done). Paths of the original machine are shown as `$LEVIOSAM2_ADNA_ROOT`.

---

## Variants track — methods (`var_METHODS.md`)

Track question: (1) does aligning ancient-DNA reads to a T2T reference and lifting to GRC (levioSAM2) change small-variant
calls on the GRC reference compared with direct GRC mapping, and (2) what do the CHM13-native calls and annotations add
to, or change in, the earlier findings, including ClinVar.
No truth set exists for these genomes. Nothing here is labelled 'error' or 'true'; sites are described as known/novel
(1000 Genomes) and by truth-free proxies.

Run dates: 1–2 December 2026. All code is in `code/` (saved as artifacts); every number in the tables comes from that code.

### 1. Inputs (read-only)
* BAMs: `R/full/bams/<LIB>/` for all 26 libraries (`R` = `$LEVIOSAM2_ADNA_ROOT`), six arms:
  direct `<LIB>.hs37d5.bam`, `<LIB>.grch38.bam`; lifted `<LIB>.chm13_to_hs37d5-final.bam`, `<LIB>.cn1_to_hs37d5-final.bam`,
  `<LIB>.chm13_to_grch38-final.bam`, `<LIB>.cn1_to_grch38-final.bam`.
* Arm names used everywhere: `hs37d5_direct`, `hs37d5_from_chm13`, `hs37d5_from_cn1`, `grch38_direct`, `grch38_from_chm13`,
  `grch38_from_cn1`; the existing CHM13 call set is `chm13_native`.
* Library sets: **primary24** = 23 Lindo Prince Rupert Harbour exomes + Enoque65 (headline); **all26** adds Brazil2 and
  Brazil12 (sensitivity arm: 10% subsample of GRCh37-ordered exports). FULL_RUN.md §3 defined its tiers on all 26
  libraries; both definitions are reported and labelled.
* Existing CHM13 call set (not recomputed): `R/full/vc/chm13/chm13.genotypes.filtered.tsv.gz`, `chm13.pass_sites.vcf.gz`,
  calling BAMs `R/full/vc/chm13/bams/`, annotation `R/results/variants/annotated_sites.tsv.gz` (VEP 116, GENCODE v35
  CAT/Liftoff, ClinVar 2022-03-13 on CHM13, 1000 Genomes T2T recall).
* Region pack `region_pack_v1.tar.gz` (GIAB stratifications v3.6, GENCODE v35 CDS, CMRG v1.00 genes, ClinVar panel BED).
* Chains: `R/chains_full/chm13v2-hs37d5.chain`, `chm13v2-grch38.chain`; levioSAM2 defer-target BEDs in the same folder.

### 2. Part A — calling on six arms (`code/var_12_call_arms.py`)
The script is a port of `12_call_variants.py`; the QC rules are copied verbatim.

Per library and arm (`prep`):
```
samtools view -u -@4 -F 0x904 -q 25 <arm BAM> | samtools markdup -@2 -s -r -u -T <tmp> - -      # MAPQ>=25, primary, duplicates removed
  | bam trimBam -.ubam <fifo>.clip.bam 3 --clip                                                  # soft-clip 3 bp at both read ends
samtools sort -@4 -m 2G -o <LIB>.bam <fifo>.clip.bam ; samtools index <LIB>.bam
```
(12_call_variants.py runs the same three tools through intermediate files; here they are connected by pipes — see §11.)
Sex: chrY/autosome read-density ratio from `samtools idxstats`, `M` if ≥0.03, `F` if ≤0.003, else `ambiguous` (same rule).

Per arm (`call`, joint over the 26 calling BAMs, genome split into 15-Mb chunks: 284 chunks hs37d5, 390 GRCh38):
```
bcftools mpileup -f <ref.fa> -b bamlist.txt -r <chunk> -q 25 -Q 30 --max-depth 2000 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP -Ou
  | bcftools call -m -v -Ob ;  bcftools concat
```
Per-genotype QC (`filter`; biallelic records, non-reference genotypes): site QUAL ≥ 30; ≥ 3 alternate reads; alternate
reads on both strands; alternate allele fraction ≥ 0.25; heterozygote two-sided binomial allele-balance p ≥ 0.01; depth
within 0.5–2× the library's median depth at called sites with DP ≥ 3; no heterozygous chrX call in libraries called `M`.
Flags (never used to reject): C>T/G>A SNV; GIAB `segdups`; GIAB `lowmappabilityall` (the CHM13-only flags of the original
script — censat, new sequence — do not exist on GRC).
Tiers: **high** = QC-passing genotype in ≥ 2 libraries; **single** = exactly 1 library (unconfirmed).
Excess heterozygosity (EXHET, paralogue signature) = ≥ 5 passing libraries and ≥ 80% of them heterozygous (same rule).

Validation of the port (no change of result):
* prep: calling BAM of Lindo163 and Lindo125 rebuilt on CHM13 → all records md5-identical to `R/full/vc/chm13/bams/`.
* filter: run on the existing `chm13.raw.vcf.gz` → genotype table columns 1–17 md5-identical to the existing table
  (15,049,074 genotype rows; 194,934 passing sites).
* all 156 library-arm BAMs: `samtools quickcheck` ok; reads written by markdup = reads in the sorted BAM.
* Sex calls: the set of libraries called `M` is identical in all six arms, so the het-chrX rule acts on the same
  libraries. Six female libraries are `ambiguous` instead of `F` on `grch38_direct` only (chrY ratio slightly above
  0.003; Lindo300 also on `grch38_from_cn1`); this does not change any QC decision.

### 3. Part B — arm comparison within one coordinate system (`code/var_20_compare_arms.py`, `var_22_contig_scope.py`)
* Site key = chrom:pos:ref:alt as written by bcftools (same caller and reference within a coordinate system).
* Known/novel: sites normalised with `bcftools norm -f <ref>` and matched by chrom:pos:ref:alt to
  - GRCh37: 1000 Genomes phase 3 sites, `ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz`
    (ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/, md5 d9c22df30ea810d5c7d98391e482d1a3 verified;
    `bcftools norm -m -any -f hs37d5.fa`, 85,273,413 alleles);
  - GRCh38: `ALL.wgs.shapeit2_integrated_snvindels_v2a.GRCh38.27022019.sites.vcf.gz` (1000 Genomes phase 3 reads
    recalled on GRCh38, EBI data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/;
    contigs renamed to chr*, same normalisation, 78,229,218 alleles). The task named only the GRCh37 set; the GRCh38
    known rate is therefore on a different (smaller, biallelic-only) site list and must not be compared with GRCh37.
* Proxies per site set: n, SNV/indel, % known (all, SNV, indel), Ts/Tv, % C>T/G>A among SNVs (damage type), EXHET rate
  among sites with ≥ 5 passing libraries, % of sites (≥ 2 libraries) where every passing genotype is heterozygous,
  % heterozygous genotypes, and % of sites in every GIAB v3.6 stratum of the pack (`strata/*.bed`), in GENCODE v35 CDS
  (`strata/cds.bed`), in CMRG genes (`cmrg_genes.bed`) and at ClinVar panel positions (bedtools intersect).
* Pairs: direct vs CHM13-lifted, direct vs CN1-lifted, CHM13-lifted vs CN1-lifted; shared / private sets per tier;
  three-way split. Genotype concordance = identical GT among (site, library) pairs passing QC in both arms at shared
  sites.
* Private-site fate from the other arm's genotype table: passes there in the other tier / called but fails QC (dominant
  reason) / no non-reference genotype.
* Read tracing (`code/var_27_read_trace.py`, pysam + `samtools view -N`): for every high-tier site (primary24) present
  in the direct arm but not in a lifted arm ("removed by lift") or the reverse ("added by lift"), reads covering the site
  in the carrier libraries (alt-supporting reads for SNVs, all covering reads for indels) are taken from the calling BAM
  of the arm that has the site and looked up by name in the full, unfiltered BAM of the other arm. Fate classes:
  same position MAPQ ≥ 25 / same position MAPQ < 25 / elsewhere MAPQ ≥ 25 (moved) / elsewhere MAPQ < 25 / unmapped /
  absent. A site is assigned the plurality fate. For removed sites the same reads are also looked up in the T2T BAM
  (`<LIB>.chm13.bam` or `<LIB>.cn1.bam`) and classified by MAPQ and by membership of the pack stratum
  `absent_from_<GRC build>` (T2T sequence without GRC counterpart, chain gaps ≥ 5 kb). "Moved call" = a site whose
  relocated reads overlap an arm-private high-tier site of the other arm.
* Contig scope (`var_22_contig_scope.py`): all high-tier sets and the arm-private sets split into primary chromosomes
  (1–22, X, Y) and other contigs (hs37d5 decoy, unplaced/unlocalised, MT, EBV); paired statistics repeated on primary
  chromosomes. This was added because the direct arms call variants on the decoy/unplaced contigs, where no 1000 Genomes
  site can exist.
* Library-level paired statistics (unit = library, n = 24 primary; Brazil reported separately without a test):
  difference lifted − direct of each per-library metric; median difference, Hodges–Lehmann estimate, distribution-free
  95% CI from the ordered Walsh averages (normal approximation of the signed-rank cut-off), two-sided Wilcoxon
  signed-rank p (scipy 1.17.1). No multiple-testing correction; p-values are descriptive.

### 4. Part C — CHM13-native calls in GRCh37 coordinates (`code/var_40_chm13_vs_hs37d5.py`, `var_chainlift.py`)
* Documented lift: `CrossMap vcf --chromid s chm13v2-hs37d5.chain chm13.pass_sites.vcf.gz hs37d5.fa` (CrossMap 0.7.3).
  CrossMap drops sites whose GRCh37 reference base equals the called allele (`Fail(REF==ALT)`) and unmappable sites.
* To give every site a cause, the chain was expanded into its ungapped blocks (`var_chainlift.py`). Validation against CrossMap on the
  194,934 CHM13 pass sites (`var_15_validate_chainlift.py`, `var_chainlift_validation.tsv`): 158,923 of the 158,940
  positions CrossMap lifted are identical; the 17 that differ are all indels on minus-strand blocks, where CrossMap
  reports the other end of the reversed interval (offset = REF length) — these are classed `ambiguous_indel` below and
  never matched by position; all 1,837 sites CrossMap could not map have no block image, and no site has more than one
  image. Each site was then classified by the
  base(s) the other assembly carries at the image (SNVs: exact, strand-aware; indels: REF/ALT haplotypes + 20 bp flank
  compared on + strand blocks; indels on − strand blocks = `ambiguous_indel`).
* Matching: a CHM13 high-tier site is **shared** if hs37d5_direct has a high-tier site with the same alleles at the
  image, or — where GRCh37 carries the called allele — a high-tier site with the alleles swapped (both alleles occur
  among the libraries, each reference reports the other allele).
* Cause of a non-shared site (first match wins): `absent_sequence` (CHM13: no chain image and inside
  `chm13/strata/absent_from_hs37d5.bed`; hs37d5: no CHM13 image — subclass decoy / unplaced / primary chromosome),
  `not_liftable` (no image otherwise), `reference_allele_flip` (the other reference carries the called allele),
  `paralogue_segdup` (same reference allele and the site is in GIAB segdups or the CHM13 SD track on either assembly, or
  the hs37d5 position has > 1 CHM13 image), `other` (subclass = what the other call set shows: passes in 1 library,
  called but fails QC, other allele at the position, not called).
* Annotation: CHM13 sites from the existing table (VEP 116 `--pick`, CAT/Liftoff GENCODE v35, ClinVar 2022-03-13,
  known = present in the 1000 Genomes T2T recall). hs37d5 sites: VEP 116.3, GFF mode, same options as
  `13_annotate_variants.py`, `gencode.v35lift37.annotation.gff3.gz` (EBI; chr names converted to b37) and
  `--custom clinvar.vcf.gz` GRCh37 release 2026-11-29 (md5 verified); known = 1000 Genomes phase 3.
  The two annotation sets and ClinVar releases differ; class counts are comparable within a direction only.

### 5. Part D — ClinVar panel and earlier findings (`code/var_25_site_pileup.py`, `var_30_clinvar_by_arm.py`,
`var_35_prior_site_read_origin.py`)
* Panel = project 2-star P/LP SNV panel: 67,343 variants at 61,594 positions (`hs37d5/clinvar_plp2star_sites.bed`,
  alleles from the project table `clinvar_plp_2star_snv.tsv`). All 67,343 variants are in the ClinVar GRCh37 VCF of
  2026-11-29 with the same coordinates/alleles; 67,338 are still P/LP with ≥ 2 stars. GRCh38 coordinates were taken from
  the ClinVar GRCh38 VCF of the same release by Variation ID (67,343 found).
* CHM13: positions through the chain (67,336 variants with a unique image; 7 not liftable; CHM13 carries the reference
  allele at 67,328 and a third base at 8; **no panel variant has CHM13 carrying the P/LP allele**). The ClinVar
  2022-03-13 CHM13 lift contains 47,671 of the panel variants; positions agree with the chain for 47,668 of the 47,669
  that have both, so the chain-based set was used to keep the same variants in every arm.
* Coverage: `bcftools mpileup -q 25 -Q 30 --max-depth 2000 -I -a FORMAT/ADF,FORMAT/ADR -R <positions>` on the calling
  BAMs of each arm (every listed position, not only variant sites). Covered = ≥ 3 reads in a library.
* Carriers: QC-passing genotypes of the main call sets (§2) whose alternate allele is the P/LP allele. Aggregate counts
  only. Raw (pre-QC) non-reference genotypes and failure reasons are counted for context.
* Earlier findings followed in every arm: CPT1A p.Pro479Leu, CFH p.Ser1191Leu, CFH p.Val1197Ala, KRT14 p.Arg388Cys,
  IL4R p.Ile75Val, BCS1L p.Arg119Ter (CHM13 coordinates from `clinvar_plp_aggregate_high.tsv`, lifted with the chains);
  PRSS1 rs111033566 (7:142458451 A>T) and ABCD1 rs201774661 (X:153008476 T>C), the paralogue false positives of the
  earlier archaic/Ust'-Ishim screen (`ancient_clinvar_candidates.tsv`); the nine Lindo 2016 Table 4 HLA-DQA1 SNPs
  (hs37d5 6:32605189, 32605197, 32605207, 32605216, 32605257, 32605271, 32609173, 32609181, 32609192; GRCh38 and CHM13
  positions through the chains). Per site and arm: libraries with depth ≥ 3, pooled reads per allele, read-fraction
  classes among libraries with depth ≥ 6 (≤ 0.15 / 0.15–0.85 / ≥ 0.85), QC-passing carriers (het/hom).
  `change_vs_direct_mapping` is rule-based (identical counts → unchanged; 0 → > 0 carriers → call appears; etc.).
* Read origin of the CHM13-native CFH and KRT14 calls: reads covering the sites in the CHM13 calling BAMs, split by
  allele, looked up by name in the hs37d5 direct BAMs and assigned to GENCODE gene loci (aggregate read counts).

### 6. Tool versions
samtools 1.21, bcftools 1.21 (htslib 1.21), bamUtil 1.0.15 (`bam trimBam`), bedtools 2.31.1, CrossMap 0.7.3,
Ensembl VEP 116.3, levioSAM2 0.5.0 (inputs, from BAM headers), pysam 0.22.1, Python 3.11.18, pandas 2.3.3,
numpy 2.4.6, scipy 1.17.1.

### 7. Machine log (shared 192-core / 960 GiB host, uncapped ZFS ARC)
MemFree and ARC size were read before every launch (`logs/prep_progress.tsv`, `logs/call.log`, `logs/stage2.log`).
* Prep: 156 library-arm jobs; MemFree at launch 201–842 GiB (median 467), ARC 83–699 GiB. 25 launch attempts were held
  (MemFree 68–103 GiB, ARC 784–804 GiB) between 21:13:37 and 21:18:06 on 1 Dec and resumed when MemFree was back above
  120 GiB; no job was launched below 120 GiB. Lowest MemFree seen while jobs were already running: 61 GiB (ARC 793 GiB, 21:07).
* Calling: MemFree 328–392 GiB, ARC 488–566 GiB. Stage 2 (comparisons, pileups, tracing): MemFree 700 → 191 GiB,
  ARC 114 → 600 GiB.
* Threads: prep 8 concurrent jobs (view -@4, markdup -@2, sort -@4); calling 40 workers; tracing ≤ 12 scans × 3
  threads; VEP 16 forks. Budget 48.

### 8. Deviations and what was NOT done
* Data scope: none reduced — all 26 libraries, all six arms, whole genome.
* Plumbing of the prep step differs from 12_call_variants.py (pipes/FIFO instead of intermediate BAM files, in-memory
  sort); records are identical (md5). Reason: bamUtil reads BAM files ~7× slower than a stream and sustained pool write
  throughput fell to 2–5 MB/s while other tracks were running. Two earlier prep attempts were stopped and restarted for
  this reason. From those attempts only complete outputs were kept: the six Enoque65 calling BAMs (built with the
  original file-based command sequence) and six finished markdup BAMs of Lindo470, which were then trimmed and sorted by
  the same commands; everything else was rebuilt.
* The GRCh38 known-site list is the 2019 GRCh38 recall, not phase 3 lifted (see §3).
* Read tracing and contig-scope tables cover high-tier sites of the 24 primary libraries only; single-library sites and
  the Brazil libraries were not traced.
* Part C was done for CHM13 → GRCh37 only (as specified); CN1-native calls were not lifted or classified, and CHM13 vs
  GRCh38 was not classified.
* Part D on CHM13 uses the panel variants lifted through the chain; the ClinVar 2022 CHM13 file was used only to check
  positions. CN1-native ClinVar evaluation was not done (no ClinVar resource on CN1).
* No damage-aware re-genotyping (ANGSD) of the six new arms; no joint re-calling of CHM13/CN1.
* No truth set, so no precision/recall; no multiple-testing correction.
* PRSS1/ABCD1: the earlier false positives were seen in other genomes; in these 26 libraries no arm has any alternate
  read at either site, so resolve/keep/worsen could not be tested.
* The cause of the CN1-lifted excess of segdup calls (self-built CN1 chain vs reference content) was not separated.

### 9. Governance
The Lindo exomes are covered by an agreement with the Metlakatla and Lax Kw'alaams First Nations. Every reporting table
is aggregate (counts over libraries). Per-library tables contain technical metrics only (genotype counts, rates,
coverage of panel positions). The per-genotype QC tables of the six arms are kept as provenance files only
(`PROVENANCE_genotypes_<arm>.tsv.gz`); they contain per-library genotypes and must not be used as reporting tables.
The site-level file `var_clinvar_carrier_sites_by_arm.tsv` gives the number of QC-passing carriers per P/LP variant and
arm without library identifiers.

### 10. Table dictionary (all TSV; long tables have one metric per row)
| file | rows | key columns |
|---|---|---|
| `var_arm_site_summary.tsv` | arm × library_set × tier (high/single/all) × metric | `build, arm, library_set, tier, metric, value` (metrics: n_sites, n_snv, n_indel, n_known_1kg, pct_known_1kg[_snv/_indel], ts_tv_ratio, pct_damage_type_CtoT_GtoA_of_snv, n_sites_ge5_passing_libraries, n_excess_het, pct_excess_het_of_sites_ge5_libraries, pct_all_het_of_sites_ge2_libraries, pct_het_of_passing_genotypes, median_passing_libraries_per_site, pct_in_stratum_*, pct_in_cmrg_genes, pct_in_clinvar_plp2star_panel_site) |
| `var_arm_site_summary_by_contig_scope.tsv` | arm × contig scope | n_sites, pct_known_1kg, ts_tv_ratio, pct_excess_het…, pct_in_segdups, pct_in_cds (primary24, high tier) |
| `var_arm_pairwise.tsv` | pair of arms × library_set × tier × metric | `arm_a, arm_b` (or `three_way`), site counts, jaccard, genotype concordance |
| `var_private_site_proxies.tsv` | comparison × site_set (shared / private_a = first arm only / private_b = second arm only / three-way regions) × metric | proxies as in the site summary; `metrics_from_arm` |
| `var_private_sites_by_contig_class.tsv` | removed/added set × contig class | n_sites, % known, Ts/Tv, EXHET, % segdup, % CDS |
| `var_private_site_fate.tsv` | private set × status in the other arm × dominant fail reason | n_sites, % known, % segdup |
| `var_private_site_read_trace.tsv` | removed/added set × dominant read fate | n_sites, pct_of_private_sites, n_reads_traced, % known/segdup/alldifficult/CDS, n_sites_moved_reads_on_private_site_of_other_arm |
| `var_removed_site_reads_on_T2T.tsv` | comparison × fate × state on the T2T reference | n_reads, pct_of_reads_in_comparison |
| `var_moved_read_locations.tsv` | set × fate × location class in the other arm | n_reads, pct_within_site_set |
| `var_library_arm_metrics.tsv` | library × arm | technical metrics (counts, rates, sex call, median depth) |
| `var_library_paired_stats.tsv`, `var_library_paired_stats_primary_chromosomes.tsv` | metric × contrast | medians, median paired difference, Hodges–Lehmann, 95% CI, Wilcoxon p, n libraries up/down |
| `var_chm13_vs_hs37d5_classes.tsv` | direction × library_set × class × subclass × metric | n_sites, % known, proxies, n_impact_*, n_clinvar_*, n_consequence_* ; `direction=lift` rows hold CrossMap counts |
| `var_chm13_vs_hs37d5_sites.tsv.gz` | site (no library identifiers) | key, image, state, class, subclass, annotation |
| `var_clinvar_by_arm.tsv` | arm × library_set × metric | panel coverage, pre-QC and QC-passing carrier counts, failure reasons |
| `var_clinvar_carrier_sites_by_arm.tsv` | P/LP variant × arm × library_set | aggregate carrier counts, pooled reads |
| `var_clinvar_panel_coverage_by_library.tsv`, `var_clinvar_panel_coverage_paired_stats.tsv` | library × arm; contrast | panel positions with depth ≥ 1 / ≥ 3; paired statistics |
| `var_prior_findings.tsv` | finding × arm × library_set | coverage, pooled reads per allele, depth ≥ 6 read-fraction classes, QC-passing carriers, `change_vs_direct_mapping` |
| `var_prior_site_read_origin.tsv` | site × allele × hs37d5 locus | n_reads, n_libraries (aggregate) |
| `var_prior_sites_in_defer_target.tsv` | site × chain | 1 if the GRC position lies in the levioSAM2 defer-target BED |
| `var_chainlift_validation.tsv` | check | chain-block lift vs CrossMap counts |
| `var_summary_Q_lift_vs_direct.tsv`, `var_summary_Q_chm13_vs_before_and_clinvar.tsv` | one summary table per question (long) | `question, coordinate_system, contrast_or_arm, metric, value, ci95_low, ci95_high, p_value, n_units, unit, source_table` |
| `var_sites_<arm>.vcf.gz` (+ .tbi) | sites-only VCF per arm | INFO: NPASS24, NHET24, NPASS26, NHET26, TIER24, EXHET24, DAMAGE, KNOWN1KG, SEGDUP, LOWMAP, CDS |
