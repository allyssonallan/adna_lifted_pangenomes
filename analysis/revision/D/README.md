# Track D: reference bias, pseudo-haploid concordance, heterozygosity and the T15 het-to-hom asymmetry

Referee concern 6 and the minor point on the asymmetry of T15 (het-to-hom 234/257 against hom-to-het 51/71).
Run on the analysis machine on 4-5 December 2026. All outputs are aggregate: per library or pooled rates and counts of
sites. Per-site and per-genotype intermediates (allele counts per library) stay in `work/` and are not reported.

## Outputs

| File | Content |
|---|---|
| `refbias_by_route.tsv` | per library (24 primary + 2 Brazil sensitivity rows) and pooled (primary24) x route x site class: GRCh37-alternate read fraction (`alt37_fraction`), split-read heterozygous-site alternate fraction (`het_split_alt_fraction`), fraction of reads matching the aligned-to reference (`refmatch_fraction`); 95% block-bootstrap CI |
| `refbias_route_differences.tsv` | paired route differences (lifted minus direct; T2T direct minus GRCh37 direct; lifted minus its T2T source) with paired block-bootstrap CI |
| `D_pseudohaploid_concordance.tsv` | random-read pseudo-haploid concordance per library pair of routes and pooled; within-route resampling baseline; excess discordance with CI |
| `D_heterozygosity_by_route.tsv` | heterozygous-call fraction and two-read mismatch rate per route (sites with >= 10 or >= 20 reads in all 8 routes), and lifted-minus-direct differences |
| `D_lift_status_allele_balance.tsv` | lifted routes: alternate fraction among committed (LO:Z:L) and deferred (re-aligned) reads |
| `D_sites_liftover_qc.tsv` | 1240K site placement in the four coordinate systems, fraction lost, agreement with the project chains |
| `D_t15_discordance_profile.tsv` | T15 genotype classes (het_to_hom, hom_to_het, conc_het, conc_hom): variant type, T2T base, depth and allele counts in each arm |
| `D_t15_read_fate.tsv` | T15 genotypes: fate of reads by GRCh37 allele (kept / lost / gained, by cause, by levioSAM2 status) |
| `D_t15_strata.tsv` | T15 genotype classes: share in GIAB segmental duplications / low-mappability regions |
| `D_t15_lost_read_origin.tsv` | where the reads removed (gained) by the lift at het-to-hom (hom-to-het) genotypes sit on the T2T assembly |
| `plots/*.png` | figures from the tables above |

(Results, verdict and the step log follow below.)

## Steps, commands and versions

Tools: samtools 1.19.2 / htslib 1.21 and bwa 0.7.17-r1188 from PATH; Python 3.10.18 with pysam 0.23.3, numpy 1.26.4,
pandas 2.3.2, scipy 1.15.2, matplotlib 3.10.6 (existing conda env `cnv`; no new environment was solved). All BAM reading
ran inside `revision_tracks/io_slot.sh` (one slot, one pass per BAM). Scripts are in `scripts/`; logs in `logs/`.

1. **1240K positions (download, approved for this revision).** AADR v66.p1, Harvard Dataverse doi:10.7910/DVN/FFIDCW
   (dataset version 14.0), file `v66.p1_1240K.aadr.patch.PUB.snp`, URL https://dataverse.harvard.edu/api/access/datafile/13994514,
   77,679,819 bytes, md5 50f66178fc81b8aa087cc4b135317e59 (matches the Dataverse record and the release's
   `v66.p1__files.md5sum`, datafile 13995422), sha256 1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf.
   Stored in `dl/aadr/`. 1,233,013 SNPs.
2. **GRCh37 sites** (`D_01_sites.py`): autosomes 1-22 only (X, Y and MT excluded: hemizygous X in males would distort
   heterozygosity), biallelic A/C/G/T; the hs37d5 base defines ref37 and the other allele alt37 (all 1,150,639 autosomal
   SNPs had the hs37d5 base among their two alleles); 228,560 transversions.
3. **Other coordinate systems by flank mapping** (`D_02_map_flanks.sh`, `D_03_parse_flanks.py`): 121-bp hs37d5 flank
   (60 + site + 60) mapped with `bwa mem -t 48` to the GRCh38 no-alt analysis set, CHM13v2.0 maskedY+rCRS and CN1 v1.0.1
   maskedY+rCRS (the references the BAMs were made with). Placed if primary alignment MAPQ >= 30, >= 100 aligned bases,
   centre base aligned to the autosome of the same number, target base one of the two alleles, no two sites on one
   position. Flank mapping was chosen over the chains so that site placement does not depend on the chains under test;
   the chains were then used as a check: lifting each CHM13/CN1 image back through `chains_full/chm13v2-hs37d5.chain`,
   `cn1-hs37d5.selfbuilt.chain`, `chm13v2-grch38.chain`, `cn1-grch38.selfbuilt.chain` (block expansion copied from the
   repository's `var_chainlift.py`) returns the GRCh37 (GRCh38) flank position for 99.995% (99.997%) of sites.
   Lost: GRCh38 0.10%, CHM13 0.16%, CN1 0.16% of transversions; 0.27% not placed in all four systems
   (227,944 transversions kept as the common site set). CHM13 carries the GRCh37 alternate allele at 68,527 (30.0%) and
   CN1 at 70,365 (30.8%) of the transversions; GRCh38 at 503 (0.2%).
4. **Pileup** (`D_04_pileup.py`, driver `D_05_slot_driver.sh`, one io_slot): one pass per BAM over all autosomal sites,
   26 libraries x 8 routes, 16 worker processes. Bases counted with BQ >= 30 and MAPQ >= 25 when aligned (M) at the
   site; counts kept by allele, by read-name parity (crc32 & 1, identical for a read in every route) and, in lifted
   routes, by levioSAM2 status (LO:Z:L present = committed lift; absent = deferred and re-aligned). Two independent
   pseudo-haploid draws per site (reservoir sampling, seed = crc32(route|library)).
5. **T15 rebuild** (`D_06_t15_genotypes.py`): logic of `var_20_compare_arms.py` (workspace copy, see deviations) on the
   per-genotype QC tables of the variant track; reproduces T15 exactly (hs37d5: 234/51 and 257/71; GRCh38: 265/44 and
   281/71). The base each T2T assembly carries at the site is taken through the project chains (inverse direction).
6. **T15 read fate** (`D_07_t15_readfate.py`, same io_slot pass): reads at every discordant SNV genotype and at 3,000
   random concordant het and 3,000 concordant hom genotypes per pair (seed 7), looked up by name between the calling BAMs,
   and in the full BAMs (`full/bams/<lib>/`, region queries only) for reads present in one calling BAM only.
7. **Origin of removed reads** (`D_11_t15_lost_read_origin.py`, separate io_slot pass): reads removed at het-to-hom and
   gained at hom-to-het genotypes (GRCh37 pairs) looked up by name in the T2T calling BAM (one full pass per BAM).
8. **Aggregation** (`D_08_refbias.py`, `D_09_t15_summary.py`) and plots (`D_10_plots.py`). Block bootstrap: 5-Mb GRCh37
   blocks (the same blocks for every route, so route differences are paired), 1,000 replicates, seed 20261204, percentile
   intervals.

## Results (pooled over the 24 primary libraries; 95% 5-Mb block-bootstrap CI)

Common site set: 227,944 autosomal 1240K transversions placed in all four systems; 118,218 of them carry >= 1 read in
GRCh37 direct (822,122 reads at BQ >= 30, MAPQ >= 25, deduplicated, 3-bp clipped). The exome libraries cover 1240K sites
thinly, so the split-read heterozygous-site measure rests on 8,729 site-library pairs (76,419 reads) and the
heterozygosity measure on 9 libraries with >= 1,000 sites at >= 10 reads in all 8 routes (22,615 site-library pairs).

### 1. Reference bias (`refbias_by_route.tsv`, `refbias_route_differences.tsv`, `plots/refbias_*.png`)

* GRCh37-alternate read fraction, all covered transversions: GRCh37 direct 0.2891 (0.2814-0.2976); CHM13 lift 0.2898;
  CN1 lift 0.2897; GRCh38 direct 0.2891; CHM13 direct 0.2906; CN1 direct 0.2902.
* Paired differences, lifted minus direct (same coordinates): CHM13 lift +0.00069 (+0.00050 to +0.00096), CN1 lift
  +0.00062 (+0.00050 to +0.00075) into GRCh37; +0.00068 and +0.00061 into GRCh38. Positive in 22-23 of 24 libraries.
* The shift follows the base the source T2T assembly carries. Where CHM13 carries the GRCh37 alternate allele (30% of
  the sites): CHM13 direct minus GRCh37 direct +0.0062 (+0.0049 to +0.0077); CHM13 lift minus GRCh37 direct +0.0018
  (+0.0013 to +0.0025), i.e. about 29% of the source-reference effect survives the lift. Same for CN1 at CN1-alternate
  sites: +0.0045 direct, +0.0013 (+0.0011 to +0.0016) lifted (29%). Where both T2T assemblies carry the GRCh37 reference
  allele the lifted and direct routes differ by < 0.0001.
* Split-read heterozygous-site alternate fraction (0.5 = no bias): GRCh37 direct 0.4869 (0.4822-0.4921), CHM13 lift
  0.4878 (0.4830-0.4930), CN1 lift 0.4872 (0.4823-0.4925), CHM13 direct 0.4889, CN1 direct 0.4880. Lifted minus direct:
  CHM13 +0.0009 (+0.0003 to +0.0017), CN1 +0.0003 (-0.0001 to +0.0006). The absolute deficit below 0.5 (about 1.3
  points) is the same in every route and also contains ascertainment of homozygous sites with error reads; only the
  paired route differences are read as bias.
* Committed versus deferred reads (`D_lift_status_allele_balance.tsv`): 96.2% of lifted reads at the sites are
  committed into GRCh37 (98.8% into GRCh38). Deferred reads have a lower alternate fraction (0.232 vs 0.292, CHM13 into
  GRCh37), so alternate-allele reads are not disproportionately deferred; the deferred reads lie in different
  (low-mappability) sites, so this comparison is not paired.

**Verdict on reference bias.** Lifting changes reference bias measurably but very little: lifted routes inherit about
29% of the source assembly's allele preference, a shift of +0.06 to +0.07 percentage points in the alternate read
fraction overall (+0.18 at sites where the T2T assembly carries the GRCh37 alternate allele). This is an order of
magnitude smaller than the residual reference bias that every route shares (about 1.3 points at heterozygous sites)
and moves alleles toward the T2T base, i.e. away from the GRCh37 reference.

### 2. Pseudo-haploid concordance (`D_pseudohaploid_concordance.tsv`, `plots/D_pseudohaploid_excess_discordance.png`)

Random-read calls at the same sites, direct vs lifted, pooled (254,767 site-library pairs): CHM13 lift vs GRCh37 direct
0.97778 (0.97659-0.97896); CN1 lift vs GRCh37 direct 0.97764 (0.97646-0.97879); CHM13 lift vs GRCh38 direct 0.97775;
CN1 lift vs GRCh38 direct 0.97795. Two independent draws within one route agree at the same rate (0.9773-0.9781),
so the excess discordance due to the lift is -0.00025 (-0.00077 to +0.00027), -0.00024 (-0.00077 to +0.00024), +0.00014
(-0.00036 to +0.00060) and +0.00009 (-0.00039 to +0.00056): none. Per library pair concordance 0.939-1.000 (238 to
42,639 sites), driven by depth and heterozygosity, not by the route; in 1 of 96 library pairs the excess-discordance interval lies above zero.

### 3. Heterozygosity (`D_heterozygosity_by_route.tsv`, `plots/D_heterozygosity_by_route.png`)

At sites with >= 10 reads in all 8 routes (9 libraries), heterozygous-call fraction (>= 2 reads of each allele,
minor fraction >= 0.2) 0.1933 (0.1842-0.2019) in every GRCh37/GRCh38 route, 0.1934 CHM13 direct, 0.1933 CN1 direct;
lifted minus direct 0.0000 (0.0000 to 0.0000) into GRCh37 and +0.00004 (0 to +0.00013) into GRCh38. Two-read mismatch
rate 0.1011 in every route (differences <= 0.00005). Same at >= 20 reads (7,505 pairs). Lifting does not change
heterozygosity at well-covered 1240K transversions.

### 4. The het-to-hom asymmetry of T15 (`D_t15_discordance_profile.tsv`, `D_t15_read_fate.tsv`, `plots/D_t15_read_fate.png`)

T15 was reproduced exactly from the variant track's genotype tables. Findings (hs37d5 pairs; GRCh38 the same):

* **Source-reference allele.** At het-to-hom genotypes (direct 0/1, lifted 1/1) the T2T assembly carries the GRCh37
  alternate allele at 80.3% (CHM13) and 65.0% (CN1) of genotypes, against 33.5% and 35.6% at concordant heterozygotes.
  At hom-to-het genotypes it carries the GRCh37 reference allele at 58.8% / 52.1%, against 34.0% / 28.9% at concordant
  homozygotes. Both discordance directions therefore move the genotype toward the T2T base.
* **Reads, not genotyping noise.** At het-to-hom genotypes the lift removes 82% (CHM13) and 77% (CN1) of the
  GRCh37-reference reads present in direct mapping (2.8 and 2.3 reads per genotype) and adds about 2 alternate reads per
  genotype (24-26% of the direct alternate reads); at concordant heterozygotes it removes 0.1-0.2% of reads of either
  allele. Removed reads are absent from the site in the full lifted BAM (not just below MAPQ 25 or duplicates);
  gained alternate reads were mostly at the site with MAPQ < 25 in direct mapping (314 of 539, CHM13). At hom-to-het
  genotypes the lift adds about 3 reference reads per genotype, mostly reads that direct mapping placed elsewhere or
  with MAPQ < 25.
* **Where it happens.** Discordant genotypes are in levioSAM2's deferred (low-mappability) territory: 23-48% of their
  retained lifted reads are deferred and re-aligned, against 5-8% at concordant genotypes; 6-26% have no unique chain
  image (no image or multiple images), against 1-3% at concordant sites.
* **Paralogous sequence.** 52-56% of het-to-hom and 61-75% of hom-to-het genotypes lie in GIAB segmental
  duplications or low-mappability regions, against 14-15% of concordant genotypes (`D_t15_strata.tsv`). The reference
  reads the lift removes at het-to-hom genotypes are, on the T2T assembly, absent from its calling BAM (72% CHM13, 75%
  CN1: MAPQ < 25, i.e. no unique placement) or placed at another T2T locus (27% / 20%); only 1% sit at the T2T image of
  the site (`D_t15_lost_read_origin.tsv`, step 11). The reference reads gained at hom-to-het genotypes sit at the T2T
  image (94% / 86%) after GRCh37 had placed them elsewhere or with MAPQ < 25.
* **Depth.** Het-to-hom genotypes are low-count heterozygotes: median 1 reference read in direct mapping (52% have <= 1),
  median depth 10 (concordant hets: 6 reference reads, depth 12). Losing two or three reads is enough to flip the call.
* **Why asymmetric.** A heterozygote whose GRCh37-reference reads relocate after T2T mapping becomes homozygous
  alternate; the reverse (hom-alt to het) needs reference reads to appear at a site where the individual carries none,
  which only happens when reads arrive from elsewhere (paralogue/low-MAPQ reads), a rarer event. Hence about 4.5:1.

**Verdict on T15.** The asymmetry is consistent with reads lost from one allele in the lift: reads carrying the allele
the T2T source assembly does not carry lose their unique placement on the T2T assembly (or move to another T2T locus)
and do not reach the site after lifting. This happens almost only in segmental duplications and low-mappability
sequence, where the T2T assemblies contain paralogous copies that GRCh37 collapses or lacks, and it flips mainly
low-count heterozygotes. Whether the removed reads are paralogue reads that created false heterozygotes in GRCh37, or
true allele reads lost by the lift, cannot be decided without a truth set; the simulation tables (T10) and track F
address that. It is not a depth artefact alone (depth is similar) and not a genome-wide reference-bias effect. It is the locus-level form of the small genome-wide allele
shift in section 1, not a change of genotype calls across the genome (genotype concordance 99.89-99.90%). The pattern
is not consistent with alternate-allele reads being preferentially deferred.

## Deviations from the brief

* **Calling BAMs instead of the raw route BAMs.** Pileups and read tracing use the calling BAMs of the variant track
  (derived from `full/bams/<lib>/` by `samtools view -F 0x904 -q 25 | samtools markdup -s -r | bam trimBam 3 --clip`):
  six GRC arms in the variant workspace
  `~/.claude-science/orgs/a5638d15-8780-40df-b6da-a1564e9ba5de/workspaces/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1/vc/<arm>/bams/`,
  CHM13 and CN1 in `leviosam2_experiments/full/vc/<chm13|cn1>/bams/`. They are exactly the requested filter
  (deduplicated, MAPQ >= 25, terminal 3 bases ignored by soft-clipping, same in every route), are the read sets behind
  T15, and are 25 times smaller (88 GB instead of about 2 TB), which mattered under the 4-slot I/O cap. The full BAMs
  were read only by region queries (T15 read fate). Deduplication is per route (as in the paper).
* **Library set.** All 26 libraries were piled up; headline numbers are the 24 primary libraries. Brazil2/Brazil12
  (10% subsamples of GRCh37-ordered exports) appear as `library_group = sensitivity_Brazil` rows only.
* **Autosomes only**; 1240K X/Y/MT sites not used.
* **Transversions only** for every reported metric (as asked). Transition counts are in the work files but not reported.
* **Split-read heterozygous-site metric** added because aggregate alternate fractions over all sites depend on allele
  frequency; it gives an absolute scale but its deficit below 0.5 also contains ascertainment of homozygous sites with
  error reads, so verdicts rest on paired route differences.
* **Heterozygosity** is reported for the 9 libraries with >= 1,000 sites at >= 10 reads in all 8 routes, plus the
  pooled value (the exome libraries cover few 1240K sites).
* **T15 read fate** covers SNV genotypes (indels: 0-3% of discordant genotypes) and a random 3,000 concordant het and
  3,000 concordant hom genotypes per pair as controls; step 11 (lost-read origin on the T2T) was run for the GRCh37
  pairs only.
* **Repository issue found (not changed):** `adna_lifted_pangenomes/analysis/variants/code/var_20_compare_arms.py` in the
  repository is truncated at line 62 (the workspace copy that produced T15 has 226 lines, including the genotype
  concordance block). T15 was rebuilt from the workspace logic. Track A/H should restore the full file. Restored in commit 42993bf (December 2026).

## Restart log (5 December 2026)

The Claude session of 4 December exited while the pileup driver was waiting for an I/O slot; all background jobs died.
Inventory on restart: steps 1-3 (download, sites, flank mapping, chain check) and step 5 (T15 rebuild) had clean logs
and complete outputs (site files 1,150,639 / 1,149,560 / 1,149,151 / 1,149,053 lines; all four `t15_gt_*` gzip-valid;
profile written once at the end of the script) and were kept. The pileup had not started (no `work/pile/`), so steps
4, 6 onward were run from scratch. Changes made for the restart: pileup and read-fate outputs are now written to a
`.partial` name and renamed when complete (no truncated file can be mistaken for a finished one); the driver prints
`DRIVER_CLEAN_END`; every long job was launched with `setsid nohup ... < /dev/null &` inside `io_slot.sh`.
Run times: pileup 208 BAMs 16 min (15:24-15:40), read fate 11 min, step 11 about 25 min (mostly waiting for a slot).

## Unfinished / not done

* Step 11 (where removed reads go on the T2T) for the GRCh38 pairs.
* No f4 statistics (not requested; needs a reference panel in all four systems).
* Whether the reads removed at het-to-hom genotypes are paralogue reads or true allele reads needs a truth set (T10
  simulation, track F).
