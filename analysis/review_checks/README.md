# analysis/review_checks/ — read-level checks of an external critique

**Question.** An external review of the project (2 December 2026) argued that several headline results are artefacts:
the CN1-lift yield gain (levioSAM2 MAPQ union plus CN1 segmental duplications and a defer BED copied from CHM13),
divergence CIs computed on reads that include PCR duplicates, an untested bwa aln seed length on untreated reads, and several QC and annotation errors. This
directory holds the code that tests the claims which need the BAMs. Claims that could be settled from existing
files (for example identical defer BEDs, missing segdup annotation in the pilot CN1 variant table, the 26- versus
24-library gained-loci count) were checked by inspection and are not repeated here.

**Status.** Run on 2 December 2026 on all 24 primary libraries. Verdict per claim, with the manuscript corrections it
implies, in `RESULTS.md`; tables in `tables/`. The manuscript has not yet been changed.

## Inputs
* `$LEVIOSAM2_ADNA_ROOT/full/bams/<sample>/` — the eight BAMs per library from `scripts/run_full.py`
  (four direct, four `*-final.bam` lifted); override with `BAMS_DIR`.
* `$LEVIOSAM2_ADNA_ROOT/chains_full/*.defer_target.bed`, `refs/`.
* Region pack (`regions/pack`, from `region_pack_v1.tar.gz` in the Dryad deposit); override with `REGION_PACK`.
* Outputs go to `$REVIEW_OUT` (default `$LEVIOSAM2_ADNA_ROOT/results/review_checks`).
* Environment: `envs/leviosam.yml` (pysam 0.22.1, numpy, pandas, bwa, samtools, seqtk).

## Steps
| Script | What it does | Claim tested |
|---|---|---|
| `code/extract.py`, `code/drive_extract.py` | One pass over 24 libraries × 8 arms × 6 chromosome groups (1,152 tasks, about 896 GB of BAM). Per primary mapped read: 64-bit BLAKE2b hash of the read name, MAPQ, chromosome, 5′ position, strand; for direct arms also read length, collapsed-read flag and, at MAPQ ≥ 25, damage-type (C→T, G→A) and other mismatches and indels. Lifted arms keep only MAPQ ≥ 25 records. | input for all joins |
| `code/test_mm.py` | The MD-tag mismatch counter of `extract.py` equals the per-base count of `scripts/10_full_compare.py` (all 69,259 confident chr17 reads of Lindo125 on CN1; 0 differences). | validation |
| `code/join_div.py` | Divergence relative to GRCh37 and CN1 versus CHM13 on reads confident in all four references, (i) all shared reads without duplicate removal, (ii) after 5′-position duplicate removal on hs37d5, CN1 or CHM13, (iii) after fragment-level removal (5′ position + length), (iv) random 300,000-read samples with and without duplicate removal. Reports the normal-approximation CI used by the paper and a 1-Mb block bootstrap (2,000 replicates, seed 11). | B (duplicates, CI width, Enoque65 sign) |
| `code/join_lift.py` | For each lift route: reads confident only after lifting versus only after direct mapping; MAPQ of the lifted-only reads on the target and on the other three references; overlap with GIAB v3.6 segmental duplications, low mappability and the defer BED; unique 5′ positions; 1-Mb windows. | A (MAPQ union, CN1 segdups, defer BED) |
| `code/lindo125_checks.py` | Lindo125: chr17 lifted-only reads with MAPQ 0 on hs37d5 (17q21.31, 17p11.2), CHM13-lift reads at *KRT14* and *CFH* and where hs37d5 places them. | A, C |
| `code/summarize_div.py` | Pools `join_div.py` outputs over libraries (medians, libraries with CI below or above zero, Wilcoxon test). | B |
| `code/join_lift_sym.py` | Symmetric version of the lift test: lifted-only and direct-only reads, each split by whether the three other references give MAPQ < 25; reads confident in exactly one direct reference. | A |
| `code/summarize_lift.py` | Pools `join_lift.py` outputs over libraries. | A |
| `code/seed_compare.py` | Yield, lost and gained reads, and damage-type / other mismatches of lost versus retained reads for the two seed settings. | E |
| `code/run_seed.sh` | bwa aln `-l 32` versus `-l 1024` on 10,024,021 untreated Enoque65 reads (`seqtk sample -s11 … 0.0308`), four references. | E |

## Run
```bash
source config/config.env                      # sets LEVIOSAM2_ADNA_ROOT
python analysis/review_checks/code/drive_extract.py 64
ls $LEVIOSAM2_ADNA_ROOT/full/bams | grep -v Brazil | xargs -P 8 -I{} python analysis/review_checks/code/join_div.py {}
python analysis/review_checks/code/summarize_div.py
ls $LEVIOSAM2_ADNA_ROOT/full/bams | grep -v Brazil | xargs -P 6 -I{} python analysis/review_checks/code/join_lift.py {}
ls $LEVIOSAM2_ADNA_ROOT/full/bams | grep -v Brazil | xargs -P 6 -I{} python analysis/review_checks/code/join_lift_sym.py {}
python analysis/review_checks/code/summarize_lift.py
python analysis/review_checks/code/lindo125_checks.py Lindo125
seqtk sample -s11 $LEVIOSAM2_ADNA_ROOT/full/trim/Enoque65.trim.fq.gz 0.0308 | gzip -1 > Enoque65.sub.fq.gz
bash analysis/review_checks/code/run_seed.sh 20 Enoque65.sub.fq.gz        # writes <ref>.l32.bam, <ref>.l1024.bam here
python analysis/review_checks/code/seed_compare.py .
```

## Tables (`tables/`)
| File | Content |
|---|---|
| `review_divergence_per_library.tsv` | per library x read set (no dedup, 5′ dedup on each reference, fragment dedup, random 300 k) x comparison x metric: n, relative change, normal and block-bootstrap 95% CI |
| `review_divergence_summary.tsv` | cohort medians and counts of libraries with CI below or above zero (other mismatches) |
| `review_lift_decomposition_per_library.tsv`, `_pooled.tsv` | lifted-only reads by MAPQ on the other references, strata, defer BED, unique 5′ positions |
| `review_lift_symmetric_per_library.tsv`, `_pooled.tsv` | net gain before and after the symmetric filter; reads confident in exactly one reference |
| `review_seed_Enoque65.tsv` | seed 32 vs 1024 on 10,024,021 Enoque65 reads |
| `review_lindo125_checks.txt` | Lindo125 chr17, *KRT14* and *CFH* read checks |
The extraction pass is I/O-bound (about 30 minutes at 64 processes on the project machine; the page cache grows by
the volume read). The `.npz` arrays take about 60 GB.

## Notes
* Read names are hashed (64-bit); a collision between two reads of one library is improbable at these read counts
  but not excluded.
* Duplicate removal here uses the 5′ position and strand of the read in the named reference, the rule of
  `samtools markdup` for single-end data; fragment-level removal adds the read length. The representative of a
  duplicate set is the read with the smallest name hash.
* Only the Brazil exports are excluded; every statistic covers the 24 primary libraries.
* Limits noted in a second review: positions are tested at the 5′ end of each read only (a lower bound for overlap
  with difficult strata); the defer-BED count is uninformative by construction, because deferred reads take the direct
  record and cannot be lifted-only; `join_lift.py` keeps only MAPQ of the direct arms, so it cannot tell whether a
  lifted-only read sits at the same locus as on another reference; "MAPQ < 25 on the three other references" includes
  reads that a reference leaves unmapped or places off chromosomes 1–22, X, Y; fragment-level duplicate removal uses
  read length, which for single-end reads that reach the read length is not the molecule length; the collapsed-read
  flag stored by `extract.py` is not used downstream.
