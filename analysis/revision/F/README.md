# Track F — genome-wide paralogue screen of reference-private calls (referee concern 10)

Run 4 December 2026 on the analysis machine. All inputs were used read-only; all outputs and intermediates are in this
folder (`work/` = intermediates, `code/` = scripts, `logs/` = run logs). No repository, `leviosam2_experiments/` or
other-track file was modified.

**Author constraints applied.** No functional-effect, consequence, pathogenicity or clinical annotation was read into or
written to any output (the only annotation joined is the gene name, from gene-body overlap). No per-individual genotype
is reported: outputs carry aggregate counts (number of libraries with a QC-passing call). Library names exist only in
two work files needed to pick reads (`work/sites/*.carriers.tsv.gz`, `work/trace/reads.tsv.gz`); they are not
deliverables. CFH and KRT14 are named only as paralogue artefacts by gene and GRCh37 position.

## Results (steps 1-7 complete, 5 December 2026, 17:10)

**23,933 reference-private high-tier sites** (called with >=2 libraries on one reference and on none of the other
three): GRCh37 2,849, GRCh38 2,116, T2T-CHM13 10,103, T2T-CN1 8,865. Strictly private (no single-library call
elsewhere either): 2,827 / 2,065 / 9,960 / 8,711.

Screen verdict, all contigs (`paralogue_verdict_by_reference.tsv`):

| Calling reference | reference-allele difference | paralogue artefact | absent-sequence artefact | paralogue, reads not moved | reads moved, no paralogue found | not paralogue | unresolved | total |
|---|---|---|---|---|---|---|---|---|
| GRCh37 | 1,086 | 839 | 130 | 706 | 78 | 10 | 0 | 2,849 |
| GRCh38 | 675 | 688 | 8 | 593 | 83 | 65 | 4 | 2,116 |
| T2T-CHM13 | 9,074 | 427 | 56 | 303 | 125 | 118 | 0 | 10,103 |
| T2T-CN1 | 7,720 | 551 | 64 | 341 | 102 | 87 | 0 | 8,865 |
| **All** | **18,555** | **2,505** | **258** | **1,943** | **388** | **280** | **4** | **23,933** |

* 77.5% of private sites (18,555) are reference-allele differences (the other reference carries the called allele);
  they make up 90% of the CHM13-private and 87% of the CN1-private sites and need no read evidence.
* Of the 5,378 private sites that are not reference-allele differences (every one had alternate-supporting reads in
  the calling BAM; 143,172 reads traced, 278,834 placed records found in the other references' full BAMs), 2,505
  (46.6%) are **paralogue artefacts** (a copy-number difference or a multicopy window on the assemblies and >=50% of
  the supporting reads placed confidently, MAPQ>=25, away from the image on another reference; the CFH/KRT14 pattern)
  and 258 (4.8%) absent-sequence artefacts. 1,943 (36.1%) sit in a paralogue/absent class but their reads do not move
  confidently (1,781 low MAPQ or unplaced on the other references, 162 confident at the image); 388 (7.2%) move without a >=95% window copy
  (short homology); only 280 (5.2%) are single-copy with reads that stay (same locus) or are poorly placed.
* Primary chromosomes only (`..._primary_chromosomes.tsv`): paralogue artefacts GRCh37 104, GRCh38 371, CHM13 427,
  CN1 551. The GRC-private artefacts are mostly on non-primary contigs: GRCh37 863 of its 969 artefact verdicts
  (paralogue + absent sequence) are on the hs37d5 decoy (669) or unplaced/unlocalised contigs (194); GRCh38 320 of
  696 on non-primary contigs. The T2T-private artefacts are all on primary chromosomes.
* Read-trace classes of the traced sites: moves to a second copy 2,843 (GRCh37 1,017, GRCh38 633, CHM13 549, CN1
  644); moves elsewhere 308; same locus confident 321; low MAPQ or unplaced 1,906 (`paralogue_class_by_read_trace.tsv`).

**Validation (`paralogue_validation_CFH_KRT14.tsv`).** The two named artefacts come out of the genome-wide screen
unaided: CFH (GRCh37 1:196716319, 6 libraries; 1:196716337, 4 libraries) and KRT14 (GRCh37 17:39739599, 6
libraries) are CHM13-private, class `copy_missing_in_calling_ref` (1 window copy in CHM13; 2 in GRCh37 and GRCh38;
2 (CFH) and 3 (KRT14) in CN1), read trace `moves_to_second_copy`, verdict `paralogue_artefact`. KRT14 survives as a
high-tier call in both CHM13 lifts (as in T39); both CFH sites are lost in all four lifted arms.

**Survival in the lifted arms (`paralogue_summary_by_reference_class_lift.tsv`).** Of the 427 CHM13-private paralogue
artefacts, 132 survive as high-tier calls in CHM13->GRCh37 and 128 in CHM13->GRCh38 (42% and 39% of those with an
image in the target build; 116 and 100 have no image). Of the 551 CN1-private paralogue artefacts, 124 survive in
CN1->GRCh37 and 130 in CN1->GRCh38 (44% of imaged in both; 267 and 257 without image). For comparison, of all
non-reference-allele private sites 255 of 1,029 (CHM13, both lifts) and 341 / 354 of 1,145 (CN1) survive, and of
the reference-allele differences 138-148 of 9,074 (CHM13) and 213-220 of 7,720 (CN1). T2T-private sites essentially
never appear in the other T2T's lifts (CHM13 artefacts in the CN1 lifts: 0). So the lift removes most
reference-private calls, but roughly 40% of the imaged paralogue artefacts are carried into the GRC coordinate arm,
which is what the KRT14 case showed for one locus.

**Crosswalk with T18 (`paralogue_crosswalk_T18.tsv`).** Of the 1,165 CHM13 high-tier sites in the pairwise
`paralogue_segdup` class (primary24), 505 are called on GRCh38 or CN1 and so are not four-way private; of the other
660, 285 are paralogue artefacts, 3 absent-sequence artefacts, 165 paralogue with reads not moved, 105
reference-allele differences, 77 reads moved without a window copy, 25 not paralogue. On the hs37d5 side 1,606
pairwise `paralogue_segdup` sites: 892 not four-way private, 269 paralogue artefacts. The pairwise
`absent_sequence` class also contains four-way paralogue artefacts (CHM13 102, hs37d5 567): absent in the one-to-one
chain but a copy exists elsewhere in the other assembly.

Gene names in `paralogue_screen.tsv` are given only for the 2,763 sites with an artefact verdict (paralogue or
absent sequence; 963 of them overlap a gene body; 805 named from GRCh37, 158 from the native annotation because the
site has no GRCh37 image or no GRCh37 gene); every other row carries `not_named`.


## Outputs

| File | Content |
|---|---|
| `paralogue_screen.tsv` | one row per reference-private high-tier site: calling reference, GRCh37 position (chain image; empty if the site has no GRCh37 image), native position, contig scope, gene name (artefact verdicts only, otherwise `not_named`), variant type (SNV/indel), number of libraries with a QC-passing call, paralogue class and window copy numbers on the four assemblies, class at 90% identity, reference-allele flag, read-trace class, screen verdict, fate in each of the four lifted arms. No alleles, no effect annotation, no per-library data |
| `paralogue_summary_by_reference_class_lift.tsv` | calling reference x paralogue class x lift: private sites, paralogue artefacts, survives (high tier in the lifted arm) / single library only / lost / no image in the lift's build, artefacts surviving; `site_set` = all private sites or excluding reference-allele differences |
| `paralogue_verdict_by_reference.tsv`, `..._primary_chromosomes.tsv` | screen verdict counts per calling reference (all contigs; chr1-22,X,Y only) |
| `paralogue_class_by_read_trace.tsv` | calling reference x paralogue class x read-trace class |
| `paralogue_crosswalk_T18.tsv` | the existing pairwise CHM13-vs-GRCh37 classes (workbook T18) against the four-way screen verdict |
| `paralogue_validation_CFH_KRT14.tsv` | the two named paralogue artefacts through the screen |
| `paralogue_screen_plot.png/.pdf` | (a) private sites by verdict per reference; (b, c) survival of CHM13- and CN1-private sites in their lifted GRC arms, by paralogue class |

## Steps and commands

Environment: the existing `leviosam` conda environment (`/home/test1/.claude-science/conda/envs/leviosam`, the
environment exported as `envs/leviosam.yml` in the repository): Python 3.11, pandas 2.3.3, numpy 1.26.4, pysam 0.22.1,
matplotlib 3.9.1, samtools 1.21, minimap2 2.28-r1209, bedtools 2.31.1. No environment was created or solved.
Each step: `<env>/bin/python code/F_0N_*.py > logs/F_0N_*.log 2>&1` (nohup, background).

### Inputs (read-only)

* Call sets (per-genotype QC tables of `12_call_variants.py` / `var_12_call_arms.py`; same caller, filters and QC on
  every reference): CHM13 native `leviosam2_experiments/full/vc/chm13/chm13.genotypes.filtered.tsv.gz`; CN1 native
  `full/vc/cn1/cn1.genotypes.filtered.tsv.gz`; hs37d5 direct, GRCh38 direct and the four lifted arms
  (`hs37d5_from_chm13`, `grch38_from_chm13`, `hs37d5_from_cn1`, `grch38_from_cn1`) from the variants-track workspace
  `/home/test1/.claude-science/orgs/.../workspaces/133e26f5-.../vc/<arm>/<arm>.genotypes.filtered.tsv.gz` (the
  `vc/` folder written by `var_12_call_arms.py`; not under `leviosam2_experiments/`).
* BAMs: calling BAMs (MAPQ>=25, primary, deduplicated, 3-bp clip) `full/vc/{chm13,cn1}/bams/<lib>.bam` and
  `<workspace>/vc/{hs37d5_direct,grch38_direct}/bams/<lib>.bam`; full unfiltered BAMs
  `full/bams/<lib>/<lib>.{hs37d5,grch38,chm13,cn1}.bam`.
* References: `leviosam2_experiments/refs/` (hs37d5; GRCh38 no-alt analysis set; CHM13v2.0 maskedY+rCRS; CN1 v1.0.1
  maskedY+rCRS).
* Chains: `chains_full/chm13v2-hs37d5.chain` (md5 d0f3df6d...), `chm13v2-grch38.chain` (1a74b07e...),
  `cn1-hs37d5.selfbuilt.chain` (cc0ec431...), `cn1-grch38.selfbuilt.chain` (d4361172...); `cn1-chm13.selfbuilt.chain.gz`
  from the staging copy of the data deposit (`.../workspaces/3891b842-.../dryad_deposit/chains/`, md5 382f9a4e...); GRCh37<->GRCh38:
  UCSC `hg19ToHg38.over.chain.gz` already on the machine (`/home/test1/Desktop/.../local_ancestry/`, md5
  35887f73fe5e2231656504d1f6430900; primary chromosomes only, chr prefix removed on the GRCh37 side).
* Gene names: region pack v1 `genes.bed` per build (GENCODE v35 / v35lift37 on GRC, CAT/Liftoff on CHM13, CN1 GFF),
  from the variants-track workspace `packdir/pack/` (the repository copy holds only the GRC builds).
* Pairwise classes for the crosswalk: `<workspace>/C/var_chm13_vs_hs37d5_sites.tsv.gz` (columns direction, key,
  class, library_set only).

### Step 1 — site tables (`F_01_sites.py`)
For each of the eight call sets, sites with >=1 QC-passing genotype among the 24 primary libraries; tier high = >=2
libraries. High-tier counts reproduce the paper: GRCh37 65,826; GRCh38 65,369; CHM13 61,309; CN1 58,953;
CHM13->GRCh37 65,343; CHM13->GRCh38 64,970; CN1->GRCh37 68,643; CN1->GRCh38 67,210.

### Step 2 — chain blocks (`F_02_chains.py`)
The six chains expanded into ungapped blocks in both directions (method of `var_chainlift.py`, validated there against
CrossMap 0.7.3). Every pair of references is linked directly: CHM13-GRCh37, CHM13-GRCh38, CN1-GRCh37, CN1-GRCh38,
CN1-CHM13, GRCh37-GRCh38.

### Step 3 — reference-private sites (`F_03_private.py`)
Every high-tier site of each direct/native call set was projected onto each other reference (all chain images). On the
other reference the site counts as *called* if that call set has a high-tier site at an image with the same alternate
allele (strand-aware) or with the alleles swapped (its reference carries the called allele and it calls the other);
indels: any high-tier indel within +-10 bp (lenient on purpose, so that indel representation does not create private
sites). A site is **private** when it is called on none of the other three references. Each other reference is also
labelled `ref_allele` (its reference sequence carries the called allele: SNV base; indel alternate haplotype with 20-bp
flanks within +-60 bp), `called_single` (passes in 1 library), `no_image` or `not_called`. A private site with
`ref_allele` on >=1 other reference is a **reference-allele difference** (the call reflects the reference base, not the
reads) and is reported but not read-traced. Lift survival: the private site at its position in the lift's target build
(native, or chain image) is matched by the same rule against the high-tier sites of each lifted arm: `survives` /
`single_library` / `lost` / `no_image`.
Check against the existing pairwise analysis (T18 / Part C): hs37d5 sites without a CHM13 image 1,499 (identical);
hs37d5 sites matched on CHM13 48,039 against 47,208 shared (difference from the lenient indel rule), reference-allele
differences 14,489 against 14,776.

### Step 4 — paralogue presence from assembly alignment (`F_04_copies.py`)
The 201-bp window centred on each private site (site +-100 bp of the calling reference) was aligned to all four
assemblies: `minimap2 -t 48 -c -x sr -N 1000 -p 0.3 --secondary=yes <ref.fa> windows.fa`. A copy = alignment covering
>=80% of the window at >=95% identity (PAF matching bases / block length); overlapping hits within 100 bp merged.
Copy numbers were also computed at >=90% identity (`paralogue_class_id90`). Class (first rule that applies):
`copy_missing_in_calling_ref` (c_R < max c_O: a second copy present in another assembly is absent or collapsed in
the calling reference), `sequence_absent_elsewhere` (no >=95% copy in >=1 other assembly), `extra_copy_in_calling_ref`
(c_R > max c_O >= 1), `multicopy_all` (c_R = max c_O >= 2), `single_copy_all`, `unresolved` (window does not realign to
its own reference, e.g. N-masked). Window size and identity were set so that a copy similar enough to capture 30-80 bp
ancient reads at MAPQ>=25 is counted; a short local homology below the window threshold is not (that case appears as
`moved_no_paralogue_detected` below). Validation before the run: the CHM13 windows of the CFH sites have 1 copy in
CHM13 and 2 in GRCh37 (CFH + CFHR1, 99% identity) and in CN1; the KRT14 window has 1 copy in CHM13, 2 in GRCh37
(+ the KRT16P6 region, 96%) and 3 in CN1.

### Step 5 — read tracing (`F_05_trace.py`, under `io_slot.sh`)
`/home/test1/adna_clinical/revision_tracks/io_slot.sh <env>/bin/python code/F_05_trace.py 2` (one I/O slot, two
concurrent readers inside it). For every private site that is not a reference-allele difference and every primary
library with a QC-passing genotype, the alternate-supporting reads (SNV: alternate base; indel: insertion/deletion of
the called type within +-3 bp) were taken from the calling BAM by index fetch at the site. These read names were
looked up in the full BAMs of the other three references of the same library, reading only the placed part of each
BAM (`samtools view -F 0x904 -N names --region-file <all contigs>`; index iterator, no pass over the unmapped tail;
the libraries are 3-4% mapped, so this reads a few percent of each file). A read not found among placed records is
unplaced. Fate on the other reference: at the chain image (+-100 bp), at another copy of the window (minimap2 loci at
>=90% identity not containing the image), elsewhere, each split at MAPQ 25; or unmapped.

### Step 6 — classes and tables (`F_06_assemble.py`)
Read-trace class (maximum over the other references): `moves_to_second_copy` (>=50% of the supporting reads sit with
MAPQ>=25 on another copy), `moves_elsewhere` (>=50% with MAPQ>=25 away from the image), `same_locus_confident`,
`low_mapq_or_unplaced`, `no_reads_traced`. Screen verdict (first rule): `reference_allele_difference`;
`paralogue_artefact` = paralogue class copy_missing / extra_copy / multicopy_all **and** reads that move confidently on
another reference (the CFH and KRT14 pattern generalised); `absent_sequence_artefact` = class sequence_absent_elsewhere
and reads move; `paralogue_reads_not_moved`; `moved_no_paralogue_detected`; `not_paralogue`; `unresolved`. Gene name:
gene-body overlap on GRCh37 (protein-coding names preferred), else on the native reference (`gene_source`).

### Step 7 — crosswalk, validation, plot (`F_07_crosswalk_plot.py`)
Crosswalk against the pairwise T18 classes (only the direction, key, class and library_set columns of the Part C
site table are read), the CFH/KRT14 validation rows and the three-panel plot.

## Restart (5 December 2026)

The session that launched the jobs exited on 4 December at about 14:50 and its background jobs died with it. Inventory
on restart: steps 1-3 complete (logs end with the last per-reference line; all gzip outputs pass `gzip -t`; 23,933
private sites); step 4 had finished the minimap2 runs against GRCh37, GRCh38 and CHM13 (PAF `.done` markers written
only after minimap2 exits; minimap2 logs end with `Real time`) and was killed during the CN1 run (empty PAF). The
empty CN1 PAF and its log were deleted and steps 4-7 were relaunched fully detached through one driver,
`setsid nohup code/F_run_remaining.sh > logs/F_run_remaining.log 2>&1 < /dev/null &` (step 4 reuses the three complete
PAFs and re-runs CN1; step 5 under `io_slot.sh`; every step appends a `STEP_END` line to its log on success). Nothing
from steps 5-7 had been produced before the exit, so nothing else was redone.


## Restart (5 December 2026, second)

The Claude app restarted at about 16:40 on 5 December and killed the driver `F_run_from5.sh` (started 16:34 by the
previous agent; its log ends at `waiting for a free slot`, so step 5 never started). Inventory at 16:47:

* Kept (verifiably complete): steps 1-3 (logs complete; all gzip outputs pass `gzip -t`); step 4: all four PAFs have
  `.done` markers and their minimap2 logs end with `Real time` (the CN1 PAF was re-made at 15:29 by
  `F_run_remaining.sh`), `copies.tsv.gz` / `copies_loci.tsv.gz` pass `gzip -t`, and `logs/F_04_copies.log` ends with
  `STEP_END F_04 2026-12-05T15:33:52`.
* Not present: no `work/trace/`, empty `logs/F_05_trace.log`, no step 6/7 output. Nothing deleted.
* Input paths: `code/F_lib.py` had already been repointed to the hard-link mirror
  `revision_tracks/_inputs/ws/` (original in `revision_tracks/_session/script_backups_pre_inputs/`). All 192 calling
  and full BAMs (24 libraries x 4 references x 2) and their indexes, and the eight call sets, were checked present.

Relaunch: steps 5-7 through a new restart-safe driver `code/F_run_steps5to7.sh` (skips any step whose log already
holds `STEP_END`; step 5 under `io_slot.sh`), started as a systemd user unit outside the app's cgroup:

```
cd /home/test1/adna_clinical/revision_tracks/F
/home/test1/adna_clinical/revision_tracks/_maint/launch.sh F-steps5to7 code/F_run_steps5to7.sh
```

Unit `rt-F-steps5to7`, log `revision_tracks/_logs/F-steps5to7.log`. Ran 16:49:18-17:09:10, rc=0 (step 5 took I/O
slot 1 at 16:49:18 and finished at 17:08:27; steps 6-7 under a minute). `F_run_remaining.sh` and `F_run_from5.sh`
are superseded and kept for the record.

After the run two changes were made to the deliverables only (no recomputation of steps 1-5), each re-run in the
foreground in under a minute with a `STEP_END ... (re-run ...)` line in its log:
`code/F_06_assemble.py` (gene names restricted to artefact verdicts, see Deviations) and `code/F_07_crosswalk_plot.py`
(plot legend of panel a moved below the axis; it covered the T2T-CN1 bar). Copy of the README before this entry:
`work/README.pre_restart2.md`.

## Deviations from the plan

1. **Gene names restricted to artefact verdicts** (decision taken at the second restart, outside the plan). The plan
   put a gene name on every private site. Under the author's constraint that genes are named only as
   paralogue/technical artefacts, `paralogue_screen.tsv` now names the gene only for sites with verdict
   `paralogue_artefact` or `absent_sequence_artefact` (2,763 rows); the other 21,170 rows carry `gene = not_named`
   (positions, classes and aggregate library counts are kept). Reference-allele differences are not named either:
   they are reference-choice differences, but the call reflects a real allele in the libraries. The full gene overlap
   remains in the work file `work/private_sites_full.tsv.gz` (not a deliverable; it also holds alleles).
2. Gene names for artefact sites without a GRCh37 image (or without a GRCh37 gene) come from the native annotation of
   the calling reference (158 rows, `gene_source = native_<ref>`); those rows have no GRCh37 position.
3. Steps 5-7 ran under systemd (`launch.sh`) instead of `setsid nohup`, through a new driver; methods unchanged.
4. Plot: panel-a legend moved below the axis (cosmetic).
5. Inputs read from the hard-link mirror `revision_tracks/_inputs/ws/` instead of the original workspace paths quoted
   under Inputs (same files, hard links).


### Author decision, 5 Dec 2026: native gene names removed
The 158 artefact rows whose gene name came from a native annotation (`native_chm13` 58, `native_cn1` 58,
`native_grch38` 42) are now `not_named`, with `gene_source` left empty. They are still counted in every summary table.
A gene is named only when it comes from GRCh37 (gene + GRCh37 position): 805 rows. `code/F_06_assemble.py` (`NAMED`)
was changed and steps 6–7 re-run. Only the `gene` and `gene_source` columns changed; the verdict counts are the same.
Backups of the earlier table, script and logs: `work/*.pre_unnamed_native.*`.
