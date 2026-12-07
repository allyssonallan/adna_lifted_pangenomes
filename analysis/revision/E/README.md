# Track E: CN1 chain validation, CN1-specific defer BED, HLA-DQA1 at the reference level

Referee concerns 5 and 7 (`referee_check_map.md`, section 1.1 row on concern 7, Track E in section 4).
Everything is in this folder. Existing BAMs, references, chains and the per-read arrays of the review checks are only read.
Outputs are prefixed `cn1_`, `dqa1_` or `E_`.

Status lines marked **[RESULT]** are filled in at the end; see "Results and verdicts".

## Environments and versions

| Tool | Version | Where |
|---|---|---|
| gargammel (fragSim, deamSim, adptSim), ART art_illumina | 1.1.4, 2016.06.05 | `~/.claude-science/conda/envs/gargammel` (the env used for S1) |
| AdapterRemoval | 2.3.4 | `envs/leviosam` |
| bwa | 0.7.18-r1243 | `envs/leviosam` |
| samtools, bedtools | 1.21, 2.31.1 | `envs/leviosam` |
| leviosam2 | 0.5.0 | `envs/leviosam` |
| minimap2 | 2.28-r1209 | `envs/leviosam` |
| mafft | as in `envs/leviosam` | |
| python, pysam, numpy, pandas | 3.11, 0.22.1, 1.26.4, 2.3.3 | `envs/leviosam` |
| **GenMap** | **1.3.0** | **new env `E/envs/genmap`** (bioconda; `CONDA_SOLVER=classic conda create -p envs/genmap -c conda-forge -c bioconda genmap=1.3.0`; not in the repository env specs, no existing env had it) |

## Session log and restart

* Session 1 (4 Dec 2026, 14:20-14:50): steps 0-4 below were written and started. The session exited; every
  background job died. The RAM disk (`/dev/shm`) was emptied at the same time (the simulated FASTQs, which had been kept
  there, were lost).
* Session 2 (5 Dec 2026, restart). Inventory:
  * Complete and trusted: `truth/tiles_{hs37d5,grch38}.paf.gz` (minimap2 exit status 0 in the `time -v` log; `gzip -t` OK),
    `dqa1/` (script finished, exit 0), `sim/genome/` inputs, `sim/inputs/`, `sim/pack_ro/` (copy of the region pack).
  * Truncated, deleted and redone: the four GenMap indexes (logs stop at "Create fwd Index"), the per-read truth
    projections in `sim/score/` (made from FASTQs that no longer exist), all of `/dev/shm`.
  * Changes made at restart: every long job is launched with `setsid nohup ... < /dev/null &`; nothing is kept on the RAM
    disk any more (simulation and mapping work on disk in `sim/work` and `sim/bams`, inside `io_slot.sh`); mapping runs
    samse on 500k-read chunks in parallel (single-threaded samse was the bottleneck in session 1).
* Coordinator note (5 Dec): systemd-logind wipes `/dev/shm` when the user's last login session ends (RemoveIPC=yes,
  Linger=no). Checked: no running or queued job of this track expects files there. `scripts/E_real_lift.sh` was patched
  before any real-library lift had started (the queued driver re-reads it per library, so no restart was needed): its
  scratch is now `E/tmp/E_lift/<lib>.<arm>` on the pool (committed/deferred BAMs, deleted after extraction).
  The obsolete session-1 helper `scripts/E_sim_map_all.sh` (read FASTQs from `/dev/shm`) was deleted; the simulation
  and mapping (`E_sim_run.sh`, `E_sim_map.sh`, `E_sim_pipeline.sh`) already work on the pool. No script uses `/dev/shm`.
* **Restart (5 Dec 2026, second).** The Claude app restarted at ~16:40 and killed every job of session 2 (they ran in the
  app's cgroup; `setsid nohup` does not leave it). Inventory at 16:50:
  * Kept (complete, unchanged since session 1/2): `truth/tiles_{hs37d5,grch38}.paf.gz`, `dqa1/`, `sim/genome/`, `sim/inputs/`, `sim/pack_ro/`.
  * Deleted as incomplete: the four GenMap indexes in `defer/genmap_idx/` (all four logs stop at "Create bwd Index ...";
    no reverse index files), the half-written lift `tmp/E_lift/Enoque65.cn1std_to_hs37d5/` (committed/deferred/unliftable
    BAMs still being written at 16:38; no array had been written). Old session-2 logs moved to `logs/old_session2/`.
  * Never started in session 2: the simulation (`sim/fastq/` and `sim/score/` empty; both `E_sim_pipeline.sh` runs were still
    waiting for an io slot when killed), so nothing to keep from it.
  * Script changes before relaunch: outputs are written as `.partial` and renamed when complete (`E_genmap_index.sh` builds
    `<label>.partial/` and writes `<label>.done`; `E_genmap_map.sh`, `E_real_lift.sh`/`E_real_extract.py`, `E_bam_extract.py`,
    `E_truth_project.py`, `E_defer_build.sh`); `E_real_extract.py` now stores the 5' position of reverse reads as
    `reference_end` (as in the review-check `extract.py`; it stored `reference_end - 1`; no array had been written with it);
    new wrappers `E_genmap_all.sh` (index + map k100 e1), `E_sim_both.sh` (both profiles in one unit, at most one io slot
    at a time; truth projections run without a slot while the next profile maps), `E_defer_all.sh` (BED builds + comparison),
    `E_defer_compare.py`, `E_real_validate.py`.
  * Decision outside the plan: the array-route validation uses Lindo125 and Lindo300 instead of Enoque65 and Lindo300
    (Enoque65 is the largest CN1 BAM, 10 GB, ~45 min per lift; the check is of lift mechanics, not of the library).
  * Relaunched with `revision_tracks/_maint/launch.sh` (systemd user units, logs in `revision_tracks/_logs/<name>.log`),
    all from `revision_tracks/E`:
    ```
    X=/home/test1/adna_clinical/leviosam2_experiments
    launch.sh E-genmap-cn1    scripts/E_genmap_all.sh cn1    $X/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa 24
    launch.sh E-genmap-chm13  scripts/E_genmap_all.sh chm13  $X/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa 24
    launch.sh E-genmap-hs37d5 scripts/E_genmap_all.sh hs37d5 $X/refs/hs37d5/hs37d5.fa 24
    launch.sh E-genmap-grch38 scripts/E_genmap_all.sh grch38 $X/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna 24
    launch.sh E-sim           scripts/E_sim_both.sh                 # BAM/FASTQ steps inside io_slot.sh
    launch.sh E-real-q1       scripts/E_real_queue1.sh              # each library lift inside io_slot.sh
    ```
    launch.sh E-stage2        scripts/E_stage2.sh     # waits for GenMap -> E_defer_all.sh -> waits for E-sim -> sim arms cn1d/cn1offd (io_slot) -> E_sim_score.sh x2 (io_slot) -> E_summarize_sim.py
    launch.sh E-real-q2       scripts/E_real_queue2.sh # waits for the CN1-specific BEDs -> cn1d_to_hs37d5 and cn1d_to_grch38 on 24 libraries, smallest CN1 BAM first (io_slot)
    ```
    (GenMap index/map read only FASTA and are CPU/RAM-bound, so they run outside the io slots, as in session 2.)
    Afterwards (run 7 Dec, see below): `python3 scripts/E_real_validate.py cn1_real_route_validation.tsv Lindo125 Lindo300` and
    `python3 scripts/E_real_summarize.py` (envs/leviosam python). Progress at hand-back (17:25): both simulations done
    (user 5,498,828 and untreated 5,489,521 reads after AdapterRemoval; session 1: 5,498,852 and 5,489,584, so the ART
    step is not fully seeded), user mapping running in an io slot, GenMap indexes building, real lifts waiting for a slot.

* **Coordinator, 7 Dec 2026: simulated-read arm redone.** `rt-E-sim` had ended rc=1 on 5 Dec 17:33 (`MAP_FAILED user`), so
  `rt-E-stage2` stopped after the defer BEDs (`SIM_UNIT_FAILED`, 18:40) and the chain validation on reads of known CN1 origin
  was never scored. Two bugs in `scripts/E_sim_map.sh`: the chunk clean-up `rm -f $B/c*.$r.bam` also matched the merged
  `cn1sim_<profile>.<ref>.bam` (names start with "c"), so all three mapped BAMs were deleted right after merging; and the lift
  step's `ln -sf $S.cn1.bam $B/$S.$1.bam` replaced the CN1 BAM by a link to itself when the label was `cn1` (leviosam2 then
  failed with "Too many levels of symbolic links" and crashed). Fixed (globs now `c[0-9][0-9].$r.bam`; no link for label
  `cn1`; old copy `_backups/E_sim_map.sh.pre_glob_fix`). The failed run's leftovers (indexes, flagstats, `.done` markers) are
  in `_backups/cn1sim_user_failed_5dec/`. Simulated FASTQs, truth tables and truth projections were complete and are reused.
  Relaunched from `revision_tracks/E`: `launch.sh E-stage3 scripts/E_stage3.sh` (map + all six lift arms per profile,
  score, `E_summarize_sim.py`). The real-library lifts use `E_real_lift.sh` and were not affected.
* Real-library finishing steps run 7 Dec as unit `rt-E-finish` (`E_real_validate.py ... Lindo125 Lindo300`, then
  `E_real_summarize.py`). Array-route validation: the re-run route reproduces the original `cn1_to_hs37d5` confident set read
  for read (Lindo125 1,096,082 and Lindo300 25,316,420 reads; 0 re-run-only, 0 original-only, same position and MAPQ for all).

## 0. Inputs prepared

```
samtools faidx CN1v1.0.1_maskedY_rCRS.fa chr1..chr22 chrX chrY > sim/genome/cn1_nuclear.fa      # CN1 nuclear, maskedY (as used for mapping)
CN1 CDS (region pack cn1/strata/cds.bed, CN1 v1.0.1 GRCh38-projected Liftoff GFF) +-100 bp, merged, chrM dropped
  -> sim/genome/cn1_cds100.bed (172,433 windows, 71.7 Mb) -> bedtools getfasta -> sim/genome/cn1_exome_windows.fa (names <ctg>.w<start0>)
sim/inputs/: len_freq_user.tsv, len_freq_untreated.tsv, misincorporation.{Lindo300,Enoque65}.txt   (copied from analysis/simulation/inputs)
```

## 1. CN1 chain validation with reads of known CN1 origin

### 1a. Simulation (`scripts/E_garg_chain_cn1.sh`, `scripts/E_truth_cn1.py`, `scripts/E_sim_run.sh`)

Same simulator chain and profiles as S1 (`analysis/simulation/sim/21_gargammel_chain.sh`, `22_garg_truth.py`):
fragSim (empirical lengths) -> deamSim `-mapdamage <misincorporation.txt> double` -> adptSim (125 bp, TruSeq adapter with
6-nt index) -> art_illumina HS25 amplicon mode -> AdapterRemoval `--trimns --trimqualities --minquality 20 --minlength 30`.
Deviations from S1: the source genome is CN1 v1.0.1 (haploid 'combine' assembly, nuclear chromosomes, maskedY) instead of
the hs37d5-based diploid donor; the capture-like set is cut from CN1 CDS +-100 bp windows; only the damaged branch was
simulated (no no-damage control); 4.0 M genome-wide + 1.5 M capture-like fragments per profile (S1: 6 M + 2 M); seeds
20261204 + slice. Profiles: exome-like = Lindo300 lengths and damage; untreated = Enoque65 lengths and damage.
Truth = CN1 interval of the trimmed read (offset of the trimmed read in the ART read, as in `22_garg_truth.py`).
Check on a 2,500-read test: read vs CN1 at the truth interval, mismatch rate 0.36% (deamination + ART errors).

### 1b. Mapping and lift (`scripts/E_sim_map.sh`; wrapper `scripts/04_leviosam2_adna.sh` = unchanged copy of the project script)

```
bwa aln -t <n> -l 32 -n 0.01 -o 2 <ref> chunk.fq.gz ; bwa samse | samtools sort       # CN1, hs37d5, GRCh38 (seed 32 as in S1)
SRC=cn1    SEED=32 04_leviosam2_adna.sh <S> <S>.cn1.bam cn1-hs37d5.selfbuilt.clft hs37d5.fa hs37d5 <commit_source> <defer_target> <dir> 25 5 40
SRC=cn1    SEED=32 04_leviosam2_adna.sh ... cn1-grch38.selfbuilt ...  grch38
SRC=cn1off SEED=32 04_leviosam2_adna.sh ... cn1-grch38.official ...   grch38      # published CRGD v1.0 chain (task 2)
(+ arms with the CN1-specific defer BED, section 3)
```

### 1c. Truth on the GRC targets (`scripts/E_make_tiles.py`, `scripts/E_tiles_align.sh`, `scripts/E_truth_project.py`)

The lift is scored against the true homologous GRC position of each read's CN1 source interval, under three definitions:

* **ind (primary, independent of both chains).** CN1 nuclear sequence cut into 2-kb tiles every 1 kb (3,096,097 tiles;
  tiles with >10% N skipped), each aligned to the target with `minimap2 -x asm5 -c --secondary=no` (one best hit per tile).
  Each read is assigned to the tile in which it is most central (>= ~440 bp flank each side); both read ends are projected
  through that tile's CIGAR. Defined only if the tile alignment is primary with MAPQ >= 20 and both ends fall in aligned
  columns. Tiles with MAPQ >= 20: 2,966,632 (hs37d5), 2,902,627 (GRCh38). No chaining across tiles, no netting.
* **self.** Projection through the self-built chain that the lift itself uses (both ends in ungapped blocks of one chain).
  This measures the lift mechanics (commit/defer, re-alignment of deferred reads), not the chain.
* **official.** Projection through the published CRGD v1.0 chain (GRCh38 only; CN1 chr15 not covered, see `06_prepare_cn1.sh`).

For all three: both ends on the same contig, projected span within 20 bp of the read span (as for the S1 GRCh38 truth).
A read is **correct** if its primary record is on the true contig with POS within 10 bp of the leftmost base of the
projected interval (T10/levioSAM2 definition); **confident** = MAPQ >= 25. Reads whose truth is undefined under a
definition (no unique homologue) are counted separately (`conf_no_truth`).

### 1d. Scoring (`scripts/E_bam_extract.py`, `scripts/E_score.py`)

Strata: target-side GIAB strata of the region pack (by the truth interval: ind if defined, else self), the current and
the new defer BEDs, CN1-side classes (CN1 CDS, CN1 MHC, CN1 regions absent from the target = commit-source BEDs),
read set, read length, and truth classes (ind/self agree or disagree, no homologue). Native CN1 mapping is scored
against the CN1 truth directly.

## 2. Published v1.0 chain versus the self-built chain

Simulation: arm `cn1off_to_grch38` above, same reads. Real libraries: `scripts/E_real_driver.sh`, `scripts/E_real_lift.sh`,
`scripts/E_real_extract.py`: leviosam2 lift of each library's existing CN1 BAM with the project commit rules into a scratch
directory, keeping only per-read arrays (committed confident records + names of deferred reads); the final record of a
deferred read is its direct-target record, exactly as in the wrapper. Validated against the original arrays on two
libraries with the original chain and defer BED (arm `cn1std_to_hs37d5`).

## 3. CN1-specific defer BED

* The current CN1 defer BEDs are byte-identical to the CHM13 ones (md5 `dce31e3d...` hs37d5, `0c734cd0...` GRCh38;
  `scripts/06_prepare_cn1.sh` copies `chm13v2-*.defer_target.bed`, i.e. levioSAM2-experiments
  `chm13v2-{hg19,grch38}-lt0.98-map_reduction_k100_e0.01.bed`). They are inherited from CHM13.
* Recipe (levioSAM2 Methods, Chen et al. 2024, PMC11610747: "GenMap ... 100-mers and a 0.01 mismatch-rate tolerance ...
  uniquely mappable regions in the source reference ... lift them to the target ... overlap these lifted unique regions
  with the low-mappability regions in the target"): `scripts/E_genmap_index.sh`, `E_genmap_map.sh` (k=100, e=1, both
  strands), `E_chain_blocks.py`, `E_defer_build.sh` (source mappability >= 0.98 lifted through the ungapped chain blocks;
  target mappability < 0.98; intersection, merged). The generation script of the levioSAM2 BEDs is not public, so the
  recipe is first checked by rebuilding the CHM13 BEDs and comparing them with the shipped ones.
* Decomposition: `scripts/E_join_lift.py` (logic of `analysis/review_checks/code/join_lift.py` / `join_lift_sym.py`).

## 4. HLA-DQA1 (`scripts/E_dqa1.py`; outputs in `dqa1/`)

GRCh38 window chr6:32,627,000-32,652,000 (HLA-DQA1, MANE ENST00000343139.11, GENCODE v35) and the HLA-DQA2 window
chr6:32,736,000-32,752,000 aligned to a chr6 window of hs37d5, CHM13v2.0 and CN1 v1.0.1 (`minimap2 -x asm20 -c --cs=long
--secondary=no`); the cs string gives a base map used to project exons, CDS and the nine sites; CDS sequences, proteins,
differences, mafft alignments. Reference level only: no reads are typed, no individual is genotyped.

## Results and verdicts

### Verdicts (coordinator, 7 Dec 2026; simulated arm from `rt-E-stage3`, real arm from `rt-E-summarize-par`)

Truth below is the chain-independent one (`ind`: 2-kb CN1 tiles aligned to the target with minimap2 asm5) unless stated.
"Newly confident" = MAPQ >= 25 after the lift but not after direct mapping of the same reads; "net" = lifted minus direct
count of correct (or incorrect) confident placements. Reads: 5,498,828 (exome-like, Lindo300 profile) and 5,489,521
(untreated, Enoque65 profile) reads of known CN1 v1.0.1 origin.

**1. The self-built chains are not a source of misplacement.** With the current (CHM13-derived) deferral BED, the CN1 lift
to hs37d5 placed newly confident reads outside GIAB difficult regions with 0.08% (USER) and 0.10% (untreated) incorrect,
and its net effect there was +4,257 / +7,738 correct and -15 / -24 incorrect, i.e. fewer misplacements than direct
hs37d5 mapping of the same reads. Into GRCh38 (no decoy) the whole-genome net change was +2,635 correct / -78 incorrect
(USER) and +7,865 / +39 (untreated); sensitivity 92.21% vs 92.16% direct (USER). The net loss of correct placements into
hs37d5 over all reads (-20,781 USER, -6,466 untreated) is not in the GIAB-stratified chromosomal sequence (both
notdifficult and alldifficult gain) and matches the decoy loss located on the hs37d5 decoy contig in Track C (the E
score tables have no contig stratum, so this attribution is by elimination).

**2. Misplacement in duplications comes from the deferral regions.** In segmental duplications 10.8% (USER) / 8.4%
(untreated) of newly confident reads were wrong and the confident-read error rate rose from 0.856% (direct) to 1.177%
(USER). With the CN1-specific deferral BED (`cn1d`) the wrong share fell to 2.6% / 3.7% and the segmental-duplication
error rate returned to 0.859% (direct level), at the cost of part of the correct gain (all difficult regions: 4,035
instead of 5,927 newly confident correct reads, USER). Genome-wide error rate of confident reads (hs37d5, USER): direct
0.130%, current BED 0.078%, CN1-specific BED 0.057%.

**3. Published v1.0 chain vs self-built chain.** On reads whose homologue the published chain defines, the two chains
behave alike under the independent truth (USER: 9,069 / 343 vs 9,063 / 397 newly confident correct / incorrect;
untreated 11,619 / 214 vs 11,600 / 272). The published chain loses sensitivity overall (USER 87.06% vs 92.21%; untreated
80.89% vs 85.64%) only because it has no block for 9.7% of the simulated reads (CN1 chr15, dropped because its length
differs between v1.0 and v1.0.1, chrM and other gaps; self-built chain: 2.6%): 272,004 (USER) and 249,056 (untreated)
correctly placed reads are lost there.

**4. The deferral-BED recipe does not reproduce the shipped files.** Rebuilding the CHM13 BEDs with the published recipe
(GenMap k100 e1, source mappability >= 0.98 lifted, target < 0.98) gives 9.8 Mb (hs37d5) and 9.3 Mb (GRCh38) on
chr1-22,X,Y against 29.1 Mb and 49.0 Mb shipped; 68-69% of the rebuilt bases lie in the shipped BED, which they cover
only 23% / 13%. The CN1-specific BEDs are built with the same recipe (11.0 Mb hs37d5, 10.4 Mb GRCh38 self-built chain,
8.6 Mb official chain) and overlap the current BED by 40% / 38% of their bases. Result 2 therefore compares two
deferral sets that differ in source assembly and in size; it shows that a CN1-derived set removes the
segmental-duplication misplacements of CN1-origin reads, not that the shipped CHM13 set is wrong for CHM13.

**5. HLA-DQA1 (reference level).** CN1 v1.0.1 DQA1 CDS = GRCh38 = GRCh37 (765 bp, 0 differences; 1 UTR mismatch in
1,574 exon bases); all nine Lindo 2016 sites carry the GRCh37 base on CN1. CHM13: 46 CDS differences (29 amino acids in
the protein alignment) and the other base at 7 of 9 sites. The current deferral BED covers 762 of 765 CDS bases and all
nine sites in both GRC builds, so every lifted read in DQA1 is deferred and takes its direct GRC record: lifted counts
equal direct counts by construction, native CN1 equals GRCh37 because the sequence is the same, and only native CHM13
(another haplotype) differs. Not a data-join artefact. The CN1-specific BED covers no DQA1 base; DQA1 counts under it
were not computed.

**6. Real libraries (24).** Array route validated read for read (Lindo125 1,096,082 and Lindo300 25,316,420 confident
reads; 0 discordant; the re-run `cn1std_to_hs37d5` arm reproduces the original pooled numbers exactly). Pooled over 24
libraries (`cn1_real_lift_decomposition_pooled.tsv`; per library in `..._by_library.tsv`):

| Lift | Net confident reads vs direct | Net after symmetric filter | Libraries net > 0 | Libraries net_sym > 0 |
|---|---|---|---|---|
| CN1 -> GRCh37, original (CHM13-derived) deferral | +2,823,015 | +134,382 | 24 | 19 |
| CN1 -> GRCh37, CN1-derived deferral | +55,939 | -477,806 | 16 | 3 |
| CN1 -> GRCh38, original deferral | +2,509,412 | -163 | 23 | 15 |
| CN1 -> GRCh38, CN1-derived deferral | -55,873 | -392,038 | 11 | 4 |
| CN1 -> GRCh38, published v1.0 chain, original deferral | -53,139,989 | -55,215,632 | 0 | 0 |

* With CN1-derived deferral regions, 3,086,771 of the 4,683,673 reads confident only after the original GRCh37 lift (65.9%)
  and 2,885,458 of 4,392,609 for GRCh38 (65.7%) fall in deferred regions and keep their direct record; reads confident only
  after direct mapping are unchanged (1,860,658 and 1,883,197). The lift's gain over direct mapping therefore disappears
  (net within +-0.005% of 1.1 billion confident reads) and becomes a small loss after the symmetric filter.
* The reads lost from the gain were mostly ambiguous: the share of lift-only reads that no other reference places
  confidently fell from 63.0% to 41.5% (GRCh37) and from 68.1% to 44.7% (GRCh38).
* The published v1.0 chain leaves 129.7 million of 1,169 million committed reads (11.1%) without a lift (CN1 chr15 and
  other sequence without blocks), and 57.0 million reads are confident only after direct mapping; it lost reads in all 24
  libraries, as the simulation predicted.

Verdict: on real data the CN1 lift's net gain in confident reads lies almost entirely in regions that CN1's own
mappability marks for deferral. With CN1-derived regions the lift is equivalent to direct mapping (no gain, slight loss
after the filter). This supports the paper's reading that the CN1 gain consists of reads in difficult, duplicated
sequence and is not usable new data; it does not show an improvement from CN1-derived regions beyond removing that gain.

**What the paper may say.** The CN1 chains do not explain the CN1-lift misplacements: on reads of CN1 origin the
self-built chain lifts with <= 0.1% wrong newly confident reads outside difficult regions and performs like the
published chain where both have blocks. The misplacements in segmental duplications follow from deferral regions
derived from CHM13; CN1-derived regions bring the error rate there back to direct mapping in simulation. HLA-DQA1
identity between direct, lifted and native-CN1 counts is explained by sequence identity plus deferral. On real libraries CN1-derived regions remove the CN1 lift's net gain (section 6). Not supported:
that CN1-derived regions improve the GRCh37-donor simulation (S1) or add usable reads on real data; the
recipe-built BEDs are not equivalent to the shipped ones.

---


**Interim (17:25, 5 Dec, second restart; the jobs are still running).** HLA-DQA1 (concern 7), reference level only,
from `dqa1/` and the new `dqa1_defer_bed_overlap.tsv`:
* The CN1 v1.0.1 DQA1 CDS (765 bp) is identical to GRCh38 and GRCh37 (0 differences, 0 amino acids), with 1 mismatch
  in 1,574 exon bases (UTR, GRCh38 chr6:32643170) and 5 in exons +-100 bp. All nine sites carry the same base on CN1 as on
  GRCh37/GRCh38. CHM13 differs: 46 CDS differences including a 3-bp deletion, 29 amino acids, other base at 7 of 9 sites.
* The current defer-target BED (the CHM13 copy that all CN1 lifts use) covers 762 of 765 DQA1 CDS bp (99.6%), all nine
  sites and 2,456 of 2,541 bp of the exons +-100 bp, on both GRCh38 and GRCh37; the CN1 commit-source BED does not cover CN1
  DQA1. Any read lifted into DQA1 is therefore deferred and its final record is its direct GRC record: the lifted
  confident counts equal the direct counts by construction. Native CN1 gives the same counts because its DQA1 sequence
  equals GRCh37's. Only native CHM13, whose DQA1 is a different haplotype, differs. This is the sequence-level
  explanation asked for in check-map row 25; it is not a data-join artefact.
* **Track H addendum (7 Dec 2026).** `dqa1_defer_bed_overlap.tsv` now also has the GRCh37 rows for the CDS and the nine
  sites: the GRCh38 MANE CDS and the nine sites were projected to hs37d5 by the constant offset of the nine sites
  (−32,223 bp in this window); the shipped (CHM13-derived) BED covers 762 of 765 CDS bases and 9 of 9 sites, as on GRCh38.

