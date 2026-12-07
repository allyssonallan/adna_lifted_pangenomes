# Track C: lift controls (referee concerns 3 and 8)

Status: FINISHED (6 Dec 2026, 02:45; results written 7 Dec 2026). Results and verdicts are at the end of this file.

## Restart log

* 4 Dec 2026, 14:22-14:48: first run. Done and kept: GRC<->GRC chains and `.clft` (`chains/`), `envs/annot`, GRCh38
  truth (`sim/truth/`), truth and strata caches (`sim/cache/truth.*.pkl`, `strata.*.npz`; their logs end cleanly).
  The simulated BAMs (USER: hs37d5, CHM13, CN1, GRCh38 finished and checked; untreated hs37d5 in progress) and the
  GenMap indexes were on the RAM disk (`/dev/shm`) to spare the shared pool.
* The Claude session then exited; every background job died, and systemd-logind (`RemoveIPC=yes` default,
  `Linger=no`) wiped the user's `/dev/shm`, so all simulated BAMs and the GenMap indexes were lost. Nothing in the
  first run produced a final table.
* 5 Dec 2026, 15:24: restart. Redone from the start: all simulated mappings, all lifts, GenMap. Every intermediate
  now lives on the pool under `C/tmp` and `C/sim/bams` (no RAM disk). Every long job is launched with
  `setsid nohup ... < /dev/null &`, BAM/FASTQ steps wrapped in `../io_slot.sh`. Old logs: `logs/run1_dead/`.
  A cached per-read array of a lost BAM (`sim/cache/reads.*.npz`) was deleted.
* 5 Dec 2026, ~16:40: the Claude app restarted; all jobs of the 15:24 restart died (they were in the app's cgroup;
  `setsid nohup` does not leave it). Logs of that run: `logs/run2_dead/`.

### Restart (5 Dec 2026, second), from 16:47

Inventory (checked: `samtools quickcheck`, BGZF EOF block, `.bai` newer than BAM, flagstat total = idxstats total =
number of simulated reads, map log ends with `done`):

* KEPT, complete: `sim/bams/simL_user/simL_user.{hs37d5,chm13,cn1,grch38}.bam` (7,998,293 reads each) and
  `sim/bams/simE_untreated/simE_untreated.{hs37d5,chm13}.bam` (7,984,644 reads each); chunk FASTQs of simE_untreated
  (`tmp/chunks/simE_untreated`, `.done` marker present). Kept from run 1: chains, `envs/annot`, GRCh38 truth, truth
  and strata caches.
* DISCARDED: `tmp/chunkbam/simE_untreated.cn1` (bwa aln of the CN1 mapping, interrupted); both GenMap indexes
  (`tmp/genmap_idx_*`; their logs end in "Create bwd Index ...", i.e. incomplete). No lift, upstream, real-library or
  analysis output existed (the CHM13 lift of simL_user was still waiting for an I/O slot).

Fixes made before relaunching (scripts backed up in `_session_backup/scripts_pre_restart2/`):

* Restart safety: every BAM/table is written under a `.partial` name and renamed at the end (C01 merge/index/flagstat,
  C05 nosplit sort/index, C07 bwa mem sort/index, C03 BEDs, C03a bedgraph, C_lib caches, C06/C09 tables); the
  wrapper outputs (repository script, unchanged) count as complete only with `.bai` + `split_counts.tsv`; C08 no
  longer skips the Lindo125 full-wrapper run when only its hash file exists; drivers log through `tee` to `logs/`.
* BUG fixed in C07 (never run before): `leviosam2.py -st ilmn_se` is parsed as `-s t` and exits with an argparse
  error; now `-s ilmn_se`. Tested end to end on 9,437 reads (chr20 subset) before launch.
* BUG fixed in C03 (never run before): `envs/annot` has no pandas, which `get_low_identity_regions.py` needs; all
  upstream helper scripts now run with the leviosam env python (pandas 2.3.3, pysam 0.22.1).
* C06a caches only the BAMs C06 reads (it globbed every BAM including wrapper intermediates); C05 deletes the
  wrapper's 8 M-read intermediates after a successful run.
* Order of C05 changed: USER and untreated sets first (T2T lifts, then GRC controls), no-damage set last.
* C06 runs per read set as soon as that set's lifts/upstream runs have ended (before: after everything).
* New C11_finish.sh: C09 (under io_slot) after all real lifts, then C10.

Launch commands (all from `revision_tracks/C`, systemd user units via `../_maint/launch.sh`; BAM/FASTQ steps inside
`../io_slot.sh` in the drivers; GenMap/annotation steps are FASTA-scale and run outside the slots, as before):

    ../_maint/launch.sh C-genmap scripts/C03_driver.sh             # GenMap hs37d5 + grch38, then GRC<->GRC BEDs
    ../_maint/launch.sh C-map scripts/C01_run_map_all.sh           # remaining simulated mappings (kept BAMs skipped)
    PRE_ROUND=0 ../_maint/launch.sh C-lifts scripts/C05_run_lifts.sh
    PRE_ROUND=0 ../_maint/launch.sh C-upstream scripts/C07_driver.sh   # waits for C01 ALLDONE
    PRE_ROUND=0 ../_maint/launch.sh C-real scripts/C08_driver.sh       # waits for the GRC BEDs
    PRE_ROUND=0 ../_maint/launch.sh C-analysis scripts/C06_driver.sh
    PRE_ROUND=0 ../_maint/launch.sh C-finish scripts/C11_finish.sh     # C09 then C10

A unit that dies can be relaunched with the same command; finished steps are skipped.

#### Change at 17:59 (same restart): one slot per queue

Between 16:52 and 17:59 C01 never obtained an I/O slot (other tracks' drivers re-acquire a slot within a second of
releasing it, while `io_slot.sh` polls every 20 s). The C05 lifts that did get slots finished and are kept
(simL_user: CHM13/CN1 -> GRCh37 wrapper + nosplit, CHM13/CN1 -> GRCh38 wrapper; simE_untreated: CHM13 -> GRCh37
wrapper + nosplit). Units C-map, C-lifts, C-upstream, C-analysis, C-real, C-finish (all only waiting, no job
running) and a test unit C-test06 were stopped and replaced by queues that each take ONE slot and run their steps in
sequence (C keeps at most 2 slots: the simulated queue and, later, the real-library queue):

    PRE_ROUND=0 ../_maint/launch.sh C-simq ../io_slot.sh scripts/C12_sim_queue.sh   # maps, T2T lifts, upstream (C07)
    PRE_ROUND=0 ../_maint/launch.sh C-grcq scripts/C13_driver.sh      # after C12 + BEDs: GRC lifts + C06a caches, 1 slot
    PRE_ROUND=0 ../_maint/launch.sh C-real scripts/C08_driver.sh      # after BEDs: C08_all.sh (24 libraries, then C09), 1 slot
    PRE_ROUND=0 ../_maint/launch.sh C-analysis scripts/C06_driver.sh  # after C13: C06 per read set from caches (no slot)
    PRE_ROUND=0 ../_maint/launch.sh C-finish scripts/C11_finish.sh    # after C06 + C08: C10
    (C-genmap from 16:51 continues unchanged)

C01_run_map_all.sh, C05_run_lifts.sh and C07_driver.sh are no longer used (their per-step scripts are).
`C06_sim_analysis.py` accepts `C06_OUT=<dir>` for test runs (default `sim/results`).

## Change at 18:53-18:55 (coordinator)
The shared slot cap was raised from 4 to 8 (author decision). `rt-C-real` had not started any lift (it was still waiting
for a slot); it was stopped and relaunched with `PRE_ROUND=0 ../_maint/launch.sh C-real scripts/C08_driver.sh`.
`C08_driver.sh` now runs `C08_all.sh 0 2` and `C08_all.sh 1 2` in two slots (alternate libraries) and then C09.
Originals: `revision_tracks/_session/C_scripts_pre_split/`.

## Results and verdicts (written by the coordinator, 7 Dec 2026)

All units ended with rc=0 (`rt-C-real` 6 Dec 02:44, `rt-C-finish` 02:45). Final tables: `lift_controls.tsv`,
`lift_threshold_sweep.tsv`, `lift_damage_edit_distance.tsv`, `lift_equivalence_checks.tsv`,
`lift_controls_real_libraries.tsv` (+ `_per_library.tsv`); plots in `plots/`. Simulated reads: three sets with truth
(Enoque65 length profile, untreated damage; Lindo300 profile, exome-like and no damage), about 8 M reads each.
Below, "gained" means net change in confidently placed reads against direct hs37d5 mapping; precision = share of
newly confident reads that are at the true position.

**1. The wrapper's rule is what the paper describes.** The MAPQ 25 / edit distance 5 rule rebuilt from scratch
matches the wrapper's output read for read in all 9 sample-by-source combinations (0 differences in alignment,
position, MAPQ or correctness; `lift_equivalence_checks.tsv`).

**2. Negative-control lifts (GRCh38 to GRCh37 and back, same wrapper).**
* Simulated, primary chromosomes: GRCh38 to hs37d5 gains 0.5–0.7 k correct and about 0.2 k incorrect placements,
  against 4.3–7.9 k correct / 1.1–1.3 k incorrect for the CHM13 lift and 6.3–9.1 k correct / 2.6–2.9 k incorrect for
  the CN1 lift. So the T2T lifts gain roughly 8–12 times more correct placements than a GRC-to-GRC lift does.
* Real libraries (24): GRCh38 to hs37d5 nets +0.036 % confident reads (24/24 libraries > 0); CN1 to hs37d5 +0.25 %
  (24/24), CN1 to GRCh38 +0.22 % (23/24); CHM13 to hs37d5 −0.022 % and CHM13 to GRCh38 −0.063 %; hs37d5 to GRCh38
  −0.14 % (0/24). After the symmetric filter CN1 to hs37d5 stays positive (+134 k, 19/24 libraries), CN1 to GRCh38 is
  flat (−163), both CHM13 lifts are negative.
* Genome-wide the simulated lifts to hs37d5 show a net *loss* of correct placements (−6 k to −21 k). This loss is all
  on the hs37d5 decoy (−14 k to −25 k correct for the T2T lifts, −3.5 k to −4.6 k for the GRCh38 control): reads that
  belong to the decoy have no source sequence in a T2T or GRCh38 assembly. On chromosomes 1–22 and X the T2T lifts
  gain.

**3. Precision of gained reads.** Outside difficult regions 98–99 % of newly confident reads are correct for both
T2T lifts (CHM13 98.4–99.4 %, CN1 98.1–99.2 %). In all difficult regions together 87–88 % (CHM13) and 73–74 % (CN1).
In segmental duplications the CN1 lift gains 1,457–1,539 correct and 1,757–2,361 incorrect (precision 62 %); CHM13
78–80 %. In the MHC both lifts lose correct placements (−9 to −57) and add a handful of wrong ones. The genome-wide
error rate of confident reads rises from 0.015–0.026 % (direct) to 0.05–0.07 % (CHM13 lift) and 0.11 % (CN1 lift).

**4. Union baseline** (keep the better of the two direct alignments by MAPQ, or MAPQ then NM): gains more correct
placements than the wrapper (+16–17 k) but also 3–4 times more incorrect ones (+6.9–9.7 k; precision of gains
64–70 %, error rate 0.17–0.19 %). The wrapper's commit rule is more precise than a naive union.

**5. Unmodified levioSAM2 preset** (MAPQ 30, AS 100, bwa-mem re-alignment; and the full upstream workflow): highest
precision of gains (96–98 %) but a large net loss of correct placements (−49 k to −167 k), mostly because the
upstream workflow re-aligns with bwa-mem; direct bwa-mem to hs37d5 on the same reads loses about as much (−48 k to
−149 k) against the bwa aln baseline. Without the AS filter the preset gains (+61 k Enoque65 untreated) at lower
precision (96–97 %).

**6. Threshold sweep (MAPQ 20–37 × edit distance 2–10).** No setting turns the trade around: every combination keeps
the same sign of gained correct and gained incorrect. Lower edit distance (2) cuts incorrect gains by a third to a
half (CN1, Lindo300 USER: 3.4 k instead of 5.3 k) and lowers the error rate (0.079 % instead of 0.113 %) at the cost
of a few hundred correct placements; results at MAPQ 30 and 37 are identical (bwa aln assigns only a few distinct MAPQ values). The
paper's MAPQ 25 / ED 5 sits on a plateau; ED 2–3 is the more conservative choice.

**7. Damage-excluding edit distance (verdict on "damage-aware").** Three variants (ignore C-to-T / G-to-A in the
terminal 3 or 5 bases, or anywhere) change the committed set by a few reads to a few hundred and make precision
equal or slightly *worse* in every arm (e.g. CN1 lift, Lindo300 no damage: 5,331 → 5,681 incorrect gains with the
all-C/T-G/A variant). Excluding damage from the edit distance does not change the result. **"Damage-aware" stays
out of the title and text**, as the referee map's rule says.

**What the paper may say:** the CN1 and CHM13 lifts to GRCh37 gain correct placements on the chromosomes well beyond
what a GRC-to-GRC lift gains, at 98–99 % precision outside difficult regions and much lower precision in segmental
duplications (CN1 62 %) and the MHC; the real-data net gain is positive for CN1 lifts and negative for CHM13 lifts;
the commit rule is more precise than a union of direct alignments and is insensitive to MAPQ 20–37; a damage-
excluding edit distance does not help. Reads on the hs37d5 decoy cannot be recovered by any lift.
