#!/usr/bin/env python3
"""Append the follow-up section to mhc_METHODS.md (idempotent). Usage: mhc_15_nodefer_methods.py <methods_md>"""
import sys
p = sys.argv[1]; base = open(p).read(); MARK = "\n## 12. Follow-up: re-lift of the CHM13 MHC reads without the defer-target BED"
if MARK in base: base = base[:base.index(MARK)]
SEC = MARK + r"""

Requested by the lead after the main result. Scripts: `mhc_11_nodefer_lift.sh`, `mhc_12_nodefer_metrics.py`, `mhc_13_nodefer_tables.py`,
`mhc_14_nodefer_report.py`. Scope: CHM13 only (not CN1), all 26 libraries, both GRC targets.

### 12.1 Re-lift

levioSAM2 0.5.0 (environment `leviosam`, unchanged) accepts the configuration; `-D` is an optional argument and was simply omitted. No
other lift-over tool was used. Per library and target:

```
IN = s1/win/<LIB>.chm13.win.bam          # every primary read of the CHM13 MHC window +/- 1 Mb, any MAPQ (set W)
leviosam2 lift -C R/chains_full/chm13v2-<tgt>.clft -a IN -p P -O bam -t 2 -m -f <target.fa> -G 0 \
               -S mapq:25 -S hdist:<H> -r R/chains_full/chm13v2-<tgt>.commit_source.bed          # no -D
```

* `nodefer_hd5`: H = 5 (the rules of `04_leviosam2_adna.sh`, minus the defer-target BED).
* `nodefer_hd15`: H = 15 (edit-distance rule relaxed). Chosen because the largest post-lift NM of a MAPQ >= 25 lifted read in the test
  library (Lindo470 -> GRCh38) was 14; at 15 no confident CHM13 MHC read is deferred for edit distance in any library.
* `ctrl_defer_hd5`: H = 5 **with** `-D R/chains_full/chm13v2-<tgt>.defer_target.bed` — a control that must reproduce the standard lifted arm.

levioSAM2 writes `P-committed.bam` (lifted records that pass the rules, plus reads in the commit-source BED, which are committed as
unmapped) and `P-deferred.bam` (source MAPQ < 25, post-lift NM > H, or unlifted: no chain block, or a lift that would change the CIGAR
under `-G 0`). Every W read gets a status (`<cfg>.status.tsv`): committed_lifted, committed_unliftable, deferred_lowMAPQ, deferred_hdist,
deferred_unlifted.

### 12.2 Assembly of the target-coordinate arm (window level)

Same logic as `04_leviosam2_adna.sh`: `samtools merge` of
1. the sorted committed records;
2. for every deferred read, its record in the direct-GRC BAM — taken from the direct **window** BAM (`s1/win/<LIB>.<tgt>.win.bam`,
   `samtools view -N`). A deferred read whose direct record is outside the target MHC +/- 1 Mb, or unmapped, is not carried; it cannot enter
   any MHC metric;
3. for reads that are **not** in W (CHM13 placed them outside its MHC window, or not at all), their record in the standard lifted arm
   (`samtools view -N ^W.names s1/win/<LIB>.chm13_to_<tgt>.win.bam`). The experiment therefore changes the treatment of the CHM13 MHC-window
   reads only.

Arms: `chm13_to_<tgt>_nodefer_hd5`, `_nodefer_hd15` (above), and `_nodefer_hd5_strict`, `_nodefer_hd15_strict`, in which
`deferred_unlifted` reads do **not** take their direct-GRC record (they stay unmapped) — the literal reading of "reads the chain cannot lift
stay unlifted". Lifted records keep the CHM13 MAPQ; direct records keep the GRC MAPQ.

**Validation.** (i) `ctrl_defer_hd5` equals the standard lifted arm in confident reads, deduplicated reads and bases >= 1x in 104/104
library x target x region rows (MHC, MHC CDS); the non-damage mismatch count differs by 1 in 5 rows (ties between equally scored duplicates
resolved by input order). (ii) No read name occurs twice in any of the 260 arm BAMs.
**Bug found and fixed.** In the first build the list of W names was shared by the two target jobs of a library, which ran concurrently;
for Lindo365 the GRCh38 job read the list while the hs37d5 job was writing it, so step 3 kept reads that were also in step 1/2 (338,672 to
339,944 duplicated names in each of its five GRCh38 arms). It was caught by validation (i) and (ii); the list is now written per target, Lindo365/GRCh38
was rebuilt and re-measured, and the checks pass for all arms. No other library was affected (W lists complete, no duplicated names).

### 12.3 Metrics and statistics

`mhc_12` runs the unchanged `one()` of `mhc_01_extract_metrics.py` on the new arms (window extraction, `-F 0x904 -q 25`,
`samtools markdup -s -r`, mismatches against the target FASTA, same gene models). `mhc_13` builds:

* `mhc_nodefer_region_gene.tsv` — library x arm x unit (8 regions; CDS of the requested genes) for direct, standard lift, the four no-defer
  arms on each target, and native CHM13: columns as `mhc_region_by_arm.tsv` plus `arm_label`, `coordinate_build`, `unit_type`, mismatch
  counts and rates.
* `mhc_nodefer_paired_stats.tsv` — same statistics as §5 (seed 20261202) for each no-defer arm vs direct, vs the standard lift and vs
  native CHM13; standard lift and native CHM13 vs direct; hd15 vs hd5; and, within each no-defer arm, the per-library non-damage mismatch
  rate of gained reads vs retained reads (`arm = <arm>:gained_reads`, `baseline = <arm>:retained_reads`).
* `mhc_nodefer_read_moves.tsv` — pooled read-name tracking of each no-defer arm against direct GRC. *Gained* = confident deduplicated MHC
  read of the no-defer arm that direct GRC does not place confidently within 10 bp; its fate on direct is `direct_MAPQlt25`,
  `direct_unmapped`, `direct_confident_other_MHC_locus` (a conflict), `direct_confident_outside_MHC`, or `not_in_direct_window_not_scanned`
  (reads outside the step-2 name scan; none occurred). *Lost* = confident deduplicated direct read not confidently within 10 bp in the
  no-defer arm. `provenance` says whether the record is a lifted record, a direct record of a deferred read, or a standard-lift record.
  Mismatch sums are those of the read as aligned in its source arm; `n_reads_ge3_other_mm` counts reads with >= 3 non-damage mismatches.
* `mhc_nodefer_lift_status.tsv` — per library x target x config, the levioSAM2 status of the reads CHM13 places confidently in its MHC,
  cross-tabulated with what direct GRC does with them (reads; reads deduplicated on CHM13).
* `mhc_nodefer_gene_crosswalk.tsv` — for committed-lifted confident deduplicated reads, gene on CHM13 vs gene on the target (pooled).
* `mhc_nodefer_dqa1_table4.tsv` — as §7, for direct, standard lift, the four no-defer arms on each target and native CHM13; pooled over
  the 23 Lindo libraries; no per-library allele count is written.
* `mhc_nodefer_control_check.tsv` — validation (i).

### 12.4 Machine log of the follow-up (MemFree / ARC, GiB)

| step | when (local) | MemFree | ARC | action |
|---|---|---|---|---|
| test lift, one library | 21:52 | 359.7 | 502.5 | run |
| build test (Lindo125) | 21:55 | 341.5 | 518.7 | run |
| re-lift, 52 library x target builds (6 at a time, `leviosam2 -t 2`) | 21:56 | 337.6 | 520.6 | launched |
| ...progress | 21:58 / 21:59 | 326.2 / 328.3 | 526.5 / 528.1 | running |
| ...end | 22:08 | 345.8 | 544.1 | finished |
| metrics on 260 arms (12 workers) | 22:09 | 346.3 | 544.4 | launched (a first launch at 22:08 stopped at once on a Python pickling error) |
| ...progress / end | 22:10 / 22:21 | 335.6 / 320.8 | 547.6 / 559.7 | finished |
| tables (10 workers) | 00:20 | 715.3 | 110.8 | launched (an attempt at 22:21, MemFree 325.7, stopped on a dtype error; two single-library debug runs followed without a memory reading) |
| duplicate-name check (10 at a time) | 00:24 | 501.0 | 247.2 | run |
| rebuild Lindo365/GRCh38, metrics (6 workers), tables (10 workers) | 00:27 | 459.0 | 313.9 | run |

No job was launched below 120 GiB MemFree. Threads: re-lift 6 x (levioSAM2 2 threads, then single-thread samtools); metrics 12 workers
(each with a short two-process samtools pipe, as in §8); tables 10 workers.

### 12.5 Deviations and limits of the follow-up

1. Window-level re-lift (reads of the CHM13 MHC window +/- 1 Mb), not a genome-wide re-run of levioSAM2; reads outside that window keep
   their standard-lift record. Validated by the control arm.
2. Two treatments of unliftable reads are reported (direct record as in the standard workflow; `_strict` = left unmapped).
3. One relaxed edit-distance value (15). `-G 0` was kept; lifting across chain gaps (`-G` > 0) was not tested.
4. CHM13 only; CN1 was not re-lifted. No variant calling on the new arms. Brazil2/Brazil12 processed and flagged, no statistics.
5. Per-gene values use the hs37d5 / GRCh38 pack gene models (GENCODE v35), so they are not subject to the CN1 annotation caveat.
"""
open(p, "w").write(base.rstrip("\n") + "\n" + SEC)
print("methods updated", len(SEC))
