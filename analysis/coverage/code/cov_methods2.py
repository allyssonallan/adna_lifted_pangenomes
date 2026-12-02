#!/usr/bin/env python
"""Follow-up: METHODS sections 12-14 (numbers read from the tables and logs) and assembly of the final cov_METHODS.md / cov_RESULTS.md.
Usage: python code/cov_methods2.py [links.tsv]   (links.tsv: filename <tab> artifact version id; optional)"""
import sys, re, glob, os
import numpy as np, pandas as pd
W = os.getcwd()
RL = pd.read_csv('out/cov_dedup_readlen.tsv', sep='\t'); FC = pd.read_csv('out/cov_par_fix_relift_check.tsv', sep='\t')
FT = pd.read_csv('out/cov_par_fix_test.tsv', sep='\t'); ST = pd.read_csv('out/cov_strata.tsv', sep='\t'); CT = pd.read_csv('out/cov_contigs.tsv', sep='\t')
PS = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob('scratch/fix/*.patch_summary.tsv'))]).set_index('pair')
fi = lambda x: f'{int(x):,}'
# memory log of the follow-up
mf, arc = [], []
for f in glob.glob('logs/sens_*.log'):
    for l in open(f):
        m = re.search(r'MemFree=([\d.]+)GiB.*?ARC=([\d.]+)GiB', l)
        if m: mf.append(float(m.group(1))); arc.append(float(m.group(2)))
launch = [l.strip() for f in ('logs/sens_launch.log', 'logs/par_fix_lift.log') for l in open(f) if 'MemFree' in l and ('launch' in l or 'rerun' in l)]
# record-based coverage against the main tables
def recchk(rs, armcol):
    x = FT[(FT.read_set == rs) & (FT.region == 'chrX_PAR')].drop_duplicates(['library', armcol]); k = ST[ST.region == 'chrX_PAR'].set_index(['library', 'arm']); out = {}
    for m in ('bp_ge1x', 'aligned_bases_bp'):
        tab = np.array([k.loc[(l, a), m] for l, a in zip(x.library, x[armcol])]); out[m] = 100 * np.abs(x[m].values - tab) / tab
    y = FT[(FT.read_set == rs) & (FT.region == 'chrY')].drop_duplicates(['library', armcol]); kc = CT[CT.contig.isin(['Y', 'chrY'])].set_index(['library', 'arm'])
    tabr = np.array([kc.loc[(l, a), 'reads_dedup'] for l, a in zip(y.library, y[armcol])])
    return out, int((y.reads_chrY_distinct_5prime.values == tabr).sum()), len(y)
cd, yd, nd = recchk('direct', 'ref_arm'); cl, yl, nl = recchk('lifted_original', 'test_arm')
M = []; A = M.append
A('''
---

# Follow-up (2 December 2026): sections 12–14

Inputs, filter (mapped, primary, MAPQ ≥ 25), library sets, region definitions, statistics and governance are those of sections 1–4 and 10. Nothing was subsampled; all 26 libraries × 8 BAMs were read in full.

## 12. Duplicate-rule sensitivity — `code/sens_lib.py`, `code/sens_server.py`, `code/sens_stats.py`

### 12.1 Rules

All three rules start from the same reads: `samtools view -F 0x904 -q 25` (mapped, primary, not supplementary, MAPQ ≥ 25).

| rule | definition |
|---|---|
| `markdup` | the main analysis: `samtools markdup -r` (single-end reads: same contig, unclipped 5′ coordinate and strand; the read with the highest base-quality sum is kept). Values are those of `cov_strata.tsv`. |
| `nodedup` | every filtered read counts. |
| `fragdedup` | fragment-level rule. A read is *end-known* when its sequence length differs from the sequencing read length of the library (the adapter was reached, so the read ends where the molecule ends) or when it is a collapsed pair (Brazil2/Brazil12). End-known reads are duplicates only if contig, unclipped start, unclipped end and strand are all identical. A *full-length* read (length equal to the sequencing read length; the far end of the molecule was not observed) is a duplicate if contig, unclipped 5′ coordinate and strand are identical. The two classes are never merged. The first record in coordinate order is kept. |

Unclipped coordinates: reference start minus leading soft/hard clip, reference end plus trailing clip (the lifted BAMs contain soft clips introduced by levioSAM2).

Read-length threshold per library (`cov_dedup_readlen.tsv`): the sequencing read length was taken from the read-length distribution of each BAM (the longest length, checked against the pile-up at that length).
22 Lindo exomes: 100 bp. Lindo507: 94 bp (its reads were hard-trimmed; no read is longer than 94 bp and 29.9% of the reads have exactly 94 bp). Enoque65: 101 and 151 bp (two run lengths).
Brazil2/Brazil12: no full-length class — every read is a collapsed pair (`M_`/`MT_` read names), so start + end + strand applies to all reads.

Limit of the rule: a full-length read that lost 1–3 bases to 3′ quality trimming is treated as end-known. Such reads are then compared by start + end, which makes the rule slightly more permissive (fewer duplicates removed) for them.
`fragdedup` therefore lies between `markdup` (strictest) and `nodedup`, as intended.

### 12.2 Computation

One streaming pass per BAM, source read with O_DIRECT and never through the page cache:

```
dd if=<BAM> bs=16M iflag=direct status=none | tee <fifo> | samtools view -F 0x904 -q 25 - | cut -f2,3,4,6      # flag, contig, position, CIGAR -> Python
samtools view -F 0x900 -N <names of the PAR/chrY reads> <fifo>                                                  # second consumer: records of the traced reads (section 13)
```

The Python consumer builds, per contig, the depth arrays of `nodedup` and `fragdedup` from the CIGAR reference blocks (same block rule as `code/cov_lib.py`: M/=/X consume depth; D and N do not) and evaluates the
same region set as the main analysis (same region-combination arrays, loaded once per build by `sens_server.py`): bp ≥1×, ≥3×, ≥10×, aligned bases, reads. Evenness and depth histograms were not recomputed.
Output: `cov_dedup_sensitivity_values.tsv` (per library × arm × rule × region; the `markdup` rows are copied from `cov_strata.tsv`).

Checks (all in `cov_dedup_readlen.tsv`):
''')
A(f'* distinct (contig, unclipped 5′, strand) keys = reads kept by `samtools markdup -r` in {int(RL.check_distinct_5prime_equals_markdup.sum())} of {len(RL)} BAMs;')
A(f'* filtered reads = `markdup` READ count of the main analysis in {int(RL.check_filtered_equals_markdup_READ.sum())} of {len(RL)} BAMs;')
A('* Lindo507 was first run with the 100-bp default; the data showed a maximum read length of 94 bp, the threshold was corrected and its 8 BAMs were run again (first results kept in `scratch/sens_old/`, not used).\n')
A('''### 12.3 Statistics and verdicts

Headline set: 2 metrics (bp ≥1×; aligned bases) × 10 comparisons (four lifted-vs-direct; GRCh38, CHM13 and CN1 direct vs hs37d5 direct; CN1 vs CHM13 lifted to hs37d5, lifted to GRCh38 and direct) × 11 regions
(chr1–22, X, Y; CDS; notdifficult; lowmappability; segdups; cds_x_lowmappability; cds_x_segdups; MHC; chrX_PAR; chrY; union of CMRG gene spans). The two comparisons with CN1 direct have 5 regions only
(no GIAB strata and no PAR annotation exist in CN1 coordinates), which gives 8 × 11 + 2 × 5 = 98 comparison × region pairs per metric, 196 headlines.
Paired statistics as in section 4 (`code/cov_statfun.py`: median paired difference, bootstrap 95% CI with 10,000 resamples and seed 20261201, relative difference, two-sided Wilcoxon signed-rank p, libraries with gain/loss),
computed separately for `primary24`, `exome23`, and as single-library differences for Enoque65, Brazil2 and Brazil12. Cross-build comparisons use absolute bp (region sizes differ between builds), as in the main analysis.
No correction for multiple testing was applied to these p-values; they are used only to say whether a headline keeps its significance class.

Verdict per headline (`cov_dedup_sensitivity_summary.tsv`, column `verdict`), from the three rules:

1. *sign*: the median relative difference has the same sign under all rules (differences below 0.0005% in absolute value count as zero);
2. *significance*: Wilcoxon p < 0.05 under all rules or under none;
3. *size*: largest/smallest absolute median relative difference ≤ 2, or the largest shift against `markdup` ≤ 0.05 percentage points.

"robust" = 1, 2 and 3; "sign and significance robust; size depends" = 1 and 2; "sign robust; significance depends" = 1 only; "NOT robust" = sign changes. For single libraries only 1 and 3 apply.

## 13. Cause of the chrX PAR and chrY losses — `code/par_*.py`, `code/par_fix_*.sh`

### 13.1 Regions

* chrX PAR1/PAR2: region pack (`chrX_PAR`), split at the centromere into PAR1 and PAR2. Target coordinates: hs37d5 X PAR1 ends at 2,699,520; GRCh38 chrX PAR1 at 2,781,479.
* chrY categories on the GRC builds: GIAB genome stratifications v3.6, `XY` folder (`GRCh37`/`GRCh38` `chrY_PAR`, `chrY_XTR`, `chrY_ampliconic`), downloaded from the NCBI GIAB FTP (`code/par_fix_prepare.sh`); "other" = chrY outside these three.
* T2T source categories: CHM13 chrX PAR1 0–2,394,410 and chrY PAR/XTR from the GIAB CHM13 XY BEDs (GIAB provides no ampliconic BED for CHM13); CHM13 chrY PAR1 mask 0–2,458,320;
  CN1 chrY PAR1 mask 0–2,404,321 (`refs/cn1/CN1_v1.0.1_chrY_PAR.derived.bed`). CN1 chrX has no published PAR annotation: PAR1 0–2,641,278 and PAR2 157,024,725–157,363,745 are the CN1 intervals that the two CN1 chains map onto the target chrX PAR (approximate).

### 13.2 Read tracing

1. Names (`par_names.py`): every read with MAPQ ≥ 25 (primary) in chrX PAR or on chrY in any of the six GRC-coordinate BAMs (2 direct + 4 lifted) of a library, by index-based region queries. 3,116,488 names over the 26 libraries.
2. Records (`sens_lib.py`, second consumer of the pass of section 12.2): for each name, the primary record in each of the 8 BAMs (contig, position, MAPQ, CIGAR, flag, `LO` tag).
3. Classification (`par_fate.py`), for each lifted arm against the direct arm of the same build, per read and region (region = category of the read's leftmost aligned position):
   *kept* (confident in the region in both), *lost* (confident in the direct arm only), *gained* (confident in the lifted arm only).
   For lost reads: T2T source record (contig category, MAPQ ≥ 25 or < 25, start inside the chain's commit-source BED or not), levioSAM2 outcome from the `LO` tag of the final record
   (`LO:Z:L` lifted and committed; `LO:Z:UM` unliftable, written unmapped by levioSAM2 into the committed BAM; no tag and record identical to the direct BAM = deferred), and the final record (unmapped / other region / same region with MAPQ < 25).
4. Counts are reads before duplicate removal, with the number of distinct (contig, 5′, strand) positions alongside (`n_distinct_5prime`). Output: `cov_par_chrY_read_fate.tsv` (per library; Brazil2/Brazil12 have `analysis_set = sensitivity`).

The outcome "deferred" versus "committed" is read from the tags of the final BAM, not from levioSAM2's intermediate files (those were not kept by the pipeline). The re-lift of section 13.5 confirms the rule on the PAR1 reads: unliftable reads appear in the committed output as unmapped records.

### 13.3 Mechanism tests (`par_chain.py`, `par_mech.py`; `cov_par_chrY_chain_content.tsv`, `cov_par_chrY_mechanisms.tsv`)

1. **Chain content.** Each `.chain` was parsed block by block; aligned blocks were intersected with the source and target categories of 13.1 (bp of each source category that have a chain block, and where the blocks go; target bp reached from each source category).
   Reverse-strand chains were converted to forward target coordinates. Target side (`par_chain_target_check.py`; `cov_par_chain_target_side.tsv`): bp of the target chrX PAR1 reached by blocks from the T2T chrX, from the T2T chrY PAR1, from both, or from neither.
2. **T2T PAR masking.** Non-N content of the PAR intervals of the four references; 10-kb window profiles (reads, reads with MAPQ 0, reads with MAPQ ≥ 25; `par_names.py`) of the CHM13 and CN1 direct BAMs over chrX 0–3.2 Mb and chrY 0–6.8 Mb;
   comparison of the 300 kb beyond the chrY PAR1 mask between CN1 and CHM13; MAPQ-0 fraction of the chrX PAR1 on CN1 against CHM13.
3. **BED coverage.** bp of each category inside the commit-source (source-unliftable) BED and the defer-target BED of each chain; share of lost reads whose T2T record starts in the commit-source BED.
4. **MAPQ after lift.** Reads confident in the direct arm whose lifted record is in the same region with MAPQ < 25, and the reverse.

MHC was not examined (excluded by the brief).

### 13.4 Sex metric (`par_sex.py`; `cov_sex_metrics_by_arm.tsv`)

Per library × arm, from the per-contig counts of deduplicated MAPQ ≥ 25 reads (`cov_contigs.tsv`): Y/(X+Y), Y/autosomes, and the project metric of `12_call_variants.py`:
R_y = (chrY reads / chrY length) / (autosomal reads / autosomal length); M if R_y ≥ 0.03, F if R_y ≤ 0.003, otherwise ambiguous. A variant with non-N lengths is given as a second column. The CN1-direct calls reproduce `results/adna_qc/sex_calls.tsv` for 26 of 26 libraries.

### 13.5 Fixes tested without re-mapping (`par_fix_prepare.sh`, `par_fix_chain.py`, `par_fix_lift.sh`, `par_fix_test.py`)

* **fix 1 (wrapper rule).** Every read with `LO:Z:UM` takes its record from the direct BAM, as a deferred read does. Evaluated from the traced records: all 26 libraries, four lifts, regions chrX PAR and chrY only.
* **fix 2 (PAR-patched chain).**
  1. The chrX PAR1 of each reference was extracted (`samtools faidx`) and the T2T PAR1 aligned to the target PAR1: `minimap2 -cx asm5 --eqx --secondary=no` (minimap2 2.28-r1209).
  2. Forward-strand alignments with MAPQ ≥ 20 were converted to chain blocks; only source bases that are in no block of the original chain were added, so each source base keeps a single target (`par_fix_chain.py`). The added intervals were removed from the commit-source BED (`bedtools subtract`).
  3. `leviosam2 index -c <patched chain> -p <prefix> -F <target .fai>` (leviosam2 0.5.0).
  4. Per library, the reads aligned to the T2T chrX PAR1 (`samtools view -b -F 0x900 <T2T BAM> chrX:1-<PAR1 end>`) were lifted twice, with the original and with the patched index, using the options of the project wrapper `04_leviosam2_adna.sh`:
     `leviosam2 lift -C <clft> -a <subset.bam> -p <out> -O bam -m -f <target fasta> -G 0 -S mapq:25 -S hdist:5 -r <commit-source BED> -D <defer-target BED>`.
     Reads that levioSAM2 defers take the direct record (the wrapper re-maps deferred reads to the target; the direct BAM is that mapping).
''')
for pair, lab in (('chm13_to_grch38', 'CHM13→GRCh38'), ('cn1_to_hs37d5', 'CN1→hs37d5'), ('chm13_to_hs37d5', 'CHM13→hs37d5'), ('cn1_to_grch38', 'CN1→GRCh38')):
    q = PS.loc[pair]
    A(f'  * {lab}: source chrX PAR1 bp in chain blocks {fi(q.bp_in_chain_blocks_before)} → {fi(q.bp_in_chain_blocks_after)} of {fi(q.source_chrX_PAR1_bp)} (+{fi(q.bp_added_by_patch)} bp; {int(q.n_chains_added)} chains, {int(q.n_blocks_added)} blocks from {int(q.minimap2_alignments_used)} alignments)'
      + ('' if pair in ('chm13_to_grch38', 'cn1_to_hs37d5') else ' — patch built, not indexed and not tested (no loss to repair)') + '.')
A(f'''
  Run for the two pairs with a PAR loss (CHM13→GRCh38, CN1→hs37d5) on all 26 libraries. Control: with the *original* index the re-lift gives the position of the existing lifted BAM for {fi(FC.relift_original_chain_identical_to_final_bam.sum())} of {fi(FC.reads_compared.sum())} committed reads (`cov_par_fix_relift_check.tsv`).
  Fix 2 was applied only to reads aligned to the T2T chrX PAR1; every other read keeps its record of the delivered lifted BAM. chrY is therefore unchanged by construction under fix 2.

### 13.6 Coverage of the fix test

`par_fix_test.py` computes bp ≥1× and aligned bases in chrX PAR and on chrY from the traced records of four read sets (direct; lifted as delivered; fix 1; fix 2): primary, MAPQ ≥ 25, one read per contig + unclipped 5′ coordinate + strand,
keeping the longest alignment (the closest record-level equivalent of `samtools markdup`, which keeps the highest base-quality sum). Statistics as in section 4.

Agreement with the main pipeline (same libraries and arms, chrX PAR): bp ≥1× differs from `cov_strata.tsv` by {cd['bp_ge1x'].min():.3f}–{cd['bp_ge1x'].max():.3f}% (median {np.median(cd['bp_ge1x']):.3f}%) in the {len(cd['bp_ge1x'])} direct BAMs and by {cl['bp_ge1x'].min():.3f}–{cl['bp_ge1x'].max():.3f}% (median {np.median(cl['bp_ge1x']):.3f}%) in the {len(cl['bp_ge1x'])} lifted BAMs;
aligned bases by {cd['aligned_bases_bp'].min():.3f}–{cd['aligned_bases_bp'].max():.3f}% (median {np.median(cd['aligned_bases_bp']):.3f}%) and {cl['aligned_bases_bp'].min():.3f}–{cl['aligned_bases_bp'].max():.3f}% (median {np.median(cl['aligned_bases_bp']):.3f}%).
The deduplicated chrY read counts equal `cov_contigs.tsv` in {yd} of {nd} direct and {yl} of {nl} lifted BAMs.

**Correction made during the work.** The first evaluation kept the *first* record in file order among duplicates. Against the main tables it was 0.2% (median; up to 1.5%) low in bp ≥1× and 2.1% (median; up to 6.2%) low in aligned bases, and it gave
other fix-2 values (CHM13→GRCh38 chrX PAR: +0.22% bp ≥1×, +0.89% aligned bases; CN1→hs37d5: +0.89%, +1.20%); a likely reason, not tested, is that the order of duplicate records differs between the read sets. The rule was changed to "longest alignment kept", which does not depend on record order, and the evaluation was run again; the reported values are from the second run.
The change was made because of the disagreement with the main tables; it moved the fix-2 residuals by a few tenths of a percent (one changed sign: CHM13→GRCh38 aligned bases) and did not change the removal of the losses.

Sex calls under each read set use the chrY count of that read set and the autosomal count of the lifted arm.

## 14. Follow-up: machine use, deviations, not done

### 14.1 Machine use

* Thread budget 48. The pass of section 12.2 ran 12 streams (hs37d5 4, GRCh38 4, CHM13 2, CN1 2 workers), each a pipeline of `dd`, `tee`, two `samtools view`, `cut` and one Python process; the streams were I/O-bound. It took 72 minutes.
  While it ran, single-thread analysis steps (chain parsing, name collection) and the minimap2 PAR alignments (2 threads, 2.4–2.8 Mb each) were run alongside, so the nominal number of processes was above 48 for short periods; the load was not measured.
  The re-lifts ran 12 at a time with `-t 2` after the pass had finished.
* MemFree and ARC were printed before every launch and logged at every task completion:''')
for l in launch: A(f'  * `{l}`')
A(f'  * fix evaluation, second run: 10:21:54, MemFree 937.6 GiB, ARC 12.9 GiB (printed by the launching cell).')
A(f'  * {len(mf)} task entries in `logs/sens_<build>.log`: MemFree {min(mf):.0f}–{max(mf):.0f} GiB (median {np.median(mf):.0f} GiB), ARC {min(arc):.0f}–{max(arc):.0f} GiB (median {np.median(arc):.0f} GiB). MemFree never fell below 120 GiB during the follow-up.')
A('''* During the pass the ARC fell from 600 GiB to about 28 GiB (the kernel released the cache; not caused by a command of this track). All bulk reads of source BAMs used O_DIRECT; index-based region queries (names; PAR1 subsets) and the small outputs used buffered I/O.
* The session was reset by the harness more than once during the follow-up (once while the fix evaluation was running; again while the documents were being written). Workspace files survived; the fix evaluation was run again as a background job. No result depends on kernel state.

### 14.2 Deviations

1. Lindo507: read-length threshold 94 bp instead of 100 bp, from the data (section 12.1).
2. "Four direct builds versus hs37d5" was implemented as GRCh38, CHM13 and CN1 direct versus hs37d5 direct (hs37d5 is the reference of the comparison).
3. Read tracing counts reads before duplicate removal and assigns a read to the category of its leftmost aligned position; the coverage tables count deduplicated bases inside the region.
4. Fix 2 was tested on all 26 libraries (the brief asked for at least 3), but only for the reads aligned to the T2T chrX PAR1 and only for the two pairs with a PAR loss.
5. The fix-test coverage rule was changed once (section 13.6).

### 14.3 Not done

* No full re-lift of the libraries with the patched chains: the effect of fix 2 outside chrX PAR1 (none is expected, the chain is unchanged elsewhere) and of fix 1 outside chrX PAR and chrY (every unliftable read genome-wide would take its direct record) was not measured.
* The patch uses forward-strand minimap2 alignments only; inverted segments of the PAR1, if any, stay unliftable (18,192 and 26,006 reads remain unliftable in the two pairs).
* No patch was tested for chrY: the chrY loss is not a chain gap (sections G2, G5 of the results).
* The duplicated segment of the CN1 chrX PAR1 (1.4–1.8 Mb) was not characterised (true duplication of that haplotype or assembly artefact).
* The alternative `cn1-grch38.official` chain was not evaluated.
* Gene-level tables (C, E) were not recomputed under the alternative duplicate rules; evenness was not recomputed; no base-quality filter; no figures.
* `fragdedup` does not model quality-trimmed full-length reads (section 12.1); no third-party tool (DeDup) was run — the rule was implemented in `sens_lib.py` and its 5′-only part validated against `samtools markdup`.
* Brazil2/Brazil12 are the 10% subsample of the upstream track and are reported separately as provisional.

### 14.4 Column dictionary of the follow-up tables

| file | rows | columns |
|---|---|---|
| `cov_dedup_sensitivity_values.tsv` | library × arm × rule × region | `dedup_rule` (markdup, nodedup, fragdedup), `region_nonN_bp`, `reads`, `bp_ge1x`, `bp_ge3x`, `bp_ge10x`, `aligned_bases_bp`, `pct_ge1x`, `mean_depth_x` |
| `cov_dedup_sensitivity.tsv` | comparison × region × metric × library group × rule | paired statistics as in `cov_paired_stats.tsv` |
| `cov_dedup_sensitivity_summary.tsv` | comparison × region × metric × library group | the three rules side by side (`*_markdup`, `*_nodedup`, `*_fragdedup`), `sign_same_all_rules`, `significance_same_all_rules`, `size_ratio_max_over_min`, `max_abs_shift_vs_markdup_pct_points`, `verdict` |
| `cov_dedup_readlen.tsv` | library × arm | reads per rule, full-length read length(s) and share, the two checks against `samtools markdup`, maximum depth per rule |
| `cov_par_chrY_read_fate.tsv` | library × lifted arm × status × region × fate | `status` (kept, lost, gained), `source_status` (T2T record), `source_in_commit_source_bed`, `leviosam2_outcome`, `final_status`, `direct_status`, `n_reads`, `n_distinct_5prime` |
| `cov_par_chrY_chain_content.tsv` | chain × record × category | `side` (source/target), `source_category`, `target_category`, `bp`, `nonN_bp` |
| `cov_par_chain_target_side.tsv` | chain | bp of the target chrX PAR1 reached from the T2T chrX, from the T2T chrY PAR1, from both, only from the chrY PAR1, from neither | |
| `cov_par_chrY_mechanisms.tsv` | `record = read_fate`: library set × lifted arm × region × mechanism (`n_reads`, `pct_of_direct_confident`, `pct_of_lost_or_gained`); `record = mechanism_test`: `mechanism_id` (1–4), `test`, `value`, `unit`, `denominator`, `pct`, `note` | |
| `cov_sex_metrics_by_arm.tsv` | library × arm | read counts (autosomes, chrX, chrY), `y_over_x_plus_y`, `y_over_autosome_reads`, `R_y_density_ratio`, `sex_call_project_rule`, comparison with the direct arm of the same build and with the CN1-direct call |
| `cov_par_fix_test.tsv` | library × lifted arm × region × read set | `read_set` (direct, lifted_original, fix1_unliftable_reads_take_direct_record, fix2_PAR_patched_chain), `bp_ge1x`, `aligned_bases_bp`, read counts |
| `cov_par_fix_test_summary.tsv` | lifted arm × region × metric × read set × library group | paired statistics against the direct arm |
| `cov_par_fix_relift_check.tsv` | library × pair | control of the re-lift and unliftable counts before/after the patch |
''')
open('scratch/methods_followup.md', 'w').write('\n'.join(M))
# ---------------- assembly
base = open('scratch/methods_base.md').read()
a = '* No start+end (DeDup-style) duplicate removal as a sensitivity analysis; no analysis without duplicate removal.\n'
assert a in base; base = base.replace(a, '* (Done in the follow-up, section 12: analysis without duplicate removal and with fragment-level duplicate removal.)\n')
a = '* The causes of the pair-specific losses (chrX PAR in CN1→hs37d5 and CHM13→GRCh38, chrY, MHC) and the correctness of the placement'
assert a in base; base = base.replace(a, '* (Done in the follow-up, section 13: cause of the chrX PAR and chrY losses.) The cause of the MHC loss and the correctness of the placement')
a = 'sequence were not investigated.'
assert a in base; base = base.replace(a, 'sequence were not investigated.', 1)
links = {}
if len(sys.argv) > 1:
    for l in open(sys.argv[1]):
        f, v = l.rstrip('\n').split('\t'); links[f] = v
def linksec(skip):
    if not links: return ''
    out = ['\n## Artifact links\n']
    for f, v in links.items():
        if f != skip: out.append('* [' + f + '](' + '{' + '{artifact:' + v + '}' + '})')
    return '\n'.join(out) + '\n'
open('cov_METHODS.md', 'w').write(base.rstrip('\n') + '\n' + '\n'.join(M) + linksec('cov_METHODS.md'))
res = open('scratch/results_base.md').read().rstrip('\n') + '\n' + open('scratch/report_followup.md').read().rstrip('\n') + '\n' + linksec('cov_RESULTS.md')
open('cov_RESULTS.md', 'w').write(res)
print(len(open('cov_METHODS.md').read()), len(res))
