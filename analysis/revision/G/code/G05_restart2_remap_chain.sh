#!/usr/bin/env bash
# Second restart (5 Dec 2026): Enoque65 re-map (-l 1024) and lifts, then post-processing and table assembly.
# The 33-chunk split of 16:10 is complete (done/Enoque65.trim.done) and kept; run_full.py resumes from its .done markers.
# No chunk had finished mapping at the kill: the partial .sai and appended .aln.log of chunks without a .done marker are
# removed first. Then: G03 (skips the split) in one I/O slot -> G51 (BAM checks, G50 in an I/O slot) -> G60 -> G23.
# Launched as systemd unit rt-G-remap.
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G; R=$G/root/full
for f in $R/chunkbam/Enoque65/*.sai $R/chunkbam/Enoque65/*.aln.log; do
  [ -e "$f" ] || continue; b=$(basename $f); c=${b%%.fq.gz.*}; ref=${b#*.fq.gz.}; ref=${ref%%.*}
  [ -e $R/done/Enoque65.$ref.$c.done ] || { echo "rm partial $b"; rm -f $f; }
done
echo "=== restart2 $(date -Is)" >> $G/logs/G03_restart_split_map.log
CORES=${CORES:-160} /home/test1/adna_clinical/revision_tracks/io_slot.sh bash $G/scripts/G03_restart_split_map.sh >> $G/logs/G03_restart_split_map.log 2>&1
bash $G/scripts/G51_after_map.sh > $G/logs/G51_after_map.log 2>&1
grep -q POST_OK $G/logs/G51_after_map.log
PY=/home/test1/.claude-science/conda/envs/python/bin/python
$PY $G/scripts/G60_assemble_enoque65.py > $G/logs/G60_assemble_enoque65.log 2>&1
$PY $G/scripts/G23_assemble_clip.py > $G/logs/G23_assemble_clip_after_remap.log 2>&1
echo REMAP_CHAIN_DONE
