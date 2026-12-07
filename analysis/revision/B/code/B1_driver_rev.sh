#!/usr/bin/env bash
# (5 Dec restart) second driver, East Asian + American libraries in reverse manifest order, logs b1x_<lib>.log.
# Run B1_pipeline.sh for every manifest library once all its files are md5-verified. Usage: B1_driver.sh [lanes=1]
B=/home/test1/adna_clinical/revision_tracks/B; cd $B; P=${1:-1}
run_lib() {
  L=$1; n=$(awk -F'\t' -v l=$L '$1==l{print split($15,a,";")}' $B/B_manifest.tsv)
  until [ "$(grep -c "VERIFIED $B/downloads/reads/$L/" $B/logs/download_reads.log)" -ge "$n" ]; do
    grep -q "FAILED $B/downloads/reads/$L/" $B/logs/download_reads.log && { echo "SKIP $L download failed"; return 1; }
    sleep 60; done
  $B/scripts/B1_pipeline.sh $L > $B/logs/b1x_$L.log 2>&1 && echo "OK $L $(date -Is)" || echo "FAIL $L $(date -Is)"
}
export -f run_lib; export B
cut -f1 B_manifest.tsv | sed 1d | grep -E "^(EAS|AMR)" | tac | xargs -P $P -I{} bash -c 'run_lib {}'
echo "B1_DRIVER_REV_DONE $(date -Is)"
