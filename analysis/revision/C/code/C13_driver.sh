#!/usr/bin/env bash
cd /home/test1/adna_clinical/revision_tracks/C
until grep -q QUEUE_DONE logs/C12_sim_queue.log 2>/dev/null && [ -s chains/grch38-hs37d5.ucsc.defer_target.bed ] && [ -s chains/hs37d5-grch38.ucsc.defer_target.bed ]; do sleep 60; done
../io_slot.sh scripts/C13_grc_queue.sh
