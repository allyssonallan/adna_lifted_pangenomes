#!/usr/bin/env bash
# validation of the array route on 2 libraries (Lindo125, Lindo300; Enoque65 replaced at the second restart, 5 Dec, to save ~1 h) (current CHM13-derived defer BED, self chain), then the official chain on all 24
E=/home/test1/adna_clinical/revision_tracks/E
$E/scripts/E_real_driver.sh cn1std_to_hs37d5:hs37d5:/home/test1/adna_clinical/leviosam2_experiments/chains_full/cn1-hs37d5.selfbuilt:/home/test1/adna_clinical/leviosam2_experiments/chains_full/cn1-hs37d5.selfbuilt.defer_target.bed Lindo125,Lindo300
$E/scripts/E_real_driver.sh cn1off_to_grch38:grch38:/home/test1/adna_clinical/leviosam2_experiments/chains_full/cn1-grch38.official:/home/test1/adna_clinical/leviosam2_experiments/chains_full/cn1-grch38.official.defer_target.bed
