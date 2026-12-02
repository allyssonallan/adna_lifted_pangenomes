# workflow/ — full re-run from raw reads

| File | Purpose |
|---|---|
| `00_fetch_raw_reads.sh` | downloads the read files of `config/raw_reads_manifest.tsv` that were used, with resume and md5 verification |
| `full_pipeline.sh` | runs the stages in order: `reads refs chains map qc compare newregions variants coverage simulation variants_arms mhc` |

```
source config/config.env
bash workflow/full_pipeline.sh all          # or one or more stage names
```

**Status.** Each stage was run during the project with the commands recorded in `scripts/README.md` and in the
`README.md` of each analysis directory. `full_pipeline.sh` strings them together and has been syntax-checked; it has
not been executed end to end as a single command. The `simulation`, `variants_arms` and `mhc` stages print the
directory to follow, because their runners were launched interactively with machine-specific scratch locations.

**Manual prerequisites.**

1. Reference assemblies in `refs/` (`config/references.tsv` gives sources and checksums), then `scripts/01_prepare_refs.sh`.
2. T2T-CN1 v1.0.1 with chrY pseudo-autosomal regions masked and rCRS as chrM (`refs/cn1/CN1v1.0.1_maskedY_rCRS.fa`): recipe in the header of `scripts/06_prepare_cn1.sh`; the PAR BED and the chains are in the data deposit.
3. A clone of `levioSAM2-experiments` under `repos/` (chains and low-mappability BEDs used by `scripts/02_prepare_chains.sh`).
4. CHM13 annotation files under `annot/chm13/` (list in `docs/FULL_RUN.md`).
5. The 10% sub-sample of Brazil-2 and Brazil-12 (`config/samples_notes.tsv`).

**Resources.** The 26-library run took about 1.3 TB of disk and was run on 192 cores with 960 GiB of memory;
`scripts/run_full.py` splits reads into 10-million-read chunks so that it also runs on smaller machines.
