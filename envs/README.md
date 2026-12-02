# envs/ — conda environments

| File | Use |
|---|---|
| `adna-fetch.yml` | downloads (aria2, sra-tools) |
| `adnaqc.yml` | authentication (DamageProfiler, mapDamage 2, ANGSD) |
| `docs.yml` | pandoc and WeasyPrint as used for the submitted documents |
| `gargammel.yml` | read simulation (gargammel 1.1.4, ART) |
| `leviosam.yml` | mapping, lift-over, variant calling, chain building (bwa, samtools, bcftools, levioSAM2 0.5.0, minimap2, transanno, AdapterRemoval, mosdepth, VEP) |
| `mhc-liftoff.yml` | gene-model projection in the MHC (Liftoff, minimap2) |
| `mhc-py.yml` | MHC read tracking (pysam) |
| `mthap.yml` | mitochondrial haplogroups (HaploGrep) for the literature validation |
| `paper.yml` | paper level: Python (pandas, NumPy, SciPy), R figure stack, pandoc, WeasyPrint |
| `rfig.yml` | R figure stack as used for the submitted figures |
| `simbench.yml` | benchmarking (rtg-tools vcfeval) |

`paper.yml` pins the top-level packages of the paper level and is what `./run_all.sh` creates (`l2a-paper`).
The other files are exports (`--no-build`) of the environments used for the analyses; `locks/` holds the exact
linux-64 package lists of the same environments (`micromamba create -n <name> -f locks/<name>.linux-64.explicit.txt`).
`make envs-full` creates the six environments needed by the full level.
