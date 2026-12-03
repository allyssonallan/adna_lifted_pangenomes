> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

> Note (2 December 2026): the nf-core/eager 2.x `bwa aln` defaults quoted in this note are out of date; the current values are in `analysis/pipeline_survey/README.md`.

# Which reference for ancient DNA, and where levioSAM2 fits

## 1. What the on-disk cohort studies used

| Study (ENA) | Data on disk | Reference used by the authors | Mapper / settings | Evidence |
|---|---|---|---|---|
| Moreno-Mayar et al. 2018 *Science* (PRJEB29074), 10.1126/science.aav2621 | 17 shotgun genomes, collapsed SE reads | "human reference genome build 37" | BWA 0.6.2, seeding disabled (`-l`), MAPQ ≥30 | Methods, Data processing |
| Moreno-Mayar et al. 2018 *Nature* (PRJEB20398, USR1/USR2), 10.1038/nature25173 | collapsed SE reads | not stated in main text (in SI) | — | main-text PDF searched; SI not checked |
| Lindo et al. 2016 *Nat Commun* (PRJNA288803), 10.1038/ncomms13175 | 25 ancient TruSeq exomes, raw SE 100 bp | hg19 | reads <35 bp removed before mapping; samtools MAPQ ≥30 | Methods + Supplementary Note 6 |
| Classic Maya, Copán, 2025 *Curr Biol* (PRJEB88222), **10.1016/j.cub.2025.05.002** | 7 shotgun genomes, collapsed SE | **hs37d5** | BWA 0.7.5 `aln -l 16500 -n 0.01 -o 2` | Methods (bioRxiv 2024.05.17.594672 version) |

All four are GRCh37-family. **Correction:** the cohort manifest lists DOI 10.1016/j.cub.2025.04.072 for PRJEB88222. That DOI resolves to an unrelated *Yersinia* paper. The correct DOI is 10.1016/j.cub.2025.05.002 (CrossRef title match). The existing, the MPI-EVA archaic/ancient VCFs (Ust'-Ishim, Denisova 3, Loschbour) and the AADR are also GRCh37.

## 2. Heng Li, "Which human reference genome to use?" (2017-11-13)

- GRCh37: use **hs37-1kg** (`human_g1k_v37.fasta.gz`), or **hs37d5** if you believe decoys help.
- GRCh38: use the NCBI **no-alt analysis set** (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`).
- Pitfalls to avoid: ALT contigs (break MAPQ for non-ALT-aware mappers), N-padded ALTs, multi-placed sequences (chrY PARs, duplicated alpha satellites) that must be hard-masked, non-rCRS chrM, and conversion of IUB codes to N.
- He notes the wrong choice "is usually not a big deal unless you study regions affected by the issues". Mixing data mapped to different builds amplifies the problems.

For aDNA this translates to: **hs37d5** for anything that must be merged with existing aDNA resources (AADR, 1240K/Twist pseudo-haploid calls, MPI-EVA VCFs). **GRCh38 no-alt** for new work (current gnomAD). The **T2T-CHM13v2.0 analysis set** gives the most complete and accurate mapping substrate.

## 3. Pipelines

- **nf-core/eager** (2.x): defaults are BWA aln (`--bwaalnn 0.04 -k 2 -l 1024 -o 1`; human pop-gen runs commonly use `-n 0.01 -o 2`). The human pop-gen tutorial and the MPI-EVA `TF_hs37` profiles use **hs37d5**; the metagenomic screening tutorial uses GRCh38. `--genome GRCh37/GRCh38` iGenomes are available. The contamination tools expect `X` (hs37d5) vs `chrX` (hg19) naming.
- **PALEOMIX** and **EAGER 1** use the same BWA-aln-on-GRCh37 convention. No mainstream aDNA pipeline ships a CHM13 profile or a lift-over stage.
- **T2T in aDNA so far:** the Altai Neanderthal and Denisovan genomes have been remapped to GRCh38 and T2T-CHM13 (Genome Biology 2025, 10.1186/s13059-025-03502-z). ~1% more reads mapped to CHM13 than to GRCh38. Acrocentric mapping rates rose from ~80% to >95%, and depth variance fell.

## 4. levioSAM2 (Chen et al. 2024, *Nat Methods*, 10.1038/s41592-023-02069-6)

Map to CHM13 first, then lift the alignments to GRCh37/38 with a chain file. Selectively re-map ("defer") reads whose lift is unreliable. Paper results (modern 30x Illumina, BWA-MEM): small-variant errors fell 39.5% for CHM13→GRCh37 and 23.9% for CHM13→GRCh38, compared with direct mapping.

**What it can and cannot do for "loci not accessed by hg19":**

- It **cannot** place reads into sequence that does not exist in GRCh37. A read in a CHM13-only region has no target coordinate. The experiments commit such reads via the source-unliftable BED, so they are *not* re-mapped and force-placed onto an hg19 paralogue.
- What it improves *inside* GRCh37 coordinates is placement in collapsed or falsely duplicated regions, and in regions where hg19 is missing paralogous copies. Reads that would mis-map to an hg19 paralogue (artefacts seen earlier in this project) are resolved on CHM13 first.
- New loci are therefore analysed in **CHM13 coordinates**. Keep the CHM13 BAM as the primary record. The lifted BAM is the bridge to GRCh37 resources .
- Size of the gap, from the levioSAM2-experiments source-unliftable BEDs (blocks ≥5 kb): CHM13v2 has **251.6 Mb** (515 regions) with no hg19 counterpart and **199.5 Mb** (1,144 regions) with no GRCh38 counterpart.

**aDNA-specific adaptations needed (implemented in `scripts/04_leviosam2_adna.sh`):**

1. The levioSAM2 workflow re-aligns deferred reads with bwa mem / Bowtie 2 / minimap2 only. For 30–60 bp damaged fragments, re-alignment must use `bwa aln -l 1024 -n 0.01 -o 2`, so the single-end path is re-implemented.
2. The paper's BWA preset commits reads with `aln_score ≥ 100`. BWA aln/samse writes **no AS:i tag**, and AS ≥ 100 assumes ~150 bp reads, so every aDNA read would fail and be deferred. Use `mapq` + `hdist` rules instead.
3. Chain contig names: the hg19 chain uses UCSC names. hs37d5 uses b37 names (`1`, `GL000191.1`, `MT`), so the chain and the target-coordinate BED are renamed. **chrM chains are dropped**: hg19 chrM is not rCRS. mtDNA is analysed against rCRS directly.
4. `.clft` indexes are rebuilt against the target `.fai` used here.

## 5. References actually downloaded and how each was verified

| Reference | Source | Verification | lh3 criteria |
|---|---|---|---|
| hs37d5 | ftp-trace.ncbi.nih.gov 1000G phase2 (901,788,727 B) | gzip member CRC32 OK (trailing 389,400 B = razip/RAZF index), 86 contig names+lengths identical to server .fai | Y PARs N-masked, rCRS MT, decoy+EBV |
| GRCh38 no-alt analysis set | NCBI GCA_000001405.15 seqs_for_alignment_pipelines.ucsc_ids (+ NCBI BWA index) | NCBI md5 (fna.gz a08035b6…, index a4f35951…) | no ALT, Y PARs masked, rCRS, EBV |
| T2T-CHM13v2.0 maskedY_rCRS | s3 human-pangenomics T2T/CHM13/assemblies/analysis_set | S3 multipart ETag + README md5 b17cd2bd… | Y PARs masked, rCRS |
| T2T-CHM13v2.0 (unmasked) | same bucket | ETag + README md5 06caded0… | Y PARs **not** masked: sensitivity only |
| T2T-CN1 v1.0.1 combine/mat/pat | CRGD genome.zju.edu.cn/files/v1.0.1 | exact byte size + gzip CRC (no checksums published) | none; masked in-session (below) |

## 6. CN1 (T2T-CN1, Han Chinese)

* Repo github.com/T2T-CN1/CN1 holds code and annotation BEDs only: rDNA arrays v0.8 mat/pat, 145,472 regulatory elements v0.8. "MF2" is CN1's internal sample name. Sequences and chains come from CRGD; CNCB GWHCBHP/M/Q00000000 and CNGB CNA0069006-8 are not reachable from this sandbox.
* CN1 v1.0.1 combine = 25 contigs, 3,098,889,462 bp, chrY unmasked, chrM 16,571 bp (not rCRS). The analysis set built here masks chrY PAR1 0-2,404,321 and PAR2 65,325,839-65,662,189 (located by aligning the CHM13 chrY PARs; PAR2 from a 97.7%-identity block, PAR1 from a single 2.49 Mb block of only 90.1% gap-inclusive identity, so the PAR1 boundary is approximate) and swaps chrM for rCRS.
* CRGD chains: CN1 v1.0 -> GRCh38.p14 (RefSeq names; 107,295 of 146,059 chains target ALT/patch scaffolds; not netted and overlapping in source) and -> CHM13v2.0. There is no CN1 -> GRCh37 chain, and no v1.0 FASTA (chr15 differs from v1.0.1 by 30,902 bp).
* Self-built chains CN1 v1.0.1 -> hs37d5 and -> GRCh38: minimap2 -cx asm5 --cs, transanno minimap2chain, rescored by aligned bases, chainNet/netChainSubset on the CN1 side, + rCRS identity chain. Coverage: 2.910 Gb aligned to hs37d5, 2.973 Gb to GRCh38. Unliftable (>=5 kb): 177.4 Mb vs hs37d5, 106.5 Mb vs GRCh38. Cross-check vs the official chain: 98.84% of 18,038 jointly liftable random positions agree within 5 bp.
