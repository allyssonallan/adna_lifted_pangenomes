# regions/ — region resource pack


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

`build_pack.py` builds, for hs37d5, GRCh38, T2T-CHM13 and T2T-CN1, sorted BED files with contig names matched to each build: Genome in a Bottle stratifications v3.6 (difficult regions, low mappability, segmental duplications, tandem repeats, extreme GC, MHC, KIR, VDJ, false and collapsed duplications of GRCh38), the challenging-gene (CMRG) benchmark v1.00, GENCODE v35 CDS and genes. `MANIFEST.tsv` lists every BED with its interval count, size and source.

The complete pack (643 MB unpacked) is in the data deposit (`docs/DRYAD.md`), because upstream releases change. `pack/` holds only the three BED files that the paper level reads.

Known defect: `cn1/cds_named.bed` of pack v1 names 86,672 of 196,139 rows by mRNA identifier; the repaired file `cn1_cds_named.repaired.bed` is in the deposit and was used for the coverage analysis.
