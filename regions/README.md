# regions/ — region resource pack

`build_pack.py` builds, for hs37d5, GRCh38, T2T-CHM13 and T2T-CN1, sorted BED files with contig names matched to each
build: Genome in a Bottle stratifications v3.6 (difficult regions, low mappability, segmental duplications, tandem
repeats, extreme GC, MHC, KIR, VDJ, false and collapsed duplications of GRCh38), the challenging medically relevant
gene benchmark v1.00, GENCODE v35 CDS and genes, and the ClinVar panel of pathogenic or likely pathogenic positions
with review status of at least two stars (hs37d5). `MANIFEST.tsv` lists every BED with its interval count, size and
source.

The complete pack (643 MB unpacked) is in the data deposit (`docs/DRYAD.md`), because upstream releases change.
`pack/` holds only the three BED files that the paper level reads.

Known defect: `cn1/cds_named.bed` of pack v1 names 86,672 of 196,139 rows by mRNA identifier; the repaired file
`cn1_cds_named.repaired.bed` is in the deposit and was used for the coverage analysis.
