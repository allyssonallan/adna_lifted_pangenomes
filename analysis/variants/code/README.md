# analysis/variants/code/ — code of the variants analysis


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

Run order, arguments and versions are in `../README.md`.

| File | Purpose |
|---|---|
| `var_12_call_arms.py` | Six-arm extension of 12_call_variants.py: the SAME caller, filters and per-genotype QC, applied to the direct GRC BAMs and the levioSAM2-lifted BAMs (GRCh37 = hs37d5 and GRCh38 coordinates). |
| `var_15_validate_chainlift.py` | Validation of the chain-block lift (var_chainlift.py) against CrossMap on the 194,934 CHM13 pass sites. |
| `var_20_compare_arms.py` | Part B: compare direct vs CHM13-lifted vs CN1-lifted call sets within one coordinate system. |
| `var_22_contig_scope.py` | Contig-scope sensitivity for Part B: the direct arms call variants on the hs37d5 decoy / unplaced contigs, where no 1000 Genomes site can exist; the lifted arms carry few reads there. |
| `var_25_site_pileup.py` | All-allele read counts at a fixed list of positions, on the calling BAMs of one arm, with the SAME read filters as the caller (bcftools mpileup -q 25 -Q 30 --max-depth 2000, BAQ on, deduplicated + 3 bp end-clipped reads). |
| `var_27_read_trace.py` | Where do the reads behind arm-private high-tier sites sit in the other arm? (remove / add / move) |
| `var_35_paralogue_site_read_origin.py` | Where the reads behind the CHM13-native paralogue-artefact calls at *CFH* and *KRT14* align on direct hs37d5 mapping (aggregate read counts). |
| `var_40_chm13_vs_hs37d5.py` | Part C: bring the existing CHM13-native calls into GRCh37 coordinates and compare them with the direct hs37d5 calls. |
| `var_90_assemble.py` | Assemble the deliverable tables of the Variants track from the per-step outputs (B/, C/, D/, trace/). |
| `var_chainlift.py` | Chain-block liftover helper (position level, both directions, with multiplicity), used to explain CrossMap results. |
| `var_fetch_ranged.py` | Ranged parallel download (EBI FTP-over-HTTPS is slow per connection). |
| `var_lib.py` | Shared helpers for the Variants track comparison scripts (var_20..var_40). |
