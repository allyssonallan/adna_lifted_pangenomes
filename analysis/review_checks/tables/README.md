# analysis/review_checks/tables/

Outputs of the review checks (24 primary libraries; see `../RESULTS.md` for the verdicts).
| File | Content |
|---|---|
| `review_divergence_per_library.tsv` | per library x read set (no dedup, 5′ dedup on each reference, fragment dedup, random 300 k) x comparison x metric: n, relative change, normal and block-bootstrap 95% CI |
| `review_divergence_summary.tsv` | cohort medians and counts of libraries with CI below or above zero (other mismatches) |
| `review_lift_decomposition_per_library.tsv`, `_pooled.tsv` | lifted-only reads by MAPQ on the other references, strata, defer BED, unique 5′ positions |
| `review_lift_symmetric_per_library.tsv`, `_pooled.tsv` | net gain before and after the symmetric filter; reads confident in exactly one reference |
| `review_seed_Enoque65.tsv` | seed 32 vs 1024 on 10,024,021 Enoque65 reads |
| `review_lindo125_checks.txt` | Lindo125 chr17, *KRT14*, *CFH* and ClinVar read checks |
The extraction pass is I/O-bound (about 30 minutes at 64 processes on the project machine; the page cache grows by
the volume read). The `.npz` arrays take about 60 GB.

## Notes
* Read names are hashed (64-bit); a collision between two reads of one library is improbable at these read counts
  but not excluded.
* Duplicate removal here uses the 5′ position and strand of the read in the named reference, the rule of
  `samtools markdup` for single-end data; fragment-level removal adds the read length. The representative of a
  duplicate set is the read with the smallest name hash.
* Only the Brazil exports are excluded; every statistic covers the 24 primary libraries.
