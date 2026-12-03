# analysis/review_checks/code/

Scripts of the review checks; see `../README.md` for inputs, order of execution and the claim each one tests.

| File | Role |
|---|---|
| `extract.py` | per-read records from one BAM and chromosome group (`.npz`) |
| `drive_extract.py` | runs `extract.py` over 24 libraries x 8 arms x 6 groups in a process pool |
| `test_mm.py` | checks the MD-tag mismatch counter against `scripts/10_full_compare.py` |
| `join_div.py` | divergence with and without duplicate removal, normal and block-bootstrap CIs |
| `join_lift.py` | decomposition of lifted-only and direct-only confident reads per lift route |
| `lindo125_checks.py` | chr17, *KRT14*, *CFH* read-level checks in one library |
| `join_lift_sym.py` | symmetric lifted-only / direct-only test and single-reference confident reads |
| `summarize_div.py` | pools `join_div.py` outputs into `review_divergence_summary.tsv` |
| `summarize_lift.py` | pools `join_lift.py` outputs |
| `seed_compare.py` | compares the two seed settings |
| `run_seed.sh` | bwa aln seed length 32 versus 1024 on an untreated shotgun subsample |
