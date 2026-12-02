# analysis/ — the five analysis tracks

| Directory | Question | Main outputs |
|---|---|---|
| `coverage/` | breadth and depth by reference and lift route; duplicate-rule sensitivity; chrX PAR and chrY losses | `tables/cov/` |
| `simulation/` | mapping accuracy on simulated ancient reads (gargammel), variant accuracy on ancientised GIAB HG002 reads, cost | `tables/sim/` |
| `variants/` | call sets by route, CHM13-native versus GRCh37 calls, ClinVar panel, earlier findings | `tables/var/` |
| `mhc/` | reads and mismatches in the MHC, HLA genes, lift without the deferral rule, *HLA-DQA1* | `tables/mhc/` |
| `pipeline_survey/` | support for T2T references in ancient-DNA pipelines | tables in the directory itself |
| `review_checks/` | read-level tests of an external critique (lift yield, duplicates in divergence, ClinVar read counts, seed length) | `results/review_checks/` (code only so far) |

Each directory has a `README.md` (methods as run), a `RESULTS.md` (findings, including null and negative results) and
its code. All tracks start from the BAMs produced by `scripts/run_full.py`.
