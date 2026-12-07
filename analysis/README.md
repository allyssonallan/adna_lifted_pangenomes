# analysis/ — the five analysis tracks


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

| Directory | Question | Main outputs |
|---|---|---|
| `coverage/` | breadth and depth by reference and lift route; duplicate-rule sensitivity; chrX PAR and chrY losses | `tables/cov/` |
| `simulation/` | mapping accuracy on simulated ancient reads (gargammel), variant accuracy on ancientised GIAB HG002 reads, cost | `tables/sim/` |
| `variants/` | call sets by route, CHM13-native versus GRCh37 calls, earlier findings | `tables/var/` |
| `mhc/` | reads and mismatches in the MHC, HLA genes, lift without the deferral rule, *HLA-DQA1* | `tables/mhc/` |
| `pipeline_survey/` | support for T2T references in ancient-DNA pipelines | tables in the directory itself |
| `review_checks/` | read-level tests of an external critique (lift yield, duplicates in divergence, seed length) | `review_checks/tables/` |
| `revision/` | referee revision, December 2026, tracks B-G: ancestry controls, lift controls, reference bias, CN1 chains and deferral regions, paralogue screen, sensitivity analyses (index in `revision/README.md`) | `revision/<track>/tables/` |

Each directory has a `README.md` (methods as run), a `RESULTS.md` (findings, including null and negative results) and its code. All tracks start from the BAMs produced by `scripts/run_full.py`.
