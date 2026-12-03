# tables/ — result tables (inputs of the paper level)


> Health-related analyses (ClinVar panel, carrier counts, follow-up of earlier health-related findings) were removed from this study in December 2026; the study makes no health-related inference.

| Directory | Produced by |
|---|---|
| `existing/` | `scripts/` (full run, QC, comparison, new sequence, literature validation) |
| `cov/` | `analysis/coverage/` |
| `sim/` | `analysis/simulation/` |
| `var/` | `analysis/variants/` |
| `mhc/` | `analysis/mhc/` |
| `pipe/` | `analysis/pipeline_survey/` |

`derive/01_derive_tables_and_numbers.py` reads these tables and writes `fig_data/`, `wb/`, `numbers/N_all.json` and three synthesis tables in this directory (`difficult_gene_breadth_changes.tsv`, `findings_by_strength.tsv`, `audit_headline_numbers.tsv`).
