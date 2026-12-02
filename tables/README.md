# tables/ — result tables (inputs of the paper level)

| Directory | Produced by |
|---|---|
| `existing/` | `scripts/` (full run, QC, comparison, new sequence, literature validation) |
| `cov/` | `analysis/coverage/` |
| `sim/` | `analysis/simulation/` |
| `var/` | `analysis/variants/` |
| `mhc/` | `analysis/mhc/` |
| `pipe/` | `analysis/pipeline_survey/` |

`derive/01_derive_tables_and_numbers.py` reads these tables and writes `fig_data/`, `wb/`, `numbers/N_all.json` and
four synthesis tables in this directory (`health_synthesis.tsv`, `health_gene_breadth_changes.tsv`,
`findings_by_strength.tsv`, `audit_headline_numbers.tsv`).
