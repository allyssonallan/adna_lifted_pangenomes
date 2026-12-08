# derive/ — from result tables to figure data, workbook sheets and summary numbers

| File | Purpose |
|---|---|
| `01_derive_tables_and_numbers.py` | reads `tables/` and `regions/pack/`; writes `fig_data/*.tsv` (figure inputs), `wb/*.tsv` and `wb/_index.tsv` (workbook sheets), four synthesis tables in `tables/`, and `numbers/N_all.json` (every summary number, by key) |
| `03_revision_tracks.py` | referee revision (December 2026): reads the aggregate tables in `analysis/revision/<track>/tables/`; appends workbook sheets T41 onwards to `wb/` and the revision numbers to `numbers/N_all.json` (run after `01`) |

`01_derive_tables_and_numbers.py` is the ordered record of the analysis cells that were run interactively while the
results were assembled, with the exploratory print statements left in. Cells that only copied files or wrote the R
scripts are not included. Run it from the repository root (`make derive`); its output is
checked by `tests/check_reproduction.py`.
