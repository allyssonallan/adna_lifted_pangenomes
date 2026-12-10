# tests/ — reproduction check

`check_reproduction.py` compares the sha256 of every file in `fig_data/`, `wb/`, the four synthesis tables and
`numbers/N_all.json` with `expected_checksums.tsv`, and checks that the figures and the workbook exist. `make check` runs it; it exits non-zero on any difference.
Figures and the workbook are not compared byte for byte, because they embed time stamps and depend on
installed fonts.
