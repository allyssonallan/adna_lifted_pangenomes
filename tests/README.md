# tests/ — reproduction check

`check_reproduction.py` compares the sha256 of every file in `fig_data/`, `wb/`, the four synthesis tables and
`numbers/N_all.json` with `expected_checksums.tsv` (the submitted versions), and checks that the figures, the workbook
and the manuscript files exist. `make check` runs it; it exits non-zero on any difference.
Figures, the workbook and DOCX/PDF files are not compared byte for byte, because they embed time stamps and depend on
installed fonts.
