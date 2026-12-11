# tests/ — reproduction check

`check_reproduction.py` compares the sha256 of every file in `fig_data/`, `wb/`, the four synthesis tables and
`numbers/N_all.json` with `expected_checksums.tsv`, the sha256 of every PNG figure in `fig/` with
`expected_figure_checksums.tsv`, and checks that the workbook exists. `make check` runs it; it exits non-zero on any
difference (`--data-only` skips the figures).
PNG figures (ragg) carry no time stamp and reproduce byte for byte, provided the figure font, Liberation Sans, is
found: `envs/results.yml` installs it (r-fontliberation) and `R/theme_adna.R` adds it to fontconfig. Without it,
fontconfig substitutes a wider font and every figure differs. After an intended change to a figure, regenerate
`expected_figure_checksums.tsv`. PDFs and the workbook are not compared: cairo embeds random font-subset names in the
PDFs, and the workbook stores time stamps.

## Synthetic regression tests

Run `python -m unittest discover -s tests -p 'test_*.py'` from the repository root. Tests cover nested BED intervals, VCF boundaries, lift dependencies and failure propagation without downloading genomes. The mapping scheduler rejects legacy `.done` caches without a run manifest; use a fresh output directory for those runs or when inputs/settings change. The manifest uses file metadata for large files, not full content checksums. Damage QC now retries incomplete outputs and reports missing required metrics rather than classifying them as OK.
