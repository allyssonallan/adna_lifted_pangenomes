# R/ — figures and workbook (R 4.5.3, ggplot2, ggstatsplot, patchwork)

| File | Purpose |
|---|---|
| `00_make_workbook.R` | Build the results workbook from the tidy sheet TSVs in wb/ (index: wb/_index.tsv) |
| `01_figure1.R` | Main Figures 1-4 and Supplementary Figs 11-12 |
| `02_supplementary_figures.R` | ===== Supplementary Fig. 1: authentication and QC ===== |
| `03_supplementary_figure10.R` | ---- a: duplicate-rule sensitivity (all primary-library comparisons) |
| `04_revision_figures.R` | Supplementary Figs 13-17 (referee revision): runs `revision/suppfig13.R` to `suppfig17.R`, which draw the figures from the aggregate tables in `analysis/revision/<track>/tables/` |
| `theme_adna.R` | One colour per reference, reused in every panel (Okabe-Ito based, colour-vision-deficiency safe). CN1 is the focal series. |

Run from the repository root (`make figures`, `make workbook`). Inputs are `fig_data/` and `wb/`; outputs go to `fig/`
(PDF by `cairo_pdf`, PNG at 300 dpi by `ragg`) and to `leviosam2_aDNA_results_workbook.xlsx`.
Colours are fixed per reference in `theme_adna.R` (colour-vision-deficiency safe). The typeface is Liberation Sans;
if it is not installed the system default sans-serif is used and text metrics change slightly.
