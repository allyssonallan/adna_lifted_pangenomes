suppressPackageStartupMessages({library(tidyverse); library(patchwork); library(ggdist); library(ggbeeswarm); library(ggrepel); library(ggtext); library(ggh4x); library(scico); library(MetBrewer); library(ggstatsplot); library(scales)})
# One colour per reference, reused in every panel (Okabe-Ito based, colour-vision-deficiency safe). CN1 is the focal series.
ref_cols  <- c("GRCh37 (hs37d5)" = "#8A8F98", "GRCh38" = "#56B4E9", "T2T-CHM13" = "#0072B2", "T2T-CN1" = "#D55E00")
ref_short <- c(hs37d5 = "GRCh37 (hs37d5)", grch38 = "GRCh38", chm13 = "T2T-CHM13", cn1 = "T2T-CN1")
src_cols  <- c("T2T-CHM13" = "#0072B2", "T2T-CN1" = "#D55E00")
fam <- "Liberation Sans"
base_pt <- 6.5
theme_adna <- function(base_size = base_pt) {
  theme_classic(base_size = base_size, base_family = fam) %+replace% theme(
    plot.title = element_text(size = base_size, face = "plain", hjust = 0, margin = margin(b = 2)),
    plot.title.position = "plot",
    plot.subtitle = element_text(size = base_size - 1, colour = "grey30", hjust = 0, margin = margin(b = 2)),
    axis.title = element_text(size = base_size), axis.text = element_text(size = base_size - 1, colour = "grey15"),
    axis.line = element_line(linewidth = 0.25, colour = "grey15"), axis.ticks = element_line(linewidth = 0.25, colour = "grey15"),
    axis.ticks.length = unit(1.5, "pt"),
    legend.title = element_text(size = base_size - 0.5), legend.text = element_text(size = base_size - 1),
    legend.key.size = unit(6, "pt"), legend.background = element_blank(), legend.box.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
    strip.background = element_blank(), strip.text = element_text(size = base_size - 0.5, hjust = 0, margin = margin(b = 1)),
    panel.grid = element_blank(), plot.tag = element_text(size = base_size + 2.5, face = "bold", family = fam),
    plot.margin = margin(3, 4, 2, 3))
}
theme_set(theme_adna())
save_fig <- function(p, stem, w_mm, h_mm) {
  ggsave(paste0(stem, ".pdf"), p, width = w_mm, height = h_mm, units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), p, width = w_mm, height = h_mm, units = "mm", dpi = 300, device = ragg::agg_png)
}
rd <- function(f) readr::read_tsv(f, show_col_types = FALSE, na = c("", "NA", "nan"))

# Workbook sheet TSV by name, independent of its number (sheets are renumbered by derive/)
wbs <- function(name) { f <- Sys.glob(sprintf("wb/T??_%s.tsv", name)); stopifnot(length(f) == 1); f }
