# Build the results workbook from the tidy sheet TSVs in wb/ (index: wb/_index.tsv)
suppressPackageStartupMessages({library(openxlsx); library(data.table)})
idx <- fread("wb/_index.tsv")
wb <- createWorkbook(creator = "levioSAM2 aDNA study")
hs <- createStyle(textDecoration = "bold", fgFill = "#0072B2", fontColour = "white", wrapText = TRUE, valign = "top", border = "Bottom")
ts <- createStyle(textDecoration = "bold", fontSize = 13)
addWorksheet(wb, "README")
readme <- c(
 "T2T-first mapping and damage-aware levioSAM2 lift-over for ancient DNA: results workbook",
 "",
 "Cohort: 24 primary libraries (23 Lindo et al. 2016 Prince Rupert Harbour exome captures, PRJNA288803; Enoque65 shotgun, PRJEB9733) + 2 sensitivity libraries (Brazil2, Brazil12; 10% subsample of GRCh37-ordered exports, provisional, excluded from headline statistics).",
 "Arms: direct mapping to hs37d5 (GRCh37), GRCh38 no-alt, T2T-CHM13v2.0 (chrY PAR masked, rCRS) and T2T-CN1 v1.0.1 (chrY PAR masked, rCRS); levioSAM2 lift CHM13->GRCh37, CHM13->GRCh38, CN1->GRCh37, CN1->GRCh38 (aDNA wrapper: commit rules MAPQ>=25 and edit distance <=5).",
 "Read filter for coverage and variants: primary alignments, MAPQ>=25, duplicates removed. Libraries are the statistical unit (n = 24 unless stated); CIs are bootstrap or Hodges-Lehmann 95% intervals; p-values are two-sided Wilcoxon signed-rank, BH-adjusted where noted.",
 "Governance: the Lindo exomes are covered by an agreement with the Metlakatla and Lax Kw'alaams First Nations. Health-relevant variants are reported in aggregate only; no sheet contains per-individual genotypes at clinically relevant sites. Per-library sheets contain technical metrics only.",
 "Simulation: S1 = gargammel 1.1.4 ancient reads from a 1000 Genomes AMR donor on a GRCh37 backbone (favours direct GRCh37 mapping); S2 = real GIAB HG002 exome reads ancientised with gargammel deamSim, benchmarked with rtg vcfeval against GIAB v4.2.1 and CMRG v1.00; S3 = compute cost.",
 "",
 "Sheet index:")
writeData(wb, "README", readme, startRow = 1)
addStyle(wb, "README", ts, rows = 1, cols = 1)
writeData(wb, "README", as.data.frame(idx), startRow = length(readme) + 1, headerStyle = hs)
setColWidths(wb, "README", cols = 1:5, widths = c(28, 110, 45, 8, 8))
for (s in idx$sheet) {
  d <- fread(file.path("wb", paste0(s, ".tsv")), na.strings = c("", "NA", "nan"))
  addWorksheet(wb, s)
  writeData(wb, s, paste0(s, ": ", idx[sheet == s]$description), startRow = 1)
  addStyle(wb, s, createStyle(textDecoration = "italic"), rows = 1, cols = 1)
  writeData(wb, s, paste0("Source: ", idx[sheet == s]$source), startRow = 2)
  writeDataTable(wb, s, d, startRow = 4, tableStyle = "TableStyleLight9", headerStyle = hs, withFilter = TRUE)
  freezePane(wb, s, firstActiveRow = 5)
  setColWidths(wb, s, cols = seq_len(ncol(d)), widths = pmin(pmax(nchar(names(d)) + 2, 10), 40))
  num <- which(sapply(d, function(x) is.double(x) && any(abs(x - round(x)) > 0, na.rm = TRUE)))
  if (length(num)) addStyle(wb, s, createStyle(numFmt = "0.0000"), rows = 5:(nrow(d) + 4), cols = num, gridExpand = TRUE, stack = TRUE)
}
saveWorkbook(wb, "leviosam2_aDNA_results_workbook.xlsx", overwrite = TRUE)
cat(length(sheets(wb)), "sheets;", round(file.size("leviosam2_aDNA_results_workbook.xlsx")/1e6, 1), "MB\n")
