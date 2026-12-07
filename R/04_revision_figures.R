# Supplementary Figs 13-17 (referee revision, December 2026), drawn in the house style from the aggregate tables of
# the revision tracks (analysis/revision/<track>/tables). One script per figure in R/revision/.
for (n in 13:17) {
  source(sprintf("R/revision/suppfig%d.R", n), local = new.env())
  cat("Supplementary Fig.", n, "written\n")
}
