# Supplementary Fig. 17: calls private to one reference, screen verdicts and fate of paralogue artefacts after lifting
# (revision track F). Run from the repository root: Rscript R/revision/suppfig17.R
# Data: aggregate tables in analysis/revision/F/tables (counts of sites; no genotypes, no gene names).
source("R/theme_adna.R")
Ft <- "analysis/revision/F/tables/"
refs <- c("GRCh37", "GRCh38", "T2T-CHM13", "T2T-CN1")
lab_txt <- function(...) geom_text(..., size = 1.83, family = fam)

# ---- a: screen verdict of the private sites that are not reference-allele differences ----
verd_lab <- c(paralogue_artefact = "Paralogue artefact", absent_sequence_artefact = "Absent-sequence artefact",
              paralogue_reads_not_moved = "Paralogue or absent-sequence class, reads do not move", moved_no_paralogue_detected = "Reads move, no copy detected",
              not_paralogue = "Not paralogue", unresolved = "Unresolved")
verd_col <- c("#882255", "#CC6677", "#DDCC77", "#6699CC", "#BBBBBB", "#333333")
vw <- rd(paste0(Ft, "paralogue_verdict_by_reference.tsv"))
stopifnot(setequal(vw$calling_reference, refs), all(rowSums(vw[, c(names(verd_lab), "reference_allele_difference")]) == vw$total_private))
n_drawn <- sum(vw[, names(verd_lab)])
tot <- colSums(vw[, names(verd_lab)])
key <- setNames(sprintf("%s: %s (%.1f%%)", verd_lab, comma(tot), 100 * tot / n_drawn), names(verd_lab))
ylab <- vw %>% transmute(calling_reference, y = sprintf("%s\n+%s reference-allele differences\n(%.1f%% of %s private sites)", sub("T2T-", "", calling_reference), comma(reference_allele_difference),
                                                       100 * reference_allele_difference / total_private, comma(total_private)))
va <- vw %>% pivot_longer(all_of(names(verd_lab)), names_to = "verdict", values_to = "n") %>% left_join(ylab, by = "calling_reference") %>%
  mutate(y = factor(y, levels = rev(ylab$y[match(refs, ylab$calling_reference)])), verdict = factor(key[verdict], levels = key)) %>%
  arrange(y, verdict) %>% group_by(y) %>% mutate(mid = cumsum(n) - n / 2, total = sum(n)) %>% ungroup()
ta <- va %>% group_by(y, total) %>% summarise(unres = n[verdict == key[["unresolved"]]], .groups = "drop") %>%
  mutate(lab = ifelse(unres > 0, sprintf("%s (%d unresolved)", comma(total), unres), comma(total)))
pa <- ggplot(va, aes(n, y, fill = verdict)) + geom_col(position = position_stack(reverse = TRUE), width = 0.62) +
  lab_txt(data = filter(va, n >= 50), aes(x = mid, label = comma(n), colour = verdict), show.legend = FALSE) +
  lab_txt(data = ta, aes(x = total, y = y, label = lab), inherit.aes = FALSE, hjust = -0.12, colour = "grey15") +
  scale_fill_manual(values = setNames(verd_col, key), name = NULL, drop = FALSE) +
  scale_colour_manual(values = setNames(c("white", "grey10", "grey10", "grey10", "grey10", "white"), key), guide = "none") +
  scale_x_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.12))) +
  labs(x = sprintf("Private sites that are not reference-allele differences (n = %s)", comma(n_drawn)), y = NULL,
       title = sprintf("High-tier sites private to one reference (n = %s), by screen verdict", comma(sum(vw$total_private))),
       subtitle = sprintf("The %s reference-allele differences (%.1f%%) are not drawn; their numbers are given beside the reference names",
                          comma(sum(vw$reference_allele_difference)), 100 * sum(vw$reference_allele_difference) / sum(vw$total_private))) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) + theme(legend.position = "bottom", axis.text.y = element_text(lineheight = 0.95))

# ---- b, c: fate of the paralogue artefacts private to each T2T assembly in the lifts from that assembly ----
fate_lab <- c(n_survives = "Survives as a high-tier call", n_single_library = "Passes in one library only", n_lost = "Lost", n_no_image = "No image in the target build")
fate_col <- setNames(c("#01665E", "#80CDC1", "#D9D9D9", "white"), fate_lab)
lift_lab <- c(chm13_to_grch37 = "CHM13 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch37 = "CN1 → GRCh37", cn1_to_grch38 = "CN1 → GRCh38")
sv <- rd(paste0(Ft, "paralogue_artefact_lift_survival.tsv"))
stopifnot(all(sv$n_survives + sv$n_single_library + sv$n_lost + sv$n_no_image == sv$n_artefacts), all(sv$n_artefacts - sv$n_no_image == sv$n_imaged),
          all(abs(100 * sv$n_survives / sv$n_imaged - sv$pct_survives_of_imaged) < 0.051),
          all(sv$n_artefacts == vw$paralogue_artefact[match(sv$calling_reference, vw$calling_reference)]))
xmax <- max(sv$n_artefacts)
fate_panel <- function(ref, legend) {
  d <- sv %>% filter(calling_reference == ref) %>% mutate(lift = fct_rev(fct_inorder(lift_lab[lift])))
  l <- d %>% pivot_longer(all_of(names(fate_lab)), names_to = "fate", values_to = "n") %>% mutate(fate = factor(fate_lab[fate], levels = fate_lab)) %>%
    arrange(lift, fate) %>% group_by(lift) %>% mutate(mid = cumsum(n) - n / 2) %>% ungroup()
  ggplot(l, aes(n, lift, fill = fate)) + geom_col(position = position_stack(reverse = TRUE), width = 0.5, colour = "grey35", linewidth = 0.2) +
    lab_txt(aes(x = mid, label = n, colour = fate), show.legend = FALSE) +
    lab_txt(data = d, aes(x = 3, y = lift, label = sprintf("%d of the %d with an image survive (%.1f%%)", n_survives, n_imaged, pct_survives_of_imaged)),
            inherit.aes = FALSE, hjust = 0, nudge_y = 0.4, colour = "grey15") +
    scale_fill_manual(values = fate_col, name = NULL, drop = FALSE) + scale_colour_manual(values = setNames(c("white", "grey15", "grey15", "grey15"), fate_lab), guide = "none") +
    scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0.02))) + scale_y_discrete(expand = expansion(add = c(0.45, 0.65))) +
    labs(x = "Paralogue-artefact sites", y = NULL, title = sprintf("%s-private paralogue artefacts after lifting (n = %d)", sub("T2T-", "", ref), d$n_artefacts[1])) +
    theme(legend.position = if (legend) "bottom" else "none")
}
pb <- fate_panel("T2T-CHM13", FALSE)
pc <- fate_panel("T2T-CN1", TRUE)

p <- pa / pb / pc + plot_layout(heights = c(4.6, 2, 2)) + plot_annotation(tag_levels = "a")
save_fig(p, "fig/SuppFig17_paralogue_screen", 183, 128)

cat("panel a, verdict counts:\n"); print(vw, width = 200); print(key)
cat("panel b, c:\n"); print(sv, width = 200)
cat("Supplementary Fig. 17 done\n")
