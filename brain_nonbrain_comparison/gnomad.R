# Supplementary Figure S6: rare-variant proportions.
.libPaths(c("R_libs", .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
outdir <- "rev2/reviewer2_S6_audit"
figure_file <- "rev2/Supplementary Figures/Supplementary Figure S6.pdf"
legacy_figure_file <- "brain_vs._non-brain/rare_allele_proportion.pdf"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(figure_file), recursive = TRUE, showWarnings = FALSE)
groups <- list(
  "Region-specificity" = c("Elevated in at least one region", "Low region-specificity", "Not detected"),
  "Tissue-specificity" = c("Elevated in brain", "Elevated in non-brain", "Low tissue-specificity")
)
cols <- c("Elevated in brain" = "#b5dfcc", "Elevated in non-brain" = "#fdcdac",
          "Low tissue-specificity" = "#cbd5e8", "Elevated in at least one region" = "#f2e8db",
          "Low region-specificity" = "#bf8552", "Not detected" = "#5e3023")
read_AF <- function(filename) {
  fields <- count.fields(filename, sep = "\t", quote = "", comment.char = "")
  stopifnot(length(fields) > 0, all(fields %in% c(1L, 2L)))
  x <- read.delim(filename, header = FALSE, fill = TRUE,
                  col.names = c("row", "Proportion"), stringsAsFactors = FALSE,
                  na.strings = c("", "NA", "NaN"), quote = "", comment.char = "")
  stopifnot(!anyNA(x$row), !anyDuplicated(x$row), is.numeric(x$Proportion),
            all(is.na(x$Proportion) | (is.finite(x$Proportion) & x$Proportion >= 0 & x$Proportion <= 1)))
  x
}
AF <- list(pgene = read_AF("brain_vs._non-brain/gnomad/pgene.AF.prop.txt"),
           pc = read_AF("brain_vs._non-brain/gnomad/protein_coding.AF.txt"))
titles <- c(pgene = "Pseudogene", parent = "Parent gene", pc = "Protein-coding gene")
all_tests <- all_data <- all_summary <- all_excluded <- plots <- list()
for (cohort in names(titles)) {
  cohort_data <- cohort_tests <- list()
  for (analysis in names(groups)) {
    kind <- if (analysis == "Region-specificity") "region" else "tissue"
    cl <- read.delim(paste0("brain_vs._non-brain/", kind, "_specificity/", cohort, "_", kind,
                           "_specificity.txt"), stringsAsFactors = FALSE)
    stopifnot(all(c("row", "subtype", "group") %in% names(cl)),
              !anyDuplicated(cl$row), !anyNA(cl$row), !anyNA(cl$subtype),
              !anyNA(cl$group), all(cl$group == analysis),
              all(cl$subtype %in% groups[[analysis]]))
    dat <- merge(cl, if (cohort == "pgene") AF$pgene else AF$pc, by = "row", all.x = TRUE)
    stopifnot(nrow(dat) == nrow(cl), !anyDuplicated(dat$row))
    dat$biotype <- unname(titles[cohort])
    key <- paste(cohort, analysis)
    all_excluded[[key]] <- dat[!is.finite(dat$Proportion), ]
    dat <- dat[is.finite(dat$Proportion), ]
    cohort_data[[analysis]] <- dat
    tt <- do.call(rbind, lapply(combn(groups[[analysis]], 2, simplify = FALSE), function(pair) {
      a <- dat$Proportion[dat$subtype == pair[1]]
      b <- dat$Proportion[dat$subtype == pair[2]]
      stopifnot(length(a) > 0, length(b) > 0)
      w <- wilcox.test(a, b, alternative = "two.sided", exact = FALSE, correct = TRUE)
      data.frame(group = analysis, .y. = "Proportion", group1 = pair[1], group2 = pair[2],
                 n1 = length(a), n2 = length(b), statistic = unname(w$statistic), p = w$p.value)
    }))
    tt$p.adj <- p.adjust(tt$p, "BH")
    tt$p.adj.signif <- ifelse(tt$p.adj < 0.0001, "****", ifelse(tt$p.adj < 0.001, "***",
                              ifelse(tt$p.adj < 0.01, "**", ifelse(tt$p.adj < 0.05, "*", "ns"))))
    cohort_tests[[analysis]] <- tt
    all_summary[[key]] <- do.call(rbind, lapply(groups[[analysis]], function(g) {
      v <- dat$Proportion[dat$subtype == g]
      data.frame(biotype = unname(titles[cohort]), group = analysis, subtype = g,
                 cohort_n = sum(cl$subtype == g), variant_proportion_n = length(v), median = median(v))
    }))
  }
  dat <- do.call(rbind, cohort_data)
  tt <- do.call(rbind, cohort_tests)
  all_data[[cohort]] <- dat
  all_tests[[cohort]] <- cbind(biotype = unname(titles[cohort]), tt)
  dat$group <- factor(dat$group, levels = names(groups))
  dat$subtype <- factor(dat$subtype, levels = unlist(groups, use.names = FALSE))
  p <- ggplot(dat, aes(subtype, Proportion, fill = subtype)) + geom_boxplot() +
    facet_wrap(~group, scales = "free_x", nrow = 1) + scale_fill_manual(values = cols) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1.15)) +
    labs(x = "", y = "Rare variant proportion", title = unname(titles[cohort])) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1))
  sig <- tt[tt$p.adj < 0.05, ]
  if (nrow(sig)) {
    sig$x1 <- vapply(seq_len(nrow(sig)), function(i) match(sig$group1[i], groups[[sig$group[i]]]), integer(1))
    sig$x2 <- vapply(seq_len(nrow(sig)), function(i) match(sig$group2[i], groups[[sig$group[i]]]), integer(1))
    stopifnot(!anyNA(sig$x1), !anyNA(sig$x2), all(sig$x1 < sig$x2))
    sig$y <- ifelse(sig$x2 - sig$x1 == 2, 1.105, ifelse(sig$x1 == 1, 1.015, 1.06))
    sig$group <- factor(sig$group, levels = names(groups))
    p <- p +
      geom_segment(data = sig, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
      geom_segment(data = sig, aes(x = x1, xend = x1, y = y - 0.015, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
      geom_segment(data = sig, aes(x = x2, xend = x2, y = y - 0.015, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
      geom_text(data = sig, aes(x = (x1 + x2)/2, y = y + 0.012, label = p.adj.signif), inherit.aes = FALSE, size = 3)
  }
  plots[[cohort]] <- p
}
results <- do.call(rbind, all_tests)
stopifnot(nrow(results) == 18, all(results$.y. == "Proportion"))
p <- plots$pgene / plots$parent / plots$pc + plot_layout(axes = "collect")
ggsave(figure_file, p, width = 8, height = 12, units = "in")
legacy_backup <- file.path(outdir, "previous_rare_allele_proportion.pdf")
if (file.exists(legacy_figure_file) && !file.exists(legacy_backup)) {
  stopifnot(file.copy(legacy_figure_file, legacy_backup))
}
stopifnot(file.copy(figure_file, legacy_figure_file, overwrite = TRUE))
for (cohort in names(titles)) {
  tt <- all_tests[[cohort]][, setdiff(names(all_tests[[cohort]]), "biotype")]
  old <- paste0("brain_vs._non-brain/tables/rare_prop_", cohort, "_wilcox_test.txt")
  backup <- file.path(outdir, paste0("previous_rare_prop_", cohort, "_wilcox_test.txt"))
  if (file.exists(old) && !file.exists(backup)) stopifnot(file.copy(old, backup))
  write.table(tt, old, sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(results, file.path(outdir, "S6_pairwise_wilcoxon_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(results[results$p.adj < 0.05, ], file.path(outdir, "S6_significant_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, all_summary), file.path(outdir, "S6_group_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, all_data), file.path(outdir, "S6_gene_proportions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, all_excluded), file.path(outdir, "S6_excluded_missing_proportions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  "S6 was recomputed from gene-level gnomAD proportions; raw variant filtering was not rerun.",
  "Pseudogene input: brain_vs._non-brain/gnomad/pgene.AF.prop.txt",
  "Parent and protein-coding input: brain_vs._non-brain/gnomad/protein_coding.AF.txt",
  "Two-sided Wilcoxon rank-sum tests; asymptotic P-values with tie and continuity corrections.",
  "BH adjustment separately within each biotype and tissue/region analysis (three comparisons).",
  "Missing proportions are excluded, not imputed as zero. Previous saved tables and the legacy figure are retained.",
  "Plots and annotations use the same gene-level values and full-precision adjusted P-values.",
  "The original gnomad.R entry point runs this analysis in a private environment.",
  capture.output(sessionInfo())
), file.path(outdir, "README.txt"))
cat("Saved", figure_file, "\n")
