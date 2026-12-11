#!/usr/bin/env Rscript
library(data.table)

all_summary <- list()
for (short in c("ASD", "BD", "SCZ")) {
  p <- file.path("code/results", paste0(tolower(short), "_pseudogene_cell_sensitivity"))
  s <- fread(file.path(p, "summary.tsv"))
  s[, disease := short]
  setcolorder(s, c("disease", setdiff(names(s), "disease")))
  original <- fread(file.path("DEG_across_disorders/DEG/Capstone/pgene/raw",
    paste0(short, "_DE.txt")))
  original <- original[!is.na(padj) & padj < 0.05,
    .(gene, original_log2FC = log2FoldChange, original_padj = padj)]
  x <- fread(file.path(p, paste0(short, "_pgene_cell_comparison.tsv.gz")))
  s[, `:=`(
    n_baseline_sig_cell_nonconverged = sum(x$significant_no_cell &
      is.na(x$pvalue_cell)),
    n_baseline_sig_converged_lost_fdr = sum(x$significant_no_cell &
      !is.na(x$pvalue_cell) & !x$significant_cell),
    n_cell_sig_gained = sum(!x$significant_no_cell & x$significant_cell))]
  all_summary[[short]] <- s
  tracking <- merge(original,
    x[, .(gene, matched_log2FC = log2FC_no_cell,
      matched_padj = padj_no_cell, cell_log2FC = log2FC_cell,
      cell_padj = padj_cell)], by = "gene", all.x = TRUE)
  tracking[, status := fifelse(is.na(matched_log2FC),
    "not_in_matched_expression_set",
    fifelse(is.na(cell_log2FC), "cell_model_not_converged", "tested"))]
  tracking[, same_direction := ifelse(status == "tested",
    sign(original_log2FC) == sign(cell_log2FC), NA)]
  fwrite(tracking, file.path(p, paste0("original_", short,
    "_significant_tracking.tsv")), sep = "\t")
  message(short, ": original significant = ", nrow(original),
    "; matched no-cell significant = ", sum(x$significant_no_cell),
    "; cell-adjusted significant = ", sum(x$significant_cell),
    "; shared significant = ",
    sum(x$significant_no_cell & x$significant_cell),
    "; original significant testable = ", sum(tracking$status == "tested"),
    "; same direction = ", sum(tracking$same_direction, na.rm = TRUE),
    "; still significant = ",
    sum(tracking$status == "tested" & tracking$cell_padj < 0.05,
      na.rm = TRUE))
  message(short, ": matched no-cell significant with nonconverged cell fit = ",
    sum(x$significant_no_cell & is.na(x$pvalue_cell)),
    "; converged but lost FDR significance = ",
    sum(x$significant_no_cell & !is.na(x$pvalue_cell) &
      !x$significant_cell))
  print(tracking[, .N, by = status])
}
fwrite(rbindlist(all_summary),
  "code/results/pseudogene_cell_sensitivity_all_disorders_summary.tsv",
  sep = "\t")
