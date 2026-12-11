#!/usr/bin/env Rscript
library(data.table)
p <- "code/results/asd_pseudogene_cell_sensitivity"
x <- fread(file.path(p, "ASD_pgene_cell_comparison.tsv.gz"))
o <- x[!is.na(padj_original) & padj_original < 0.05]
original <- fread("DEG_across_disorders/DEG/Capstone/pgene/raw/ASD_DE.txt")
original <- original[!is.na(padj) & padj < 0.05,
  .(gene, original_log2FC = log2FoldChange, original_padj = padj)]
tracking <- merge(original,
  x[, .(gene, matched_log2FC = log2FC_no_cell,
    matched_padj = padj_no_cell, cell_log2FC = log2FC_cell,
    cell_padj = padj_cell)], by = "gene", all.x = TRUE)
tracking[, status := fifelse(is.na(matched_log2FC),
  "not_in_matched_expression_set",
  fifelse(is.na(cell_log2FC), "cell_model_not_converged", "tested"))]
tracking[, same_direction := ifelse(status == "tested",
  sign(original_log2FC) == sign(cell_log2FC), NA)]
fwrite(tracking, file.path(p, "original_ASD_significant_tracking.tsv"),
  sep = "\t")
message("Rows in matched model: ", nrow(x))
message("Original result rows represented: ", sum(!is.na(x$padj_original)))
message("Original significant represented: ", nrow(o))
message("Original significant in matched no-cell model: ",
  sum(o$significant_no_cell))
message("Original significant in cell-adjusted model: ",
  sum(o$significant_cell))
message("Original significant same direction after cell adjustment: ",
  sum(sign(o$log2FC_original) == sign(o$log2FC_cell), na.rm = TRUE))
message("Matched effect correlation: ",
  cor(x$log2FC_no_cell, x$log2FC_cell, use = "complete.obs"))
message("Matched direction agreement: ",
  sum(x$same_direction, na.rm = TRUE), "/", sum(!is.na(x$same_direction)))
message("Cell adjustment gained significance: ",
  sum(!x$significant_no_cell & x$significant_cell))
message("Cell adjustment lost significance: ",
  sum(x$significant_no_cell & !x$significant_cell))
message("Original significant direction changes:")
print(o[sign(log2FC_original) != sign(log2FC_cell),
  .(gene, log2FC_original, log2FC_cell, padj_cell)])
message("Top 20 original pseudogenes:")
print(o[order(padj_original)][1:min(20L, .N),
  .(gene, log2FC_original, padj_original, log2FC_no_cell,
    padj_no_cell, log2FC_cell, padj_cell)])
