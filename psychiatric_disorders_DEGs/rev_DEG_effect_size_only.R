#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})


out_dir <- "DEG_across_disorders/effect_size_all_tested"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_de <- function(path, gene_class, disease_short) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    mutate(
      gene_class = gene_class,
      disease_short = disease_short,
      abs_log2FC = abs(log2FoldChange)
    )
}

de_all <- bind_rows(
  read_de("DEG_across_disorders/DEG/Capstone/pgene/raw/ASD_DE.txt", "pseudogene", "ASD"),
  read_de("DEG_across_disorders/DEG/Capstone/pgene/raw/BD_DE.txt", "pseudogene", "BD"),
  read_de("DEG_across_disorders/DEG/Capstone/pgene/raw/SCZ_DE.txt", "pseudogene", "SCZ"),
  read_de("DEG_across_disorders/DEG/Capstone/pc/raw/ASD_DE.txt", "protein_coding", "ASD"),
  read_de("DEG_across_disorders/DEG/Capstone/pc/raw/BD_DE.txt", "protein_coding", "BD"),
  read_de("DEG_across_disorders/DEG/Capstone/pc/raw/SCZ_DE.txt", "protein_coding", "SCZ")
)

# Figure 5A uses BH-adjusted P < 0.05 for both classes without an effect-size
# cutoff. Downstream formal DEG analyses retain the class-specific definitions:
# pseudogenes: BH-adjusted P < 0.05
# protein-coding genes: BH-adjusted P < 0.05 and |log2FC| > 0.2.
de_all <- de_all %>%
  mutate(
    is_figure5a = padj < 0.05 & abs_log2FC > 0,
    is_final_DEG = case_when(
      gene_class == "pseudogene" ~ padj < 0.05,
      gene_class == "protein_coding" ~ padj < 0.05 & abs_log2FC > 0.2,
      TRUE ~ FALSE
    )
  )

effect_summary <- de_all %>%
  group_by(disease_short, gene_class) %>%
  summarise(
    comparison_set = "all_tested_after_expression_filter",
    n_tested = n(),
    n_final_DEG = sum(is_final_DEG),
    median_abs_log2FC = median(abs_log2FC, na.rm = TRUE),
    mean_abs_log2FC = mean(abs_log2FC, na.rm = TRUE),
    .groups = "drop"
  )

effect_wilcox <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  d <- de_all %>% filter(disease_short == dis)
  wt <- wilcox.test(abs_log2FC ~ gene_class, data = d)
  data.frame(
    disease_short = dis,
    comparison_set = "all_tested_after_expression_filter",
    p_value = wt$p.value,
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"))

deg_effect_summary <- de_all %>%
  filter(is_figure5a) %>%
  group_by(disease_short, gene_class) %>%
  summarise(
    comparison_set = "Figure5A_FDR_significant_no_FC_cutoff",
    n_tested = n(),
    n_figure5a = n(),
    median_abs_log2FC = median(abs_log2FC, na.rm = TRUE),
    mean_abs_log2FC = mean(abs_log2FC, na.rm = TRUE),
    .groups = "drop"
  )

write.table(effect_summary,
            file.path(out_dir, "effect_size_all_tested_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(effect_wilcox,
            file.path(out_dir, "effect_size_all_tested_wilcox.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(deg_effect_summary,
            file.path(out_dir, "effect_size_DEG_only_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nAll tested genes after expression filter:\n")
print(effect_summary)
cat("\nWilcoxon tests comparing pseudogenes and protein-coding genes across all tested genes:\n")
print(effect_wilcox)
cat("\nFigure 5A summary (BH-adjusted P < 0.05; no effect-size cutoff):\n")
print(deg_effect_summary)
