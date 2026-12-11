suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

base_dir <- if (dir.exists("DEG")) {
  "."
} else if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else {
  stop("Cannot locate DEG directory. Run from project root or DEG_across_disorders.")
}

eqtl_df <- read.delim(file.path(base_dir, "DEG/eQTL/Brain_Frontal_Cortex_BA9.v7.signif_variant_gene_pairs.txt"))
eqtl_df$gene_id <- sub("\\..*", "", eqtl_df$gene_id)
eqtl_genes <- unique(eqtl_df$gene_id)

ASD_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/ASD_DE.txt"), sep = "\t", header = TRUE)
BD_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/BD_DE.txt"), sep = "\t", header = TRUE)
SCZ_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/SCZ_DE.txt"), sep = "\t", header = TRUE)

ASD <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/ASD_DE.txt"), sep = "\t", header = TRUE)
BD <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/BD_DE.txt"), sep = "\t", header = TRUE)
SCZ <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/SCZ_DE.txt"), sep = "\t", header = TRUE)

calc_overlap <- function(data, eqtl_gene_set, deg_filter, title_text) {
  data <- data %>%
    mutate(
      type = case_when(
        log2FoldChange > 0 ~ "upregulated",
        log2FoldChange < 0 ~ "downregulated",
        TRUE ~ NA_character_
      ),
      is_eGene = gene %in% eqtl_gene_set,
      is_DEG = deg_filter(log2FoldChange, padj)
    ) %>%
    filter(!is.na(type))

  summary <- data %>%
    filter(is_DEG) %>%
    group_by(disease, type) %>%
    summarise(
      total_DEG = n(),
      eqtl_overlap_count = sum(is_eGene),
      percent_overlap = round(eqtl_overlap_count / total_DEG * 100, 2),
      .groups = "drop"
    )

  stats <- data %>%
    group_by(disease, type) %>%
    summarise(
      a_overlap = sum(is_DEG & is_eGene),
      b_deg_only = sum(is_DEG & !is_eGene),
      c_egene_only = sum(!is_DEG & is_eGene),
      d_neither = sum(!is_DEG & !is_eGene),
      universe_n = n(),
      .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(
      fisher = list(fisher.test(matrix(c(a_overlap, b_deg_only, c_egene_only, d_neither), nrow = 2, byrow = TRUE), alternative = "greater")),
      odds_ratio = unname(fisher$estimate),
      p_value = fisher$p.value
    ) %>%
    ungroup() %>%
    mutate(p_adj_bh = p.adjust(p_value, method = "BH")) %>%
    dplyr::select(-fisher)

  summary$type <- factor(summary$type, levels = c("upregulated", "downregulated"))
  summary$disease <- factor(summary$disease, levels = c("Autism Spectrum Disorder", "Bipolar Disorder", "Schizophrenia"), labels = c("ASD", "BD", "SCZ"))

  p <- ggplot(summary, aes(x = disease, y = percent_overlap, fill = type)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.7) +
    ylab("Percentage of DEGs overlapping eGenes (%)") + xlab("") +
    scale_fill_manual(values = c("upregulated" = "#1f77b4", "downregulated" = "#ff7f0e")) +
    ylim(0, 40) +
    theme_bw(base_size = 12) +
    theme(legend.title = element_blank(), axis.text = element_text(color = "black")) +
    ggtitle(title_text)

  list(summary = summary, stats = stats, plot = p)
}

pgene_res <- calc_overlap(
  rbind(ASD_p, BD_p, SCZ_p),
  eqtl_genes,
  deg_filter = function(log2fc, padj) padj < 0.05,
  title_text = "Pseudogene"
)

pc_res <- calc_overlap(
  rbind(ASD, BD, SCZ),
  eqtl_genes,
  deg_filter = function(log2fc, padj) abs(log2fc) > 0.2 & padj < 0.05,
  title_text = "Protein-coding gene"
)

p <- pgene_res$plot + pc_res$plot + plot_layout(axis_titles = "collect", guides = "collect")
ggsave(file.path(base_dir, "DEG/eQTL/perc_DEG_overlap_eQTL.pdf"), p, width = 6, height = 4)

write.table(
  pgene_res$stats,
  file.path(base_dir, "DEG/eQTL/deg_eqtl_fisher_stats_pseudogene.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  pc_res$stats,
  file.path(base_dir, "DEG/eQTL/deg_eqtl_fisher_stats_proteincoding.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
