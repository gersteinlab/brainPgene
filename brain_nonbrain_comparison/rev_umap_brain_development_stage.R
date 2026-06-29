library(dplyr)
library(ggplot2)
library(patchwork)
library(umap)

t_expr_matrix <- function(file, group_label) {
  data <- read.table(file, sep = "\t", header = TRUE, check.names = FALSE)
  expr <- as.data.frame(t(data[, -1]))
  colnames(expr) <- data[, 1]
  expr$sample_id <- rownames(expr)
  expr$dataset_group <- group_label
  expr
}

annotate_stage <- function(df, metadata) {
  df %>%
    left_join(metadata %>% select(specimenID, days), by = c("sample_id" = "specimenID")) %>%
    mutate(
      plot_group = case_when(
        dataset_group == "Non-brain" ~ "Non-brain",
        dataset_group == "Brain" & days < 280 ~ "Prenatal brain",
        dataset_group == "Brain" & days >= 280 ~ "Postnatal/adult brain",
        TRUE ~ "Brain"
      ),
      plot_group = factor(
        plot_group,
        levels = c("Non-brain", "Prenatal brain", "Postnatal/adult brain")
      )
    )
}

run_umap <- function(df, title) {
  feature_cols <- setdiff(colnames(df), c("sample_id", "dataset_group", "days", "plot_group"))
  set.seed(612)
  umap_res <- umap(df[, feature_cols])
  plot_df <- data.frame(
    UMAP1 = umap_res$layout[, 1],
    UMAP2 = umap_res$layout[, 2],
    plot_group = df$plot_group
  )

  ggplot(plot_df, aes(UMAP1, UMAP2, color = plot_group)) +
    geom_point(size = 1.8, alpha = 0.88) +
    scale_color_manual(
      values = c(
        "Non-brain" = "#8a8f98",
        "Prenatal brain" = "#2b6cb0",
        "Postnatal/adult brain" = "#c2410c"
      )
    ) +
    labs(title = title, x = "UMAP1", y = "UMAP2", color = "Sample group") +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(color = "black"),
      legend.text = element_text(color = "black"),
      legend.position = "bottom"
    )
}

metadata <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv", check.names = FALSE)

pc_entex <- t_expr_matrix("brain_vs._non-brain/data/pc_expression_ENTEx.tsv", "Non-brain")
pc_brain <- t_expr_matrix("brain_vs._non-brain/data/pc_expression_BrainSpan.tsv", "Brain")
pc <- bind_rows(pc_entex, pc_brain) %>% annotate_stage(metadata)

pgene_entex <- t_expr_matrix("brain_vs._non-brain/data/pgene_expression_ENTEx.tsv", "Non-brain")
pgene_brain <- t_expr_matrix("brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv", "Brain")
pgene <- bind_rows(pgene_entex, pgene_brain) %>% annotate_stage(metadata)

p_pc <- run_umap(pc, "Protein-coding gene")
p_pgene <- run_umap(pgene, "Pseudogene")

p <- p_pc + p_pgene + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("brain_vs._non-brain/umap_brain_development_stage.pdf", p, width = 8.2, height = 4.6)
