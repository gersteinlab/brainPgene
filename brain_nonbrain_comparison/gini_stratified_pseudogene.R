# Stratify tissue-level Gini (Fig 2A style) by pseudogene class and detection rate.
# Run from the study data directory.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ineq)
})

root <- getwd()

pgene_parent <- read.table("parent/pgene_dist_HiC_filtered.txt", sep = "\t", header = TRUE)
metadata_brainspan <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
dup_pro_pgene <- unlist(lapply(pgene_parent$Pgene, function(x) strsplit(x, "\\.")[[1]][1]))
unitary_pgene <- read.table("parent/fasta/unitary_pgene.bed", sep = "\t", header = FALSE) %>%
  dplyr::select(V28) %>%
  pull()
unitary_pgene <- unlist(lapply(unitary_pgene, function(x) strsplit(x, "\\.")[[1]][1]))
pgene_filtered_by_parent <- c(dup_pro_pgene, unitary_pgene)
sample_filtered <- metadata_brainspan %>% filter(days > 6841) %>% pull(specimenID)

pgene_fpkm_brainspan <- read.table(
  "brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv",
  sep = "\t", header = TRUE, row.names = 1
)
pgene_fpkm_brainspan <- pgene_fpkm_brainspan[, colnames(pgene_fpkm_brainspan) %in% sample_filtered]
pgene_fpkm_entex <- read.table(
  "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv",
  sep = "\t", header = TRUE, row.names = 1
)
pgene_fpkm_combined <- cbind(pgene_fpkm_brainspan, pgene_fpkm_entex)
pgene_index_by_fpkm <- apply(pgene_fpkm_combined, 1, function(x) sum(x > 0.5) / ncol(pgene_fpkm_combined)) >= 1 / 3
pgene_combined_transcribed <- rownames(pgene_fpkm_combined[pgene_index_by_fpkm, ])

pgenes <- intersect(pgene_filtered_by_parent, pgene_combined_transcribed)

tissueSpecGini_named <- function(Mat_1, Mat_2, gene_filter = NULL) {
  if (!is.null(gene_filter)) {
    Mat_1 <- Mat_1[rownames(Mat_1) %in% gene_filter, , drop = FALSE]
    Mat_2 <- Mat_2[rownames(Mat_2) %in% gene_filter, , drop = FALSE]
  }
  Mat <- cbind(Mat_1, Mat_2)
  apply(Mat, 1, ineq)
}

pgene_gini <- tissueSpecGini_named(pgene_fpkm_brainspan, pgene_fpkm_entex, pgenes)

hic_type <- pgene_parent %>%
  mutate(
    row = unlist(lapply(Pgene, function(x) strsplit(x, "\\.")[[1]][1])),
    Type = as.character(Type)
  ) %>%
  dplyr::select(row, Type) %>%
  distinct(row, .keep_all = TRUE)

plot_df <- data.frame(
  row = names(pgene_gini),
  gini = as.numeric(pgene_gini),
  stringsAsFactors = FALSE
) %>%
  left_join(hic_type %>% rename(hic_Type = Type), by = "row") %>%
  mutate(
    Type = case_when(
      row %in% unitary_pgene ~ "Unitary",
      !is.na(hic_Type) ~ hic_Type,
      TRUE ~ "Unknown"
    )
  ) %>%
  dplyr::select(row, gini, Type)

Mat <- cbind(pgene_fpkm_brainspan, pgene_fpkm_entex)
det_rate <- apply(Mat[plot_df$row, , drop = FALSE], 1, function(x) sum(x > 0.5) / length(x))
plot_df$det_rate <- as.numeric(det_rate[plot_df$row])
plot_df <- plot_df %>%
  mutate(
    det_tert = dplyr::ntile(det_rate, 3),
    det_tert = factor(det_tert, levels = 1:3, labels = c("Low det. (tertile 1)", "Medium (T2)", "High det. (T3)"))
  )

out_dir <- "brain_vs._non-brain/tissue_specificity"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

p_type <- ggplot(plot_df, aes(x = gini, color = Type)) +
  geom_density(linewidth = 0.8) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(
    x = "Gini coefficient",
    y = "Density",
    title = "Pseudogene tissue expression inequality by pseudogene class",
    color = "Class"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "gini_pseudogene_by_class.pdf"), p_type, width = 7, height = 4.5)

p_type_fill <- ggplot(plot_df, aes(x = gini, fill = Type)) +
  geom_density(alpha = 0.35) +
  scale_x_continuous(limits = c(0, 1)) +
  facet_wrap(~Type, ncol = 1, scales = "free_y") +
  labs(x = "Gini coefficient", y = "Density", title = "Same data, faceted by class") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

ggsave(file.path(out_dir, "gini_pseudogene_by_class_faceted.pdf"), p_type_fill, width = 6, height = 8)

p_det <- ggplot(plot_df, aes(x = gini, color = det_tert)) +
  geom_density(linewidth = 0.8) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(
    x = "Gini coefficient",
    y = "Density",
    title = "By sample detection rate (FPKM \u2265 0.5), tertiles",
    color = "Detection"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "gini_pseudogene_by_detection_tertile.pdf"), p_det, width = 7.5, height = 4.5)

summ <- plot_df %>%
  group_by(Type) %>%
  summarise(
    n = n(),
    gini_median = median(gini),
    gini_iqr = IQR(gini),
    .groups = "drop"
  )
write.table(summ, file.path(out_dir, "gini_pseudogene_by_class_summary.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

message("Wrote PDFs and gini_pseudogene_by_class_summary.txt to ", file.path(root, out_dir))
