#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggsci)
  library(ineq)
})


# Match tissue_region_specificity.Rmd preprocessing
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
pgene_fpkm_brainspan <- pgene_fpkm_brainspan[, colnames(pgene_fpkm_brainspan) %in% sample_filtered, drop = FALSE]
pgene_fpkm_entex <- read.table(
  "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv",
  sep = "\t", header = TRUE, row.names = 1
)
pgene_fpkm_combined <- cbind(pgene_fpkm_brainspan, pgene_fpkm_entex)
pgene_index_by_fpkm <- apply(pgene_fpkm_combined, 1, function(x) sum(x > 0.5) / ncol(pgene_fpkm_combined)) >= 1 / 3
pgene_combined_transcribed <- rownames(pgene_fpkm_combined[pgene_index_by_fpkm, , drop = FALSE])

bg_pgene <- intersect(pgene_filtered_by_parent, pgene_combined_transcribed)

pgene_type_cols <- c(
  Processed = "#9268AC",
  Duplicated = "#565DA8",
  Unitary = "#749B58",
  Unknown = "grey70"
)

get_pgene_type <- function(gene_ids, parent_df, unitary_ids) {
  type_df <- parent_df %>%
    mutate(
      row = unlist(lapply(Pgene, function(x) strsplit(x, "\\.")[[1]][1])),
      Type = as.character(Type)
    ) %>%
    dplyr::select(row, Type) %>%
    distinct(row, .keep_all = TRUE)

  data.frame(row = gene_ids, stringsAsFactors = FALSE) %>%
    left_join(type_df %>% rename(parent_type = Type), by = "row") %>%
    mutate(
      subtype = case_when(
        row %in% unitary_ids ~ "Unitary",
        !is.na(parent_type) ~ parent_type,
        TRUE ~ "Unknown"
      ),
      subtype = factor(subtype, levels = c("Processed", "Duplicated", "Unitary", "Unknown"))
    ) %>%
    dplyr::select(row, subtype)
}

# Fig2A-style tissue Gini
tissueSpecGini <- function(Mat_1, Mat_2, gene_filter = NULL) {
  if (!is.null(gene_filter)) {
    Mat_1 <- Mat_1[rownames(Mat_1) %in% gene_filter, , drop = FALSE]
    Mat_2 <- Mat_2[rownames(Mat_2) %in% gene_filter, , drop = FALSE]
  }
  Mat <- cbind(Mat_1, Mat_2)
  apply(Mat, 1, ineq)
}

tissue_gini <- tissueSpecGini(pgene_fpkm_brainspan, pgene_fpkm_entex, bg_pgene)
tissue_df <- data.frame(row = names(tissue_gini), gini = as.numeric(tissue_gini), stringsAsFactors = FALSE) %>%
  left_join(get_pgene_type(names(tissue_gini), pgene_parent, unitary_pgene), by = "row")

p_tissue <- ggplot(tissue_df, aes(x = gini, color = subtype, fill = subtype)) +
  geom_density(alpha = 0.20, linewidth = 0.9) +
  scale_color_manual(values = pgene_type_cols, drop = TRUE) +
  scale_fill_manual(values = pgene_type_cols, drop = TRUE) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(
    x = "Gini Coefficient",
    y = "Density",
    title = "Fig2A-style tissue Gini by pseudogene type",
    color = "Pseudogene type",
    fill = "Pseudogene type"
  ) +
  theme_bw(base_size = 14)

ggsave(
  "brain_vs._non-brain/tissue_specificity/tissue_expression_inequality_pgene_type_density.pdf",
  p_tissue, width = 7, height = 5
)

# Fig2C-style region Gini
regionSpecGini <- function(Mat, bg, thres) {
  temp <- Mat[rownames(Mat) %in% bg, , drop = FALSE]
  index <- apply(temp, 1, function(x) sum(x >= thres) / ncol(temp) >= 0.8)
  detected <- temp[index, , drop = FALSE]
  apply(detected, 1, ineq)
}

region_gini <- regionSpecGini(pgene_fpkm_brainspan, bg_pgene, 0.5)
region_df <- data.frame(row = names(region_gini), gini = as.numeric(region_gini), stringsAsFactors = FALSE) %>%
  left_join(get_pgene_type(names(region_gini), pgene_parent, unitary_pgene), by = "row")

p_region <- ggplot(region_df, aes(x = gini, color = subtype, fill = subtype)) +
  geom_density(alpha = 0.20, linewidth = 0.9) +
  scale_color_manual(values = pgene_type_cols, drop = TRUE) +
  scale_fill_manual(values = pgene_type_cols, drop = TRUE) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(
    x = "Gini Coefficient",
    y = "Density",
    title = "Fig2C-style region Gini by pseudogene type",
    color = "Pseudogene type",
    fill = "Pseudogene type"
  ) +
  theme_bw(base_size = 14)

ggsave(
  "brain_vs._non-brain/region_specificity/region_expression_inequality_pgene_type_density.pdf",
  p_region, width = 7, height = 5
)

# Save summaries for quick reporting
tissue_summary <- tissue_df %>%
  group_by(subtype) %>%
  summarise(n = n(), median_gini = median(gini), iqr_gini = IQR(gini), .groups = "drop")
write.table(
  tissue_summary,
  "brain_vs._non-brain/tissue_specificity/tissue_expression_inequality_pgene_type_summary.txt",
  sep = "\t", row.names = FALSE, quote = FALSE
)

region_summary <- region_df %>%
  group_by(subtype) %>%
  summarise(n = n(), median_gini = median(gini), iqr_gini = IQR(gini), .groups = "drop")
write.table(
  region_summary,
  "brain_vs._non-brain/region_specificity/region_expression_inequality_pgene_type_summary.txt",
  sep = "\t", row.names = FALSE, quote = FALSE
)

message("Done: exported Fig2A/Fig2C type-stratified density plots and summaries.")
