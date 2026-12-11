#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
})


lr_dir <- "long-read/Patowary"
out_dir <- file.path(lr_dir, "benchmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) {
  x <- sub("\\..*$", "", x)
  sub("_.*$", "", x)
}

gene_metrics <- function(tx_matrix, sample_cols, value_prefix = "count") {
  mat <- as.matrix(tx_matrix[, sample_cols, drop = FALSE])
  mode(mat) <- "numeric"
  rows <- split(seq_len(nrow(tx_matrix)), tx_matrix$gene_id_clean)

  do.call(rbind, lapply(names(rows), function(gene_id) {
    idx <- rows[[gene_id]]
    gene_by_sample <- colSums(mat[idx, , drop = FALSE], na.rm = TRUE)
    values <- data.frame(
      gene_id = gene_id,
      sum = sum(gene_by_sample, na.rm = TRUE),
      max = max(gene_by_sample, na.rm = TRUE),
      mean = mean(gene_by_sample, na.rm = TRUE),
      median = median(gene_by_sample, na.rm = TRUE),
      n_samples_gt0 = sum(gene_by_sample > 0, na.rm = TRUE),
      n_samples_ge1 = sum(gene_by_sample >= 1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    colnames(values)[-1] <- paste0(value_prefix, "_", colnames(values)[-1])
    values
  }))
}

summarize_set <- function(details, class_label, final_ids) {
  class_df <- details[details$gene_class == class_label, , drop = FALSE]
  class_df$in_final_class_set <- class_df$gene_id %in% final_ids
  lr_supported <- class_df[class_df$count_sum >= 1, , drop = FALSE]
  in_final_supported <- lr_supported[lr_supported$in_final_class_set, , drop = FALSE]
  not_final_supported <- lr_supported[!lr_supported$in_final_class_set, , drop = FALSE]

  data.frame(
    gene_class = class_label,
    final_short_read_set = length(final_ids),
    long_read_supported = nrow(lr_supported),
    final_set_with_long_read_support = nrow(in_final_supported),
    pct_final_set_supported = round(100 * nrow(in_final_supported) / length(final_ids), 1),
    long_read_supported_not_in_final_set = nrow(not_final_supported),
    pct_long_read_supported_captured_by_final_set = round(100 * nrow(in_final_supported) / nrow(lr_supported), 1),
    median_count_sum_in_final = median(in_final_supported$count_sum),
    median_count_sum_not_in_final = median(not_final_supported$count_sum),
    median_count_max_in_final = median(in_final_supported$count_max),
    median_count_max_not_in_final = median(not_final_supported$count_max),
    stringsAsFactors = FALSE
  )
}

message("Reading Patowary TALON transcript classification...")
tx_class <- read_excel(file.path(lr_dir, "DataS2.xlsx"), sheet = "A")
tx_class <- tx_class %>%
  mutate(
    gene_id_clean = clean_id(gene_id),
    gene_class = case_when(
      grepl("pseudogene", gene_type) ~ "pseudogene",
      gene_type == "protein_coding" ~ "protein_coding",
      TRUE ~ "other"
    )
  ) %>%
  select(gene_id_clean, gene_name, gene_type, gene_class,
         transcript_id, transcript_status, transcript_type) %>%
  distinct()

message("Reading Patowary TALON transcript quantification...")
tx_counts <- read_excel(file.path(lr_dir, "DataS2.xlsx"), sheet = "B")
sample_cols <- setdiff(colnames(tx_counts), c("gene_id", "gene_name", "transcript_id"))
tx_counts <- tx_counts %>%
  mutate(gene_id_clean = clean_id(gene_id))

message("Reading Patowary TALON whitelist/filter information...")
tx_filter <- read_excel(file.path(lr_dir, "DataS2.xlsx"), sheet = "C") %>%
  mutate(
    gene_id_clean = clean_id(gene_id),
    long_read_db = as.logical(long_read_db)
  ) %>%
  select(transcript_id, gene_id_clean, n_reads, n_reads_fracA,
         n_donors_fracA, within_CAGE_peak, within_polyA_site,
         polyA_motif_found, long_read_db)

message("Collapsing transcript counts to gene-level support metrics...")
count_metrics <- gene_metrics(tx_counts, sample_cols, "count")

tx_summary <- tx_class %>%
  group_by(gene_id_clean) %>%
  summarise(
    gene_name = first(na.omit(gene_name)),
    gene_type = first(na.omit(gene_type)),
    gene_class = first(na.omit(gene_class)),
    n_talon_transcripts = n_distinct(transcript_id),
    n_talon_novel_transcripts = sum(transcript_status == "NOVEL", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(gene_id = gene_id_clean)

filter_summary <- tx_filter %>%
  group_by(gene_id_clean) %>%
  summarise(
    talon_n_reads_sum = sum(n_reads, na.rm = TRUE),
    talon_n_reads_max = max(n_reads, na.rm = TRUE),
    n_long_read_db_transcripts = sum(long_read_db, na.rm = TRUE),
    n_transcripts_with_cage = sum(within_CAGE_peak, na.rm = TRUE),
    n_transcripts_with_polya = sum(within_polyA_site, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(gene_id = gene_id_clean)

final_pgene <- clean_id(rownames(read.table(
  "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
  header = TRUE, row.names = 1, sep = "\t", check.names = FALSE
)))
final_pc <- clean_id(rownames(read.table(
  "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
  header = TRUE, row.names = 1, sep = "\t", check.names = FALSE
)))

details <- tx_summary %>%
  left_join(count_metrics, by = "gene_id") %>%
  left_join(filter_summary, by = "gene_id") %>%
  mutate(
    in_final_short_read_set = gene_id %in% c(final_pgene, final_pc),
    in_final_pseudogene_set = gene_id %in% final_pgene,
    in_final_protein_coding_set = gene_id %in% final_pc,
    long_read_supported_count_ge1 = count_sum >= 1,
    long_read_supported_talon_n_reads_ge1 = talon_n_reads_sum >= 1,
    long_read_supported_long_read_db = n_long_read_db_transcripts >= 1
  )

numeric_cols <- names(details)[vapply(details, is.numeric, logical(1))]
for (col in numeric_cols) details[[col]][is.na(details[[col]])] <- 0

summary <- bind_rows(
  summarize_set(details, "pseudogene", final_pgene),
  summarize_set(details, "protein_coding", final_pc)
)

threshold_summary <- bind_rows(Map(function(class_label, final_ids) {
  class_df <- details[details$gene_class == class_label, , drop = FALSE]
  bind_rows(
    data.frame(gene_class = class_label, support_definition = "count_sum >= 1",
               long_read_supported = sum(class_df$count_sum >= 1),
               in_final = sum(class_df$count_sum >= 1 & class_df$gene_id %in% final_ids),
               not_in_final = sum(class_df$count_sum >= 1 & !(class_df$gene_id %in% final_ids))),
    data.frame(gene_class = class_label, support_definition = "count_max >= 1",
               long_read_supported = sum(class_df$count_max >= 1),
               in_final = sum(class_df$count_max >= 1 & class_df$gene_id %in% final_ids),
               not_in_final = sum(class_df$count_max >= 1 & !(class_df$gene_id %in% final_ids))),
    data.frame(gene_class = class_label, support_definition = "TALON n_reads_sum >= 1",
               long_read_supported = sum(class_df$talon_n_reads_sum >= 1),
               in_final = sum(class_df$talon_n_reads_sum >= 1 & class_df$gene_id %in% final_ids),
               not_in_final = sum(class_df$talon_n_reads_sum >= 1 & !(class_df$gene_id %in% final_ids))),
    data.frame(gene_class = class_label, support_definition = "long_read_db transcript >= 1",
               long_read_supported = sum(class_df$n_long_read_db_transcripts >= 1),
               in_final = sum(class_df$n_long_read_db_transcripts >= 1 & class_df$gene_id %in% final_ids),
               not_in_final = sum(class_df$n_long_read_db_transcripts >= 1 & !(class_df$gene_id %in% final_ids)))
  )
}, c("pseudogene", "protein_coding"), list(final_pgene, final_pc)))

selected_symbols <- c("CEND1P1", "DRAXINP1", "DNM1P51", "BNIP3P9", "GBAP1")
selected_examples <- details %>%
  filter(gene_name %in% selected_symbols) %>%
  select(gene_id, gene_name, gene_type, in_final_short_read_set,
         n_talon_transcripts, n_talon_novel_transcripts,
         count_sum, count_max, count_n_samples_gt0,
         talon_n_reads_sum, talon_n_reads_max,
         n_long_read_db_transcripts,
         long_read_supported_count_ge1,
         long_read_supported_talon_n_reads_ge1,
         long_read_supported_long_read_db)

write.table(summary, file.path(out_dir, "patowary_long_read_benchmark_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(threshold_summary, file.path(out_dir, "patowary_long_read_benchmark_threshold_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(selected_examples, file.path(out_dir, "patowary_long_read_selected_pseudogene_examples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(details %>% filter(gene_class %in% c("pseudogene", "protein_coding")),
            file.path(out_dir, "patowary_long_read_gene_level_details.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(summary)
cat("\nThreshold summary:\n")
print(threshold_summary)
cat("\nSelected examples:\n")
print(selected_examples)
message("Wrote benchmark outputs to: ", out_dir)
