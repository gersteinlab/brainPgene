#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

out_dir <- "QC/mapping_rate_pseudogene_detection"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

fpkm_threshold <- 0.5

dataset_files <- data.frame(
  dataset = c("BrainSpan", "Capstone", "ENTEx"),
  pgene_expr = c(
    "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
    "quantification/Capstone/pgene_expression_Capstone.tsv",
    "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv"
  ),
  samtools = c(
    "samtools_qc/BrainSpan_SAMtools_summary.tsv",
    "samtools_qc/Captsone_SAMtools_summary.tsv",
    "samtools_qc/ENTEx_SAMtools_summary.tsv"
  ),
  stringsAsFactors = FALSE
)

read_expr <- function(path) {
  x <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  genes <- x[[1]]
  mat <- as.matrix(x[, -1, drop = FALSE])
  mode(mat) <- "numeric"
  rownames(mat) <- genes
  mat
}

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, quote = "", comment.char = "")
}

calc_detection <- function(dataset, expr_path) {
  expr <- read_expr(expr_path)
  data.frame(
    dataset = dataset,
    sample = colnames(expr),
    quantifiable_pseudogenes = nrow(expr),
    pseudogenes_detected = colSums(expr > fpkm_threshold, na.rm = TRUE),
    pseudogene_detection_rate = colSums(expr > fpkm_threshold, na.rm = TRUE) / nrow(expr),
    stringsAsFactors = FALSE
  )
}

load_samtools <- function(dataset, path) {
  x <- read_tsv(path)
  x$dataset <- dataset
  numeric_cols <- c(
    "total_reads", "mapped_reads", "mapping_rate", "unmapped_reads",
    "properly_paired_rate", "duplicate_reads", "duplicate_rate",
    "MQ0_reads", "MQ0_rate", "average_read_length",
    "insert_size_average", "chrM_mapped_reads", "chrM_rate"
  )
  for (col in intersect(numeric_cols, names(x))) {
    x[[col]] <- suppressWarnings(as.numeric(x[[col]]))
  }
  x[, c("dataset", setdiff(names(x), "dataset")), drop = FALSE]
}

spearman_row <- function(df, group, x_metric = "mapping_rate") {
  ok <- is.finite(df[[x_metric]]) & is.finite(df$pseudogene_detection_rate)
  n <- sum(ok)
  if (n < 5 || length(unique(df[[x_metric]][ok])) < 2 ||
      length(unique(df$pseudogene_detection_rate[ok])) < 2) {
    return(data.frame(group = group, x_metric = x_metric,
                      n = n, rho = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(cor.test(
    df[[x_metric]][ok],
    df$pseudogene_detection_rate[ok],
    method = "spearman",
    exact = FALSE
  ))
  data.frame(group = group, x_metric = x_metric,
             n = n, rho = unname(test$estimate), p_value = test$p.value)
}

plot_scatter <- function(df, dataset) {
  ok <- is.finite(df$mapping_rate) & is.finite(df$pseudogene_detection_rate)
  if (sum(ok) < 5) return(invisible(NULL))
  pdf(file.path(fig_dir, paste0(dataset, "_mapping_rate_vs_pseudogene_detection_rate.pdf")),
      width = 5.8, height = 4.6)
  par(mar = c(4.7, 5.1, 2.4, 1.0))
  plot(df$mapping_rate[ok], 100 * df$pseudogene_detection_rate[ok],
       pch = 19, col = adjustcolor("#2b6cb0", 0.65),
       xlab = "Mapping rate (%)",
       ylab = "Pseudogene detection rate (%)",
       main = dataset)
  abline(lm(I(100 * pseudogene_detection_rate) ~ mapping_rate,
            data = df[ok, , drop = FALSE]), col = "#c53030", lwd = 2)
  dev.off()
}

detection <- do.call(rbind, lapply(seq_len(nrow(dataset_files)), function(i) {
  calc_detection(dataset_files$dataset[i], dataset_files$pgene_expr[i])
}))
samtools <- do.call(rbind, lapply(seq_len(nrow(dataset_files)), function(i) {
  load_samtools(dataset_files$dataset[i], dataset_files$samtools[i])
}))

matched <- merge(detection, samtools, by = c("dataset", "sample"), all.x = TRUE)

match_summary <- do.call(rbind, lapply(split(matched, matched$dataset), function(df) {
  ok <- is.finite(df$mapping_rate)
  data.frame(
    dataset = unique(df$dataset),
    expression_samples = nrow(df),
    samples_with_samtools = sum(ok),
    median_mapping_rate = median(df$mapping_rate, na.rm = TRUE),
    mean_mapping_rate = mean(df$mapping_rate, na.rm = TRUE),
    median_detection_rate = median(df$pseudogene_detection_rate, na.rm = TRUE),
    mean_detection_rate = mean(df$pseudogene_detection_rate, na.rm = TRUE),
    median_total_reads = median(df$total_reads, na.rm = TRUE),
    median_MQ0_rate = median(df$MQ0_rate, na.rm = TRUE),
    median_chrM_rate = median(df$chrM_rate, na.rm = TRUE)
  )
}))

cor_by_dataset <- do.call(rbind, lapply(split(matched, matched$dataset), function(df) {
  spearman_row(df, unique(df$dataset), "mapping_rate")
}))
cor_pooled <- spearman_row(matched, "All_samples", "mapping_rate")
cor_results <- rbind(
  data.frame(analysis = "within_dataset", cor_by_dataset),
  data.frame(analysis = "pooled_all_samples", cor_pooled)
)
cor_results$FDR <- p.adjust(cor_results$p_value, method = "BH")

dataset_level_df <- data.frame(
  dataset = match_summary$dataset,
  mapping_rate = match_summary$mean_mapping_rate,
  pseudogene_detection_rate = match_summary$mean_detection_rate
)
dataset_level_cor <- data.frame(
  group = "Dataset_means_n3",
  x_metric = "mean_mapping_rate",
  n = nrow(dataset_level_df),
  rho = suppressWarnings(cor(
    dataset_level_df$mapping_rate,
    dataset_level_df$pseudogene_detection_rate,
    method = "spearman"
  )),
  p_value = NA_real_
)

lm_df <- matched[is.finite(matched$mapping_rate) &
                   is.finite(matched$pseudogene_detection_rate), , drop = FALSE]
lm_results <- data.frame(
  model = character(),
  estimate = numeric(),
  p_value = numeric(),
  r_squared = numeric()
)
if (nrow(lm_df) >= 5 && length(unique(lm_df$dataset)) >= 2) {
  fit <- summary(lm(pseudogene_detection_rate ~ mapping_rate + dataset, data = lm_df))
  lm_results <- data.frame(
    model = "pseudogene_detection_rate ~ mapping_rate + dataset",
    estimate = coef(fit)["mapping_rate", "Estimate"],
    p_value = coef(fit)["mapping_rate", "Pr(>|t|)"],
    r_squared = fit$r.squared
  )
}

write.table(matched, file.path(out_dir, "mapping_rate_pseudogene_detection_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(match_summary, file.path(out_dir, "mapping_rate_pseudogene_detection_dataset_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cor_results, file.path(out_dir, "mapping_rate_pseudogene_detection_spearman.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dataset_level_cor, file.path(out_dir, "mapping_rate_pseudogene_detection_dataset_level_spearman.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lm_results, file.path(out_dir, "mapping_rate_pseudogene_detection_linear_model.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

for (dataset in unique(matched$dataset)) {
  plot_scatter(matched[matched$dataset == dataset, , drop = FALSE], dataset)
}

summary_lines <- c(
  "Question: Is mapping rate related to the rate of pseudogenes detected per sample or per dataset?",
  "",
  paste0("Pseudogene detection rate definition: fraction of ", unique(detection$quantifiable_pseudogenes),
         " quantifiable pseudogenes with FPKM > ", fpkm_threshold, " in each sample."),
  "",
  "Dataset-level descriptive summary:",
  capture.output(print(match_summary, row.names = FALSE)),
  "",
  "Per-sample Spearman correlations:",
  capture.output(print(cor_results, row.names = FALSE)),
  "",
  "Dataset-level Spearman correlation across three dataset means; reported as descriptive only because n = 3:",
  capture.output(print(dataset_level_cor, row.names = FALSE)),
  "",
  "Linear model adjusted for dataset:",
  capture.output(print(lm_results, row.names = FALSE))
)
writeLines(summary_lines, file.path(out_dir, "mapping_rate_pseudogene_detection_summary.txt"))

message("Wrote outputs to: ", normalizePath(out_dir))
