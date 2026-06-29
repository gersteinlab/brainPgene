#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

out_dir <- "QC/rin_pseudogene_detection"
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

read_csv_clean <- function(path) {
  x <- read.csv(path, check.names = FALSE)
  names(x) <- sub("^\ufeff", "", names(x))
  x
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

load_rin_metadata <- function() {
  brain <- read_csv_clean("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
  brain_meta <- data.frame(
    dataset = "BrainSpan",
    sample = brain$specimenID,
    RIN = suppressWarnings(as.numeric(brain$RIN)),
    study = "BrainSpan",
    libraryPrep = brain$libraryPrep,
    stringsAsFactors = FALSE
  )

  cap <- read_csv_clean("metadata/Capstone/Capstone_RNAseq_meta.csv")
  cap_meta <- data.frame(
    dataset = "Capstone",
    sample = sub("[.]Aligned[.]sortedByCoord[.]out[.]bam$", "", cap$fileName),
    RIN = suppressWarnings(as.numeric(cap$RIN)),
    study = cap$study,
    libraryPrep = cap$libraryPrep,
    stringsAsFactors = FALSE
  )

  entex <- read_csv_clean("metadata/ENTEx/meta_RNAseq_bam_ENTEx.csv")
  entex_meta <- data.frame(
    dataset = "ENTEx",
    sample = entex$fileAccession,
    RIN = NA_real_,
    study = "ENTEx",
    libraryPrep = entex$libraryPrep,
    stringsAsFactors = FALSE
  )

  rbind(brain_meta, cap_meta, entex_meta)
}

spearman_row <- function(df, group) {
  ok <- is.finite(df$RIN) & is.finite(df$pseudogene_detection_rate)
  n <- sum(ok)
  if (n < 5 || length(unique(df$RIN[ok])) < 2 ||
      length(unique(df$pseudogene_detection_rate[ok])) < 2) {
    return(data.frame(group = group, n = n, rho = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(cor.test(
    df$RIN[ok],
    df$pseudogene_detection_rate[ok],
    method = "spearman",
    exact = FALSE
  ))
  data.frame(group = group, n = n, rho = unname(test$estimate), p_value = test$p.value)
}

plot_scatter <- function(df, dataset) {
  ok <- is.finite(df$RIN) & is.finite(df$pseudogene_detection_rate)
  if (sum(ok) < 5) return(invisible(NULL))
  pdf(file.path(fig_dir, paste0(dataset, "_RIN_vs_pseudogene_detection_rate.pdf")),
      width = 5.8, height = 4.6)
  par(mar = c(4.7, 5.1, 2.4, 1.0))
  plot(df$RIN[ok], 100 * df$pseudogene_detection_rate[ok],
       pch = 19, col = adjustcolor("#2b6cb0", 0.65),
       xlab = "RIN",
       ylab = "Pseudogene detection rate (%)",
       main = dataset)
  abline(lm(I(100 * pseudogene_detection_rate) ~ RIN,
            data = df[ok, , drop = FALSE]), col = "#c53030", lwd = 2)
  dev.off()
}

detection <- do.call(rbind, lapply(seq_len(nrow(dataset_files)), function(i) {
  calc_detection(dataset_files$dataset[i], dataset_files$pgene_expr[i])
}))
rin_meta <- load_rin_metadata()

matched <- merge(detection, rin_meta, by = c("dataset", "sample"), all.x = TRUE)

match_summary <- do.call(rbind, lapply(split(matched, matched$dataset), function(df) {
  data.frame(
    dataset = unique(df$dataset),
    expression_samples = nrow(df),
    samples_with_RIN = sum(is.finite(df$RIN)),
    median_RIN = ifelse(any(is.finite(df$RIN)), median(df$RIN, na.rm = TRUE), NA_real_),
    mean_detection_rate = mean(df$pseudogene_detection_rate, na.rm = TRUE),
    median_detection_rate = median(df$pseudogene_detection_rate, na.rm = TRUE)
  )
}))

cor_by_dataset <- do.call(rbind, lapply(split(matched, matched$dataset), function(df) {
  spearman_row(df, unique(df$dataset))
}))
cor_pooled <- spearman_row(matched, "All_RIN_available_samples")
cor_results <- rbind(
  data.frame(analysis = "within_dataset", cor_by_dataset),
  data.frame(analysis = "pooled_available_RIN", cor_pooled)
)
cor_results$FDR <- p.adjust(cor_results$p_value, method = "BH")

lm_df <- matched[is.finite(matched$RIN) & is.finite(matched$pseudogene_detection_rate), , drop = FALSE]
lm_results <- data.frame(
  model = character(),
  estimate = numeric(),
  p_value = numeric(),
  r_squared = numeric()
)
if (nrow(lm_df) >= 5 && length(unique(lm_df$dataset)) >= 2) {
  fit <- summary(lm(pseudogene_detection_rate ~ RIN + dataset, data = lm_df))
  lm_results <- data.frame(
    model = "pseudogene_detection_rate ~ RIN + dataset",
    estimate = coef(fit)["RIN", "Estimate"],
    p_value = coef(fit)["RIN", "Pr(>|t|)"],
    r_squared = fit$r.squared
  )
}

write.table(matched, file.path(out_dir, "rin_pseudogene_detection_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(match_summary, file.path(out_dir, "rin_pseudogene_detection_dataset_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cor_results, file.path(out_dir, "rin_pseudogene_detection_spearman.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lm_results, file.path(out_dir, "rin_pseudogene_detection_linear_model.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

for (dataset in unique(matched$dataset)) {
  plot_scatter(matched[matched$dataset == dataset, , drop = FALSE], dataset)
}

summary_lines <- c(
  "Question: Does RNA integrity correlate with pseudogene detection?",
  "",
  paste0("Pseudogene detection rate definition: fraction of ", unique(detection$quantifiable_pseudogenes),
         " quantifiable pseudogenes with FPKM > ", fpkm_threshold, " in each sample."),
  "",
  "RIN availability and detection-rate summary:",
  capture.output(print(match_summary, row.names = FALSE)),
  "",
  "Spearman correlations:",
  capture.output(print(cor_results, row.names = FALSE)),
  "",
  "Linear model adjusted for dataset where RIN was available:",
  capture.output(print(lm_results, row.names = FALSE))
)
writeLines(summary_lines, file.path(out_dir, "rin_pseudogene_detection_summary.txt"))

message("Wrote outputs to: ", normalizePath(out_dir))
