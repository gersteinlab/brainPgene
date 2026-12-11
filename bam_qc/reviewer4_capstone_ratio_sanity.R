options(stringsAsFactors = FALSE)

out_dir <- "reviewer4_qc_analysis/capstone_ratio_sanity"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

threshold <- 0.5
pseudocount <- 0.1

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, comment.char = "", quote = "")
}

read_csv_clean <- function(path) {
  x <- read.csv(path, check.names = FALSE)
  names(x) <- sub("^\ufeff", "", names(x))
  x
}

read_expr <- function(path) {
  x <- read_tsv(path)
  genes <- x[[1]]
  mat <- as.matrix(x[, -1, drop = FALSE])
  mode(mat) <- "numeric"
  rownames(mat) <- genes
  mat
}

spearman_row <- function(df, x, y, group = "All", metric = y) {
  ok <- is.finite(df[[x]]) & is.finite(df[[y]])
  n <- sum(ok)
  if (n < 5 || length(unique(df[[x]][ok])) < 2 || length(unique(df[[y]][ok])) < 2) {
    return(data.frame(group = group, metric = metric, x = x, y = y, n = n, rho = NA, p_value = NA))
  }
  test <- suppressWarnings(cor.test(df[[x]][ok], df[[y]][ok], method = "spearman", exact = FALSE))
  data.frame(group = group, metric = metric, x = x, y = y, n = n,
             rho = unname(test$estimate), p_value = test$p.value)
}

sample_median <- function(mat) {
  apply(mat, 2, median, na.rm = TRUE)
}

sample_mean <- function(mat) {
  colMeans(mat, na.rm = TRUE)
}

ratio_summary <- function(pg, pa, pair_filter, name) {
  pair_filter[is.na(pair_filter)] <- FALSE
  if (sum(pair_filter) == 0) {
    return(data.frame(sample = colnames(pg), metric = name, n_pairs = 0))
  }

  pg2 <- pg[pair_filter, , drop = FALSE]
  pa2 <- pa[pair_filter, , drop = FALSE]
  ratio <- log2((pg2 + pseudocount) / (pa2 + pseudocount))
  data.frame(
    sample = colnames(pg2),
    metric = name,
    n_pairs = nrow(pg2),
    median_log2_ratio = sample_median(ratio),
    mean_log2_ratio = sample_mean(ratio),
    median_log2_pgene_expr = sample_median(log2(pg2 + pseudocount)),
    median_log2_parent_expr = sample_median(log2(pa2 + pseudocount)),
    mean_log2_pgene_expr = sample_mean(log2(pg2 + pseudocount)),
    mean_log2_parent_expr = sample_mean(log2(pa2 + pseudocount)),
    pgene_detected_pair_rate = colMeans(pg2 > threshold, na.rm = TRUE),
    parent_detected_pair_rate = colMeans(pa2 > threshold, na.rm = TRUE)
  )
}

dynamic_ratio_summary <- function(pg, pa, name, keep_fun) {
  ratio <- log2((pg + pseudocount) / (pa + pseudocount))
  out <- lapply(colnames(pg), function(s) {
    keep <- keep_fun(pg[, s], pa[, s])
    keep[is.na(keep)] <- FALSE
    vals <- ratio[keep, s]
    data.frame(
      sample = s,
      metric = name,
      n_pairs = sum(keep),
      median_log2_ratio = if (sum(keep) > 0) median(vals, na.rm = TRUE) else NA_real_,
      mean_log2_ratio = if (sum(keep) > 0) mean(vals, na.rm = TRUE) else NA_real_,
      median_log2_pgene_expr = if (sum(keep) > 0) median(log2(pg[keep, s] + pseudocount), na.rm = TRUE) else NA_real_,
      median_log2_parent_expr = if (sum(keep) > 0) median(log2(pa[keep, s] + pseudocount), na.rm = TRUE) else NA_real_,
      mean_log2_pgene_expr = if (sum(keep) > 0) mean(log2(pg[keep, s] + pseudocount), na.rm = TRUE) else NA_real_,
      mean_log2_parent_expr = if (sum(keep) > 0) mean(log2(pa[keep, s] + pseudocount), na.rm = TRUE) else NA_real_,
      pgene_detected_pair_rate = if (sum(keep) > 0) mean(pg[keep, s] > threshold, na.rm = TRUE) else NA_real_,
      parent_detected_pair_rate = if (sum(keep) > 0) mean(pa[keep, s] > threshold, na.rm = TRUE) else NA_real_
    )
  })
  do.call(rbind, out)
}

pgene <- read_expr("quantification/Capstone/pgene_expression_Capstone.tsv")
parent <- read_expr("quantification/Capstone/pc_expression_Capstone.tsv")
parent_map <- read_tsv("parent/pgene_parent_mapping_GRCh37.txt")
qc <- read_tsv("reviewer4_qc_analysis/matched_qc_pseudogene_summary.tsv")
qc <- qc[qc$dataset == "Capstone", , drop = FALSE]
meta <- read_csv_clean("metadata/Capstone/Capstone_RNAseq_meta.csv")
meta$sample <- sub("\\.Aligned\\.sortedByCoord\\.out\\.bam$", "", meta$fileName)

samples <- Reduce(intersect, list(colnames(pgene), colnames(parent), qc$sample))
pgene <- pgene[, samples, drop = FALSE]
parent <- parent[, samples, drop = FALSE]

pairs <- parent_map[parent_map$Pgene %in% rownames(pgene) &
                      parent_map$ParentGene %in% rownames(parent), , drop = FALSE]
pairs <- pairs[!duplicated(pairs[, c("Pgene", "ParentGene")]), , drop = FALSE]

pg <- pgene[pairs$Pgene, samples, drop = FALSE]
pa <- parent[pairs$ParentGene, samples, drop = FALSE]
rownames(pg) <- paste(pairs$Pgene, pairs$ParentGene, sep = "|")
rownames(pa) <- rownames(pg)

pair_sets <- list(
  all_parent_mapped_pairs = rep(TRUE, nrow(pg)),
  pgene_detected_in_at_least_one_third_samples = rowMeans(pg > threshold, na.rm = TRUE) >= 1 / 3,
  parent_detected_in_at_least_one_third_samples = rowMeans(pa > threshold, na.rm = TRUE) >= 1 / 3,
  either_detected_in_at_least_one_third_samples = rowMeans((pg > threshold) | (pa > threshold), na.rm = TRUE) >= 1 / 3,
  both_detected_in_at_least_one_third_samples = rowMeans((pg > threshold) & (pa > threshold), na.rm = TRUE) >= 1 / 3
)

static_summaries <- do.call(rbind, lapply(names(pair_sets), function(nm) {
  ratio_summary(pg, pa, pair_sets[[nm]], nm)
}))

dynamic_summaries <- rbind(
  dynamic_ratio_summary(pg, pa, "sample_level_parent_gt_0.5", function(pg_col, pa_col) pa_col > threshold),
  dynamic_ratio_summary(pg, pa, "sample_level_either_gt_0.5", function(pg_col, pa_col) pg_col > threshold | pa_col > threshold),
  dynamic_ratio_summary(pg, pa, "sample_level_both_gt_0.5", function(pg_col, pa_col) pg_col > threshold & pa_col > threshold)
)

sample_metrics <- rbind(static_summaries, dynamic_summaries)
sample_metrics <- merge(sample_metrics, qc, by = "sample", all.x = TRUE)
sample_metrics <- merge(
  sample_metrics,
  meta[, c("sample", "study", "diagnosis", "libraryPrep", "platform", "readLength", "isStranded", "RIN", "PMI"), drop = FALSE],
  by = "sample",
  all.x = TRUE,
  suffixes = c("", "_meta")
)

write.table(
  sample_metrics,
  file.path(out_dir, "capstone_parent_ratio_sample_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

pair_set_summary <- data.frame(
  pair_set = names(pair_sets),
  n_pairs = vapply(pair_sets, sum, numeric(1)),
  fraction_of_parent_mapped_pairs = vapply(pair_sets, mean, numeric(1))
)
write.table(
  pair_set_summary,
  file.path(out_dir, "capstone_pair_set_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

metrics_to_test <- c(
  "median_log2_ratio", "mean_log2_ratio",
  "median_log2_pgene_expr", "median_log2_parent_expr",
  "mean_log2_pgene_expr", "mean_log2_parent_expr",
  "pgene_detected_pair_rate", "parent_detected_pair_rate",
  "n_pairs"
)

cor_all <- do.call(rbind, lapply(split(sample_metrics, sample_metrics$metric), function(df) {
  do.call(rbind, lapply(metrics_to_test, function(y) {
    spearman_row(df, "intronic_fraction", y, group = "All", metric = unique(df$metric)[1])
  }))
}))
cor_all$FDR <- p.adjust(cor_all$p_value, method = "BH")

write.table(
  cor_all,
  file.path(out_dir, "capstone_intronic_correlation_by_ratio_definition.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

main_metric <- sample_metrics[sample_metrics$metric == "all_parent_mapped_pairs", , drop = FALSE]
study_summary <- aggregate(
  cbind(intronic_fraction, median_log2_ratio, median_log2_pgene_expr,
        median_log2_parent_expr, pgene_detected_pair_rate,
        parent_detected_pair_rate, quantifiable_pseudogene_detected_rate) ~ study,
  data = main_metric,
  FUN = function(x) mean(x, na.rm = TRUE)
)
study_n <- aggregate(sample ~ study, data = main_metric, FUN = length)
names(study_n)[2] <- "n_samples"
study_summary <- merge(study_n, study_summary, by = "study", all.x = TRUE)
study_summary <- study_summary[order(-study_summary$n_samples), ]

write.table(
  study_summary,
  file.path(out_dir, "capstone_study_level_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

within_study <- do.call(rbind, lapply(split(main_metric, main_metric$study), function(df) {
  if (nrow(df) < 10) {
    return(data.frame(study = unique(df$study)[1], n = nrow(df), rho = NA, p_value = NA))
  }
  res <- spearman_row(df, "intronic_fraction", "median_log2_ratio", group = unique(df$study)[1])
  data.frame(study = unique(df$study)[1], n = res$n, rho = res$rho, p_value = res$p_value)
}))
within_study <- within_study[order(-within_study$n), ]

write.table(
  within_study,
  file.path(out_dir, "capstone_within_study_intronic_vs_ratio.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

intronic_by_sample <- qc$intronic_fraction[match(samples, qc$sample)]
pair_level_cor <- function(pair_filter, name) {
  ratio <- log2((pg[pair_filter, , drop = FALSE] + pseudocount) /
                  (pa[pair_filter, , drop = FALSE] + pseudocount))
  out <- lapply(seq_len(nrow(ratio)), function(i) {
    y <- ratio[i, ]
    ok <- is.finite(intronic_by_sample) & is.finite(y)
    if (sum(ok) < 20 || length(unique(y[ok])) < 3) {
      return(data.frame(pair_set = name, pair_id = rownames(ratio)[i],
                        Pgene = pairs$Pgene[pair_filter][i],
                        ParentGene = pairs$ParentGene[pair_filter][i],
                        n = sum(ok), rho = NA_real_, p_value = NA_real_))
    }
    test <- suppressWarnings(cor.test(intronic_by_sample[ok], y[ok],
                                      method = "spearman", exact = FALSE))
    data.frame(pair_set = name, pair_id = rownames(ratio)[i],
               Pgene = pairs$Pgene[pair_filter][i],
               ParentGene = pairs$ParentGene[pair_filter][i],
               n = sum(ok), rho = unname(test$estimate), p_value = test$p.value)
  })
  do.call(rbind, out)
}

pair_level_results <- do.call(rbind, lapply(names(pair_sets), function(nm) {
  pair_level_cor(pair_sets[[nm]], nm)
}))
pair_level_results$FDR <- ave(
  pair_level_results$p_value,
  pair_level_results$pair_set,
  FUN = function(p) p.adjust(p, method = "BH")
)

pair_level_summary <- do.call(rbind, lapply(split(pair_level_results, pair_level_results$pair_set), function(df) {
  ok <- is.finite(df$rho)
  data.frame(
    pair_set = unique(df$pair_set)[1],
    n_pairs_tested = sum(ok),
    median_rho = median(df$rho[ok], na.rm = TRUE),
    mean_rho = mean(df$rho[ok], na.rm = TRUE),
    fraction_positive = mean(df$rho[ok] > 0, na.rm = TRUE),
    fraction_FDR_lt_0.05 = mean(df$FDR[ok] < 0.05, na.rm = TRUE),
    fraction_abs_rho_gt_0.3 = mean(abs(df$rho[ok]) > 0.3, na.rm = TRUE)
  )
}))

write.table(
  pair_level_results,
  file.path(out_dir, "capstone_pair_level_intronic_vs_ratio.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  pair_level_summary,
  file.path(out_dir, "capstone_pair_level_intronic_vs_ratio_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

lm_df <- main_metric[
  is.finite(main_metric$intronic_fraction) &
    is.finite(main_metric$median_log2_ratio) &
    !is.na(main_metric$study),
  ,
  drop = FALSE
]
lm_no_study <- summary(lm(median_log2_ratio ~ intronic_fraction, data = lm_df))
lm_with_study <- summary(lm(median_log2_ratio ~ intronic_fraction + study, data = lm_df))
lm_rows <- rbind(
  data.frame(model = "ratio ~ intronic_fraction",
             term = "intronic_fraction",
             estimate = coef(lm_no_study)["intronic_fraction", "Estimate"],
             p_value = coef(lm_no_study)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_no_study$r.squared),
  data.frame(model = "ratio ~ intronic_fraction + study",
             term = "intronic_fraction",
             estimate = coef(lm_with_study)["intronic_fraction", "Estimate"],
             p_value = coef(lm_with_study)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_with_study$r.squared)
)

write.table(
  lm_rows,
  file.path(out_dir, "capstone_intronic_ratio_lm_study_adjustment.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

plot_scatter <- function(df, x, y, file, color_group = NULL) {
  ok <- is.finite(df[[x]]) & is.finite(df[[y]])
  if (sum(ok) < 5) return(invisible(NULL))
  pdf(file, width = 5.6, height = 4.8)
  par(mar = c(4.8, 4.9, 2.0, 1.0))
  if (!is.null(color_group) && color_group %in% names(df)) {
    group <- as.factor(df[[color_group]][ok])
    cols <- grDevices::hcl.colors(length(levels(group)), "Dark 3")
    plot(df[[x]][ok], df[[y]][ok], pch = 19, col = adjustcolor(cols[group], 0.7),
         xlab = x, ylab = y)
    legend("topleft", legend = levels(group), col = cols, pch = 19, cex = 0.55, bty = "n")
  } else {
    plot(df[[x]][ok], df[[y]][ok], pch = 19, col = adjustcolor("#2b6cb0", 0.55),
         xlab = x, ylab = y)
  }
  abline(lm(df[[y]][ok] ~ df[[x]][ok]), col = "#c53030", lwd = 2)
  dev.off()
}

plot_scatter(
  main_metric,
  "intronic_fraction",
  "median_log2_ratio",
  file.path(fig_dir, "capstone_intronic_vs_parent_ratio_colored_by_study.pdf"),
  color_group = "study"
)
plot_scatter(
  main_metric,
  "intronic_fraction",
  "median_log2_pgene_expr",
  file.path(fig_dir, "capstone_intronic_vs_median_pgene_expr.pdf")
)
plot_scatter(
  main_metric,
  "intronic_fraction",
  "median_log2_parent_expr",
  file.path(fig_dir, "capstone_intronic_vs_median_parent_expr.pdf")
)
plot_scatter(
  main_metric,
  "intronic_fraction",
  "pgene_detected_pair_rate",
  file.path(fig_dir, "capstone_intronic_vs_pgene_detected_pair_rate.pdf")
)
plot_scatter(
  main_metric,
  "intronic_fraction",
  "parent_detected_pair_rate",
  file.path(fig_dir, "capstone_intronic_vs_parent_detected_pair_rate.pdf")
)

message("Wrote Capstone ratio sanity outputs to: ", normalizePath(out_dir))
