options(stringsAsFactors = FALSE)

out_dir <- "QC/intronic_parent_ratio"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

fpkm_threshold <- 0.5
parent_fpkm_threshold <- 1
pseudocount <- 0.1
primary_pair_set <- "sample_level_pgene_gt_0.5_parent_gt_1"
parent_map_path <- "parent/pgene_dist_HiC_filtered.txt"

dataset_files <- data.frame(
  dataset = c("BrainSpan", "Capstone", "ENTEx"),
  pgene_expr = c(
    "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
    "quantification/Capstone/pgene_expression_Capstone.tsv",
    "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv"
  ),
  parent_expr = c(
    "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
    "quantification/Capstone/pc_expression_Capstone.tsv",
    "brain_vs._non-brain/data/pc_expression_ENTEx.tsv"
  ),
  rseqc = c(
    "RseQC/BrainSpan_RseQC_summary.tsv",
    "RseQC/Capstone_RseQC_summary.tsv",
    "RseQC/ENTEx_RseQC_summary.tsv"
  )
)

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, comment.char = "", quote = "")
}

clean_ensembl_gene_id <- function(x) {
  sub("[._].*$", "", x)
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

spearman_row <- function(df, group, ratio_metric) {
  ok <- is.finite(df$intronic_fraction) & is.finite(df[[ratio_metric]])
  n <- sum(ok)
  if (n < 5 ||
      length(unique(df$intronic_fraction[ok])) < 2 ||
      length(unique(df[[ratio_metric]][ok])) < 2) {
    return(data.frame(group = group, ratio_metric = ratio_metric,
                      n = n, rho = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(cor.test(
    df$intronic_fraction[ok],
    df[[ratio_metric]][ok],
    method = "spearman",
    exact = FALSE
  ))
  data.frame(group = group, ratio_metric = ratio_metric,
             n = n, rho = unname(test$estimate), p_value = test$p.value)
}

calc_dataset_metrics <- function(dataset, pgene_expr_path, parent_expr_path, rseqc_path, parent_map) {
  pgene <- read_expr(pgene_expr_path)
  parent <- read_expr(parent_expr_path)
  rseqc <- read_tsv(rseqc_path)

  pairs <- parent_map[parent_map$Pgene %in% rownames(pgene) &
                        parent_map$ParentGene %in% rownames(parent), , drop = FALSE]
  pairs <- pairs[!duplicated(pairs[, c("Pgene", "ParentGene")]), , drop = FALSE]

  mapping_summary <- data.frame(
    dataset = dataset,
    source_parent_map = parent_map_path,
    source_pairs = nrow(parent_map),
    source_unique_pseudogenes = length(unique(parent_map$Pgene)),
    source_unique_parent_genes = length(unique(parent_map$ParentGene)),
    expression_pseudogenes = nrow(pgene),
    expression_parent_genes = nrow(parent),
    pairs_overlapping_expression = nrow(pairs),
    unique_pseudogenes_overlapping_expression = length(unique(pairs$Pgene)),
    unique_parent_genes_overlapping_expression = length(unique(pairs$ParentGene))
  )

  samples <- Reduce(intersect, list(colnames(pgene), colnames(parent), rseqc$sample))
  pg <- pgene[pairs$Pgene, samples, drop = FALSE]
  pa <- parent[pairs$ParentGene, samples, drop = FALSE]
  rownames(pg) <- paste(pairs$Pgene, pairs$ParentGene, sep = "|")
  rownames(pa) <- rownames(pg)

  pair_sets <- list(
    all_parent_mapped_pairs = rep(TRUE, nrow(pg)),
    parent_detected_in_at_least_one_third_samples = rowMeans(pa > fpkm_threshold, na.rm = TRUE) >= 1 / 3,
    pgene_detected_in_at_least_one_third_samples = rowMeans(pg > fpkm_threshold, na.rm = TRUE) >= 1 / 3,
    either_detected_in_at_least_one_third_samples = rowMeans((pg > fpkm_threshold) | (pa > fpkm_threshold), na.rm = TRUE) >= 1 / 3,
    both_detected_in_at_least_one_third_samples = rowMeans((pg > fpkm_threshold) & (pa > fpkm_threshold), na.rm = TRUE) >= 1 / 3
  )

  ratio <- log2((pg + pseudocount) / (pa + pseudocount))
  metrics <- lapply(names(pair_sets), function(set_name) {
    keep <- pair_sets[[set_name]]
    data.frame(
      dataset = dataset,
      sample = samples,
      pair_set = set_name,
      n_pairs = sum(keep),
      median_log2_pseudogene_parent_ratio = apply(ratio[keep, , drop = FALSE], 2, median, na.rm = TRUE),
      mean_log2_pseudogene_parent_ratio = colMeans(ratio[keep, , drop = FALSE], na.rm = TRUE),
      median_log2_pseudogene_expression = apply(log2(pg[keep, , drop = FALSE] + pseudocount), 2, median, na.rm = TRUE),
      median_log2_parent_expression = apply(log2(pa[keep, , drop = FALSE] + pseudocount), 2, median, na.rm = TRUE),
      pgene_detected_pair_rate = colMeans(pg[keep, , drop = FALSE] > fpkm_threshold, na.rm = TRUE),
      parent_detected_pair_rate = colMeans(pa[keep, , drop = FALSE] > fpkm_threshold, na.rm = TRUE)
    )
  })
  metrics <- do.call(rbind, metrics)

  dynamic_metrics <- do.call(rbind, lapply(samples, function(sample_id) {
    keep <- pg[, sample_id] > fpkm_threshold & pa[, sample_id] > parent_fpkm_threshold
    keep[is.na(keep)] <- FALSE
    if (!any(keep)) {
      return(data.frame(
        dataset = dataset,
        sample = sample_id,
        pair_set = primary_pair_set,
        n_pairs = 0,
        median_log2_pseudogene_parent_ratio = NA_real_,
        mean_log2_pseudogene_parent_ratio = NA_real_,
        median_log2_pseudogene_expression = NA_real_,
        median_log2_parent_expression = NA_real_,
        pgene_detected_pair_rate = NA_real_,
        parent_detected_pair_rate = NA_real_
      ))
    }
    data.frame(
      dataset = dataset,
      sample = sample_id,
      pair_set = primary_pair_set,
      n_pairs = sum(keep),
      median_log2_pseudogene_parent_ratio = median(ratio[keep, sample_id], na.rm = TRUE),
      mean_log2_pseudogene_parent_ratio = mean(ratio[keep, sample_id], na.rm = TRUE),
      median_log2_pseudogene_expression = median(log2(pg[keep, sample_id] + pseudocount), na.rm = TRUE),
      median_log2_parent_expression = median(log2(pa[keep, sample_id] + pseudocount), na.rm = TRUE),
      pgene_detected_pair_rate = mean(pg[keep, sample_id] > fpkm_threshold, na.rm = TRUE),
      parent_detected_pair_rate = mean(pa[keep, sample_id] > parent_fpkm_threshold, na.rm = TRUE)
    )
  }))
  metrics <- rbind(metrics, dynamic_metrics)

  metrics <- merge(
    metrics,
    rseqc[, c("sample", "intronic_fraction", "exonic_fraction",
              "intergenic_or_unassigned_fraction", "assigned_fraction",
              "data_type", "strandedness_call"), drop = FALSE],
    by = "sample",
    all.x = TRUE
  )

  static_pair_summary <- data.frame(
    dataset = dataset,
    pair_set = names(pair_sets),
    n_pairs = vapply(pair_sets, sum, numeric(1)),
    fraction_of_all_parent_mapped_pairs = vapply(pair_sets, mean, numeric(1)),
    n_pairs_min = vapply(pair_sets, sum, numeric(1)),
    n_pairs_median = vapply(pair_sets, sum, numeric(1)),
    n_pairs_max = vapply(pair_sets, sum, numeric(1))
  )
  dynamic_pair_summary <- data.frame(
    dataset = dataset,
    pair_set = primary_pair_set,
    n_pairs = median(dynamic_metrics$n_pairs, na.rm = TRUE),
    fraction_of_all_parent_mapped_pairs = median(dynamic_metrics$n_pairs, na.rm = TRUE) / nrow(pg),
    n_pairs_min = min(dynamic_metrics$n_pairs, na.rm = TRUE),
    n_pairs_median = median(dynamic_metrics$n_pairs, na.rm = TRUE),
    n_pairs_max = max(dynamic_metrics$n_pairs, na.rm = TRUE)
  )

  list(
    metrics = metrics,
    pair_sets = rbind(static_pair_summary, dynamic_pair_summary),
    mapping_summary = mapping_summary
  )
}

plot_scatter <- function(df, title, file, color_by = NULL) {
  ok <- is.finite(df$intronic_fraction) &
    is.finite(df$median_log2_pseudogene_parent_ratio)
  if (sum(ok) < 5) return(invisible(NULL))
  pdf(file, width = 5.8, height = 4.8)
  par(mar = c(4.7, 5.0, 2.4, 1.0))
  if (!is.null(color_by) && color_by %in% names(df)) {
    group <- as.factor(df[[color_by]][ok])
    cols <- hcl.colors(length(levels(group)), "Dark 3")
    plot(df$intronic_fraction[ok], df$median_log2_pseudogene_parent_ratio[ok],
         pch = 19, col = adjustcolor(cols[group], 0.75),
         xlab = "Intronic fraction (%)",
         ylab = "Median log2(pseudogene/parent expression)",
         main = title)
    legend("topleft", legend = levels(group), col = cols, pch = 19,
           bty = "n", cex = 0.75)
  } else {
    plot(df$intronic_fraction[ok], df$median_log2_pseudogene_parent_ratio[ok],
         pch = 19, col = adjustcolor("#2b6cb0", 0.6),
         xlab = "Intronic fraction (%)",
         ylab = "Median log2(pseudogene/parent expression)",
         main = title)
  }
  abline(lm(median_log2_pseudogene_parent_ratio ~ intronic_fraction,
            data = df[ok, , drop = FALSE]), col = "#c53030", lwd = 2)
  dev.off()
}

parent_map <- read_tsv(parent_map_path)
required <- c("Pgene", "ParentGene")
if (!all(required %in% names(parent_map))) {
  stop("Parent map must contain columns: Pgene and ParentGene")
}
parent_map$Pgene <- clean_ensembl_gene_id(parent_map$Pgene)
parent_map$ParentGene <- clean_ensembl_gene_id(parent_map$ParentGene)
parent_map <- parent_map[!is.na(parent_map$Pgene) &
                           !is.na(parent_map$ParentGene) &
                           parent_map$Pgene != "" &
                           parent_map$ParentGene != "", , drop = FALSE]
parent_map <- parent_map[!duplicated(parent_map[, c("Pgene", "ParentGene")]), , drop = FALSE]

results <- lapply(seq_len(nrow(dataset_files)), function(i) {
  calc_dataset_metrics(
    dataset_files$dataset[i],
    dataset_files$pgene_expr[i],
    dataset_files$parent_expr[i],
    dataset_files$rseqc[i],
    parent_map
  )
})

sample_metrics <- do.call(rbind, lapply(results, `[[`, "metrics"))
pair_set_summary <- do.call(rbind, lapply(results, `[[`, "pair_sets"))
parent_map_overlap_summary <- do.call(rbind, lapply(results, `[[`, "mapping_summary"))

capstone_meta <- read_csv_clean("metadata/Capstone/Capstone_RNAseq_meta.csv")
capstone_meta$sample <- sub("[.]Aligned[.]sortedByCoord[.]out[.]bam$", "", capstone_meta$fileName)
capstone_meta <- capstone_meta[, c("sample", "study", "libraryPrep", "diagnosis",
                                   "platform", "readLength", "RIN", "PMI"), drop = FALSE]
sample_metrics <- merge(sample_metrics, capstone_meta, by = "sample", all.x = TRUE)

write.table(
  sample_metrics,
  file.path(out_dir, "intronic_parent_ratio_sample_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  pair_set_summary,
  file.path(out_dir, "intronic_parent_ratio_pair_set_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  parent_map_overlap_summary,
  file.path(out_dir, "parent_map_overlap_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

main <- sample_metrics[sample_metrics$pair_set == primary_pair_set, , drop = FALSE]
sensitivity <- sample_metrics[sample_metrics$pair_set != primary_pair_set, , drop = FALSE]

cor_dataset <- do.call(rbind, lapply(split(main, main$dataset), function(df) {
  spearman_row(df, unique(df$dataset)[1], "median_log2_pseudogene_parent_ratio")
}))

cor_capstone_library <- do.call(rbind, lapply(split(main[main$dataset == "Capstone", ], main$libraryPrep[main$dataset == "Capstone"]), function(df) {
  spearman_row(df, paste0("Capstone_", unique(df$libraryPrep)[1]), "median_log2_pseudogene_parent_ratio")
}))

cor_sensitivity <- do.call(rbind, lapply(split(sensitivity, paste(sensitivity$dataset, sensitivity$pair_set, sep = "__")), function(df) {
  spearman_row(df, paste(unique(df$dataset)[1], unique(df$pair_set)[1], sep = "__"),
               "median_log2_pseudogene_parent_ratio")
}))

cor_results <- rbind(
  data.frame(analysis = "dataset_main", cor_dataset),
  data.frame(analysis = "capstone_by_libraryPrep", cor_capstone_library),
  data.frame(analysis = "dataset_sensitivity_pair_sets", cor_sensitivity)
)
cor_results$FDR <- p.adjust(cor_results$p_value, method = "BH")

write.table(
  cor_results,
  file.path(out_dir, "intronic_parent_ratio_spearman_results.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cap_main <- main[main$dataset == "Capstone" &
                   !is.na(main$libraryPrep) &
                   is.finite(main$intronic_fraction) &
                   is.finite(main$median_log2_pseudogene_parent_ratio), , drop = FALSE]

lm_no_adjust <- summary(lm(median_log2_pseudogene_parent_ratio ~ intronic_fraction, data = cap_main))
lm_library <- summary(lm(median_log2_pseudogene_parent_ratio ~ intronic_fraction + libraryPrep, data = cap_main))
lm_study <- summary(lm(median_log2_pseudogene_parent_ratio ~ intronic_fraction + study, data = cap_main))
lm_library_study <- summary(lm(median_log2_pseudogene_parent_ratio ~ intronic_fraction + libraryPrep + study, data = cap_main))

lm_results <- rbind(
  data.frame(model = "ratio ~ intronic_fraction",
             estimate = coef(lm_no_adjust)["intronic_fraction", "Estimate"],
             p_value = coef(lm_no_adjust)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_no_adjust$r.squared),
  data.frame(model = "ratio ~ intronic_fraction + libraryPrep",
             estimate = coef(lm_library)["intronic_fraction", "Estimate"],
             p_value = coef(lm_library)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_library$r.squared),
  data.frame(model = "ratio ~ intronic_fraction + study",
             estimate = coef(lm_study)["intronic_fraction", "Estimate"],
             p_value = coef(lm_study)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_study$r.squared),
  data.frame(model = "ratio ~ intronic_fraction + libraryPrep + study",
             estimate = coef(lm_library_study)["intronic_fraction", "Estimate"],
             p_value = coef(lm_library_study)["intronic_fraction", "Pr(>|t|)"],
             r_squared = lm_library_study$r.squared)
)

write.table(
  lm_results,
  file.path(out_dir, "capstone_intronic_parent_ratio_lm_adjustment.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cap_library_summary <- aggregate(
  cbind(intronic_fraction, median_log2_pseudogene_parent_ratio,
        median_log2_pseudogene_expression, median_log2_parent_expression,
        pgene_detected_pair_rate, parent_detected_pair_rate) ~ libraryPrep,
  data = cap_main,
  FUN = function(x) c(n = length(x), mean = mean(x, na.rm = TRUE), median = median(x, na.rm = TRUE))
)
write.table(
  cap_library_summary,
  file.path(out_dir, "capstone_libraryPrep_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

for (dataset in unique(main$dataset)) {
  df <- main[main$dataset == dataset, , drop = FALSE]
  plot_scatter(
    df,
    dataset,
    file.path(fig_dir, paste0(dataset, "_intronic_fraction_vs_parent_ratio.pdf")),
    color_by = if (dataset == "Capstone") "libraryPrep" else NULL
  )
}

summary_lines <- c(
  "Question: Do intronic retention percentages correlate with pseudogene-parent gene expression ratios?",
  "",
  paste("Parent-pseudogene mapping used:", parent_map_path),
  paste("Source parent-pseudogene pairs after ID cleanup:", nrow(parent_map)),
  "",
  paste0("Main definition: sample-level median log2((pseudogene FPKM + ", pseudocount,
         ") / (parent gene FPKM + ", pseudocount, ")) across pairs with pseudogene FPKM > ",
         fpkm_threshold, " and parent gene FPKM > ", parent_fpkm_threshold,
         " in that sample."),
  "",
  "Dataset-level Spearman results:",
  capture.output(print(cor_dataset, row.names = FALSE)),
  "",
  "Capstone library-prep stratified Spearman results:",
  capture.output(print(cor_capstone_library, row.names = FALSE)),
  "",
  "Capstone linear models testing intronic fraction after technical adjustment:",
  capture.output(print(lm_results, row.names = FALSE))
)
writeLines(summary_lines, file.path(out_dir, "intronic_parent_ratio_summary.txt"))

message("Wrote outputs to: ", normalizePath(out_dir))
