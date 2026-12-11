options(stringsAsFactors = FALSE)

out_dir <- "reviewer4_qc_analysis"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

fpkm_threshold <- 0.5
min_sample_fraction <- 1 / 3
pseudogene_parent_pseudocount <- 0.1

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
  gene_col <- names(x)[1]
  genes <- x[[gene_col]]
  x <- x[, -1, drop = FALSE]
  mat <- as.matrix(x)
  mode(mat) <- "numeric"
  rownames(mat) <- genes
  mat
}

prefer_file <- function(primary, fallback) {
  if (file.exists(primary)) primary else fallback
}

calc_pseudogene_detection <- function(dataset, pgene_expr_path) {
  expr <- read_expr(pgene_expr_path)
  retained <- rowMeans(expr > fpkm_threshold, na.rm = TRUE) >= min_sample_fraction
  expr_retained <- expr[retained, , drop = FALSE]

  data.frame(
    dataset = dataset,
    sample = colnames(expr),
    pseudogene_total = nrow(expr),
    retained_pseudogene_total = nrow(expr_retained),
    pseudogene_detected_count_all = colSums(expr > fpkm_threshold, na.rm = TRUE),
    pseudogene_detected_rate_all = colSums(expr > fpkm_threshold, na.rm = TRUE) / nrow(expr),
    pseudogene_detected_count = colSums(expr_retained > fpkm_threshold, na.rm = TRUE),
    pseudogene_detected_rate = colSums(expr_retained > fpkm_threshold, na.rm = TRUE) / nrow(expr_retained),
    row.names = NULL
  )
}

calc_parent_ratio <- function(dataset, pgene_expr_path, pc_expr_path, parent_map_path) {
  pgene <- read_expr(pgene_expr_path)
  pc <- read_expr(pc_expr_path)
  parent_map <- read_tsv(parent_map_path)
  names(parent_map) <- sub("^\ufeff", "", names(parent_map))

  required <- c("Pgene", "ParentGene")
  if (!all(required %in% names(parent_map))) {
    stop("Parent map must contain columns: Pgene and ParentGene")
  }

  samples <- intersect(colnames(pgene), colnames(pc))
  parent_map <- parent_map[parent_map$Pgene %in% rownames(pgene) &
                             parent_map$ParentGene %in% rownames(pc), , drop = FALSE]
  parent_map <- parent_map[!duplicated(parent_map[, c("Pgene", "ParentGene")]), , drop = FALSE]

  if (length(samples) == 0 || nrow(parent_map) == 0) {
    return(data.frame(
      dataset = dataset,
      sample = character(),
      parent_ratio_pairs = integer(),
      median_log2_pseudogene_parent_ratio = numeric(),
      mean_log2_pseudogene_parent_ratio = numeric()
    ))
  }

  out <- lapply(samples, function(s) {
    pg <- pgene[parent_map$Pgene, s]
    pa <- pc[parent_map$ParentGene, s]
    ratio <- log2((pg + pseudogene_parent_pseudocount) / (pa + pseudogene_parent_pseudocount))
    ratio <- ratio[is.finite(ratio)]
    data.frame(
      dataset = dataset,
      sample = s,
      parent_ratio_pairs = length(ratio),
      median_log2_pseudogene_parent_ratio = median(ratio, na.rm = TRUE),
      mean_log2_pseudogene_parent_ratio = mean(ratio, na.rm = TRUE)
    )
  })
  do.call(rbind, out)
}

add_dataset <- function(path, dataset) {
  x <- read_tsv(path)
  x$dataset <- dataset
  x
}

samtools <- rbind(
  add_dataset("samtools_qc/BrainSpan_SAMtools_summary.tsv", "BrainSpan"),
  add_dataset("samtools_qc/Captsone_SAMtools_summary.tsv", "Capstone"),
  add_dataset(
    prefer_file(
      "reviewer4_qc_analysis/ENTEx_recomputed_qc/ENTEx_SAMtools_summary.tsv",
      "samtools_qc/ENTEx_SAMtools_summary.tsv"
    ),
    "ENTEx"
  )
)

rseqc <- rbind(
  add_dataset("RseQC/BrainSpan_RseQC_summary.tsv", "BrainSpan"),
  add_dataset("RseQC/Capstone_RseQC_summary.tsv", "Capstone"),
  add_dataset(
    prefer_file(
      "reviewer4_qc_analysis/ENTEx_recomputed_qc/ENTEx_RSeQC_summary.tsv",
      "RseQC/ENTEx_RseQC_summary.tsv"
    ),
    "ENTEx"
  )
)

pgene_detection <- rbind(
  calc_pseudogene_detection("BrainSpan", "quantification/BrainSpan/pgene_expression_BrainSpan.tsv"),
  calc_pseudogene_detection("Capstone", "quantification/Capstone/pgene_expression_Capstone.tsv"),
  calc_pseudogene_detection("ENTEx", "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv")
)

pgene_detection$quantifiable_pseudogene_total <- pgene_detection$pseudogene_total
pgene_detection$quantifiable_pseudogene_detected_count <- pgene_detection$pseudogene_detected_count_all
pgene_detection$quantifiable_pseudogene_detected_rate <- pgene_detection$pseudogene_detected_rate_all

parent_ratio <- rbind(
  calc_parent_ratio(
    "BrainSpan",
    "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
    "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
    "parent/pgene_parent_mapping_GRCh37.txt"
  ),
  calc_parent_ratio(
    "Capstone",
    "quantification/Capstone/pgene_expression_Capstone.tsv",
    "quantification/Capstone/pc_expression_Capstone.tsv",
    "parent/pgene_parent_mapping_GRCh37.txt"
  ),
  calc_parent_ratio(
    "ENTEx",
    "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv",
    "brain_vs._non-brain/data/pc_expression_ENTEx.tsv",
    "parent/pgene_parent_mapping_GRCh37.txt"
  )
)

capstone_meta <- read_csv_clean("metadata/Capstone/Capstone_RNAseq_meta.csv")
capstone_meta$dataset <- "Capstone"
capstone_meta$sample <- sub("\\.Aligned\\.sortedByCoord\\.out\\.bam$", "", capstone_meta$fileName)

brainspan_meta <- read_csv_clean("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
brainspan_meta$dataset <- "BrainSpan"
brainspan_meta$sample <- brainspan_meta$specimenID

entex_meta <- read_csv_clean("metadata/ENTEx/meta_RNAseq_bam_ENTEx.csv")
entex_meta$dataset <- "ENTEx"
entex_meta$sample <- entex_meta$fileAccession
entex_meta$RIN <- NA
entex_meta$PMI <- NA

common_meta_cols <- c(
  "dataset", "sample", "tissue", "individualID", "sex", "ageDeath",
  "libraryPrep", "isStranded", "runType", "PMI", "RIN"
)

metadata <- rbind(
  capstone_meta[, intersect(common_meta_cols, names(capstone_meta)), drop = FALSE],
  brainspan_meta[, intersect(common_meta_cols, names(brainspan_meta)), drop = FALSE],
  entex_meta[, intersect(common_meta_cols, names(entex_meta)), drop = FALSE]
)

for (col in common_meta_cols) {
  if (!col %in% names(metadata)) metadata[[col]] <- NA
}
metadata <- metadata[, common_meta_cols]

merged <- merge(samtools, rseqc, by = c("dataset", "sample"), all = TRUE)
merged <- merge(merged, pgene_detection, by = c("dataset", "sample"), all = TRUE)
merged <- merge(merged, parent_ratio, by = c("dataset", "sample"), all = TRUE)
merged <- merge(merged, metadata, by = c("dataset", "sample"), all.x = TRUE)

numeric_cols <- c(
  "mapping_rate", "properly_paired_rate", "duplicate_rate", "MQ0_rate",
  "chrM_rate", "exonic_fraction", "intronic_fraction",
  "intergenic_or_unassigned_fraction", "assigned_fraction",
  "failed_fraction", "RIN", "PMI", "pseudogene_detected_rate",
  "pseudogene_detected_rate_all", "quantifiable_pseudogene_detected_rate",
  "median_log2_pseudogene_parent_ratio"
)
for (col in intersect(numeric_cols, names(merged))) {
  merged[[col]] <- suppressWarnings(as.numeric(merged[[col]]))
}

write.table(
  pgene_detection,
  file.path(out_dir, "pseudogene_detection_per_sample.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  parent_ratio,
  file.path(out_dir, "pseudogene_parent_ratio_per_sample.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  merged,
  file.path(out_dir, "merged_qc_pseudogene_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

sample_match_summary <- do.call(rbind, lapply(
  sort(unique(c(samtools$dataset, rseqc$dataset, pgene_detection$dataset))),
  function(dataset) {
    sam <- unique(samtools$sample[samtools$dataset == dataset])
    rsq <- unique(rseqc$sample[rseqc$dataset == dataset])
    pge <- unique(pgene_detection$sample[pgene_detection$dataset == dataset])
    data.frame(
      dataset = dataset,
      samtools_samples = length(sam),
      rseqc_samples = length(rsq),
      pseudogene_expression_samples = length(pge),
      samtools_rseqc_overlap = length(intersect(sam, rsq)),
      samtools_expression_overlap = length(intersect(sam, pge)),
      rseqc_expression_overlap = length(intersect(rsq, pge))
    )
  }
))

write.table(
  sample_match_summary,
  file.path(out_dir, "sample_match_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

matched <- merged[
  is.finite(merged$quantifiable_pseudogene_detected_rate) &
    (is.finite(merged$mapping_rate) | is.finite(merged$intronic_fraction)),
  ,
  drop = FALSE
]

write.table(
  matched,
  file.path(out_dir, "matched_qc_pseudogene_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

spearman_row <- function(df, dataset, x, y) {
  ok <- is.finite(df[[x]]) & is.finite(df[[y]])
  n <- sum(ok)
  if (n < 4 || length(unique(df[[x]][ok])) < 2 || length(unique(df[[y]][ok])) < 2) {
    return(data.frame(dataset = dataset, x = x, y = y, n = n, rho = NA, p_value = NA))
  }
  test <- suppressWarnings(cor.test(df[[x]][ok], df[[y]][ok], method = "spearman", exact = FALSE))
  data.frame(dataset = dataset, x = x, y = y, n = n,
             rho = unname(test$estimate), p_value = test$p.value)
}

tests <- list(
  c("RIN", "quantifiable_pseudogene_detected_rate"),
  c("mapping_rate", "quantifiable_pseudogene_detected_rate"),
  c("MQ0_rate", "quantifiable_pseudogene_detected_rate"),
  c("chrM_rate", "quantifiable_pseudogene_detected_rate"),
  c("intronic_fraction", "quantifiable_pseudogene_detected_rate"),
  c("intronic_fraction", "median_log2_pseudogene_parent_ratio"),
  c("assigned_fraction", "quantifiable_pseudogene_detected_rate"),
  c("failed_fraction", "quantifiable_pseudogene_detected_rate")
)

cor_results <- do.call(rbind, c(
  lapply(tests, function(test) spearman_row(matched, "All", test[1], test[2])),
  unlist(lapply(split(matched, matched$dataset), function(df) {
    dataset <- unique(df$dataset)[1]
    lapply(tests, function(test) spearman_row(df, dataset, test[1], test[2]))
  }), recursive = FALSE)
))

cor_results$FDR_within_table <- p.adjust(cor_results$p_value, method = "BH")

write.table(
  cor_results,
  file.path(out_dir, "correlation_results.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

dataset_summary <- aggregate(
  cbind(mapping_rate, MQ0_rate, chrM_rate, intronic_fraction,
        quantifiable_pseudogene_detected_rate, median_log2_pseudogene_parent_ratio) ~ dataset,
  data = matched,
  FUN = function(x) mean(x, na.rm = TRUE)
)
dataset_n <- aggregate(sample ~ dataset, data = matched, FUN = length)
names(dataset_n)[2] <- "n_samples"
dataset_summary <- merge(dataset_n, dataset_summary, by = "dataset", all.x = TRUE)

write.table(
  dataset_summary,
  file.path(out_dir, "dataset_level_qc_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

plot_scatter <- function(df, x, y, dataset = "All") {
  if (!x %in% names(df) || !y %in% names(df)) return(NULL)
  ok <- is.finite(df[[x]]) & is.finite(df[[y]])
  if (sum(ok) < 4) return(NULL)

  file <- file.path(fig_dir, paste0(dataset, "_", x, "_vs_", y, ".pdf"))
  pdf(file, width = 5.2, height = 4.6)
  par(mar = c(4.6, 4.8, 2.2, 1.0))
  plot(
    df[[x]][ok], df[[y]][ok],
    pch = 19, col = adjustcolor("#2b6cb0", alpha.f = 0.55),
    xlab = x, ylab = y,
    main = dataset
  )
  if (length(unique(df[[x]][ok])) > 1) {
    abline(lm(df[[y]][ok] ~ df[[x]][ok]), col = "#c53030", lwd = 2)
  }
  dev.off()
}

plot_tests <- list(
  c("mapping_rate", "quantifiable_pseudogene_detected_rate"),
  c("RIN", "quantifiable_pseudogene_detected_rate"),
  c("intronic_fraction", "quantifiable_pseudogene_detected_rate"),
  c("intronic_fraction", "median_log2_pseudogene_parent_ratio"),
  c("MQ0_rate", "quantifiable_pseudogene_detected_rate"),
  c("chrM_rate", "quantifiable_pseudogene_detected_rate")
)

for (test in plot_tests) plot_scatter(matched, test[1], test[2], "All")
for (dataset in unique(matched$dataset)) {
  df <- matched[matched$dataset == dataset, , drop = FALSE]
  for (test in plot_tests) plot_scatter(df, test[1], test[2], dataset)
}

outlier <- matched
outlier$low_mapping_rate <- is.finite(outlier$mapping_rate) & outlier$mapping_rate < 80
outlier$high_MQ0_rate <- is.finite(outlier$MQ0_rate) & outlier$MQ0_rate > 10
outlier$high_chrM_rate <- is.finite(outlier$chrM_rate) & outlier$chrM_rate > 20
outlier$high_intronic_fraction <- ave(
  outlier$intronic_fraction,
  outlier$dataset,
  FUN = function(x) {
    q <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
    iqr <- q[2] - q[1]
    x > q[2] + 1.5 * iqr
  }
)
outlier$low_RIN <- is.finite(outlier$RIN) & outlier$RIN < 5
outlier$qc_flag <- outlier$low_mapping_rate | outlier$high_MQ0_rate |
  outlier$high_chrM_rate | outlier$high_intronic_fraction | outlier$low_RIN

write.table(
  outlier[outlier$qc_flag %in% TRUE, ],
  file.path(out_dir, "qc_flagged_samples.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

message("Wrote reviewer 4 QC outputs to: ", normalizePath(out_dir))
