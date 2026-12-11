#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})

repo_dir <- getwd()

input_dir <- file.path(repo_dir, "DEG_across_disorders", "DEG", "Capstone")
output_dir <- file.path(repo_dir, "code", "results", "joint_psychiatric_DEG", "summary")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_matrix <- function(path) {
  header <- strsplit(readLines(path, n = 1L), "\t", fixed = TRUE)[[1L]]
  x <- fread(
    path,
    skip = 1L,
    header = FALSE,
    col.names = c("gene", header),
    check.names = FALSE
  )
  gene <- x[[1L]]
  x[[1L]] <- NULL
  mat <- as.matrix(x)
  rownames(mat) <- gene
  mat
}

count_files <- c(
  pseudogene = file.path(input_dir, "pgene", "Capstone_pgene_count.tsv"),
  PCG = file.path(input_dir, "pc", "Capstone_pc_count.tsv")
)
fpkm_files <- c(
  pseudogene = file.path(input_dir, "pgene", "Capstone_pgene_fpkm.tsv"),
  PCG = file.path(input_dir, "pc", "Capstone_pc_fpkm.tsv")
)

message("Reading count matrices")
count_parts <- lapply(count_files, read_matrix)
stopifnot(identical(colnames(count_parts[[1L]]), colnames(count_parts[[2L]])))
gene_type <- rep(names(count_parts), lengths(lapply(count_parts, rownames)))
counts <- do.call(rbind, count_parts)
storage.mode(counts) <- "integer"

metadata <- fread(
  file.path(output_dir, "sample_inclusion.tsv"),
  check.names = FALSE
)
metadata <- metadata[has_cell_fraction == TRUE]
metadata <- metadata[sample %in% colnames(counts)]

diseases <- c(
  ASD = "Autism Spectrum Disorder",
  BD = "Bipolar Disorder",
  SCZ = "Schizophrenia"
)

summarize_keep <- function(keep, disease, sample_set, rule, n_samples, n_case, n_control) {
  data.table(
    disease = disease,
    sample_set = sample_set,
    rule = rule,
    gene_type = c("all", "pseudogene", "PCG"),
    retained = c(
      sum(keep),
      sum(keep[gene_type == "pseudogene"]),
      sum(keep[gene_type == "PCG"])
    ),
    available = c(
      length(keep),
      sum(gene_type == "pseudogene"),
      sum(gene_type == "PCG")
    ),
    n_samples = n_samples,
    n_case = n_case,
    n_control = n_control
  )[, retained_percent := 100 * retained / available]
}

results <- list()
k <- 0L

select_samples <- function(disease, sample_set) {
  md <- metadata[diagnosis %in% c("Control", disease)]
  if (sample_set == "mixed_studies") {
    eligible <- md[, .(
      n_case = sum(diagnosis == disease),
      n_control = sum(diagnosis == "Control")
    ), by = study][n_case >= 2L & n_control >= 4L, study]
    md <- md[study %in% eligible]
  }
  md
}

sample_sets <- c("all_available", "mixed_studies")

for (short in names(diseases)) {
  disease <- diseases[[short]]
  for (sample_set in sample_sets) {
  md <- select_samples(disease, sample_set)
  md <- md[match(intersect(colnames(counts), md$sample), sample)]
  y <- counts[, md$sample, drop = FALSE]
  group <- factor(md$diagnosis, levels = c("Control", disease))
  n <- ncol(y)
  n_case <- sum(group == disease)
  n_control <- sum(group == "Control")
  cpm_y <- edgeR::cpm(y)

  rules <- list(
    count_ge_1_in_10pct = rowSums(y >= 1) >= ceiling(0.10 * n),
    count_ge_1_in_25pct = rowSums(y >= 1) >= ceiling(0.25 * n),
    total_count_ge_10 = rowSums(y) >= 10,
    count_ge_10_in_10pct = rowSums(y >= 10) >= ceiling(0.10 * n),
    count_ge_10_in_25pct = rowSums(y >= 10) >= ceiling(0.25 * n),
    cpm_ge_1_in_10pct = rowSums(cpm_y >= 1) >= ceiling(0.10 * n),
    cpm_ge_1_in_25pct = rowSums(cpm_y >= 1) >= ceiling(0.25 * n),
    filterByExpr_diagnosis = edgeR::filterByExpr(y, group = group),
    filterByExpr_min_count_5 = edgeR::filterByExpr(
      y, group = group, min.count = 5, min.total.count = 10
    ),
    filterByExpr_min_count_1 = edgeR::filterByExpr(
      y, group = group, min.count = 1, min.total.count = 10
    )
  )

  for (rule in names(rules)) {
    k <- k + 1L
    results[[k]] <- summarize_keep(
      rules[[rule]], short, sample_set, rule, n, n_case, n_control
    )
  }
  rm(y, cpm_y)
  invisible(gc())
  }
}

message("Reading FPKM matrices")
fpkm_parts <- lapply(fpkm_files, read_matrix)
stopifnot(identical(colnames(fpkm_parts[[1L]]), colnames(fpkm_parts[[2L]])))
fpkm <- do.call(rbind, fpkm_parts)
storage.mode(fpkm) <- "double"

for (short in names(diseases)) {
  disease <- diseases[[short]]
  for (sample_set in sample_sets) {
  md <- select_samples(disease, sample_set)
  md <- md[match(intersect(colnames(fpkm), md$sample), sample)]
  x <- fpkm[, md$sample, drop = FALSE]
  group <- factor(md$diagnosis, levels = c("Control", disease))
  n <- ncol(x)
  n_case <- sum(group == disease)
  n_control <- sum(group == "Control")

  rules <- list(
    fpkm_gt_0.1_in_10pct = rowSums(x > 0.1) >= ceiling(0.10 * n),
    fpkm_gt_0.1_in_25pct = rowSums(x > 0.1) >= ceiling(0.25 * n),
    fpkm_gt_0.1_in_smallest_group = rowSums(x > 0.1) >= min(n_case, n_control),
    fpkm_gt_0.1_in_10pct_either_group =
      rowSums(x[, group == "Control", drop = FALSE] > 0.1) >= ceiling(0.10 * n_control) |
      rowSums(x[, group == disease, drop = FALSE] > 0.1) >= ceiling(0.10 * n_case),
    fpkm_gt_0.1_in_25pct_either_group =
      rowSums(x[, group == "Control", drop = FALSE] > 0.1) >= ceiling(0.25 * n_control) |
      rowSums(x[, group == disease, drop = FALSE] > 0.1) >= ceiling(0.25 * n_case),
    original_quantile_90_gt_0.1 = apply(x, 1L, quantile, probs = 0.90) > 0.1
  )
  for (rule in names(rules)) {
    k <- k + 1L
    results[[k]] <- summarize_keep(
      rules[[rule]], short, sample_set, rule, n, n_case, n_control
    )
  }
  rm(x)
  invisible(gc())
  }
}

summary_dt <- rbindlist(results)
setorder(summary_dt, disease, rule, gene_type)
fwrite(
  summary_dt,
  file.path(output_dir, "filtering_threshold_diagnostic.tsv"),
  sep = "\t"
)
print(summary_dt)
