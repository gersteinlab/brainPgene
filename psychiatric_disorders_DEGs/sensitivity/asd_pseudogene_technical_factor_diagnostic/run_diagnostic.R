#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(sva)
})

options(stringsAsFactors = FALSE)
set.seed(20260922)

repo_dir <- getwd()
output_dir <- file.path(repo_dir, "code", "asd_pseudogene_technical_factor_diagnostic", "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

write_tsv <- function(x, path) {
  fwrite(as.data.table(x), path, sep = "\t", quote = FALSE, na = "NA")
}

safe_z <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

metadata_path <- file.path(
  repo_dir, "DEG_across_disorders", "DEG", "Capstone", "Capstone_metadata.tsv"
)
count_path <- file.path(
  repo_dir, "DEG_across_disorders", "DEG", "Capstone", "pgene",
  "Capstone_pgene_count.tsv"
)
fpkm_path <- file.path(
  repo_dir, "DEG_across_disorders", "DEG", "Capstone", "pgene",
  "Capstone_pgene_fpkm.tsv"
)
old_result_path <- file.path(
  repo_dir, "DEG_across_disorders", "DEG", "Capstone", "pgene", "raw",
  "ASD_DE.txt"
)

message_time("Reading the original metadata and pseudogene matrices")
metadata <- fread(metadata_path, data.table = FALSE)
rownames(metadata) <- metadata[[1L]]
metadata[[1L]] <- NULL

counts <- fread(count_path, data.table = FALSE, check.names = FALSE)
rownames(counts) <- counts[[1L]]
counts[[1L]] <- NULL
fpkm <- fread(fpkm_path, data.table = FALSE, check.names = FALSE)
rownames(fpkm) <- fpkm[[1L]]
fpkm[[1L]] <- NULL

disease_label <- "Autism Spectrum Disorder"
keep_samples <- metadata$diagnosis %in% c(disease_label, "Control")
md <- metadata[keep_samples, , drop = FALSE]
md <- md[order(rownames(md)), , drop = FALSE]
samples <- rownames(md)
stopifnot(all(samples %in% colnames(counts)), all(samples %in% colnames(fpkm)))

counts <- as.matrix(counts[, samples, drop = FALSE])
storage.mode(counts) <- "integer"
fpkm <- as.matrix(fpkm[, samples, drop = FALSE])
storage.mode(fpkm) <- "double"

# Reproduce the original pseudogene filter exactly.
old_filter <- apply(
  fpkm, 1L,
  function(x) as.numeric(quantile(x, 0.9, na.rm = TRUE, names = FALSE)) > 0.1
)
counts <- counts[old_filter, , drop = FALSE]
fpkm <- fpkm[old_filter, , drop = FALSE]

md$diagnosis_binary <- factor(
  ifelse(md$diagnosis == disease_label, "Disease", "Control"),
  levels = c("Control", "Disease")
)

message_time(
  "Original analysis universe: ", nrow(counts), " pseudogenes; ",
  sum(md$diagnosis_binary == "Disease"), " ASD; ",
  sum(md$diagnosis_binary == "Control"), " controls"
)

# Estimate the original five surrogate variables once, then reuse them in every
# new model so that changes can be attributed to the added covariates.
dds_sva <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = md,
  design = ~ diagnosis_binary
)
dds_sva <- estimateSizeFactors(dds_sva)
dat <- counts(dds_sva, normalized = TRUE)
dat_sva <- dat[rowMeans(dat) > 1, , drop = FALSE]
mod <- model.matrix(~ diagnosis_binary, data = as.data.frame(colData(dds_sva)))
mod0 <- model.matrix(~ 1, data = as.data.frame(colData(dds_sva)))
message_time("Estimating the original five surrogate variables")
sv_fit <- svaseq(dat_sva, mod, mod0, n.sv = 5)
sv <- as.matrix(sv_fit$sv)
colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
for (nm in colnames(sv)) md[[nm]] <- sv[, nm]
write_tsv(
  data.table(sample = rownames(md), sv),
  file.path(output_dir, "original_five_surrogate_variables.tsv.gz")
)

for (v in c("study", "sex", "libraryPrep", "isStranded", "platform")) {
  md[[v]] <- droplevels(factor(make.names(as.character(md[[v]]))))
}
md$ageDeath_z <- safe_z(md$ageDeath)
md$ageDeathSquared_z <- safe_z(md$ageDeathSquared)
md$PMI_z <- safe_z(md$PMI)
md$RIN_z <- safe_z(md$RIN)
md$RINSquared_z <- safe_z(md$RINSquared)

baseline_terms <- c(colnames(sv), "diagnosis_binary")

select_added_terms <- function(candidate_terms, model_id) {
  kept <- character()
  rows <- list()
  for (term in candidate_terms) {
    x <- md[[term]]
    if (is.factor(x) && nlevels(droplevels(x)) < 2L) {
      rows[[length(rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "constant"
      )
      next
    }
    if (!is.factor(x) && (!is.finite(sd(x)) || sd(x) == 0)) {
      rows[[length(rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "constant"
      )
      next
    }
    trial <- reformulate(c(kept, term, baseline_terms))
    mm <- model.matrix(trial, data = md)
    if (qr(mm)$rank < ncol(mm)) {
      rows[[length(rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "collinear"
      )
    } else {
      kept <- c(kept, term)
      rows[[length(rows) + 1L]] <- data.table(
        term = term, status = "kept", reason = "estimable"
      )
    }
  }
  log <- rbindlist(rows, fill = TRUE)
  log[, model_id := model_id]
  write_tsv(log, file.path(output_dir, paste0(model_id, "_covariate_selection.tsv")))
  kept
}

run_model <- function(model_id, candidate_terms) {
  selected <- select_added_terms(candidate_terms, model_id)
  final_formula <- reformulate(c(selected, colnames(sv), "diagnosis_binary"))
  mm <- model.matrix(final_formula, data = md)
  if (qr(mm)$rank < ncol(mm)) stop("Rank-deficient model: ", model_id)

  message_time(
    "Running ", model_id, " with design ",
    paste(deparse(final_formula), collapse = "")
  )
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = md,
    design = final_formula
  )
  dds <- DESeq(dds, quiet = TRUE, minReplicatesForReplace = Inf)
  coef_name <- grep(
    "^diagnosis_binary_Disease_vs_Control$", resultsNames(dds), value = TRUE
  )
  stopifnot(length(coef_name) == 1L)
  res <- results(dds, name = coef_name, alpha = 0.05)
  out <- data.table(
    gene = rownames(dds),
    baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    beta_converged = mcols(dds)$betaConv,
    model_id = model_id,
    design = paste(deparse(final_formula), collapse = "")
  )
  write_tsv(out, file.path(output_dir, paste0(model_id, "_DE.tsv.gz")))
  out
}

study_result <- run_model("old_plus_study", c("study"))
technical_result <- run_model(
  "old_plus_study_technical",
  c(
    "study", "sex", "ageDeath_z", "ageDeathSquared_z", "PMI_z",
    "RIN_z", "RINSquared_z", "libraryPrep", "isStranded", "platform"
  )
)

old_result <- fread(old_result_path)
old_result <- old_result[, .(
  gene,
  baseMean = NA_real_,
  log2FoldChange,
  lfcSE = NA_real_,
  stat = NA_real_,
  pvalue,
  padj,
  beta_converged = TRUE,
  model_id = "saved_old_model",
  design = "~ SV1 + SV2 + SV3 + SV4 + SV5 + diagnosis"
)]

all_results <- rbindlist(
  list(old_result, study_result, technical_result),
  use.names = TRUE, fill = TRUE
)

summary <- all_results[, .(
  n_universe = if (model_id == "saved_old_model") nrow(counts) else .N,
  n_valid_pvalue = sum(is.finite(pvalue)),
  n_padj_nonmissing = sum(!is.na(padj)),
  n_raw_p_0_05 = sum(pvalue < 0.05, na.rm = TRUE),
  n_fdr_0_05 = sum(padj < 0.05, na.rm = TRUE),
  n_up_fdr_0_05 = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
  n_down_fdr_0_05 = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
  median_abs_log2fc = median(abs(log2FoldChange), na.rm = TRUE)
), by = .(model_id, design)]
write_tsv(summary, file.path(output_dir, "model_summary.tsv"))

wide <- dcast(
  all_results[, .(gene, model_id, log2FoldChange, pvalue, padj)],
  gene ~ model_id,
  value.var = c("log2FoldChange", "pvalue", "padj")
)
write_tsv(wide, file.path(output_dir, "gene_level_model_comparison.tsv.gz"))

model_names <- c("saved_old_model", "old_plus_study", "old_plus_study_technical")
comparison_rows <- list()
for (i in seq_len(length(model_names) - 1L)) {
  for (j in (i + 1L):length(model_names)) {
    a <- model_names[[i]]
    b <- model_names[[j]]
    x <- all_results[model_id == a, .(
      gene, lfc_a = log2FoldChange, padj_a = padj
    )]
    y <- all_results[model_id == b, .(
      gene, lfc_b = log2FoldChange, padj_b = padj
    )]
    z <- merge(x, y, by = "gene")
    comparison_rows[[length(comparison_rows) + 1L]] <- data.table(
      model_a = a,
      model_b = b,
      n_common = nrow(z),
      spearman_log2fc = cor(z$lfc_a, z$lfc_b, method = "spearman", use = "complete.obs"),
      n_sig_a = sum(z$padj_a < 0.05, na.rm = TRUE),
      n_sig_b = sum(z$padj_b < 0.05, na.rm = TRUE),
      n_sig_both = sum(z$padj_a < 0.05 & z$padj_b < 0.05, na.rm = TRUE)
    )
  }
}
write_tsv(
  rbindlist(comparison_rows),
  file.path(output_dir, "model_pairwise_comparison.tsv")
)

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message_time("Diagnostic analysis complete: ", output_dir)
