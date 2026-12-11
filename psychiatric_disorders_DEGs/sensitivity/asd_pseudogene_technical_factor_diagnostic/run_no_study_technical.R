#!/usr/bin/env Rscript

# Sensitivity model: original ASD pseudogene samples, genes, and SVs;
# specified measured covariates, without study.
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

repo_dir <- getwd()
result_dir <- file.path(repo_dir, "code", "asd_pseudogene_technical_factor_diagnostic", "results")
model_id <- "old_plus_technical_no_study"

input_dir <- file.path(repo_dir, "DEG_across_disorders", "DEG", "Capstone")
pgene_dir <- file.path(input_dir, "pgene")
md <- fread(file.path(input_dir, "Capstone_metadata.tsv"), data.table = FALSE)
rownames(md) <- md[[1L]]
md[[1L]] <- NULL
md <- md[md$diagnosis %in% c("Autism Spectrum Disorder", "Control"), , drop = FALSE]
md <- md[order(rownames(md)), , drop = FALSE]
samples <- rownames(md)

counts <- fread(file.path(pgene_dir, "Capstone_pgene_count.tsv"),
                data.table = FALSE, check.names = FALSE)
rownames(counts) <- counts[[1L]]
counts[[1L]] <- NULL
fpkm <- fread(file.path(pgene_dir, "Capstone_pgene_fpkm.tsv"),
              data.table = FALSE, check.names = FALSE)
rownames(fpkm) <- fpkm[[1L]]
fpkm[[1L]] <- NULL
stopifnot(all(samples %in% colnames(counts)), all(samples %in% colnames(fpkm)))
fpkm <- as.matrix(fpkm[, samples, drop = FALSE])
storage.mode(fpkm) <- "double"
keep <- apply(fpkm, 1L, function(x) quantile(x, 0.9, names = FALSE) > 0.1)
counts <- as.matrix(counts[keep, samples, drop = FALSE])
storage.mode(counts) <- "integer"
stopifnot(nrow(counts) == 1005L, ncol(counts) == 992L,
          sum(md$diagnosis == "Autism Spectrum Disorder") == 35L)

sv <- fread(file.path(result_dir, "original_five_surrogate_variables.tsv.gz"))
stopifnot(setequal(sv$sample, samples))
sv <- sv[match(samples, sample)]
stopifnot(identical(sv$sample, samples))
for (term in paste0("SV", 1:5)) md[[term]] <- sv[[term]]

md$diagnosis_binary <- factor(
  ifelse(md$diagnosis == "Autism Spectrum Disorder", "Disease", "Control"),
  levels = c("Control", "Disease")
)
for (term in c("sex", "libraryPrep", "isStranded")) {
  md[[term]] <- droplevels(factor(make.names(as.character(md[[term]]))))
}
safe_z <- function(x) {
  x <- as.numeric(x)
  (x - mean(x)) / sd(x)
}
md$ageDeath_z <- safe_z(md$ageDeath)
md$PMI_z <- safe_z(md$PMI)
md$RIN_z <- safe_z(md$RIN)

baseline <- c(paste0("SV", 1:5), "diagnosis_binary")
candidates <- c("sex", "ageDeath_z", "PMI_z", "RIN_z", "libraryPrep", "isStranded")
selected <- character()
covariate_log <- list()
for (term in candidates) {
  x <- md[[term]]
  constant <- if (is.factor(x)) nlevels(x) < 2L else !is.finite(sd(x)) || sd(x) == 0
  reason <- "estimable"
  if (constant) {
    reason <- "constant"
  } else {
    formula_trial <- reformulate(c(selected, term, baseline))
    mm <- model.matrix(formula_trial, data = md)
    if (qr(mm)$rank < ncol(mm)) reason <- "collinear"
  }
  if (reason == "estimable") selected <- c(selected, term)
  covariate_log[[length(covariate_log) + 1L]] <- data.table(
    term = term,
    status = if (reason == "estimable") "kept" else "dropped",
    reason = reason
  )
}
fwrite(rbindlist(covariate_log),
       file.path(result_dir, paste0(model_id, "_covariate_selection.tsv")),
       sep = "\t")

final_formula <- reformulate(c(selected, baseline))
message("Samples: 35 ASD + 957 controls; genes: ", nrow(counts))
message("Design: ", paste(deparse(final_formula), collapse = ""))
dds <- DESeqDataSetFromMatrix(countData = counts, colData = md, design = final_formula)
# Match the two prior diagnostic models so the effect of study can be compared.
dds <- DESeq(dds, quiet = TRUE, minReplicatesForReplace = Inf)
coefficient <- grep("^diagnosis_binary_Disease_vs_Control$",
                    resultsNames(dds), value = TRUE)
stopifnot(length(coefficient) == 1L)
res <- results(dds, name = coefficient, alpha = 0.05)
out <- data.table(
  gene = rownames(dds), baseMean = res$baseMean,
  log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE,
  stat = res$stat, pvalue = res$pvalue, padj = res$padj,
  beta_converged = mcols(dds)$betaConv,
  model_id = model_id, design = paste(deparse(final_formula), collapse = "")
)
fwrite(out, file.path(result_dir, paste0(model_id, "_DE.tsv.gz")), sep = "\t", na = "NA")
summary <- out[, .(
  n_tested = .N,
  n_valid_pvalue = sum(is.finite(pvalue)),
  n_raw_p_0_05 = sum(pvalue < 0.05, na.rm = TRUE),
  n_fdr_0_05 = sum(padj < 0.05, na.rm = TRUE),
  n_up_fdr_0_05 = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
  n_down_fdr_0_05 = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE)
)]
summary[, `:=`(model_id = model_id, design = paste(deparse(final_formula), collapse = ""))]
fwrite(summary, file.path(result_dir, paste0(model_id, "_summary.tsv")), sep = "\t")
message("Completed: ", summary$n_fdr_0_05, " pseudogenes at FDR < 0.05")
