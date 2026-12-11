#!/usr/bin/env Rscript

# ASD protein-coding sensitivity analysis matching the earlier pseudogene
# no-study technical-factor diagnostic. The legacy PCG workflow does not
# apply an FPKM expression filter, so neither does this run.
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(sva)
})

repo_dir <- getwd()
result_dir <- file.path(repo_dir, "code", "asd_pcg_technical_factor_diagnostic", "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

input_dir <- file.path(repo_dir, "DEG_across_disorders", "DEG", "Capstone")
md <- fread(file.path(input_dir, "Capstone_metadata.tsv"), data.table = FALSE)
rownames(md) <- md[[1L]]
md[[1L]] <- NULL
md <- md[md$diagnosis %in% c("Autism Spectrum Disorder", "Control"), , drop = FALSE]
md <- md[order(rownames(md)), , drop = FALSE]
samples <- rownames(md)

counts <- fread(file.path(input_dir, "pc", "Capstone_pc_count.tsv"),
                data.table = FALSE, check.names = FALSE)
rownames(counts) <- counts[[1L]]
counts[[1L]] <- NULL
stopifnot(all(samples %in% colnames(counts)))
counts <- as.matrix(counts[, samples, drop = FALSE])
storage.mode(counts) <- "integer"
stopifnot(ncol(counts) == 992L,
          sum(md$diagnosis == "Autism Spectrum Disorder") == 35L,
          sum(md$diagnosis == "Control") == 957L)

md$diagnosis_binary <- factor(
  ifelse(md$diagnosis == "Autism Spectrum Disorder", "Disease", "Control"),
  levels = c("Control", "Disease")
)
for (term in c("sex", "libraryPrep", "isStranded")) {
  md[[term]] <- droplevels(factor(make.names(as.character(md[[term]]))))
}
safe_z <- function(x) {
  x <- as.numeric(x)
  stopifnot(all(is.finite(x)), sd(x) > 0)
  (x - mean(x)) / sd(x)
}
md$ageDeath_z <- safe_z(md$ageDeath)
md$PMI_z <- safe_z(md$PMI)
md$RIN_z <- safe_z(md$RIN)

# Estimate the five SVs from the PCG counts as in the original PCG workflow.
dds <- DESeqDataSetFromMatrix(countData = counts, colData = md,
                              design = ~ diagnosis_binary)
dds <- estimateSizeFactors(dds)
normalized <- counts(dds, normalized = TRUE)
dat_sva <- normalized[rowMeans(normalized) > 1, , drop = FALSE]
mod <- model.matrix(~ diagnosis_binary, colData(dds))
mod0 <- model.matrix(~ 1, colData(dds))
sv <- svaseq(dat_sva, mod, mod0, n.sv = 5)$sv
stopifnot(nrow(sv) == nrow(md), ncol(sv) == 5L)
for (i in seq_len(5L)) md[[paste0("SV", i)]] <- sv[, i]
fwrite(data.table(sample = samples, as.data.table(sv)),
       file.path(result_dir, "pcg_five_surrogate_variables.tsv.gz"), sep = "\t")

candidates <- c("sex", "ageDeath_z", "PMI_z", "RIN_z", "libraryPrep", "isStranded")
baseline <- c(paste0("SV", 1:5), "diagnosis_binary")
selected <- character()
selection <- vector("list", length(candidates))
for (i in seq_along(candidates)) {
  term <- candidates[[i]]
  x <- md[[term]]
  constant <- if (is.factor(x)) nlevels(x) < 2L else !is.finite(sd(x)) || sd(x) == 0
  reason <- "estimable"
  if (constant) {
    reason <- "constant"
  } else {
    mm <- model.matrix(reformulate(c(selected, term, baseline)), data = md)
    if (qr(mm)$rank < ncol(mm)) reason <- "collinear"
  }
  if (reason == "estimable") selected <- c(selected, term)
  selection[[i]] <- data.table(term = term,
                               status = if (reason == "estimable") "kept" else "dropped",
                               reason = reason)
}
fwrite(rbindlist(selection), file.path(result_dir, "covariate_selection.tsv"), sep = "\t")
final_formula <- reformulate(c(selected, baseline))
message("Samples: 35 ASD + 957 controls; PCGs: ", nrow(dds))
message("Design: ", paste(deparse(final_formula), collapse = ""))

colData(dds) <- S4Vectors::DataFrame(md)
design(dds) <- final_formula
dds <- DESeq(dds, quiet = TRUE, minReplicatesForReplace = Inf)
coefficient <- grep("^diagnosis_binary_Disease_vs_Control$",
                    resultsNames(dds), value = TRUE)
stopifnot(length(coefficient) == 1L)
res <- results(dds, name = coefficient, alpha = 0.05)
out <- data.table(gene = rownames(dds), baseMean = res$baseMean,
                  log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE,
                  stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                  beta_converged = mcols(dds)$betaConv)
fwrite(out, file.path(result_dir, "old_plus_technical_no_study_pcg_DE.tsv.gz"),
       sep = "\t", na = "NA")
summary <- out[, .(n_tested = .N,
                   n_valid_pvalue = sum(is.finite(pvalue)),
                   n_raw_p_0_05 = sum(pvalue < 0.05, na.rm = TRUE),
                   n_fdr_0_05 = sum(padj < 0.05, na.rm = TRUE),
                   n_up_fdr_0_05 = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
                   n_down_fdr_0_05 = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE))]
summary[, `:=`(n_case = 35L, n_control = 957L,
              design = paste(deparse(final_formula), collapse = ""))]
fwrite(summary, file.path(result_dir, "old_plus_technical_no_study_pcg_summary.tsv"),
       sep = "\t")
message("Completed: ", summary$n_fdr_0_05, " PCGs at FDR < 0.05")
