#!/usr/bin/env Rscript

# Disease-specific pseudogene-only cell-composition sensitivity analysis. Both fits use
# identical genes, samples, and surrogate variables; only cell PCs differ.
suppressPackageStartupMessages({
  library(DESeq2)
  library(sva)
  library(readxl)
  library(data.table)
})

set.seed(20260923)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[[1L]] %in% c("BD", "SCZ")) {
  stop("Usage: Rscript $BRAINPGENE_REPO/psychiatric_disorders_DEGs/sensitivity/psychiatric_pseudogene_cell_sensitivity.R BD|SCZ")
}
short <- args[[1L]]
disease_name <- c(BD = "Bipolar Disorder", SCZ = "Schizophrenia")[[short]]
base <- "DEG_across_disorders/DEG/Capstone"
out <- file.path("code/results", paste0(tolower(short), "_pseudogene_cell_sensitivity"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

meta <- read.table(file.path(base, "Capstone_metadata.tsv"),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
count <- as.matrix(read.table(file.path(base, "pgene/Capstone_pgene_count.tsv"),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))
fpkm <- as.matrix(read.table(file.path(base, "pgene/Capstone_pgene_fpkm.tsv"),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))

cell_raw <- as.data.frame(read_excel("code/data/DER-24_Cell_fractions_Normalized.xlsx"))
stopifnot("CellType" %in% names(cell_raw))
cell <- t(as.matrix(cell_raw[, setdiff(names(cell_raw), "CellType"), drop = FALSE]))
storage.mode(cell) <- "double"
colnames(cell) <- cell_raw$CellType
raw_meta <- fread("metadata/Capstone/Capstone_RNAseq_meta.csv", encoding = "UTF-8")
raw_meta[, sample := sub("\\.Aligned\\.sortedByCoord\\.out\\.bam$", "", fileName)]
stopifnot(!anyDuplicated(raw_meta$sample))
sample_to_individual <- setNames(raw_meta$individualID, raw_meta$sample)
req <- c(paste0("Adult-Ex", 1:8), paste0("Adult-In", 1:8),
  "Adult-Astrocytes", "Adult-Endothelial", "Adult-Microglia",
  "Adult-OtherNeuron", "Adult-OPC", "Adult-Oligo",
  "Dev-Quiescent", "Dev-Replicating")
stopifnot(all(req %in% colnames(cell)))

samples <- rownames(meta)[meta$diagnosis %in% c("Control", disease_name)]
message("Metadata ", short, "+Control: ", length(samples), "; cases: ",
  sum(meta[samples, "diagnosis"] == disease_name))
samples <- intersect(samples, colnames(count))
samples <- intersect(samples, colnames(fpkm))
message("Count/FPKM overlap: ", length(samples), "; cases: ",
  sum(meta[samples, "diagnosis"] == disease_name))
samples <- samples[!is.na(sample_to_individual[samples]) &
  sample_to_individual[samples] %in% rownames(cell)]
individuals <- unname(sample_to_individual[samples])
samples <- samples[complete.cases(cell[individuals, req, drop = FALSE])]
individuals <- unname(sample_to_individual[samples])
message("Cell fraction overlap: ", length(samples), "; cases: ",
  sum(meta[samples, "diagnosis"] == disease_name))
stopifnot(!anyDuplicated(individuals))
md <- meta[samples, , drop = FALSE]
md$diagnosis <- factor(ifelse(md$diagnosis == disease_name, short, "Control"),
  levels = c("Control", short))
stopifnot(nlevels(droplevels(md$diagnosis)) == 2L)

broad <- data.frame(
  Excitatory = rowSums(cell[individuals, paste0("Adult-Ex", 1:8), drop = FALSE]),
  Inhibitory = rowSums(cell[individuals, paste0("Adult-In", 1:8), drop = FALSE]),
  Astrocyte = cell[individuals, "Adult-Astrocytes"],
  Endothelial = cell[individuals, "Adult-Endothelial"],
  Microglia = cell[individuals, "Adult-Microglia"],
  OtherNeuron = cell[individuals, "Adult-OtherNeuron"],
  OPC = cell[individuals, "Adult-OPC"],
  Oligodendrocyte = cell[individuals, "Adult-Oligo"],
  Developmental = rowSums(cell[individuals,
    c("Dev-Quiescent", "Dev-Replicating"), drop = FALSE]),
  row.names = samples)
stopifnot(max(abs(rowSums(broad) - 1)) < 1e-6)
varying <- vapply(broad, function(x) sd(x) > 1e-8, logical(1))
pca <- prcomp(broad[, varying, drop = FALSE], center = TRUE, scale. = TRUE)
prop <- pca$sdev^2 / sum(pca$sdev^2)
k <- min(which(cumsum(prop) >= 0.8)[1L], 5L)
pc_names <- paste0("cellPC", seq_len(k))
md[pc_names] <- pca$x[, seq_len(k), drop = FALSE]
fwrite(data.table(component = pc_names, variance_explained = prop[seq_len(k)],
  cumulative_variance = cumsum(prop)[seq_len(k)]),
  file.path(out, "cell_pc_variance.tsv"), sep = "\t")
fwrite(data.table(sample = samples, diagnosis = as.character(md$diagnosis),
  study = md$study), file.path(out, "samples.tsv"), sep = "\t")

counts <- count[, samples, drop = FALSE]
fpkms <- fpkm[, samples, drop = FALSE]
keep <- apply(fpkms, 1, function(x) quantile(x, 0.9, na.rm = TRUE) > 0.1)
counts <- counts[rownames(counts) %in% rownames(fpkms)[keep], , drop = FALSE]
storage.mode(counts) <- "integer"
stopifnot(nrow(counts) > 0L, identical(colnames(counts), rownames(md)))
dds <- DESeqDataSetFromMatrix(countData = counts, colData = md,
  design = ~ diagnosis)
dds <- estimateSizeFactors(dds)
dat <- counts(dds, normalized = TRUE)
dat <- dat[rowMeans(dat) > 1, , drop = FALSE]
sv <- svaseq(dat, mod = model.matrix(~ diagnosis, data = md),
  mod0 = model.matrix(~ 1, data = md), n.sv = 5)$sv
sv_names <- paste0("SV", 1:5)
colData(dds)[sv_names] <- sv
sv_dt <- as.data.table(sv)
setnames(sv_dt, sv_names)
fwrite(data.table(sample = samples, sv_dt),
  file.path(out, "surrogate_variables.tsv"), sep = "\t")

fit_model <- function(cell_adjusted) {
  terms <- c(sv_names, if (cell_adjusted) pc_names, "diagnosis")
  design(dds) <- reformulate(terms)
  if (qr(model.matrix(design(dds), data = as.data.frame(colData(dds))))$rank !=
      ncol(model.matrix(design(dds), data = as.data.frame(colData(dds))))) {
    stop("Design matrix is rank deficient")
  }
  fit <- DESeq(dds, quiet = TRUE)
  fit <- fit[which(mcols(fit)$betaConv), ]
  res <- as.data.table(as.data.frame(results(fit,
    contrast = c("diagnosis", short, "Control"))), keep.rownames = "gene")
  res[, model := if (cell_adjusted) "cell_adjusted" else "matched_no_cell"]
  res
}

message("Fitting matched ", short, " pseudogene model without cell covariates")
no_cell <- fit_model(FALSE)
message("Fitting matched ", short, " pseudogene model with cell covariates")
with_cell <- fit_model(TRUE)
fwrite(no_cell, file.path(out, paste0(short, "_pgene_matched_no_cell_DE.tsv.gz")), sep = "\t")
fwrite(with_cell, file.path(out, paste0(short, "_pgene_cell_adjusted_DE.tsv.gz")), sep = "\t")

comparison <- merge(
  no_cell[, .(gene, log2FC_no_cell = log2FoldChange,
    pvalue_no_cell = pvalue, padj_no_cell = padj)],
  with_cell[, .(gene, log2FC_cell = log2FoldChange,
    pvalue_cell = pvalue, padj_cell = padj)], by = "gene", all.x = TRUE)
comparison[, `:=`(
  significant_no_cell = !is.na(padj_no_cell) & padj_no_cell < 0.05,
  significant_cell = !is.na(padj_cell) & padj_cell < 0.05,
  same_direction = sign(log2FC_no_cell) == sign(log2FC_cell))]
original <- fread(file.path(base, "pgene/raw", paste0(short, "_DE.txt")))
setnames(original, c("log2FoldChange", "pvalue", "padj"),
  c("log2FC_original", "pvalue_original", "padj_original"))
comparison <- merge(comparison,
  original[, .(gene, log2FC_original, pvalue_original, padj_original)],
  by = "gene", all.x = TRUE)
fwrite(comparison, file.path(out, paste0(short, "_pgene_cell_comparison.tsv.gz")), sep = "\t")

orig_sig <- original[!is.na(padj_original) & padj_original < 0.05, gene]
v <- comparison[gene %in% orig_sig & is.finite(pvalue_cell)]
summary <- data.table(
  n_case = sum(md$diagnosis == short),
  n_control = sum(md$diagnosis == "Control"),
  n_pgenes_input = nrow(counts),
  n_cell_pcs = k,
  cell_variance_explained = sum(prop[seq_len(k)]),
  n_tested_both = sum(is.finite(comparison$pvalue_no_cell) & is.finite(comparison$pvalue_cell)),
  n_fdr_original = length(orig_sig),
  n_fdr_matched_no_cell = sum(comparison$significant_no_cell),
  n_fdr_cell = sum(comparison$significant_cell),
  n_fdr_both_matched = sum(comparison$significant_no_cell & comparison$significant_cell),
  n_original_sig_tested = nrow(v),
  n_original_sig_same_direction = sum(sign(v$log2FC_original) == sign(v$log2FC_cell), na.rm = TRUE),
  n_original_sig_cell_fdr = sum(v$significant_cell))
fwrite(summary, file.path(out, "summary.tsv"), sep = "\t")
print(summary)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
