#!/usr/bin/env Rscript

# Matched sensitivity analysis of the original pooled pseudogene DEG model.
# The only design change is adding sex, PMI, and RIN to the original five-SV
# diagnosis model. Samples, genes, and surrogate variables are held fixed.
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(sva)
})

root <- "DEG_across_disorders/DEG/Capstone"
outdir <- "code/results/sex_pmi_rin_pseudogene_sensitivity"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- fread(file.path(root, "Capstone_metadata.tsv"), data.table = FALSE)
rownames(meta) <- meta[[1L]]
meta[[1L]] <- NULL
count <- fread(file.path(root, "pgene/Capstone_pgene_count.tsv"), data.table = FALSE,
               check.names = FALSE)
rownames(count) <- count[[1L]]
count[[1L]] <- NULL
fpkm <- fread(file.path(root, "pgene/Capstone_pgene_fpkm.tsv"), data.table = FALSE,
              check.names = FALSE)
rownames(fpkm) <- fpkm[[1L]]
fpkm[[1L]] <- NULL

diseases <- c(ASD = "Autism Spectrum Disorder", BD = "Bipolar Disorder",
              SCZ = "Schizophrenia")
summary_rows <- list()
comparison_rows <- list()

for (short in names(diseases)) {
  disease <- diseases[[short]]
  md <- meta[meta$diagnosis %in% c("Control", disease), , drop = FALSE]
  md <- md[order(rownames(md)), , drop = FALSE]
  samples <- rownames(md)
  stopifnot(all(samples %in% colnames(count)), all(samples %in% colnames(fpkm)))
  stopifnot(!anyNA(md[, c("sex", "PMI", "RIN")]))
  f <- as.matrix(fpkm[, samples, drop = FALSE])
  storage.mode(f) <- "double"
  keep <- apply(f, 1L, function(x) quantile(x, 0.9, names = FALSE) > 0.1)
  cmat <- as.matrix(count[keep, samples, drop = FALSE])
  storage.mode(cmat) <- "integer"
  md$diagnosis_binary <- factor(
    ifelse(md$diagnosis == disease, "Disease", "Control"),
    levels = c("Control", "Disease")
  )
  md$sex <- droplevels(factor(md$sex))
  md$PMI_z <- as.numeric(scale(as.numeric(md$PMI)))
  md$RIN_z <- as.numeric(scale(as.numeric(md$RIN)))
  stopifnot(all(is.finite(md$PMI_z)), all(is.finite(md$RIN_z)))

  dds <- DESeqDataSetFromMatrix(countData = cmat, colData = md,
                                design = ~ diagnosis_binary)
  dds <- estimateSizeFactors(dds)
  normalized <- counts(dds, normalized = TRUE)
  normalized <- normalized[rowMeans(normalized) > 1, , drop = FALSE]
  mod <- model.matrix(~ diagnosis_binary, data = as.data.frame(colData(dds)))
  mod0 <- model.matrix(~ 1, data = as.data.frame(colData(dds)))
  sv <- svaseq(normalized, mod, mod0, n.sv = 5)$sv
  stopifnot(ncol(sv) == 5L, nrow(sv) == length(samples))
  for (k in seq_len(5L)) dds[[paste0("SV", k)]] <- sv[, k]
  sv_names <- paste0("SV", 1:5)
  baseline_design <- reformulate(c(sv_names, "diagnosis_binary"))
  adjusted_design <- reformulate(c("sex", "PMI_z", "RIN_z", sv_names,
                                 "diagnosis_binary"))
  stopifnot(qr(model.matrix(adjusted_design,
                            data = as.data.frame(colData(dds))))$rank ==
              ncol(model.matrix(adjusted_design,
                                data = as.data.frame(colData(dds)))))

  results_by_model <- list()
  for (model_name in c("baseline", "sex_pmi_rin")) {
    current <- dds
    design(current) <- if (model_name == "baseline") baseline_design else adjusted_design
    message(short, " ", model_name, " ", nrow(current), " genes / ", ncol(current),
            " samples")
    current <- DESeq(current, quiet = TRUE)
    current <- current[which(mcols(current)$betaConv), ]
    coefficient <- "diagnosis_binary_Disease_vs_Control"
    stopifnot(coefficient %in% resultsNames(current))
    res <- results(current, name = coefficient)
    out <- data.table(
      gene = rownames(current),
      baseMean = res$baseMean,
      log2FoldChange = res$log2FoldChange,
      lfcSE = res$lfcSE,
      pvalue = res$pvalue,
      padj = res$padj,
      beta_converged = mcols(current)$betaConv
    )
    results_by_model[[model_name]] <- out
    fwrite(out, file.path(outdir, paste0(short, "_", model_name, "_DE.tsv.gz")),
           sep = "\t", na = "NA")
    summary_rows[[length(summary_rows) + 1L]] <- data.table(
      disease = short, model = model_name,
      n_cases = sum(md$diagnosis_binary == "Disease"),
      n_controls = sum(md$diagnosis_binary == "Control"),
      n_genes = nrow(out), n_valid_pvalue = sum(is.finite(out$pvalue)),
      n_fdr_0_05 = sum(out$padj < 0.05, na.rm = TRUE),
      n_up = sum(out$padj < 0.05 & out$log2FoldChange > 0, na.rm = TRUE),
      n_down = sum(out$padj < 0.05 & out$log2FoldChange < 0, na.rm = TRUE),
      formula = paste(deparse(design(current)), collapse = "")
    )
  }
  a <- results_by_model$baseline
  b <- results_by_model$sex_pmi_rin
  setnames(a, c("log2FoldChange", "pvalue", "padj"),
           c("baseline_log2FC", "baseline_pvalue", "baseline_padj"))
  setnames(b, c("log2FoldChange", "pvalue", "padj"),
           c("adjusted_log2FC", "adjusted_pvalue", "adjusted_padj"))
  merged <- merge(a[, .(gene, baseline_log2FC, baseline_pvalue, baseline_padj)],
                  b[, .(gene, adjusted_log2FC, adjusted_pvalue, adjusted_padj)],
                  by = "gene", all = TRUE)
  merged[, baseline_sig := is.finite(baseline_padj) & baseline_padj < 0.05]
  merged[, adjusted_sig := is.finite(adjusted_padj) & adjusted_padj < 0.05]
  fwrite(merged, file.path(outdir, paste0(short, "_paired_gene_comparison.tsv.gz")),
         sep = "\t", na = "NA")
  comparison_rows[[length(comparison_rows) + 1L]] <- data.table(
    disease = short,
    n_baseline_sig = sum(merged$baseline_sig),
    n_adjusted_sig = sum(merged$adjusted_sig),
    n_sig_both = sum(merged$baseline_sig & merged$adjusted_sig),
    n_baseline_sig_adjusted_estimate = sum(merged$baseline_sig &
        is.finite(merged$adjusted_log2FC)),
    n_baseline_sig_same_direction = sum(merged$baseline_sig &
        is.finite(merged$adjusted_log2FC) &
        sign(merged$baseline_log2FC) == sign(merged$adjusted_log2FC)),
    spearman_log2FC = suppressWarnings(cor(merged$baseline_log2FC,
        merged$adjusted_log2FC, method = "spearman", use = "complete.obs"))
  )
}

fwrite(rbindlist(summary_rows), file.path(outdir, "model_summary.tsv"), sep = "\t")
fwrite(rbindlist(comparison_rows), file.path(outdir, "paired_comparison_summary.tsv"),
       sep = "\t")
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
print(rbindlist(summary_rows))
print(rbindlist(comparison_rows))
