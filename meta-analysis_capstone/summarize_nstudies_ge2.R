#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

dt <- fread("meta-analysis/meta/all_meta_analysis.tsv")

summary_k2 <- dt[n_studies >= 2, {
  n_pooled_sig <- sum(pooled_padj < 0.05, na.rm = TRUE)
  n_pooled_same <- sum(pooled_padj < 0.05 & pooled_meta_same_direction, na.rm = TRUE)
  .(
    n_genes_meta_k2 = .N,
    n_meta_fdr_0_05 = sum(meta_padj < 0.05, na.rm = TRUE),
    n_meta_nominal_0_05 = sum(meta_pvalue < 0.05, na.rm = TRUE),
    n_pooled_fdr_0_05 = n_pooled_sig,
    n_pooled_fdr_0_05_same_direction = n_pooled_same,
    prop_pooled_fdr_0_05_same_direction = ifelse(n_pooled_sig > 0, n_pooled_same / n_pooled_sig, NA_real_),
    n_pooled_fdr_0_05_meta_nominal = sum(pooled_padj < 0.05 & meta_pvalue < 0.05, na.rm = TRUE),
    n_pooled_fdr_0_05_meta_fdr = sum(pooled_padj < 0.05 & meta_padj < 0.05, na.rm = TRUE),
    median_I2 = median(I2, na.rm = TRUE),
    prop_low_heterogeneity_I2_lt_50 = mean(I2 < 50, na.rm = TRUE)
  )
}, by = .(biotype, disease, disease_short)]

fwrite(summary_k2, "meta-analysis/summary/meta_analysis_summary_nstudies_ge2.tsv", sep = "\t")
print(summary_k2)
