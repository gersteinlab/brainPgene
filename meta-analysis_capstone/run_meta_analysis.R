#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  .libPaths(c(file.path(getwd(), "R_libs"), .libPaths()))
  library(data.table)
  library(DESeq2)
  library(sva)
  library(metafor)
})

repo_dir <- normalizePath(file.path(getwd()), mustWork = TRUE)
out_dir <- file.path(repo_dir, "meta-analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "study_level"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "meta"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "summary"), showWarnings = FALSE, recursive = TRUE)

capstone_dir <- file.path(repo_dir, "DEG_across_disorders", "DEG", "Capstone")
metadata_file <- file.path(capstone_dir, "Capstone_metadata.tsv")

diseases <- c("Autism Spectrum Disorder", "Bipolar Disorder", "Schizophrenia")
disease_short <- c(
  "Autism Spectrum Disorder" = "ASD",
  "Bipolar Disorder" = "BD",
  "Schizophrenia" = "SCZ"
)

biotype_files <- list(
  pgene = list(
    count = file.path(capstone_dir, "pgene", "Capstone_pgene_count.tsv"),
    raw_dir = file.path(capstone_dir, "pgene", "raw")
  ),
  pc = list(
    count = file.path(capstone_dir, "pc", "Capstone_pc_count.tsv"),
    raw_dir = file.path(capstone_dir, "pc", "raw")
  )
)

message_with_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", ...)
}

read_count_matrix <- function(path) {
  dt <- fread(path)
  gene <- dt[[1]]
  dt[[1]] <- NULL
  mat <- as.matrix(dt)
  storage.mode(mat) <- "integer"
  rownames(mat) <- gene
  mat
}

read_metadata <- function(path) {
  md <- fread(path)
  # The file has an unlabeled sample-id column; fread assigns existing headers
  # to the wrong fields unless we correct names explicitly.
  setnames(md, c(
    "sample", "sex", "ageDeath", "diagnosis", "study", "PMI", "RIN",
    "libraryPrep", "isStranded", "platform", "ageDeathSquared", "RINSquared"
  ))
  md[, ageDeath := as.numeric(ageDeath)]
  md[, PMI := as.numeric(PMI)]
  md[, RIN := as.numeric(RIN)]
  md[, diagnosis := as.character(diagnosis)]
  md[, study := as.character(study)]
  md
}

read_pooled_results <- function(raw_dir, short_name) {
  path <- file.path(raw_dir, paste0(short_name, "_DE.txt"))
  dt <- fread(path)
  setnames(dt, old = c("log2FoldChange", "pvalue", "padj"), new = c("pooled_log2FC", "pooled_pvalue", "pooled_padj"))
  dt[, .(gene, pooled_log2FC, pooled_pvalue, pooled_padj)]
}

eligible_studies <- function(md, disease, min_case = 2L, min_control = 4L) {
  md_sub <- md[diagnosis %in% c("Control", disease)]
  tab <- md_sub[, .(
    n_case = sum(diagnosis == disease),
    n_control = sum(diagnosis == "Control"),
    n_total = .N
  ), by = study]
  tab[n_case >= min_case & n_control >= min_control][order(study)]
}

run_study_deseq <- function(counts, md, disease, study_name, genes, biotype) {
  md_sub <- md[study == study_name & diagnosis %in% c("Control", disease)]
  samples <- intersect(md_sub$sample, colnames(counts))
  md_sub <- md_sub[match(samples, sample)]
  md_sub <- md_sub[!is.na(diagnosis)]
  samples <- md_sub$sample

  n_case <- sum(md_sub$diagnosis == disease)
  n_control <- sum(md_sub$diagnosis == "Control")
  if (n_case < 2 || n_control < 4) {
    return(NULL)
  }

  genes_present <- intersect(genes, rownames(counts))
  sub_counts <- counts[genes_present, samples, drop = FALSE]
  keep <- rowSums(sub_counts) >= 10 & rowSums(sub_counts > 0) >= 2
  sub_counts <- sub_counts[keep, , drop = FALSE]
  if (nrow(sub_counts) == 0) return(NULL)

  coldata <- as.data.frame(md_sub)
  rownames(coldata) <- coldata$sample
  coldata$diagnosis_binary <- factor(
    ifelse(coldata$diagnosis == disease, "Disease", "Control"),
    levels = c("Control", "Disease")
  )
  coldata$sex <- factor(coldata$sex)
  coldata$libraryPrep <- factor(coldata$libraryPrep)
  coldata$isStranded <- factor(coldata$isStranded)
  coldata$platform <- factor(coldata$platform)

  dds <- DESeqDataSetFromMatrix(
    countData = sub_counts,
    colData = coldata,
    design = ~ diagnosis_binary
  )
  size_factor_method <- "ratio"
  dds <- tryCatch(
    estimateSizeFactors(dds),
    error = function(e) {
      size_factor_method <<- "poscounts"
      estimateSizeFactors(dds, type = "poscounts")
    }
  )

  sva_status <- "not_run"
  n_sv <- 0L
  design_formula <- ~ diagnosis_binary
  ddssva <- dds
  dat <- counts(dds, normalized = TRUE)
  idx <- rowMeans(dat) > 1
  dat_sva <- dat[idx, , drop = FALSE]
  mod <- model.matrix(~ diagnosis_binary, colData(dds))
  mod0 <- model.matrix(~ 1, colData(dds))
  max_sv <- max(0L, min(5L, ncol(dat_sva) - ncol(mod) - 1L))
  if (nrow(dat_sva) >= 10 && max_sv > 0) {
    svseq <- tryCatch(
      svaseq(dat_sva, mod, mod0, n.sv = max_sv),
      error = function(e) {
        warning(sprintf("SVA failed for %s %s %s: %s", biotype, disease_short[[disease]], study_name, conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(svseq) && !is.null(svseq$sv) && ncol(as.matrix(svseq$sv)) > 0) {
      sv_mat <- as.matrix(svseq$sv)
      n_sv <- ncol(sv_mat)
      for (i in seq_len(n_sv)) {
        ddssva[[paste0("SV", i)]] <- sv_mat[, i]
      }
      design_formula <- as.formula(paste("~", paste(c(paste0("SV", seq_len(n_sv)), "diagnosis_binary"), collapse = " + ")))
      design(ddssva) <- design_formula
      sva_status <- "used"
    } else {
      sva_status <- "failed_fallback_diagnosis_only"
    }
  } else {
    sva_status <- "insufficient_genes_or_samples_fallback_diagnosis_only"
  }

  ddssva <- DESeq(ddssva, quiet = TRUE, minReplicatesForReplace = Inf)
  ddssva <- ddssva[which(mcols(ddssva)$betaConv), ]
  result_name <- "diagnosis_binary_Disease_vs_Control"
  if (!(result_name %in% resultsNames(ddssva))) {
    result_name <- resultsNames(ddssva)[grepl("diagnosis_binary", resultsNames(ddssva))][1]
  }
  res_df <- as.data.frame(results(ddssva, name = result_name))
  res_df$gene <- rownames(res_df)
  res <- as.data.table(res_df)

  out <- res[, .(
    gene,
    log2FoldChange,
    lfcSE,
    stat,
    pvalue,
    padj
  )]
  out <- out[is.finite(log2FoldChange) & is.finite(lfcSE) & lfcSE > 0]
  out[, `:=`(
    biotype = biotype,
    disease = disease,
    disease_short = disease_short[[disease]],
    study = study_name,
    n_case = n_case,
    n_control = n_control,
    n_total = n_case + n_control,
    design = paste(deparse(design_formula), collapse = ""),
    n_sv = n_sv,
    sva_status = sva_status,
    size_factor_method = size_factor_method
  )]
  out
}

random_effects_meta <- function(beta, se) {
  ok <- is.finite(beta) & is.finite(se) & se > 0
  beta <- beta[ok]
  se <- se[ok]
  k <- length(beta)
  if (k == 0) {
    return(list(beta = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_, tau2 = NA_real_, Q = NA_real_, Q_p = NA_real_, I2 = NA_real_))
  }
  if (k == 1) {
    return(list(beta = beta[1], se = se[1], z = beta[1] / se[1], p = 2 * pnorm(-abs(beta[1] / se[1])), tau2 = 0, Q = NA_real_, Q_p = NA_real_, I2 = NA_real_))
  }
  fit <- tryCatch(
    metafor::rma.uni(yi = beta, sei = se, method = "DL"),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(beta = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_, tau2 = NA_real_, Q = NA_real_, Q_p = NA_real_, I2 = NA_real_))
  }
  list(
    beta = as.numeric(fit$b[1]),
    se = as.numeric(fit$se),
    z = as.numeric(fit$zval),
    p = as.numeric(fit$pval),
    tau2 = as.numeric(fit$tau2),
    Q = as.numeric(fit$QE),
    Q_p = as.numeric(fit$QEp),
    I2 = as.numeric(fit$I2)
  )
}

meta_by_gene <- function(study_dt, pooled_dt) {
    meta <- study_dt[, {
    m <- random_effects_meta(log2FoldChange, lfcSE)
    meta_sign <- sign(m$beta)
    study_sign <- sign(log2FoldChange)
    .(
      meta_log2FC = m$beta,
      meta_SE = m$se,
      meta_z = m$z,
      meta_pvalue = m$p,
      tau2 = m$tau2,
      Q = m$Q,
      Q_pvalue = m$Q_p,
      I2 = m$I2,
      n_studies = .N,
      studies = paste(study, collapse = ";"),
      n_same_direction_as_meta = sum(study_sign == meta_sign, na.rm = TRUE),
      prop_same_direction_as_meta = ifelse(.N > 0, sum(study_sign == meta_sign, na.rm = TRUE) / .N, NA_real_),
      n_positive = sum(log2FoldChange > 0, na.rm = TRUE),
      n_negative = sum(log2FoldChange < 0, na.rm = TRUE),
      min_study_pvalue = min(pvalue, na.rm = TRUE)
    )
  }, by = .(biotype, disease, disease_short, gene)]

  meta[, meta_padj := p.adjust(meta_pvalue, method = "BH"), by = .(biotype, disease)]
  meta <- merge(meta, pooled_dt, by = "gene", all.x = TRUE)
  meta[, pooled_meta_same_direction := sign(pooled_log2FC) == sign(meta_log2FC)]
  setcolorder(meta, c(
    "biotype", "disease", "disease_short", "gene",
    "meta_log2FC", "meta_SE", "meta_z", "meta_pvalue", "meta_padj",
    "tau2", "Q", "Q_pvalue", "I2", "n_studies", "studies",
    "n_same_direction_as_meta", "prop_same_direction_as_meta",
    "n_positive", "n_negative", "min_study_pvalue",
    "pooled_log2FC", "pooled_pvalue", "pooled_padj", "pooled_meta_same_direction"
  ))
  meta[order(disease_short, meta_padj, meta_pvalue)]
}

summarize_results <- function(meta_dt, study_dt) {
  tested_summary <- study_dt[, .(
    n_genes_with_study_estimate = uniqueN(gene),
    median_n_case = as.numeric(median(n_case)),
    median_n_control = as.numeric(median(n_control))
  ), by = .(biotype, disease, disease_short, study)]

  meta_summary <- meta_dt[, .(
    n_genes_meta = .N,
    n_meta_fdr_0_05 = sum(meta_padj < 0.05, na.rm = TRUE),
    n_meta_nominal_0_05 = sum(meta_pvalue < 0.05, na.rm = TRUE),
    n_pooled_fdr_0_05 = sum(pooled_padj < 0.05, na.rm = TRUE),
    n_pooled_fdr_0_05_same_direction = sum(pooled_padj < 0.05 & pooled_meta_same_direction, na.rm = TRUE),
    prop_pooled_fdr_0_05_same_direction = {
      denom <- sum(pooled_padj < 0.05, na.rm = TRUE)
      ifelse(denom > 0, sum(pooled_padj < 0.05 & pooled_meta_same_direction, na.rm = TRUE) / denom, NA_real_)
    },
    n_pooled_fdr_0_05_meta_nominal = sum(pooled_padj < 0.05 & meta_pvalue < 0.05, na.rm = TRUE),
    n_pooled_fdr_0_05_meta_fdr = sum(pooled_padj < 0.05 & meta_padj < 0.05, na.rm = TRUE),
    median_I2 = median(I2, na.rm = TRUE),
    prop_low_heterogeneity_I2_lt_50 = mean(I2 < 50, na.rm = TRUE)
  ), by = .(biotype, disease, disease_short)]

  list(tested_summary = tested_summary, meta_summary = meta_summary)
}

md <- read_metadata(metadata_file)
sample_summary <- rbindlist(lapply(diseases, function(disease) {
  tab <- eligible_studies(md, disease, min_case = 2L, min_control = 4L)
  tab[, `:=`(disease = disease, disease_short = disease_short[[disease]])]
  tab
}), fill = TRUE)
fwrite(sample_summary, file.path(out_dir, "summary", "eligible_studies.tsv"), sep = "\t")

all_study_results <- list()
all_meta_results <- list()

for (biotype in names(biotype_files)) {
  message_with_time("Reading count matrix for ", biotype)
  counts <- read_count_matrix(biotype_files[[biotype]]$count)
  counts <- counts[, intersect(colnames(counts), md$sample), drop = FALSE]

  for (disease in diseases) {
    short <- disease_short[[disease]]
    message_with_time("Running ", biotype, " / ", short)
    pooled <- read_pooled_results(biotype_files[[biotype]]$raw_dir, short)
    genes <- pooled$gene
    studies <- eligible_studies(md, disease, min_case = 2L, min_control = 4L)$study

    disease_study_results <- list()
    for (study_name in studies) {
      message_with_time("  Study ", study_name)
      res <- tryCatch(
        run_study_deseq(counts, md, disease, study_name, genes, biotype),
        error = function(e) {
          warning(sprintf("Failed DESeq2 for %s %s %s: %s", biotype, short, study_name, conditionMessage(e)))
          NULL
        }
      )
      if (!is.null(res) && nrow(res) > 0) {
        disease_study_results[[study_name]] <- res
      }
    }

    study_dt <- rbindlist(disease_study_results, fill = TRUE)
    study_path <- file.path(out_dir, "study_level", paste0(biotype, "_", short, "_study_level_DE.tsv"))
    fwrite(study_dt, study_path, sep = "\t")
    all_study_results[[paste(biotype, short, sep = "_")]] <- study_dt

    meta_dt <- meta_by_gene(study_dt, pooled)
    meta_path <- file.path(out_dir, "meta", paste0(biotype, "_", short, "_meta_analysis.tsv"))
    fwrite(meta_dt, meta_path, sep = "\t")
    all_meta_results[[paste(biotype, short, sep = "_")]] <- meta_dt
  }
}

study_all <- rbindlist(all_study_results, fill = TRUE)
meta_all <- rbindlist(all_meta_results, fill = TRUE)
fwrite(study_all, file.path(out_dir, "study_level", "all_study_level_DE.tsv"), sep = "\t")
fwrite(meta_all, file.path(out_dir, "meta", "all_meta_analysis.tsv"), sep = "\t")

summaries <- summarize_results(meta_all, study_all)
fwrite(summaries$tested_summary, file.path(out_dir, "summary", "study_level_gene_counts.tsv"), sep = "\t")
fwrite(summaries$meta_summary, file.path(out_dir, "summary", "meta_analysis_summary.tsv"), sep = "\t")

highlight <- meta_all[pooled_padj < 0.05][
  order(biotype, disease_short, -abs(pooled_log2FC))
]
fwrite(highlight, file.path(out_dir, "summary", "pooled_significant_genes_meta_check.tsv"), sep = "\t")

message_with_time("Done. Results written to ", out_dir)
