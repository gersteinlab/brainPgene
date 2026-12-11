#!/usr/bin/env Rscript

# Joint pseudogene/protein-coding psychiatric differential-expression analysis.
#
# Main principles
# 1. Pseudogenes and protein-coding genes are rows of one count matrix.
# 2. The same diagnosis-independent low-count filter is applied to both classes.
# 3. DESeq2 normalization, dispersion fitting, independent filtering, and FDR
#    correction are therefore performed over one joint gene universe.
# 4. Cell composition and measured covariates are included before SVA.
# 5. Cohort-specific estimates are combined by random-effects meta-analysis.

repo_dir <- getwd()
.libPaths(c(file.path(repo_dir, "R_libs"), .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(BiocParallel)
  library(sva)
  library(readxl)
})

args <- commandArgs(trailingOnly = TRUE)
validate_only <- "--validate-only" %in% args
summarize_only <- "--summarize-only" %in% args
include_pooled <- "--include-pooled" %in% args
skip_sva_global <- "--skip-sva" %in% args
shrink_lfc <- "--shrink-lfc" %in% args
overwrite <- "--overwrite" %in% args

arg_value <- function(prefix, default = NULL) {
  hit <- grep(paste0("^", prefix), args, value = TRUE)
  if (length(hit) == 0L) return(default)
  sub(prefix, "", hit[[1L]])
}

only_model <- arg_value("--only-model=", NULL)
max_sv <- as.integer(arg_value("--max-sv=", "5"))
if (!is.finite(max_sv) || max_sv < 0L) stop("--max-sv must be a non-negative integer")
parallel_workers <- as.integer(arg_value("--workers=", "1"))
if (!is.finite(parallel_workers) || parallel_workers < 1L) {
  stop("--workers must be a positive integer")
}
bp_param <- if (parallel_workers > 1L) {
  MulticoreParam(workers = parallel_workers, progressbar = FALSE)
} else {
  SerialParam()
}

set.seed(20260921)

input_dir <- file.path(repo_dir, "DEG_across_disorders", "DEG", "Capstone")
output_dir <- file.path(repo_dir, "code", "results", "joint_psychiatric_DEG")
data_dir <- file.path(repo_dir, "code", "data")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "models"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "meta_analysis"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "summary"), recursive = TRUE, showWarnings = FALSE)

files <- list(
  pgene_count = file.path(input_dir, "pgene", "Capstone_pgene_count.tsv"),
  pcg_count = file.path(input_dir, "pc", "Capstone_pc_count.tsv"),
  analysis_metadata = file.path(input_dir, "Capstone_metadata.tsv"),
  raw_metadata = file.path(repo_dir, "metadata", "Capstone", "Capstone_RNAseq_meta.csv"),
  cell_fraction = file.path(data_dir, "DER-24_Cell_fractions_Normalized.xlsx")
)

missing_files <- names(files)[!file.exists(unlist(files))]
if (length(missing_files) > 0L) {
  stop("Missing required input(s): ", paste(missing_files, collapse = ", "))
}

diseases <- c("Autism Spectrum Disorder", "Bipolar Disorder", "Schizophrenia")
disease_short <- c(
  "Autism Spectrum Disorder" = "ASD",
  "Bipolar Disorder" = "BD",
  "Schizophrenia" = "SCZ"
)

# A lenient common prefilter avoids imposing protein-coding expression levels on
# pseudogenes. DESeq2 performs its default independent filtering later over the
# combined gene universe.
min_total_count <- 10L
formal_min_case <- 5L
formal_min_control <- 5L
low_n_min_case <- 2L
low_n_min_control <- 4L
cell_pc_variance_target <- 0.80
max_cell_pcs <- 5L

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", ...)
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

read_tsv_with_unnamed_first_column <- function(path, first_column_name) {
  header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  fread(
    path,
    skip = 1L,
    header = FALSE,
    col.names = c(first_column_name, header),
    check.names = FALSE
  )
}

read_count_matrix <- function(path, gene_type) {
  dt <- read_tsv_with_unnamed_first_column(path, "gene")
  gene <- as.character(dt[[1L]])
  dt[[1L]] <- NULL
  if (anyDuplicated(gene)) stop("Duplicated gene IDs in ", path)
  mat <- as.matrix(dt)
  storage.mode(mat) <- "integer"
  rownames(mat) <- gene
  attr(mat, "gene_type") <- gene_type
  mat
}

read_analysis_metadata <- function(path) {
  md <- read_tsv_with_unnamed_first_column(path, "sample")
  expected <- c(
    "sample", "sex", "ageDeath", "diagnosis", "study", "PMI", "RIN",
    "libraryPrep", "isStranded", "platform", "ageDeathSquared", "RINSquared"
  )
  if (ncol(md) != length(expected)) {
    stop("Unexpected number of columns in analysis metadata: ", ncol(md))
  }
  setnames(md, expected)
  for (v in c("ageDeath", "PMI", "RIN", "ageDeathSquared", "RINSquared")) {
    md[, (v) := as.numeric(get(v))]
  }
  md[, `:=`(
    sample = as.character(sample),
    diagnosis = as.character(diagnosis),
    study = as.character(study),
    sex = as.character(sex),
    libraryPrep = as.character(libraryPrep),
    isStranded = as.character(isStranded),
    platform = as.character(platform)
  )]
  md
}

read_and_merge_metadata <- function(analysis_path, raw_path) {
  md <- read_analysis_metadata(analysis_path)
  raw <- fread(raw_path, check.names = FALSE, encoding = "UTF-8")
  raw[, sample := sub("\\.Aligned\\.sortedByCoord\\.out\\.bam$", "", fileName)]
  needed <- c("sample", "individualID", "specimenID")
  if (!all(needed %in% names(raw))) stop("Raw metadata lacks required sample identifiers")
  if (anyDuplicated(raw$sample)) stop("Duplicated sample names in raw metadata")
  md <- merge(md, raw[, ..needed], by = "sample", all.x = TRUE, sort = FALSE)
  if (anyNA(md$individualID)) stop("Could not map all analysis samples to individualID")
  md
}

read_cell_fractions <- function(path) {
  raw <- as.data.frame(read_excel(path, sheet = 1, .name_repair = "unique"), check.names = FALSE)
  if (!"CellType" %in% names(raw)) stop("DER-24 file does not contain CellType")
  cell_type <- as.character(raw$CellType)
  fraction_mat <- as.matrix(raw[, setdiff(names(raw), "CellType"), drop = FALSE])
  storage.mode(fraction_mat) <- "numeric"
  rownames(fraction_mat) <- cell_type
  sample_mat <- t(fraction_mat)

  required <- c(
    paste0("Adult-Ex", 1:8), paste0("Adult-In", 1:8),
    "Adult-Astrocytes", "Adult-Endothelial", "Dev-Quiescent",
    "Dev-Replicating", "Adult-Microglia", "Adult-OtherNeuron",
    "Adult-OPC", "Adult-Oligo"
  )
  missing <- setdiff(required, colnames(sample_mat))
  if (length(missing) > 0L) stop("Missing DER-24 cell types: ", paste(missing, collapse = ", "))

  broad <- data.table(
    individualID = rownames(sample_mat),
    cell_Excitatory = rowSums(sample_mat[, paste0("Adult-Ex", 1:8), drop = FALSE]),
    cell_Inhibitory = rowSums(sample_mat[, paste0("Adult-In", 1:8), drop = FALSE]),
    cell_Astrocyte = sample_mat[, "Adult-Astrocytes"],
    cell_Endothelial = sample_mat[, "Adult-Endothelial"],
    cell_Microglia = sample_mat[, "Adult-Microglia"],
    cell_OtherNeuron = sample_mat[, "Adult-OtherNeuron"],
    cell_OPC = sample_mat[, "Adult-OPC"],
    cell_Oligodendrocyte = sample_mat[, "Adult-Oligo"],
    cell_Developmental = rowSums(sample_mat[, c("Dev-Quiescent", "Dev-Replicating"), drop = FALSE])
  )
  fraction_cols <- grep("^cell_", names(broad), value = TRUE)
  sums <- rowSums(as.matrix(broad[, ..fraction_cols]))
  if (max(abs(sums - 1), na.rm = TRUE) > 1e-6) {
    stop("Broad DER-24 fractions do not sum to one")
  }
  broad
}

safe_z <- function(x) {
  x <- as.numeric(x)
  sx <- sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx <= sqrt(.Machine$double.eps)) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

make_cell_pcs <- function(coldata, model_id) {
  cell_cols <- grep("^cell_", names(coldata), value = TRUE)
  x <- as.data.frame(coldata[, cell_cols, drop = FALSE])
  varying <- vapply(x, function(v) is.finite(sd(v)) && sd(v) > 1e-8, logical(1))
  x <- x[, varying, drop = FALSE]
  if (ncol(x) == 0L) stop("No variable cell-composition covariates for ", model_id)

  pc <- prcomp(x, center = TRUE, scale. = TRUE)
  prop <- pc$sdev^2 / sum(pc$sdev^2)
  target_k <- which(cumsum(prop) >= cell_pc_variance_target)[1L]
  k <- min(max_cell_pcs, target_k, ncol(pc$x), nrow(pc$x) - 2L)
  if (!is.finite(k) || k < 1L) k <- 1L

  scores <- as.data.frame(pc$x[, seq_len(k), drop = FALSE])
  names(scores) <- paste0("cellPC", seq_len(k))
  for (nm in names(scores)) coldata[[nm]] <- scores[[nm]]

  loading_dt <- as.data.table(pc$rotation[, seq_len(k), drop = FALSE], keep.rownames = "cell_fraction")
  variance_dt <- data.table(
    component = paste0("cellPC", seq_len(k)),
    variance_explained = prop[seq_len(k)],
    cumulative_variance = cumsum(prop)[seq_len(k)]
  )
  write_tsv(loading_dt, file.path(output_dir, "models", paste0(model_id, "_cellPC_loadings.tsv")))
  write_tsv(variance_dt, file.path(output_dir, "models", paste0(model_id, "_cellPC_variance.tsv")))
  list(coldata = coldata, pc_terms = names(scores), variance = variance_dt)
}

term_is_variable <- function(x) {
  if (is.factor(x) || is.character(x) || is.logical(x)) return(length(unique(x[!is.na(x)])) > 1L)
  sx <- sd(as.numeric(x), na.rm = TRUE)
  is.finite(sx) && sx > sqrt(.Machine$double.eps)
}

select_estimable_terms <- function(coldata, candidates, reserve_df, model_id) {
  kept <- character()
  log_rows <- list()

  for (term in candidates) {
    if (!term %in% names(coldata)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "dropped", reason = "not_available")
      next
    }
    if (!term_is_variable(coldata[[term]])) {
      log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "dropped", reason = "constant_within_model")
      next
    }

    trial_terms <- c(kept, term, "diagnosis_binary")
    mm <- tryCatch(model.matrix(reformulate(trial_terms), data = coldata), error = function(e) NULL)
    if (is.null(mm)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "dropped", reason = "model_matrix_error")
      next
    }
    rank <- qr(mm)$rank
    residual_df <- nrow(mm) - rank
    if (rank < ncol(mm)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "dropped", reason = "collinear_with_existing_terms_or_diagnosis")
      next
    }
    if (residual_df < reserve_df) {
      log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "dropped", reason = "insufficient_residual_df")
      next
    }
    kept <- c(kept, term)
    log_rows[[length(log_rows) + 1L]] <- data.table(term = term, status = "kept", reason = "estimable")
  }

  log_dt <- rbindlist(log_rows, fill = TRUE)
  log_dt[, model_id := model_id]
  write_tsv(log_dt, file.path(output_dir, "models", paste0(model_id, "_covariate_selection.tsv")))
  list(terms = kept, log = log_dt)
}

prepare_coldata <- function(md_sub, disease, pooled, analysis_tier, model_id) {
  coldata <- as.data.frame(md_sub)
  rownames(coldata) <- coldata$sample
  coldata$diagnosis_binary <- factor(
    ifelse(coldata$diagnosis == disease, "Disease", "Control"),
    levels = c("Control", "Disease")
  )
  for (v in c("study", "sex", "libraryPrep", "isStranded", "platform")) {
    coldata[[v]] <- droplevels(factor(make.names(as.character(coldata[[v]]))))
  }

  coldata$ageDeath_z <- safe_z(coldata$ageDeath)
  coldata$ageDeathSquared_z <- safe_z(coldata$ageDeath^2)
  coldata$PMI_z <- safe_z(coldata$PMI)
  coldata$RIN_z <- safe_z(coldata$RIN)
  coldata$RINSquared_z <- safe_z(coldata$RIN^2)

  if (analysis_tier == "descriptive_low_n") {
    pc_info <- list(coldata = coldata, pc_terms = character(), variance = data.table())
    candidates <- character()
    reserve_df <- 2L
  } else {
    pc_info <- make_cell_pcs(coldata, model_id)
    coldata <- pc_info$coldata
    candidates <- c(
      if (pooled) "study" else character(),
      "sex", "ageDeath_z", "ageDeathSquared_z", "PMI_z", "RIN_z", "RINSquared_z",
      "libraryPrep", "isStranded", "platform", pc_info$pc_terms
    )
    reserve_df <- max_sv + 3L
  }

  selected <- select_estimable_terms(coldata, candidates, reserve_df, model_id)
  list(coldata = coldata, explicit_terms = selected$terms, pc_info = pc_info, covariate_log = selected$log)
}

filter_summary <- function(counts_sub, feature_info, model_id) {
  n_samples <- ncol(counts_sub)
  min_10pct <- max(2L, ceiling(0.10 * n_samples))
  dt <- copy(feature_info)
  dt[, pass_total_count_10 := rowSums(counts_sub) >= 10L]
  dt[, pass_count_ge_10_in_10pct := rowSums(counts_sub >= 10L) >= min_10pct]
  dt[, pass_nonzero_in_10pct := rowSums(counts_sub > 0L) >= min_10pct]
  summary <- dt[, .(
    n_input = .N,
    n_pass_primary_total_count_10 = sum(pass_total_count_10),
    n_pass_count_ge_10_in_10pct = sum(pass_count_ge_10_in_10pct),
    n_pass_nonzero_in_10pct = sum(pass_nonzero_in_10pct),
    n_samples = n_samples,
    threshold_samples_10pct = min_10pct
  ), by = gene_type]
  summary[, model_id := model_id]
  summary
}

run_joint_model <- function(counts, feature_info, md_sub, disease, pooled, analysis_tier, model_id) {
  result_path <- file.path(output_dir, "models", paste0(model_id, "_joint_DE.tsv.gz"))
  if (file.exists(result_path) && !overwrite) {
    message_time("Skipping existing model ", model_id, " (use --overwrite to rerun)")
    return(fread(result_path))
  }

  md_sub <- copy(md_sub)
  samples <- md_sub$sample
  if (!all(samples %in% colnames(counts))) stop("Count matrix lacks samples for ", model_id)
  counts_sub <- counts[, samples, drop = FALSE]

  fsum <- filter_summary(counts_sub, feature_info, model_id)
  keep <- rowSums(counts_sub) >= min_total_count
  counts_sub <- counts_sub[keep, , drop = FALSE]
  feature_sub <- feature_info[keep]
  if (nrow(counts_sub) == 0L) stop("No genes pass the common prefilter for ", model_id)

  prep <- prepare_coldata(md_sub, disease, pooled, analysis_tier, model_id)
  coldata <- prep$coldata
  explicit_terms <- prep$explicit_terms
  if (!identical(rownames(coldata), colnames(counts_sub))) stop("Metadata/count order mismatch for ", model_id)

  explicit_formula <- reformulate(c(explicit_terms, "diagnosis_binary"))
  null_formula <- if (length(explicit_terms) > 0L) reformulate(explicit_terms) else ~ 1

  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData = coldata,
    design = explicit_formula
  )
  size_factor_method <- "ratio"
  dds <- tryCatch(
    estimateSizeFactors(dds),
    error = function(e) {
      size_factor_method <<- "poscounts"
      estimateSizeFactors(dds, type = "poscounts")
    }
  )

  n_sv_used <- 0L
  sva_status <- if (skip_sva_global) "skipped_by_option" else "not_run"
  sv_terms <- character()
  if (!skip_sva_global && analysis_tier != "descriptive_low_n" && max_sv > 0L) {
    dat <- counts(dds, normalized = TRUE)
    dat_sva <- dat[rowMeans(dat) > 1, , drop = FALSE]
    mod <- model.matrix(explicit_formula, data = as.data.frame(colData(dds)))
    mod0 <- model.matrix(null_formula, data = as.data.frame(colData(dds)))
    n_sv_target <- max(0L, min(max_sv, ncol(dat_sva) - ncol(mod) - 2L))
    if (nrow(dat_sva) >= 10L && n_sv_target > 0L) {
      sv_fit <- tryCatch(
        svaseq(dat_sva, mod, mod0, n.sv = n_sv_target),
        error = function(e) {
          warning("SVA failed for ", model_id, ": ", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(sv_fit) && !is.null(sv_fit$sv)) {
        sv <- as.matrix(sv_fit$sv)
        n_sv_used <- ncol(sv)
        if (n_sv_used > 0L) {
          sv_terms <- paste0("SV", seq_len(n_sv_used))
          for (i in seq_len(n_sv_used)) colData(dds)[[sv_terms[[i]]]] <- sv[, i]
          sva_status <- "used"
        }
      } else {
        sva_status <- "failed"
      }
    } else {
      sva_status <- "insufficient_residual_df_or_genes"
    }
  }

  final_formula <- reformulate(c(explicit_terms, sv_terms, "diagnosis_binary"))
  design(dds) <- final_formula
  final_mm <- model.matrix(final_formula, data = as.data.frame(colData(dds)))
  if (qr(final_mm)$rank < ncol(final_mm)) stop("Final model matrix is rank deficient for ", model_id)

  message_time(
    "Running ", model_id, ": ", nrow(dds), " genes; ", ncol(dds),
    " samples; design ", paste(deparse(final_formula), collapse = "")
  )
  dds <- DESeq(
    dds,
    quiet = TRUE,
    minReplicatesForReplace = Inf,
    parallel = parallel_workers > 1L,
    BPPARAM = bp_param
  )
  coef_name <- grep("^diagnosis_binary_Disease_vs_Control$", resultsNames(dds), value = TRUE)
  if (length(coef_name) != 1L) {
    coef_name <- grep("diagnosis_binary.*Disease", resultsNames(dds), value = TRUE)[1L]
  }
  if (!is.character(coef_name) || is.na(coef_name)) stop("Cannot identify diagnosis coefficient for ", model_id)

  res_default <- results(dds, name = coef_name, alpha = 0.05, independentFiltering = TRUE)
  res_all <- results(dds, name = coef_name, alpha = 0.05, independentFiltering = FALSE)
  res_shrunk <- NULL
  if (shrink_lfc) {
    res_shrunk <- tryCatch(
      lfcShrink(dds, coef = coef_name, type = "normal", quiet = TRUE),
      error = function(e) {
        warning("LFC shrinkage failed for ", model_id, ": ", conditionMessage(e))
        NULL
      }
    )
  }

  out <- data.table(
    gene = rownames(dds),
    gene_type = feature_sub$gene_type,
    baseMean = res_all$baseMean,
    log2FoldChange = res_all$log2FoldChange,
    lfcSE = res_all$lfcSE,
    stat = res_all$stat,
    pvalue = res_all$pvalue,
    padj_deseq2_joint = res_default$padj,
    padj_joint_all_finite = p.adjust(res_all$pvalue, method = "BH"),
    log2FoldChange_shrunken = if (is.null(res_shrunk)) NA_real_ else res_shrunk$log2FoldChange,
    lfcSE_shrunken = if (is.null(res_shrunk)) NA_real_ else res_shrunk$lfcSE,
    beta_converged = mcols(dds)$betaConv
  )
  out[, `:=`(
    disease = disease,
    disease_short = disease_short[[disease]],
    model_id = model_id,
    model_scope = if (pooled) "pooled" else "cohort",
    analysis_tier = analysis_tier,
    study = if (pooled) "MULTI_STUDY" else unique(md_sub$study),
    n_case = sum(md_sub$diagnosis == disease),
    n_control = sum(md_sub$diagnosis == "Control"),
    n_total = nrow(md_sub),
    n_sv = n_sv_used,
    sva_status = sva_status,
    size_factor_method = size_factor_method,
    design = paste(deparse(final_formula), collapse = "")
  )]

  fsum <- merge(
    fsum,
    out[, .(
      n_valid_pvalue = sum(is.finite(pvalue)),
      n_deseq2_padj_nonmissing = sum(!is.na(padj_deseq2_joint)),
      n_fdr_0_05 = sum(padj_deseq2_joint < 0.05, na.rm = TRUE),
      n_joint_all_finite_fdr_0_05 = sum(padj_joint_all_finite < 0.05, na.rm = TRUE)
    ), by = gene_type],
    by = "gene_type", all.x = TRUE
  )
  write_tsv(fsum, file.path(output_dir, "models", paste0(model_id, "_filtering_summary.tsv")))
  write_tsv(as.data.table(coldata, keep.rownames = "sample"), file.path(output_dir, "models", paste0(model_id, "_samples.tsv")))
  write_tsv(out, result_path)
  out
}

random_effects_dl <- function(beta, se) {
  ok <- is.finite(beta) & is.finite(se) & se > 0
  beta <- beta[ok]
  se <- se[ok]
  k <- length(beta)
  empty <- list(
    beta = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_, tau2 = NA_real_,
    Q = NA_real_, Q_p = NA_real_, I2 = NA_real_
  )
  if (k < 2L) return(empty)

  # DerSimonian-Laird random-effects meta-analysis. This direct calculation is
  # algebraically equivalent to metafor::rma.uni(..., method = "DL") but avoids
  # constructing one model object per gene.
  w_fixed <- 1 / se^2
  fixed_beta <- sum(w_fixed * beta) / sum(w_fixed)
  q <- sum(w_fixed * (beta - fixed_beta)^2)
  df <- k - 1L
  c_term <- sum(w_fixed) - sum(w_fixed^2) / sum(w_fixed)
  tau2 <- if (is.finite(c_term) && c_term > 0) max(0, (q - df) / c_term) else 0
  w_random <- 1 / (se^2 + tau2)
  random_beta <- sum(w_random * beta) / sum(w_random)
  random_se <- sqrt(1 / sum(w_random))
  z_value <- random_beta / random_se
  p_value <- 2 * pnorm(-abs(z_value))
  q_p <- pchisq(q, df = df, lower.tail = FALSE)
  i2 <- if (is.finite(q) && q > 0) max(0, (q - df) / q) * 100 else 0
  list(
    beta = random_beta,
    se = random_se,
    z = z_value,
    p = p_value,
    tau2 = tau2,
    Q = q,
    Q_p = q_p,
    I2 = i2
  )
}

run_meta_analysis <- function(cohort_results, pooled_results, disease) {
  disease_name <- disease
  short <- disease_short[[disease_name]]
  formal <- cohort_results[
    disease == disease_name & analysis_tier == "formal" &
      is.finite(log2FoldChange) & is.finite(lfcSE) & lfcSE > 0
  ]
  if (nrow(formal) == 0L || uniqueN(formal$study) < 2L) {
    note <- data.table(
      disease = disease_name,
      disease_short = short,
      status = "not_run",
      reason = "fewer_than_two_formal_independent_cohorts"
    )
    write_tsv(note, file.path(output_dir, "meta_analysis", paste0(short, "_meta_status.tsv")))
    return(NULL)
  }
  n_formal_cohorts <- uniqueN(formal$study)

  meta <- formal[, {
    m <- random_effects_dl(log2FoldChange, lfcSE)
    meta_sign <- sign(m$beta)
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
      n_same_direction = sum(sign(log2FoldChange) == meta_sign, na.rm = TRUE),
      n_nominal_0_05_same_direction = sum(pvalue < 0.05 & sign(log2FoldChange) == meta_sign, na.rm = TRUE),
      n_cohort_fdr_0_05_same_direction = sum(padj_deseq2_joint < 0.05 & sign(log2FoldChange) == meta_sign, na.rm = TRUE)
    )
  }, by = .(gene, gene_type, disease, disease_short)]

  # Joint correction across pseudogenes and protein-coding genes.
  meta[, meta_padj_joint := p.adjust(meta_pvalue, method = "BH")]
  meta[, `:=`(
    n_formal_cohorts = n_formal_cohorts,
    complete_cohort_coverage = n_studies == n_formal_cohorts,
    all_studies_same_direction = n_same_direction == n_studies,
    meta_padj_joint_complete_coverage = NA_real_
  )]
  meta[
    complete_cohort_coverage & is.finite(meta_pvalue),
    meta_padj_joint_complete_coverage := p.adjust(meta_pvalue, method = "BH")
  ]
  meta[, robust_replicated :=
    complete_cohort_coverage &
    meta_padj_joint_complete_coverage < 0.05 &
    all_studies_same_direction &
    n_nominal_0_05_same_direction >= 2L
  ]
  pooled <- pooled_results[disease == disease_name, .(
    gene,
    pooled_log2FC = log2FoldChange,
    pooled_log2FC_shrunken = log2FoldChange_shrunken,
    pooled_pvalue = pvalue,
    pooled_padj_deseq2_joint = padj_deseq2_joint,
    pooled_padj_joint_all_finite = padj_joint_all_finite
  )]
  meta <- merge(meta, pooled, by = "gene", all.x = TRUE)
  meta[, pooled_meta_same_direction := sign(pooled_log2FC) == sign(meta_log2FC)]
  setorder(meta, meta_padj_joint, meta_pvalue)
  write_tsv(meta, file.path(output_dir, "meta_analysis", paste0(short, "_joint_random_effects_meta.tsv.gz")))
  meta
}

message_time("Reading metadata and DER-24 cell fractions")
md_all <- read_and_merge_metadata(files$analysis_metadata, files$raw_metadata)
cell_fraction <- read_cell_fractions(files$cell_fraction)
md_all <- merge(md_all, cell_fraction, by = "individualID", all.x = TRUE, sort = FALSE)
cell_cols <- grep("^cell_", names(md_all), value = TRUE)
md_all[, has_cell_fraction := complete.cases(md_all[, cell_cols, with = FALSE])]
md_all[, inclusion_reason := ifelse(has_cell_fraction, "included", "missing_DER24_cell_fraction")]
write_tsv(md_all, file.path(output_dir, "summary", "sample_inclusion.tsv"))

md <- md_all[has_cell_fraction == TRUE]
setorder(md, sample)

sample_counts <- md_all[, .(
  n_total = .N,
  n_with_cell_fraction = sum(has_cell_fraction),
  n_missing_cell_fraction = sum(!has_cell_fraction)
), by = .(study, diagnosis)]
write_tsv(sample_counts, file.path(output_dir, "summary", "sample_counts_by_study_diagnosis.tsv"))

message_time("Reading and combining pseudogene and protein-coding count matrices")
pgene_counts <- read_count_matrix(files$pgene_count, "pseudogene")
pcg_counts <- read_count_matrix(files$pcg_count, "protein_coding")
if (!identical(colnames(pgene_counts), colnames(pcg_counts))) stop("Count matrices have different sample columns")
if (length(intersect(rownames(pgene_counts), rownames(pcg_counts))) > 0L) stop("Gene IDs overlap between biotypes")

counts <- rbind(pgene_counts, pcg_counts)
feature_info <- data.table(
  gene = rownames(counts),
  gene_type = c(rep("pseudogene", nrow(pgene_counts)), rep("protein_coding", nrow(pcg_counts)))
)
if (!all(md$sample %in% colnames(counts))) stop("Counts missing cell-fraction-matched samples")
counts <- counts[, md$sample, drop = FALSE]

input_audit <- data.table(
  item = c(
    "pseudogene_rows", "protein_coding_rows", "combined_gene_rows",
    "analysis_metadata_samples", "cell_fraction_matched_samples",
    "count_matrix_samples", "overlapping_gene_ids"
  ),
  value = c(
    nrow(pgene_counts), nrow(pcg_counts), nrow(counts),
    nrow(md_all), nrow(md), ncol(counts),
    length(intersect(rownames(pgene_counts), rownames(pcg_counts)))
  )
)
write_tsv(input_audit, file.path(output_dir, "summary", "input_audit.tsv"))

model_plan <- rbindlist(lapply(diseases, function(dis) {
  x <- md[diagnosis %in% c("Control", dis)]
  tab <- x[, .(
    n_case = sum(diagnosis == dis),
    n_control = sum(diagnosis == "Control"),
    n_total = .N
  ), by = study]
  tab[, `:=`(
    disease = dis,
    disease_short = disease_short[[dis]],
    eligible_low_n = n_case >= low_n_min_case & n_control >= low_n_min_control,
    eligible_formal = n_case >= formal_min_case & n_control >= formal_min_control
  )]
  tab
}), fill = TRUE)
setcolorder(model_plan, c("disease", "disease_short", "study", "n_case", "n_control", "n_total", "eligible_low_n", "eligible_formal"))
write_tsv(model_plan, file.path(output_dir, "summary", "model_plan.tsv"))

if (validate_only) {
  message_time("Validation complete; no DESeq2 models were run")
  quit(save = "no", status = 0L)
}

all_results <- list()

if (!summarize_only) {
  for (dis in diseases) {
    short <- disease_short[[dis]]
    plan_dis <- model_plan[disease == dis & eligible_low_n == TRUE]
    eligible_studies <- plan_dis$study
    if (length(eligible_studies) == 0L) next

    md_pool <- md[study %in% eligible_studies & diagnosis %in% c("Control", dis)]
    pooled_id <- paste0("pooled_", short)
    if (include_pooled || identical(only_model, pooled_id)) {
      pooled_res <- run_joint_model(
        counts, feature_info, md_pool, dis, pooled = TRUE,
        analysis_tier = "formal", model_id = pooled_id
      )
      all_results[[pooled_id]] <- pooled_res
    }

    for (st in eligible_studies) {
      row <- plan_dis[study == st]
      tier <- if (isTRUE(row$eligible_formal)) "formal" else "descriptive_low_n"
      cohort_id <- paste0("cohort_", short, "_", gsub("[^A-Za-z0-9]+", "_", st))
      if (!is.null(only_model) && !identical(only_model, cohort_id)) next
      md_cohort <- md[study == st & diagnosis %in% c("Control", dis)]
      cohort_res <- run_joint_model(
        counts, feature_info, md_cohort, dis, pooled = FALSE,
        analysis_tier = tier, model_id = cohort_id
      )
      all_results[[cohort_id]] <- cohort_res
    }
  }

  if (!is.null(only_model)) {
    message_time("Requested model completed: ", only_model)
    quit(save = "no", status = 0L)
  }
  all_dt <- rbindlist(all_results, fill = TRUE)
} else {
  model_files <- Sys.glob(file.path(output_dir, "models", "*_joint_DE.tsv.gz"))
  if (!include_pooled) {
    model_files <- model_files[grepl("/cohort_", model_files)]
  }
  if (length(model_files) == 0L) stop("No completed model result files found")
  message_time("Summarizing ", length(model_files), " completed model files")
  all_dt <- rbindlist(lapply(model_files, fread), fill = TRUE)
}
write_tsv(all_dt, file.path(output_dir, "all_joint_DE_results.tsv.gz"))

pooled_dt <- all_dt[model_scope == "pooled"]
cohort_dt <- all_dt[model_scope == "cohort"]
meta_list <- lapply(diseases, function(dis) run_meta_analysis(cohort_dt, pooled_dt, dis))
meta_list <- Filter(Negate(is.null), meta_list)
if (length(meta_list) > 0L) {
  meta_all <- rbindlist(meta_list, fill = TRUE)
  write_tsv(meta_all, file.path(output_dir, "meta_analysis", "all_joint_random_effects_meta.tsv.gz"))
  write_tsv(
    meta_all[robust_replicated == TRUE],
    file.path(output_dir, "meta_analysis", "robust_replicated_candidates.tsv")
  )
  replication_summary <- meta_all[, .(
    n_formal_cohorts = max(n_formal_cohorts),
    n_tested_in_at_least_two_cohorts = sum(is.finite(meta_pvalue)),
    n_tested_in_all_formal_cohorts = sum(complete_cohort_coverage & is.finite(meta_pvalue)),
    n_complete_coverage_joint_fdr_0_05 = sum(meta_padj_joint_complete_coverage < 0.05, na.rm = TRUE),
    n_robust_replicated = sum(robust_replicated, na.rm = TRUE)
  ), by = .(disease, disease_short, gene_type)]
  write_tsv(
    replication_summary,
    file.path(output_dir, "summary", "replication_summary.tsv")
  )
}

significance_summary <- all_dt[, .(
  n_prefiltered = .N,
  n_valid_pvalue = sum(is.finite(pvalue)),
  n_padj_nonmissing = sum(!is.na(padj_deseq2_joint)),
  n_fdr_0_05 = sum(padj_deseq2_joint < 0.05, na.rm = TRUE),
  n_up_fdr_0_05 = sum(padj_deseq2_joint < 0.05 & log2FoldChange > 0, na.rm = TRUE),
  n_down_fdr_0_05 = sum(padj_deseq2_joint < 0.05 & log2FoldChange < 0, na.rm = TRUE)
), by = .(model_id, model_scope, analysis_tier, disease, disease_short, study, gene_type, n_case, n_control, n_total, n_sv, sva_status, design)]
write_tsv(significance_summary, file.path(output_dir, "summary", "significance_summary.tsv"))

session <- capture.output(sessionInfo())
writeLines(session, file.path(output_dir, "summary", "sessionInfo.txt"))
message_time("All analyses completed. Results: ", output_dir)
