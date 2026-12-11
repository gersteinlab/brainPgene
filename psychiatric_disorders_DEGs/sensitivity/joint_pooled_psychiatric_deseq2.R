#!/usr/bin/env Rscript

# Pooled transcriptome-wide psychiatric differential-expression analysis.
#
# Pseudogenes and protein-coding genes are filtered with the same expression
# rule, concatenated into one count matrix, and tested in a single DESeq2 model
# per disorder. The primary model adjusts measured covariates plus SVA. Two
# matched-sample models isolate the effect of explicit cell-composition
# adjustment.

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
overwrite <- "--overwrite" %in% args
skip_sva <- "--skip-sva" %in% args

arg_value <- function(prefix, default = NULL) {
  hit <- grep(paste0("^", prefix), args, value = TRUE)
  if (length(hit) == 0L) return(default)
  sub(prefix, "", hit[[1L]])
}

only_disease <- toupper(arg_value("--only-disease=", "ALL"))
if (!only_disease %in% c("ALL", "ASD", "BD", "SCZ")) {
  stop("--only-disease must be ALL, ASD, BD, or SCZ")
}
max_sv <- as.integer(arg_value("--max-sv=", "5"))
if (!is.finite(max_sv) || max_sv < 0L) {
  stop("--max-sv must be a non-negative integer")
}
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
data_dir <- file.path(repo_dir, "code", "data")
output_dir <- file.path(
  repo_dir, "code", "results", "pooled_joint_full1779_fpkm01_25pct"
)
model_dir <- file.path(output_dir, "models")
summary_dir <- file.path(output_dir, "summary")
robustness_dir <- file.path(output_dir, "robustness")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(robustness_dir, recursive = TRUE, showWarnings = FALSE)

files <- list(
  pgene_count = file.path(repo_dir, "quantification", "Capstone", "pgene_count_Capstone.tsv"),
  pcg_count = file.path(repo_dir, "quantification", "Capstone", "pc_count_Capstone.tsv"),
  pgene_fpkm = file.path(repo_dir, "quantification", "Capstone", "pgene_expression_Capstone.tsv"),
  pcg_fpkm = file.path(repo_dir, "quantification", "Capstone", "pc_expression_Capstone.tsv"),
  raw_metadata = file.path(repo_dir, "metadata", "Capstone", "Capstone_RNAseq_meta.csv"),
  cell_fraction = file.path(data_dir, "DER-24_Cell_fractions_Normalized.xlsx")
)
missing_files <- names(files)[!file.exists(unlist(files))]
if (length(missing_files) > 0L) {
  stop("Missing required input(s): ", paste(missing_files, collapse = ", "))
}

disease_names <- c(
  ASD = "Autism Spectrum Disorder",
  BD = "Bipolar Disorder",
  SCZ = "Schizophrenia"
)
case_studies <- list(
  ASD = c("UCLA-ASD", "Yale-ASD"),
  BD = c("BrainGVEX", "CMC_HBCC", "CMC", "BipSeq"),
  SCZ = c("BrainGVEX", "CMC_HBCC", "CMC", "LIBD_szControl")
)

fpkm_threshold <- 0.1
prevalence_fraction <- 0.25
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
  header <- strsplit(
    readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE
  )[[1L]]
  fread(
    path,
    skip = 1L,
    header = FALSE,
    col.names = c(first_column_name, header),
    check.names = FALSE
  )
}

read_expression_matrix <- function(path, storage = c("integer", "double")) {
  storage <- match.arg(storage)
  first_header <- strsplit(
    readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE
  )[[1L]][1L]
  dt <- if (identical(first_header, "Gene")) {
    fread(path, header = TRUE, check.names = FALSE)
  } else {
    read_tsv_with_unnamed_first_column(path, "gene")
  }
  gene <- as.character(dt[[1L]])
  dt[[1L]] <- NULL
  if (anyDuplicated(gene)) stop("Duplicated gene IDs in ", path)
  mat <- as.matrix(dt)
  storage.mode(mat) <- storage
  rownames(mat) <- gene
  mat
}

parse_age_death <- function(x) {
  x <- trimws(as.character(x))
  out <- suppressWarnings(as.numeric(sub("\\+$", "", x)))
  pcw <- grepl("^[0-9.]+[[:space:]]+PCW$", x, ignore.case = TRUE)
  pcw_value <- suppressWarnings(as.numeric(sub("[[:space:]]+PCW$", "", x[pcw], ignore.case = TRUE)))
  # Preserve the conversion used in the original manuscript analysis.
  out[pcw] <- -(1 - pcw_value / 40)
  out[x == "" | is.na(x)] <- NA_real_
  out
}

study_median_impute <- function(x, study) {
  x <- as.numeric(x)
  missing <- !is.finite(x)
  if (!any(missing)) return(x)
  global_median <- median(x[is.finite(x)], na.rm = TRUE)
  for (i in which(missing)) {
    candidate <- x[study == study[[i]] & is.finite(x)]
    x[[i]] <- if (length(candidate)) median(candidate) else global_median
  }
  x
}

read_full_metadata <- function(path) {
  md <- fread(path, check.names = FALSE, encoding = "UTF-8")
  md[, sample := sub("\\.Aligned\\.sortedByCoord\\.out\\.bam$", "", fileName)]
  if (anyDuplicated(md$sample)) stop("Duplicated sample names in raw metadata")
  md <- md[toupper(as.character(isUsed)) == "TRUE"]

  md[, `:=`(
    ageDeath_original = as.character(ageDeath),
    PMI_original = as.character(PMI),
    sex_original = as.character(sex)
  )]
  md[, ageDeath := parse_age_death(ageDeath_original)]
  md[, PMI := suppressWarnings(as.numeric(PMI_original))]
  md[, RIN := as.numeric(RIN)]
  md[, `:=`(
    ageDeath_missing = !is.finite(ageDeath),
    PMI_missing = !is.finite(PMI),
    sex_missing = is.na(sex) | trimws(sex) == ""
  )]
  md[, ageDeath := study_median_impute(ageDeath, study)]
  md[, PMI := study_median_impute(PMI, study)]
  md[sex_missing == TRUE, sex := "Unknown"]
  md[, `:=`(
    ageDeathSquared = ageDeath^2,
    RINSquared = RIN^2,
    diagnosis = as.character(diagnosis),
    study = as.character(study),
    sex = as.character(sex),
    libraryPrep = as.character(libraryPrep),
    isStranded = as.character(isStranded),
    platform = as.character(platform)
  )]
  md
}

read_cell_fractions <- function(path) {
  raw <- as.data.frame(
    read_excel(path, sheet = 1, .name_repair = "unique"),
    check.names = FALSE
  )
  if (!"CellType" %in% names(raw)) stop("DER-24 file lacks CellType")
  cell_type <- as.character(raw$CellType)
  fraction_mat <- as.matrix(raw[, setdiff(names(raw), "CellType"), drop = FALSE])
  storage.mode(fraction_mat) <- "double"
  rownames(fraction_mat) <- cell_type
  sample_mat <- t(fraction_mat)

  required <- c(
    paste0("Adult-Ex", 1:8), paste0("Adult-In", 1:8),
    "Adult-Astrocytes", "Adult-Endothelial", "Dev-Quiescent",
    "Dev-Replicating", "Adult-Microglia", "Adult-OtherNeuron",
    "Adult-OPC", "Adult-Oligo"
  )
  missing <- setdiff(required, colnames(sample_mat))
  if (length(missing) > 0L) {
    stop("Missing DER-24 cell types: ", paste(missing, collapse = ", "))
  }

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
    cell_Developmental = rowSums(
      sample_mat[, c("Dev-Quiescent", "Dev-Replicating"), drop = FALSE]
    )
  )
  cell_cols <- grep("^cell_", names(broad), value = TRUE)
  sums <- rowSums(as.matrix(broad[, ..cell_cols]))
  if (max(abs(sums - 1), na.rm = TRUE) > 1e-6) {
    stop("Broad DER-24 fractions do not sum to one")
  }
  broad
}

safe_z <- function(x) {
  x <- as.numeric(x)
  sx <- sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx <= sqrt(.Machine$double.eps)) {
    return(rep(0, length(x)))
  }
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

make_cell_pcs <- function(coldata, model_id) {
  cell_cols <- grep("^cell_", names(coldata), value = TRUE)
  x <- as.data.frame(coldata[, cell_cols, drop = FALSE])
  if (!all(complete.cases(x))) stop("Missing cell fractions in ", model_id)
  varying <- vapply(
    x, function(v) is.finite(sd(v)) && sd(v) > 1e-8, logical(1)
  )
  x <- x[, varying, drop = FALSE]
  if (ncol(x) == 0L) stop("No variable cell fractions for ", model_id)

  pc <- prcomp(x, center = TRUE, scale. = TRUE)
  prop <- pc$sdev^2 / sum(pc$sdev^2)
  target_k <- which(cumsum(prop) >= cell_pc_variance_target)[1L]
  k <- min(max_cell_pcs, target_k, ncol(pc$x), nrow(pc$x) - 2L)
  if (!is.finite(k) || k < 1L) k <- 1L

  scores <- as.data.frame(pc$x[, seq_len(k), drop = FALSE])
  names(scores) <- paste0("cellPC", seq_len(k))
  for (nm in names(scores)) coldata[[nm]] <- scores[[nm]]

  loadings <- as.data.table(
    pc$rotation[, seq_len(k), drop = FALSE], keep.rownames = "cell_fraction"
  )
  variance <- data.table(
    component = paste0("cellPC", seq_len(k)),
    variance_explained = prop[seq_len(k)],
    cumulative_variance = cumsum(prop)[seq_len(k)]
  )
  write_tsv(loadings, file.path(model_dir, paste0(model_id, "_cellPC_loadings.tsv")))
  write_tsv(variance, file.path(model_dir, paste0(model_id, "_cellPC_variance.tsv")))
  list(coldata = coldata, pc_terms = names(scores))
}

term_is_variable <- function(x) {
  if (is.factor(x) || is.character(x) || is.logical(x)) {
    return(length(unique(x[!is.na(x)])) > 1L)
  }
  sx <- sd(as.numeric(x), na.rm = TRUE)
  is.finite(sx) && sx > sqrt(.Machine$double.eps)
}

select_estimable_terms <- function(coldata, candidates, reserve_df, model_id) {
  kept <- character()
  log_rows <- list()
  for (term in candidates) {
    if (!term %in% names(coldata)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "not_available"
      )
      next
    }
    if (!term_is_variable(coldata[[term]])) {
      log_rows[[length(log_rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "constant_within_model"
      )
      next
    }
    trial <- c(kept, term, "diagnosis_binary")
    mm <- tryCatch(
      model.matrix(reformulate(trial), data = coldata),
      error = function(e) NULL
    )
    if (is.null(mm)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "model_matrix_error"
      )
      next
    }
    if (nrow(mm) != nrow(coldata)) {
      stop("Missing covariate values remained in ", model_id)
    }
    rank <- qr(mm)$rank
    residual_df <- nrow(mm) - rank
    if (rank < ncol(mm)) {
      log_rows[[length(log_rows) + 1L]] <- data.table(
        term = term, status = "dropped",
        reason = "collinear_with_existing_terms_or_diagnosis"
      )
      next
    }
    if (residual_df < reserve_df) {
      log_rows[[length(log_rows) + 1L]] <- data.table(
        term = term, status = "dropped", reason = "insufficient_residual_df"
      )
      next
    }
    kept <- c(kept, term)
    log_rows[[length(log_rows) + 1L]] <- data.table(
      term = term, status = "kept", reason = "estimable"
    )
  }
  log_dt <- rbindlist(log_rows, fill = TRUE)
  log_dt[, model_id := model_id]
  write_tsv(
    log_dt, file.path(model_dir, paste0(model_id, "_covariate_selection.tsv"))
  )
  kept
}

prepare_coldata <- function(md_sub, disease, adjust_cell, model_id) {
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

  pc_terms <- character()
  if (adjust_cell) {
    cell_fit <- make_cell_pcs(coldata, model_id)
    coldata <- cell_fit$coldata
    pc_terms <- cell_fit$pc_terms
  }
  candidates <- c(
    "study", "sex", "ageDeath_z", "ageDeathSquared_z", "PMI_z",
    "RIN_z", "RINSquared_z", "libraryPrep", "isStranded", "platform",
    "ageDeath_missing", "PMI_missing", pc_terms
  )
  selected <- select_estimable_terms(
    coldata, candidates, reserve_df = max_sv + 3L, model_id = model_id
  )
  list(coldata = coldata, explicit_terms = selected)
}

make_expression_filter <- function(fpkm, counts, md_sub, disease, feature_info, filter_id) {
  samples <- md_sub$sample
  case_samples <- md_sub[diagnosis == disease, sample]
  control_samples <- md_sub[diagnosis == "Control", sample]
  min_case <- ceiling(prevalence_fraction * length(case_samples))
  min_control <- ceiling(prevalence_fraction * length(control_samples))

  case_detected <- rowSums(
    fpkm[, case_samples, drop = FALSE] > fpkm_threshold
  )
  control_detected <- rowSums(
    fpkm[, control_samples, drop = FALSE] > fpkm_threshold
  )
  pass_fpkm <- case_detected >= min_case | control_detected >= min_control
  pass_nonzero_count <- rowSums(counts[, samples, drop = FALSE]) > 0L
  keep <- pass_fpkm & pass_nonzero_count

  detail <- copy(feature_info)
  detail[, `:=`(
    case_detected = case_detected,
    control_detected = control_detected,
    case_fraction = case_detected / length(case_samples),
    control_fraction = control_detected / length(control_samples),
    pass_fpkm = pass_fpkm,
    pass_nonzero_count = pass_nonzero_count,
    retained = keep,
    filter_id = filter_id
  )]
  summary <- detail[, .(
    n_input = .N,
    n_pass_fpkm = sum(pass_fpkm),
    n_pass_nonzero_count = sum(pass_nonzero_count),
    n_retained = sum(retained),
    n_case = length(case_samples),
    n_control = length(control_samples),
    min_case_samples = min_case,
    min_control_samples = min_control,
    fpkm_threshold = fpkm_threshold,
    prevalence_fraction = prevalence_fraction
  ), by = gene_type]
  summary[, filter_id := filter_id]
  write_tsv(
    detail,
    file.path(summary_dir, paste0(filter_id, "_expression_filter.tsv.gz"))
  )
  write_tsv(
    summary,
    file.path(summary_dir, paste0(filter_id, "_expression_filter_summary.tsv"))
  )
  list(keep = keep, summary = summary)
}

run_joint_model <- function(
  counts, feature_info, keep, md_sub, disease, disease_short,
  model_variant, adjust_cell, model_id
) {
  result_path <- file.path(model_dir, paste0(model_id, "_joint_DE.tsv.gz"))
  if (file.exists(result_path) && !overwrite) {
    message_time("Skipping existing model ", model_id)
    return(fread(result_path))
  }

  md_sub <- copy(md_sub)
  setorder(md_sub, sample)
  counts_sub <- counts[keep, md_sub$sample, drop = FALSE]
  feature_sub <- feature_info[keep]
  if (nrow(counts_sub) == 0L) stop("No genes retained for ", model_id)

  prep <- prepare_coldata(md_sub, disease, adjust_cell, model_id)
  coldata <- prep$coldata
  explicit_terms <- prep$explicit_terms
  if (!identical(rownames(coldata), colnames(counts_sub))) {
    stop("Metadata/count order mismatch for ", model_id)
  }

  explicit_formula <- reformulate(c(explicit_terms, "diagnosis_binary"))
  null_formula <- if (length(explicit_terms)) {
    reformulate(explicit_terms)
  } else {
    ~1
  }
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

  sv_terms <- character()
  sva_status <- if (skip_sva) "skipped_by_option" else "not_run"
  if (!skip_sva && max_sv > 0L) {
    dat <- counts(dds, normalized = TRUE)
    dat_sva <- dat[rowMeans(dat) > 1, , drop = FALSE]
    mod <- model.matrix(explicit_formula, data = as.data.frame(colData(dds)))
    mod0 <- model.matrix(null_formula, data = as.data.frame(colData(dds)))
    available_df <- nrow(mod) - qr(mod)$rank - 2L
    n_sv_target <- max(0L, min(max_sv, available_df))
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
        if (ncol(sv) > 0L) {
          sv_terms <- paste0("SV", seq_len(ncol(sv)))
          for (i in seq_len(ncol(sv))) {
            colData(dds)[[sv_terms[[i]]]] <- sv[, i]
          }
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
  final_mm <- model.matrix(final_formula, data = as.data.frame(colData(dds)))
  if (qr(final_mm)$rank < ncol(final_mm)) {
    stop("Final model matrix is rank deficient for ", model_id)
  }
  design(dds) <- final_formula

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
  coef_name <- grep(
    "^diagnosis_binary_Disease_vs_Control$", resultsNames(dds), value = TRUE
  )
  if (length(coef_name) != 1L) {
    coef_name <- grep(
      "diagnosis_binary.*Disease", resultsNames(dds), value = TRUE
    )[1L]
  }
  if (!is.character(coef_name) || is.na(coef_name)) {
    stop("Cannot identify diagnosis coefficient for ", model_id)
  }

  res_default <- results(
    dds, name = coef_name, alpha = 0.05, independentFiltering = TRUE
  )
  res_all <- results(
    dds, name = coef_name, alpha = 0.05, independentFiltering = FALSE
  )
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
    beta_converged = mcols(dds)$betaConv
  )
  out[, `:=`(
    disease = disease,
    disease_short = disease_short,
    model_id = model_id,
    model_variant = model_variant,
    cell_adjusted = adjust_cell,
    n_case = sum(md_sub$diagnosis == disease),
    n_control = sum(md_sub$diagnosis == "Control"),
    n_total = nrow(md_sub),
    n_sv = length(sv_terms),
    sva_status = sva_status,
    size_factor_method = size_factor_method,
    design = paste(deparse(final_formula), collapse = "")
  )]

  sample_audit <- as.data.table(as.data.frame(colData(dds)))
  write_tsv(sample_audit, file.path(model_dir, paste0(model_id, "_samples.tsv")))
  write_tsv(out, result_path)
  out
}

compare_cell_models <- function(no_cell, cell, disease_short) {
  x <- merge(
    no_cell[, .(
      gene, gene_type,
      log2FC_no_cell = log2FoldChange,
      pvalue_no_cell = pvalue,
      padj_no_cell = padj_deseq2_joint
    )],
    cell[, .(
      gene, gene_type,
      log2FC_cell = log2FoldChange,
      pvalue_cell = pvalue,
      padj_cell = padj_deseq2_joint
    )],
    by = c("gene", "gene_type"),
    all = FALSE
  )
  if (nrow(x) != nrow(no_cell) || nrow(x) != nrow(cell)) {
    stop("Matched cell sensitivity models do not contain the same genes for ", disease_short)
  }
  x[, `:=`(
    sig_no_cell = !is.na(padj_no_cell) & padj_no_cell < 0.05,
    sig_cell = !is.na(padj_cell) & padj_cell < 0.05,
    same_direction = sign(log2FC_no_cell) == sign(log2FC_cell)
  )]
  write_tsv(
    x,
    file.path(
      robustness_dir,
      paste0(disease_short, "_matched_cell_sensitivity_gene_comparison.tsv.gz")
    )
  )

  summarize_one <- function(dt, type_label) {
    ok <- is.finite(dt$log2FC_no_cell) & is.finite(dt$log2FC_cell)
    sig_union <- dt$sig_no_cell | dt$sig_cell
    sig_intersection <- dt$sig_no_cell & dt$sig_cell
    data.table(
      disease_short = disease_short,
      gene_type = type_label,
      n_compared = sum(ok),
      pearson_log2FC = if (sum(ok) >= 3L) {
        cor(dt$log2FC_no_cell[ok], dt$log2FC_cell[ok], method = "pearson")
      } else NA_real_,
      spearman_log2FC = if (sum(ok) >= 3L) {
        cor(dt$log2FC_no_cell[ok], dt$log2FC_cell[ok], method = "spearman")
      } else NA_real_,
      direction_concordance = mean(dt$same_direction[ok], na.rm = TRUE),
      n_fdr_no_cell = sum(dt$sig_no_cell),
      n_fdr_cell = sum(dt$sig_cell),
      n_fdr_overlap = sum(sig_intersection),
      fdr_jaccard = if (sum(sig_union) > 0L) {
        sum(sig_intersection) / sum(sig_union)
      } else NA_real_
    )
  }
  rbind(
    summarize_one(x, "all"),
    rbindlist(lapply(unique(x$gene_type), function(gt) {
      summarize_one(x[gene_type == gt], gt)
    }))
  )
}

message_time("Reading metadata and DER-24 cell fractions")
md_all <- read_full_metadata(files$raw_metadata)
cell_fraction <- read_cell_fractions(files$cell_fraction)
md_all <- merge(md_all, cell_fraction, by = "individualID", all.x = TRUE, sort = FALSE)
cell_cols <- grep("^cell_", names(md_all), value = TRUE)
md_all[, has_cell_fraction := complete.cases(md_all[, cell_cols, with = FALSE])]

core_covariates <- c(
  "sample", "study", "diagnosis", "sex", "ageDeath", "PMI", "RIN",
  "libraryPrep", "isStranded", "platform"
)
md_all[, has_core_covariates := complete.cases(
  md_all[, core_covariates, with = FALSE]
)]
md_all[, inclusion_reason := fifelse(
  !has_core_covariates, "missing_core_covariate",
  fifelse(!has_cell_fraction, "missing_DER24_cell_fraction", "complete")
)]
write_tsv(md_all, file.path(summary_dir, "sample_inclusion.tsv"))
imputation_log <- rbindlist(list(
  md_all[ageDeath_missing == TRUE, .(
    sample, diagnosis, study, variable = "ageDeath",
    original_value = ageDeath_original,
    imputed_value = as.character(ageDeath),
    method = "study_median"
  )],
  md_all[PMI_missing == TRUE, .(
    sample, diagnosis, study, variable = "PMI",
    original_value = PMI_original,
    imputed_value = as.character(PMI),
    method = "study_median"
  )],
  md_all[sex_missing == TRUE, .(
    sample, diagnosis, study, variable = "sex",
    original_value = sex_original,
    imputed_value = sex,
    method = "explicit_Unknown_level"
  )]
), fill = TRUE)
write_tsv(imputation_log, file.path(summary_dir, "covariate_imputation_log.tsv"))

message_time("Reading and combining raw counts and FPKM matrices")
pgene_counts <- read_expression_matrix(files$pgene_count, "integer")
pcg_counts <- read_expression_matrix(files$pcg_count, "integer")
pgene_fpkm <- read_expression_matrix(files$pgene_fpkm, "double")
pcg_fpkm <- read_expression_matrix(files$pcg_fpkm, "double")

if (!identical(colnames(pgene_counts), colnames(pcg_counts)) ||
    !identical(colnames(pgene_counts), colnames(pgene_fpkm)) ||
    !identical(colnames(pgene_counts), colnames(pcg_fpkm))) {
  stop("Count and FPKM matrices have different sample columns")
}
if (!identical(rownames(pgene_counts), rownames(pgene_fpkm)) ||
    !identical(rownames(pcg_counts), rownames(pcg_fpkm))) {
  stop("Count and FPKM matrices have different gene rows")
}
if (length(intersect(rownames(pgene_counts), rownames(pcg_counts))) > 0L) {
  stop("Gene IDs overlap between pseudogene and protein-coding matrices")
}

counts <- rbind(pgene_counts, pcg_counts)
fpkm <- rbind(pgene_fpkm, pcg_fpkm)
feature_info <- data.table(
  gene = rownames(counts),
  gene_type = c(
    rep("pseudogene", nrow(pgene_counts)),
    rep("protein_coding", nrow(pcg_counts))
  )
)
rm(pgene_counts, pcg_counts, pgene_fpkm, pcg_fpkm)
invisible(gc())

if (!all(md_all$sample %in% colnames(counts))) {
  stop("Expression matrices lack metadata samples")
}

diseases_to_run <- if (only_disease == "ALL") {
  names(disease_names)
} else {
  only_disease
}

model_plan_rows <- list()
for (short in names(disease_names)) {
  disease <- disease_names[[short]]
  md_primary <- md_all[
    (
      diagnosis == "Control" |
        (diagnosis == disease & study %in% case_studies[[short]])
    ) & has_core_covariates == TRUE
  ]
  md_matched <- md_primary[has_cell_fraction == TRUE]
  for (variant in c("primary", "matched_no_cell", "cell_adjusted")) {
    z <- if (variant == "primary") md_primary else md_matched
    model_plan_rows[[length(model_plan_rows) + 1L]] <- data.table(
      disease = disease,
      disease_short = short,
      model_variant = variant,
      studies = paste(sort(unique(z$study)), collapse = ";"),
      n_case = sum(z$diagnosis == disease),
      n_control = sum(z$diagnosis == "Control"),
      n_total = nrow(z),
      cell_adjusted = variant == "cell_adjusted",
      requires_cell_complete_samples = variant != "primary"
    )
  }
}
model_plan <- rbindlist(model_plan_rows)
write_tsv(model_plan, file.path(summary_dir, "model_plan.tsv"))

if (validate_only) {
  message_time("Validation complete; no DESeq2 models were run")
  quit(save = "no", status = 0L)
}

all_results <- list()
robustness <- list()

for (short in diseases_to_run) {
  disease <- disease_names[[short]]
  md_primary <- md_all[
    (
      diagnosis == "Control" |
        (diagnosis == disease & study %in% case_studies[[short]])
    ) & has_core_covariates == TRUE
  ]
  md_matched <- md_primary[has_cell_fraction == TRUE]
  setorder(md_primary, sample)
  setorder(md_matched, sample)

  primary_filter <- make_expression_filter(
    fpkm, counts, md_primary, disease, feature_info,
    paste0("pooled_", short, "_primary")
  )
  matched_filter <- make_expression_filter(
    fpkm, counts, md_matched, disease, feature_info,
    paste0("pooled_", short, "_matched")
  )

  primary_id <- paste0("pooled_", short, "_primary_technical_sva")
  no_cell_id <- paste0("pooled_", short, "_matched_no_cell_technical_sva")
  cell_id <- paste0("pooled_", short, "_cell_adjusted_technical_sva")

  primary <- run_joint_model(
    counts, feature_info, primary_filter$keep, md_primary, disease, short,
    "primary", FALSE, primary_id
  )
  no_cell <- run_joint_model(
    counts, feature_info, matched_filter$keep, md_matched, disease, short,
    "matched_no_cell", FALSE, no_cell_id
  )
  cell <- run_joint_model(
    counts, feature_info, matched_filter$keep, md_matched, disease, short,
    "cell_adjusted", TRUE, cell_id
  )

  all_results[[primary_id]] <- primary
  all_results[[no_cell_id]] <- no_cell
  all_results[[cell_id]] <- cell
  robustness[[short]] <- compare_cell_models(no_cell, cell, short)
}

all_dt <- rbindlist(all_results, fill = TRUE)
write_tsv(all_dt, file.path(output_dir, "all_pooled_joint_DE_results.tsv.gz"))

significance_summary <- all_dt[, .(
  n_retained = .N,
  n_valid_pvalue = sum(is.finite(pvalue)),
  n_padj_nonmissing = sum(!is.na(padj_deseq2_joint)),
  n_fdr_0_05 = sum(padj_deseq2_joint < 0.05, na.rm = TRUE),
  n_up_fdr_0_05 = sum(
    padj_deseq2_joint < 0.05 & log2FoldChange > 0, na.rm = TRUE
  ),
  n_down_fdr_0_05 = sum(
    padj_deseq2_joint < 0.05 & log2FoldChange < 0, na.rm = TRUE
  )
), by = .(
  disease, disease_short, model_id, model_variant, cell_adjusted,
  gene_type, n_case, n_control, n_total, n_sv, sva_status,
  size_factor_method, design
)]
write_tsv(
  significance_summary,
  file.path(summary_dir, "significance_summary.tsv")
)
write_tsv(
  rbindlist(robustness, fill = TRUE),
  file.path(summary_dir, "cell_sensitivity_summary.tsv")
)

writeLines(capture.output(sessionInfo()), file.path(summary_dir, "sessionInfo.txt"))
message_time("All requested pooled analyses completed: ", output_dir)
