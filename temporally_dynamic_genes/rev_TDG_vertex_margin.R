# REF1.10b: Per-gene vertex margin -- a deterministic per-gene
# "confidence" score for the four-category temporal-pattern assignment.
#
# The classifier:
#   axis = -betaTime / (2 * betaTime2)
#   sign(betaTime2) decides U vs Inverted-U; the position of axis vs
#   [tmin, tmax] decides whether the parabola's vertex falls inside the
#   observed time range (-> U / Inv-U) or outside (-> Rising / Falling).
#   Category boundaries therefore live at axis = tmin and axis = tmax.
#
# We define
#   margin_raw  = distance from axis to the nearest category boundary
#   margin_norm = margin_raw / (tmax - tmin)
#
# Genes with margin_norm ~ 0 are borderline: a small change in the
# fitted coefficients would re-classify them. Genes with large margin
# are unambiguous. This is computed directly from the fitted model --
# no parameter tuning, no randomness -- consistent with the
# deterministic nature of the assignment.

suppressPackageStartupMessages({
  library(dplyr)
  library(maSigPro)
})
setwd("/Users/yzjiang/Desktop/brain_pgene")

OUT_DIR <- "temporal_dynamic_expression/parameter_sensitivity"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Classifier (identical to TDG_human.R) ----
assignTemporalGeneType <- function(df, min, max) {
  df <- df %>% mutate(axis = ifelse(betaTime2 == 0, NA, -betaTime / (2 * betaTime2)))
  types <- character(nrow(df))
  for (i in seq_len(nrow(df))) {
    if (is.na(df$axis[i])) {
      types[i] <- ifelse(df$betaTime[i] > 0, "Rising", "Falling")
    } else if (df$betaTime2[i] > 0) {
      types[i] <- ifelse(df$axis[i] <= min, "Rising",
                  ifelse(df$axis[i] >= max, "Falling", "U-shaped"))
    } else {
      types[i] <- ifelse(df$axis[i] <= min, "Falling",
                  ifelse(df$axis[i] >= max, "Rising", "Inverted U-shaped"))
    }
  }
  df %>% mutate(type = types)
}

add_vertex_margin <- function(df, tmin, tmax) {
  span <- tmax - tmin
  df %>%
    mutate(
      margin_raw = case_when(
        is.na(axis)                 ~ NA_real_,
        axis >= tmin & axis <= tmax ~ pmin(axis - tmin, tmax - axis),
        axis <  tmin                ~ tmin - axis,
        axis >  tmax                ~ axis - tmax
      ),
      margin_norm = margin_raw / span
    )
}

# ---- Per-region: run pipeline at default (Q = 0.05, r2 = 0.3) ----
margin_for_region <- function(expr_matrix, edesign_table, tissue,
                              Q = 0.05, rsq = 0.3) {
  expr <- expr_matrix %>% dplyr::select(ends_with(tissue))
  edesign <- edesign_table %>%
    filter(.data[[tissue]] == 1) %>%
    select(specimenID, Time, Replicate, all_of(tissue)) %>%
    mutate(Time = log2(Time))
  rownames(edesign) <- edesign$specimenID
  edesign <- edesign %>% select(-specimenID)
  if (nrow(edesign) < 8) return(NULL)

  d <- make.design.matrix(edesign, degree = 2)
  fit <- p.vector(expr, d, Q = Q, MT.adjust = "BH", counts = FALSE)
  tstep <- T.fit(fit, step.method = "two.ways.backward")
  sigs <- get.siggenes(tstep, rsq = rsq, vars = "all")
  if (is.null(sigs$sig.genes$coefficients) ||
      nrow(sigs$sig.genes$coefficients) == 0) return(NULL)

  tmin <- min(edesign$Time); tmax <- max(edesign$Time)
  res  <- sigs$sig.genes$coefficients
  df   <- assignTemporalGeneType(res, tmin, tmax)
  df   <- add_vertex_margin(df, tmin, tmax)
  df$gene_id <- rownames(res)
  df$region  <- tissue
  df$tmin    <- tmin
  df$tmax    <- tmax
  df %>% select(region, gene_id, betaTime, betaTime2, axis,
                type, margin_raw, margin_norm, tmin, tmax)
}

# ---- Driver ----
run_margin <- function(species_label, expr_path, meta_path, edesign_path,
                       tissue_path, out_prefix) {
  cat(sprintf("\n========== %s ==========\n", species_label))
  expr <- read.table(expr_path, header = TRUE, sep = "\t",
                     row.names = 1, check.names = FALSE)
  meta <- read.csv(meta_path)
  edesign <- read.table(edesign_path, sep = "\t", header = TRUE)
  edesign <- edesign[edesign$specimenID %in% meta$specimenID, ]
  tissue_meta <- read.csv(tissue_path) %>% filter(sampleNum > 10)
  regions <- tissue_meta$tissue

  all_res <- list()
  for (tissue in regions) {
    cat(sprintf("[%s] %s : ", species_label, tissue))
    t0 <- Sys.time()
    res <- tryCatch(
      margin_for_region(expr, edesign, tissue),
      error = function(e) { cat("ERR:", conditionMessage(e), " "); NULL }
    )
    if (!is.null(res)) all_res[[tissue]] <- res
    cat(sprintf("done (%.1f sec, %d genes)\n",
                as.numeric(Sys.time() - t0, units = "secs"),
                if (is.null(res)) 0L else nrow(res)))
  }

  out <- bind_rows(all_res)
  outfile <- file.path(OUT_DIR, paste0(out_prefix, "_margin.tsv"))
  write.table(out, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Saved: %s (%d rows)\n", outfile, nrow(out)))
  invisible(out)
}

# Human pseudogenes
hs_pgene <- run_margin(
  "HUMAN PSEUDOGENE",
  "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
  "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv",
  "metadata/BrainSpan/edesign_RNAseq_bam_BrainSpan.txt",
  "metadata/BrainSpan/tissue_group.csv",
  "human_pgene"
)

# Human protein-coding
hs_pc <- run_margin(
  "HUMAN PROTEIN-CODING",
  "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
  "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv",
  "metadata/BrainSpan/edesign_RNAseq_bam_BrainSpan.txt",
  "metadata/BrainSpan/tissue_group.csv",
  "human_pc"
)

cat("\n==================== DONE ====================\n")
