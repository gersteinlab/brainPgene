# REF1.10: Parameter sensitivity of temporally dynamic (TD) gene classification
# Vary rsq in {0.2, 0.3, 0.4, 0.5} while holding Q = 0.05 (BH-adjusted).
# For each (region, rsq), report:
#   - number of TD genes (n_TD)
#   - count and proportion of each category (Rising, Falling, U-shaped, Inverted U-shaped)
#
# Efficiency: maSigPro p.vector + T.fit are run ONCE per region; get.siggenes()
# is called with each rsq value (cheap re-filter).

suppressPackageStartupMessages({
  library(dplyr)
  library(maSigPro)
  library(tidyr)
})
setwd("/Users/yzjiang/Desktop/brain_pgene")

OUT_DIR <- "temporal_dynamic_expression/parameter_sensitivity"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ----- Reuse classification logic from TDG_human.R -----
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

# ----- Run TD pipeline once, then filter at multiple rsq -----
TD_sweep <- function(expr_matrix, edesign_table, tissue, rsq_grid, Q = 0.05) {
  expr <- expr_matrix %>% dplyr::select(ends_with(tissue))
  edesign <- edesign_table %>%
    filter(.data[[tissue]] == 1) %>%
    select(specimenID, Time, Replicate, all_of(tissue)) %>%
    mutate(Time = log2(Time))
  rownames(edesign) <- edesign$specimenID
  edesign <- edesign %>% select(-specimenID)

  if (nrow(edesign) < 8) {
    return(NULL)  # too few samples
  }

  d <- make.design.matrix(edesign, degree = 2)
  fit <- p.vector(expr, d, Q = Q, MT.adjust = "BH", counts = FALSE)
  tstep <- T.fit(fit, step.method = "two.ways.backward")

  tmin <- min(edesign$Time); tmax <- max(edesign$Time)

  results <- lapply(rsq_grid, function(r) {
    sigs <- tryCatch(get.siggenes(tstep, rsq = r, vars = "all"),
                     error = function(e) NULL)
    if (is.null(sigs) || is.null(sigs$sig.genes$coefficients) ||
        nrow(sigs$sig.genes$coefficients) == 0) {
      return(data.frame(rsq = r, n_TD = 0,
                        Rising = 0, Falling = 0,
                        `U-shaped` = 0, `Inverted U-shaped` = 0,
                        check.names = FALSE))
    }
    res <- sigs$sig.genes$coefficients
    df  <- assignTemporalGeneType(res, tmin, tmax)
    tab <- table(factor(df$type,
                        levels = c("Rising", "Falling", "U-shaped", "Inverted U-shaped")))
    data.frame(rsq = r, n_TD = sum(tab),
               Rising = as.integer(tab["Rising"]),
               Falling = as.integer(tab["Falling"]),
               `U-shaped` = as.integer(tab["U-shaped"]),
               `Inverted U-shaped` = as.integer(tab["Inverted U-shaped"]),
               check.names = FALSE)
  })
  bind_rows(results) %>% mutate(region = tissue) %>%
    select(region, rsq, n_TD, Rising, Falling, `U-shaped`, `Inverted U-shaped`)
}

# ----- Driver -----
run_sensitivity <- function(species_label, expr_path, meta_path, edesign_path,
                            tissue_path, rsq_grid, out_prefix) {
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
    cat(sprintf("[%s] %s ... ", species_label, tissue))
    t0 <- Sys.time()
    res <- tryCatch(
      TD_sweep(expr, edesign, tissue, rsq_grid),
      error = function(e) { cat(" ERROR:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(res)) {
      all_res[[tissue]] <- res
      cat(sprintf("done (%.1f sec)\n", as.numeric(Sys.time() - t0, units = "secs")))
    }
  }
  out <- bind_rows(all_res)
  outfile <- file.path(OUT_DIR, paste0(out_prefix, ".tsv"))
  write.table(out, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Saved: %s (%d rows)\n", outfile, nrow(out)))
  invisible(out)
}

rsq_grid <- c(0.2, 0.3, 0.4, 0.5)

# Human pseudogenes
hs_pgene <- run_sensitivity(
  "HUMAN PSEUDOGENE",
  "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
  "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv",
  "metadata/BrainSpan/edesign_RNAseq_bam_BrainSpan.txt",
  "metadata/BrainSpan/tissue_group.csv",
  rsq_grid, "human_pgene_sensitivity"
)

# Human protein-coding (slower)
hs_pc <- run_sensitivity(
  "HUMAN PROTEIN-CODING",
  "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
  "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv",
  "metadata/BrainSpan/edesign_RNAseq_bam_BrainSpan.txt",
  "metadata/BrainSpan/tissue_group.csv",
  rsq_grid, "human_pc_sensitivity"
)

cat("\n==================== DONE ====================\n")
