suppressPackageStartupMessages({
  library(dplyr)
})

OUT_DIR <- "DEG_across_disorders/DEG/Capstone/cross_disorder_overlap"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

read_de <- function(path) {
  read.table(path, header = TRUE, sep = "\t",
             stringsAsFactors = FALSE, quote = "", check.names = FALSE)
}

# Test parameters used for Figure 5B and the associated overlap tests.
PADJ <- 0.05

# ----- helper: split DE table into up/down DE gene sets -----
split_dirsig <- function(df, padj_threshold = PADJ, log2fc_threshold = 0) {
  df_sig <- df %>%
    filter(
      !is.na(padj),
      !is.na(log2FoldChange),
      padj < .env$padj_threshold
    )

  list(
    up = df_sig %>%
      filter(log2FoldChange > .env$log2fc_threshold) %>%
      pull(gene) %>%
      unique(),
    down = df_sig %>%
      filter(log2FoldChange < -.env$log2fc_threshold) %>%
      pull(gene) %>%
      unique()
  )
}

# ----- helper: 3-way overlap test by permutation -----
# Universe = genes tested in all 3 disorders.
# Each disorder gets a random subset of size = observed |DE_i| from universe.
# Repeat B times; compare observed |A∩B∩C| to null distribution.
perm3 <- function(universe, A, B, C, B_perm = 10000, seed = 42) {
  set.seed(seed)
  A <- intersect(A, universe); B <- intersect(B, universe); C <- intersect(C, universe)
  obs <- length(Reduce(intersect, list(A, B, C)))
  null <- replicate(B_perm, {
    a <- sample(universe, length(A))
    b <- sample(universe, length(B))
    c <- sample(universe, length(C))
    length(Reduce(intersect, list(a, b, c)))
  })
  p <- (sum(null >= obs) + 1) / (B_perm + 1)
  list(observed = obs, expected = mean(null), null_sd = sd(null),
       p_value = p, n_universe = length(universe),
       n_A = length(A), n_B = length(B), n_C = length(C))
}

# ----- pairwise Fisher exact for 2-way overlap -----
pair_fisher <- function(universe, X, Y) {
  X <- intersect(X, universe); Y <- intersect(Y, universe)
  in_both <- length(intersect(X, Y))
  in_X    <- length(setdiff(X, Y))
  in_Y    <- length(setdiff(Y, X))
  in_neither <- length(universe) - in_both - in_X - in_Y
  m <- matrix(c(in_both, in_X, in_Y, in_neither), nrow = 2,
              dimnames = list(c("inX","notX"), c("inY","notY")))
  ft <- fisher.test(m, alternative = "greater")
  data.frame(n_X = length(X), n_Y = length(Y),
             overlap = in_both,
             expected = length(X) * length(Y) / length(universe),
             OR = unname(ft$estimate), p = ft$p.value)
}

# ----- run for both gene types and collect tidy data frames -----
run_for <- function(label, gene_type, asd_path, bd_path, scz_path,
                    log2fc_threshold) {
  asd <- read_de(asd_path); bd <- read_de(bd_path); scz <- read_de(scz_path)
  universe <- Reduce(intersect, list(asd$gene, bd$gene, scz$gene))

  asd_s <- split_dirsig(asd, log2fc_threshold = log2fc_threshold)
  bd_s <- split_dirsig(bd, log2fc_threshold = log2fc_threshold)
  scz_s <- split_dirsig(scz, log2fc_threshold = log2fc_threshold)

  cat(sprintf("\n========== %s ==========\n", label))
  cat(sprintf("Universe (tested in all 3 disorders) = %d\n", length(universe)))
  cat(sprintf(
    "DEG definition: padj < %.2f and |log2FC| > %.1f; direction = sign(log2FC)\n",
    PADJ, log2fc_threshold
  ))
  cat(sprintf("Significant up:   ASD=%d  BD=%d  SCZ=%d\n",
              length(asd_s$up),  length(bd_s$up),  length(scz_s$up)))
  cat(sprintf("Significant down: ASD=%d  BD=%d  SCZ=%d\n",
              length(asd_s$down), length(bd_s$down), length(scz_s$down)))

  # 3-way permutation
  three_way <- lapply(c("up","down"), function(dir) {
    r <- perm3(universe, asd_s[[dir]], bd_s[[dir]], scz_s[[dir]])
    data.frame(gene_type   = gene_type,
               direction   = dir,
               n_universe  = r$n_universe,
               n_ASD       = r$n_A,
               n_BD        = r$n_B,
               n_SCZ       = r$n_C,
               observed    = r$observed,
               expected    = round(r$expected, 3),
               null_sd     = round(r$null_sd, 3),
               empirical_p = signif(r$p_value, 4))
  }) %>% bind_rows()

  cat("\n-- 3-way overlap permutation test (10,000 perm) --\n")
  for (i in seq_len(nrow(three_way))) {
    cat(sprintf("  %s: observed=%d  expected=%.2f (sd=%.2f)  empirical P=%.4g\n",
                three_way$direction[i], three_way$observed[i],
                three_way$expected[i], three_way$null_sd[i], three_way$empirical_p[i]))
  }

  # Pairwise Fisher
  pair_rows <- lapply(c("up","down"), function(dir) {
    pairs <- list(c("ASD","BD"), c("ASD","SCZ"), c("BD","SCZ"))
    sets  <- list(ASD=asd_s[[dir]], BD=bd_s[[dir]], SCZ=scz_s[[dir]])
    lapply(pairs, function(p) {
      f <- pair_fisher(universe, sets[[p[1]]], sets[[p[2]]])
      data.frame(gene_type   = gene_type,
                 direction   = dir,
                 disorder_X  = p[1], disorder_Y = p[2],
                 n_X         = f$n_X, n_Y = f$n_Y,
                 overlap     = f$overlap,
                 expected    = round(f$expected, 3),
                 OR          = round(f$OR, 3),
                 p           = signif(f$p, 4))
    }) %>% bind_rows()
  }) %>% bind_rows()

  cat("\n-- Pairwise Fisher exact (one-sided, greater) --\n")
  for (i in seq_len(nrow(pair_rows))) {
    cat(sprintf("  %s: %s vs %s  |X|=%d |Y|=%d  obs=%d  exp=%.2f  OR=%.2f  P=%.4g\n",
                pair_rows$direction[i], pair_rows$disorder_X[i], pair_rows$disorder_Y[i],
                pair_rows$n_X[i], pair_rows$n_Y[i], pair_rows$overlap[i],
                pair_rows$expected[i], pair_rows$OR[i], pair_rows$p[i]))
  }

  list(three_way = three_way, pairwise = pair_rows)
}

pgene_res <- run_for("PSEUDOGENES", "pseudogene",
                     "DEG_across_disorders/DEG/Capstone/pgene/raw/ASD_DE.txt",
                     "DEG_across_disorders/DEG/Capstone/pgene/raw/BD_DE.txt",
                     "DEG_across_disorders/DEG/Capstone/pgene/raw/SCZ_DE.txt",
                     log2fc_threshold = 0)

pc_res <- run_for("PROTEIN-CODING GENES", "PCG",
                  "DEG_across_disorders/DEG/Capstone/pc/raw/ASD_DE.txt",
                  "DEG_across_disorders/DEG/Capstone/pc/raw/BD_DE.txt",
                  "DEG_across_disorders/DEG/Capstone/pc/raw/SCZ_DE.txt",
                  log2fc_threshold = 0.2)

# ----- write TSVs -----
three_way_all <- bind_rows(pgene_res$three_way, pc_res$three_way)
pairwise_all  <- bind_rows(pgene_res$pairwise,  pc_res$pairwise)

write.table(pgene_res$three_way,
            file.path(OUT_DIR, "pseudogene_3way_perm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pgene_res$pairwise,
            file.path(OUT_DIR, "pseudogene_pairwise_fisher.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pc_res$three_way,
            file.path(OUT_DIR, "PCG_3way_perm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pc_res$pairwise,
            file.path(OUT_DIR, "PCG_pairwise_fisher.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(three_way_all,
            file.path(OUT_DIR, "summary_3way_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pairwise_all,
            file.path(OUT_DIR, "summary_pairwise_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("\nSaved 6 TSV files to: %s/\n", OUT_DIR))
