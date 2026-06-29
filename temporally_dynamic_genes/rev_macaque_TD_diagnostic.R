suppressPackageStartupMessages({ library(dplyr) })
setwd("/Users/yzjiang/Desktop/brain_pgene")

hs_pgene <- read.table("quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
                        header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
mq_pgene <- read.table("quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv",
                        header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
hs_pc <- read.table("quantification/BrainSpan/pc_expression_BrainSpan.tsv",
                     header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
mq_pc <- read.table("quantification/NHP_macaque/pc_expression_NHP_macaque.tsv",
                     header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

cat("=== Expression matrix dimensions ===\n")
cat("Human   pgene :", nrow(hs_pgene), "genes x", ncol(hs_pgene), "samples\n")
cat("Macaque pgene :", nrow(mq_pgene), "genes x", ncol(mq_pgene), "samples\n")
cat("Human   pc    :", nrow(hs_pc), "genes x", ncol(hs_pc), "samples\n")
cat("Macaque pc    :", nrow(mq_pc), "genes x", ncol(mq_pc), "samples\n\n")

mat_summary <- function(mat, label) {
  m <- as.matrix(mat)
  cat(sprintf("[%s]\n", label))
  cat("  median FPKM (all entries):", round(median(m), 4), "\n")
  cat("  fraction of entries > 0.5 FPKM :", round(mean(m > 0.5), 3), "\n")
  cat("  fraction of entries > 1   FPKM :", round(mean(m > 1.0), 3), "\n")
  cat("  median fraction-of-samples-with-FPKM>0.5 per gene:",
      round(median(rowMeans(m > 0.5)), 3), "\n")
}

mat_summary(hs_pgene, "Human pgene")
mat_summary(mq_pgene, "Macaque pgene")
mat_summary(hs_pc,    "Human pc")
mat_summary(mq_pc,    "Macaque pc")

cat("\n=== Conclusion ===\n")
cat("Per-region samples (median): human ~33, macaque ~27\n")
cat("Universe pgene             : human 4065, macaque 3174\n")
