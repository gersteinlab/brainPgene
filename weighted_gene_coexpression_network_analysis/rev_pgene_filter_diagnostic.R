suppressPackageStartupMessages({ library(dplyr) })
setwd("/Users/yzjiang/Desktop/brain_pgene")

hs_p <- read.table("quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
                    header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
mm_p <- read.table("quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv",
                    header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

cat("=== Pseudogene WGCNA inclusion ===\n")
cat(sprintf("Human  : universe = %d ; passed (FPKM>0.5 in >=200 of 603 samples) = %d (%.1f%% included, %.1f%% excluded)\n",
            nrow(hs_p),
            sum(rowSums(hs_p > 0.5) >= 200),
            sum(rowSums(hs_p > 0.5) >= 200)/nrow(hs_p)*100,
            100 - sum(rowSums(hs_p > 0.5) >= 200)/nrow(hs_p)*100))
cat(sprintf("Macaque: universe = %d ; passed (FPKM>0.5 in >=100 of 430 samples) = %d (%.1f%% included, %.1f%% excluded)\n",
            nrow(mm_p),
            sum(rowSums(mm_p > 0.5) >= 100),
            sum(rowSums(mm_p > 0.5) >= 100)/nrow(mm_p)*100,
            100 - sum(rowSums(mm_p > 0.5) >= 100)/nrow(mm_p)*100))

cat("\n=== Threshold equivalence ===\n")
cat(sprintf("Human threshold  : 200/603 = %.1f%% of samples must show FPKM > 0.5\n", 200/603*100))
cat(sprintf("Macaque threshold: 100/430 = %.1f%% of samples must show FPKM > 0.5\n", 100/430*100))

cat("\n=== Pseudogene detection rate distribution ===\n")
cat(sprintf("Human  : median fraction-of-samples-with-FPKM>0.5 per gene = %.3f\n",
            median(rowMeans(hs_p > 0.5))))
cat(sprintf("Macaque: median fraction-of-samples-with-FPKM>0.5 per gene = %.3f\n",
            median(rowMeans(mm_p > 0.5))))
