suppressPackageStartupMessages({ library(dplyr) })
setwd("/Users/yzjiang/Desktop/brain_pgene")

regions <- c("DFC","MFC","OFC","VFC","M1C","IPC","S1C","A1C",
             "ITC","STC","V1C","AMY","HIP","STR","CBC","MD")

verify <- function(rds_path, expr_path, label) {
  pgene <- readRDS(rds_path)
  pgene <- sapply(regions, function(x) rownames(pgene[[x]]),
                  simplify = FALSE, USE.NAMES = TRUE)
  TDGs <- unlist(pgene, use.names = FALSE) %>% unique()
  binaryDf <- data.frame(matrix(ncol = length(regions), nrow = length(TDGs)),
                          row.names = TDGs)
  colnames(binaryDf) <- regions
  for (i in seq_along(regions)) {
    binaryDf[, i] <- rownames(binaryDf) %in% pgene[[regions[i]]]
  }
  binaryDf_mat <- apply(binaryDf, c(1, 2), as.integer) %>% as.matrix()
  expr <- read.table(expr_path, header = TRUE, row.names = 1,
                      sep = "\t", check.names = FALSE)
  universe <- nrow(expr)
  td_total <- nrow(binaryDf_mat)
  td_one <- sum(rowSums(binaryDf_mat) == 1)
  td_multi <- sum(rowSums(binaryDf_mat) >= 2)
  non_td <- universe - td_total
  cat(sprintf("=== %s ===\n", label))
  cat(sprintf("  Universe (rows of expr matrix) : %d\n", universe))
  cat(sprintf("  TD in any region (unique)      : %d (%.1f%%)\n",
              td_total, td_total/universe*100))
  cat(sprintf("    -> TD in 1 region            : %d (%.1f%%)\n",
              td_one, td_one/universe*100))
  cat(sprintf("    -> TD in >1 regions          : %d (%.1f%%)\n",
              td_multi, td_multi/universe*100))
  cat(sprintf("  Non-TD                          : %d (%.1f%%)\n",
              non_td, non_td/universe*100))
  cat(sprintf("  Sanity check sum                : %d\n",
              td_one + td_multi + non_td))
  cat("\n")
}

verify("temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds",
       "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
       "human / pseudogene")
verify("temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds",
       "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
       "human / protein-coding")

cat("=== Reading existing pgene_TDG_nonTDG.txt directly ===\n")
file_pg <- read.table("temporal_dynamic_expression/human/pgene_TDG_nonTDG.txt",
                       header = TRUE, sep = "\t")
print(table(file_pg$Type))
cat("Total in file:", nrow(file_pg), "\n\n")

cat("=== Reading existing pc_TDG_nonTDG.txt directly ===\n")
file_pc <- read.table("temporal_dynamic_expression/human/pc_TDG_nonTDG.txt",
                       header = TRUE, sep = "\t")
print(table(file_pc$Type))
cat("Total in file:", nrow(file_pc), "\n")
