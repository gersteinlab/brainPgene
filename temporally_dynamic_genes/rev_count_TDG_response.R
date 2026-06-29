suppressPackageStartupMessages({ library(dplyr) })
setwd("/Users/yzjiang/Desktop/brain_pgene")
regions <- c("DFC","MFC","OFC","VFC","M1C","IPC","S1C","A1C",
             "ITC","STC","V1C","AMY","HIP","STR","CBC","MD")

count_one <- function(rds, expr_path, label) {
  obj <- readRDS(rds)
  used_regions <- intersect(regions, names(obj))
  obj <- sapply(used_regions, function(x) rownames(obj[[x]]), simplify = FALSE)
  td_genes <- unique(unlist(obj))
  hdr <- readLines(expr_path, n = 1)
  expr_rows <- length(readLines(expr_path)) - 1L
  n_total <- expr_rows
  cat(sprintf("[%s] universe = %d, TD = %d (%.1f%%), Non-TD = %d (%.1f%%)\n",
              label, n_total,
              length(td_genes), length(td_genes)/n_total*100,
              n_total - length(td_genes), (n_total - length(td_genes))/n_total*100))
}

count_one("temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds",
          "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
          "human / pgene")
count_one("temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds",
          "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
          "human / protein-coding")
count_one("temporal_dynamic_expression/macaque/pgene_temporallyDynamicGene.rds",
          "quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv",
          "macaque / pgene")
count_one("temporal_dynamic_expression/macaque/protein_coding_temporallyDynamicGene.rds",
          "quantification/NHP_macaque/pc_expression_NHP_macaque.tsv",
          "macaque / protein-coding")
