#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(eulerr)
})

base_dir <- if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else if (dir.exists("DEG")) {
  "."
} else {
  stop("Cannot locate the DEG directory. Run from the project root or DEG_across_disorders.")
}

read_de <- function(gene_class, disease_short) {
  subdir <- if (gene_class == "Pseudogene") "pgene" else "pc"
  read.table(
    file.path(
      base_dir,
      "DEG/Capstone",
      subdir,
      "raw",
      paste0(disease_short, "_DE.txt")
    ),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

ASD_p <- read_de("Pseudogene", "ASD")
BD_p <- read_de("Pseudogene", "BD")
SCZ_p <- read_de("Pseudogene", "SCZ")
ASD <- read_de("Protein-coding gene", "ASD")
BD <- read_de("Protein-coding gene", "BD")
SCZ <- read_de("Protein-coding gene", "SCZ")

plot_triple_venn <- function(
  data,
  type,
  padj_threshold = 0.05,
  log2FC_threshold = 0
) {
  select_direction <- function(df) {
    df <- as.data.frame(df) %>%
      filter(
        !is.na(padj),
        !is.na(log2FoldChange),
        padj < padj_threshold
      )

    if (type == "upregulated") {
      df <- df %>% filter(log2FoldChange > log2FC_threshold)
    } else if (type == "downregulated") {
      df <- df %>% filter(log2FoldChange < -log2FC_threshold)
    } else {
      stop("Unknown direction: ", type)
    }

    unique(df$gene)
  }

  ASD_set <- select_direction(data[[1]])
  BD_set <- select_direction(data[[2]])
  SCZ_set <- select_direction(data[[3]])
  abc <- Reduce(intersect, list(ASD_set, BD_set, SCZ_set))

  # eulerr expects mutually exclusive region counts in this input form.
  model <- euler(c(
    "ASD" = length(setdiff(ASD_set, union(BD_set, SCZ_set))),
    "BD" = length(setdiff(BD_set, union(ASD_set, SCZ_set))),
    "SCZ" = length(setdiff(SCZ_set, union(ASD_set, BD_set))),
    "ASD&BD" = length(setdiff(intersect(ASD_set, BD_set), SCZ_set)),
    "ASD&SCZ" = length(setdiff(intersect(ASD_set, SCZ_set), BD_set)),
    "BD&SCZ" = length(setdiff(intersect(BD_set, SCZ_set), ASD_set)),
    "ASD&BD&SCZ" = length(abc)
  ))

  plot(
    model,
    quantities = TRUE,
    labels = c("ASD", "BD", "SCZ"),
    fills = list(
      fill = c("#8E63CECC", "#E69F00CC", "#009E73CC"),
      alpha = 0.82
    ),
    edges = list(col = "grey20"),
    lty = 1,
    main = tools::toTitleCase(type)
  )
}

pc_out <- file.path(base_dir, "DEG/Capstone/pc")
pgene_out <- file.path(base_dir, "DEG/Capstone/pgene")

DE_pc_count <- lapply(seq(0, 1, 0.001), function(x) {
  rbind(ASD, BD, SCZ) %>%
    filter(abs(log2FoldChange) > x, padj < 0.05) %>%
    summarise(n = n()) %>%
    pull()
})
pdf(file.path(pc_out, "log2FC_threshold.pdf"), width = 5, height = 5)
plot(
  x = seq(0, 1, 0.001),
  y = DE_pc_count,
  xlab = "log2FC",
  ylab = "Number of DE genes",
  main = "Protein-coding gene",
  pch = 16
)
abline(v = 0.2, col = "red")
dev.off()

DE_pgene_count <- lapply(seq(0, 1, 0.001), function(x) {
  rbind(ASD_p, BD_p, SCZ_p) %>%
    filter(abs(log2FoldChange) > x, padj < 0.05) %>%
    summarise(n = n()) %>%
    pull()
})
pdf(file.path(pgene_out, "log2FC_threshold.pdf"), width = 5, height = 5)
plot(
  x = seq(0, 1, 0.001),
  y = DE_pgene_count,
  xlab = "log2FC",
  ylab = "Number of DE genes",
  main = "Pseudogene",
  pch = 16
)
dev.off()

pdf(file.path(pgene_out, "pgene_upregulated.pdf"), width = 5, height = 5)
plot_triple_venn(
  list(ASD_p, BD_p, SCZ_p),
  type = "upregulated",
  log2FC_threshold = 0
)
dev.off()

pdf(file.path(pgene_out, "pgene_downregulated.pdf"), width = 5, height = 5)
plot_triple_venn(
  list(ASD_p, BD_p, SCZ_p),
  type = "downregulated",
  log2FC_threshold = 0
)
dev.off()

pdf(file.path(pc_out, "pc_upregulated.pdf"), width = 5, height = 5)
plot_triple_venn(
  list(ASD, BD, SCZ),
  type = "upregulated",
  log2FC_threshold = 0.2
)
dev.off()

pdf(file.path(pc_out, "pc_downregulated.pdf"), width = 5, height = 5)
plot_triple_venn(
  list(ASD, BD, SCZ),
  type = "downregulated",
  log2FC_threshold = 0.2
)
dev.off()
