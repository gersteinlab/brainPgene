#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(ggplot2)
  library(latex2exp)
  library(ggsci)
})

base_dir <- if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else if (dir.exists("DEG")) {
  "."
} else {
  stop("Cannot locate the DEG directory. Run from the project root or DEG_across_disorders.")
}

out_dir <- file.path(base_dir, "DEG/Capstone/pc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

padj_threshold <- 0.05
log2fc_threshold <- 0.2
enrichment_fdr_threshold <- 0.1

read_de <- function(disease) {
  read.table(
    file.path(out_dir, "raw", paste0(disease, "_DE.txt")),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

select_directional_degs <- function(data, direction) {
  if (direction == "upregulated") {
    data %>%
      filter(
        !is.na(padj),
        padj < padj_threshold,
        log2FoldChange > log2fc_threshold
      )
  } else if (direction == "downregulated") {
    data %>%
      filter(
        !is.na(padj),
        padj < padj_threshold,
        log2FoldChange < -log2fc_threshold
      )
  } else {
    stop("Unknown direction: ", direction)
  }
}

run_go_enrichment <- function(data, direction, disease) {
  degs <- select_directional_degs(data, direction)

  ego <- enrichGO(
    gene = unique(degs$gene),
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    minGSSize = 3,
    pvalueCutoff = enrichment_fdr_threshold,
    keyType = "ENSEMBL",
    readable = TRUE
  )

  result <- as.data.frame(ego)
  if (nrow(result) == 0) {
    return(list(
      enrichment = data.frame(),
      gene_count = data.frame(
        Disease = disease,
        Type = tools::toTitleCase(direction),
        n_DEG = nrow(degs)
      )
    ))
  }

  simplified <- as.data.frame(clusterProfiler::simplify(ego))
  simplified <- simplified %>%
    filter(!is.na(p.adjust), p.adjust < enrichment_fdr_threshold) %>%
    mutate(
      Disease = disease,
      Type = tools::toTitleCase(direction),
      n_DEG = nrow(degs)
    )

  list(
    enrichment = simplified,
    gene_count = data.frame(
      Disease = disease,
      Type = tools::toTitleCase(direction),
      n_DEG = nrow(degs)
    )
  )
}

de_tables <- list(
  ASD = read_de("ASD"),
  BD = read_de("BD"),
  SCZ = read_de("SCZ")
)

go_runs <- unlist(
  lapply(names(de_tables), function(disease) {
    lapply(c("upregulated", "downregulated"), function(direction) {
      run_go_enrichment(de_tables[[disease]], direction, disease)
    })
  }),
  recursive = FALSE
)

go_all <- bind_rows(lapply(go_runs, `[[`, "enrichment"))
go_gene_counts <- bind_rows(lapply(go_runs, `[[`, "gene_count"))

if (nrow(go_all) == 0) {
  stop("No GO biological-process enrichments passed BH-adjusted P < 0.1.")
}

go_all <- go_all %>%
  mutate(
    Disease = factor(Disease, levels = c("ASD", "BD", "SCZ")),
    Type = factor(Type, levels = c("Upregulated", "Downregulated"))
  ) %>%
  arrange(Disease, Type, p.adjust)

go_top <- go_all %>%
  group_by(Disease, Type) %>%
  slice_min(order_by = p.adjust, n = 7, with_ties = FALSE) %>%
  ungroup()

write.table(
  go_all,
  file.path(out_dir, "S18_GO_enrichment_all_log2FC_direction.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  go_top,
  file.path(out_dir, "S18_GO_enrichment_top7_log2FC_direction.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  go_gene_counts,
  file.path(out_dir, "S18_directional_DEG_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

x_upper <- max(
  8,
  ceiling(max(-log10(pmax(go_top$p.adjust, .Machine$double.xmin)), na.rm = TRUE))
)

p_go <- ggplot(
  go_top,
  aes(x = -log10(pmax(p.adjust, .Machine$double.xmin)), y = Description)
) +
  geom_point(aes(size = Count, color = Disease)) +
  geom_vline(xintercept = 1, linetype = "dotted") +
  xlab(TeX("$-\\log_{10}FDR$")) +
  ylab(NULL) +
  theme_bw(base_size = 12) +
  scale_color_manual(
    values = c(
      ASD = "#8E63CECC",
      BD = "#E69F00CC",
      SCZ = "#009E73CC"
    )
  ) +
  facet_grid(~ Type) +
  scale_x_continuous(limits = c(0, x_upper)) +
  theme(axis.text = element_text(color = "black"))

ggsave(
  file.path(out_dir, "BP_enrichment.pdf"),
  p_go,
  width = 12,
  height = 10,
  device = cairo_pdf
)
ggsave(
  file.path(out_dir, "BP_enrichment.png"),
  p_go,
  width = 12,
  height = 10,
  dpi = 300
)

message("Updated S18 outputs written to ", out_dir)
