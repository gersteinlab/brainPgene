#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(ggplot2)
  library(latex2exp)
  library(ggsci)
  library(readxl)
  library(tidyr)
})

base_dir <- if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else if (dir.exists("DEG")) {
  "."
} else {
  stop("Cannot locate the DEG directory. Run from the project root or DEG_across_disorders.")
}

out_dir <- file.path(base_dir, "DEG/Capstone/pc")
marker_file <- file.path(base_dir, "Cell_marker_Human.xlsx")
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

cell_marker_data <- read_excel(marker_file)
cells <- cell_marker_data %>%
  select(cell_name, GeneID) %>%
  mutate(geneID = strsplit(as.character(GeneID), ", ")) %>%
  unnest(geneID) %>%
  filter(!is.na(geneID), geneID != "")

run_cell_enrichment <- function(data, direction, disease) {
  degs <- select_directional_degs(data, direction)
  mappings <- bitr(
    unique(degs$gene),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  entrez_ids <- unique(na.omit(mappings$ENTREZID))

  result <- enricher(
    entrez_ids,
    TERM2GENE = cells,
    pAdjustMethod = "BH",
    pvalueCutoff = enrichment_fdr_threshold
  )

  if (is.null(result)) {
    enrichment <- data.frame()
  } else {
    enrichment <- as.data.frame(result) %>%
      filter(!is.na(p.adjust), p.adjust < enrichment_fdr_threshold) %>%
      mutate(
        Disease = disease,
        Type = tools::toTitleCase(direction),
        n_DEG = nrow(degs),
        n_mapped_DEG = length(entrez_ids)
      )
  }

  list(
    enrichment = enrichment,
    gene_count = data.frame(
      Disease = disease,
      Type = tools::toTitleCase(direction),
      n_DEG = nrow(degs),
      n_mapped_DEG = length(entrez_ids)
    )
  )
}

de_tables <- list(
  ASD = read_de("ASD"),
  BD = read_de("BD"),
  SCZ = read_de("SCZ")
)

cell_runs <- unlist(
  lapply(names(de_tables), function(disease) {
    lapply(c("upregulated", "downregulated"), function(direction) {
      run_cell_enrichment(de_tables[[disease]], direction, disease)
    })
  }),
  recursive = FALSE
)

cell_all <- bind_rows(lapply(cell_runs, `[[`, "enrichment"))
cell_gene_counts <- bind_rows(lapply(cell_runs, `[[`, "gene_count"))

if (nrow(cell_all) == 0) {
  stop("No cell-type enrichments passed BH-adjusted P < 0.1.")
}

cell_all <- cell_all %>%
  mutate(
    Disease = factor(Disease, levels = c("ASD", "BD", "SCZ")),
    Type = factor(Type, levels = c("Upregulated", "Downregulated"))
  ) %>%
  arrange(Disease, Type, p.adjust)

cell_top <- cell_all %>%
  group_by(Disease, Type) %>%
  slice_min(order_by = p.adjust, n = 7, with_ties = FALSE) %>%
  ungroup()

write.table(
  cell_all,
  file.path(out_dir, "S19_cell_type_enrichment_all_log2FC_direction.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  cell_top,
  file.path(out_dir, "S19_cell_type_enrichment_top7_log2FC_direction.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  cell_gene_counts,
  file.path(out_dir, "S19_directional_DEG_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cell_plot <- cell_top %>%
  mutate(
    Disease = factor(as.character(Disease), levels = c("ASD", "BD", "SCZ"))
  )

p_cell <- ggplot(
  cell_plot,
  aes(y = Disease, x = Description, fill = -log10(pmax(p.adjust, .Machine$double.xmin)))
) +
  geom_tile(linewidth = 1.5, linetype = 1) +
  facet_wrap(~ Type, nrow = 2) +
  scale_fill_viridis_c(
    option = "viridis",
    direction = 1
  ) +
  theme_bw(base_size = 14) +
  coord_fixed() +
  xlab(NULL) +
  ylab("Brain disorder") +
  guides(
    fill = guide_colourbar(
      title = TeX("$-\\log_{10}FDR$"),
      barwidth = 1,
      barheight = 10
    )
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.text = element_text(color = "black")
  )

ggsave(
  file.path(out_dir, "cellType.pdf"),
  p_cell,
  width = 10,
  height = 5,
  device = cairo_pdf
)
ggsave(
  file.path(out_dir, "cellType.png"),
  p_cell,
  width = 10,
  height = 5,
  dpi = 300
)

message("Updated S19 outputs written to ", out_dir)
