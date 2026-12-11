suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggsci)
  library(rtracklayer)
  library(ComplexUpset)
})

base_dir <- if (dir.exists("DEG")) {
  "."
} else if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else {
  stop("Cannot locate DEG directory. Run from project root or DEG_across_disorders.")
}

pgene_gtf <- import(file.path("GTF", "pgene", "human", "pexon_human.gtf")) %>% as.data.frame()
pc_gtf <- import(file.path("GTF", "protein_coding", "human", "protein_coding_human.gtf")) %>% as.data.frame()

ASD_HMAGMA <- read.table(file.path(base_dir, "DEG/MAGMA/ASD_H-MAGMA.txt"), header = TRUE) %>%
  mutate(padj = p.adjust(P, method = "BH")) %>% filter(padj < 0.05)
BD_HMAGMA <- read.table(file.path(base_dir, "DEG/MAGMA/BD_H-MAGMA.txt"), header = TRUE) %>%
  mutate(padj = p.adjust(P, method = "BH")) %>% filter(padj < 0.05)
SCZ_HMAGMA <- read.table(file.path(base_dir, "DEG/MAGMA/SCZ_H-MAGMA.txt"), header = TRUE) %>%
  mutate(padj = p.adjust(P, method = "BH")) %>% filter(padj < 0.05)

ASD_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/ASD_DE.txt"), sep = "\t", header = TRUE)
BD_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/BD_DE.txt"), sep = "\t", header = TRUE)
SCZ_p <- read.table(file.path(base_dir, "DEG/Capstone/pgene/raw/SCZ_DE.txt"), sep = "\t", header = TRUE)

ASD <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/ASD_DE.txt"), sep = "\t", header = TRUE)
BD <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/BD_DE.txt"), sep = "\t", header = TRUE)
SCZ <- read.table(file.path(base_dir, "DEG/Capstone/pc/raw/SCZ_DE.txt"), sep = "\t", header = TRUE)

pseudogene_genes <- pgene_gtf %>% select(gene_id) %>% mutate(gene = sub("\\..*", "", gene_id)) %>% distinct(gene) %>% pull()
protein_coding_genes <- pc_gtf %>% select(gene_id) %>% mutate(gene = sub("\\..*", "", gene_id)) %>% distinct(gene) %>% pull()

calc_overlap_fisher <- function(de_genes, hmagma_genes, universe_genes, disease_label, gene_type_label) {
  de_set <- unique(intersect(de_genes, universe_genes))
  hmagma_set <- unique(intersect(hmagma_genes, universe_genes))
  universe_set <- unique(universe_genes)

  a <- length(intersect(de_set, hmagma_set))
  b <- length(setdiff(de_set, hmagma_set))
  c <- length(setdiff(hmagma_set, de_set))
  d <- length(setdiff(universe_set, union(de_set, hmagma_set)))

  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
  data.frame(
    disease = disease_label,
    gene_type = gene_type_label,
    a_overlap = a,
    b_de_only = b,
    c_hmagma_only = c,
    d_neither = d,
    universe_n = length(universe_set),
    odds_ratio = unname(ft$estimate),
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
}

plot_UpSet_DEG_GWAS <- function(DEG_pc, DEG_pgene, HMAGMA_df, title, padj_threshold = 0.05, log2FC_threshold = 0.2) {
  DEG_pc_genes <- DEG_pc %>% filter(padj < padj_threshold, abs(log2FoldChange) > log2FC_threshold) %>% pull(gene)
  DEG_pgene_genes <- DEG_pgene %>% filter(padj < padj_threshold) %>% pull(gene)
  DEG <- c(DEG_pc_genes, DEG_pgene_genes)

  HMAGMA_gene <- HMAGMA_df %>% filter(GENE %in% c(pseudogene_genes, protein_coding_genes)) %>% pull(GENE)

  geneList <- unique(c(HMAGMA_gene, DEG))
  DE <- geneList %in% DEG
  HMAGMA <- geneList %in% HMAGMA_gene
  Type <- ifelse(geneList %in% pseudogene_genes, "Pseudogene", "Protein-coding gene")

  df <- data.frame(Gene = geneList, DE = DE, HMAGMA = HMAGMA, Type = Type)
  group <- colnames(df)[2:3]

  write.table(df, file.path(base_dir, "DEG/MAGMA", paste0(title, ".txt")), quote = FALSE, row.names = FALSE, sep = "\t")

  p <- upset(
    df, group, name = "", width_ratio = 0.3,
    base_annotations = list(),
    annotations = list(
      "Count" = (
        ggplot(mapping = aes(fill = Type)) +
          geom_bar(stat = "count", position = "dodge") + coord_trans(y = "sqrt") +
          geom_text(stat = "count", aes(label = ..count..), color = "black", size = 3, position = position_dodge(width = 0.9), vjust = -1) +
          ylab("Count") + scale_fill_igv(alpha = 1) + theme(legend.position = "top", legend.title = element_blank())
      )
    ),
    set_sizes = (
      upset_set_size(geom = geom_bar(aes(fill = Type, x = group), width = 0.2), position = "left") +
        scale_fill_igv(alpha = 1) + theme(axis.text.x = element_text(angle = 90)) + theme(legend.position = "none")
    ),
    wrap = TRUE
  ) + ggtitle(title)

  stats_pgene <- calc_overlap_fisher(
    de_genes = DEG_pgene_genes,
    hmagma_genes = HMAGMA_gene,
    universe_genes = pseudogene_genes,
    disease_label = title,
    gene_type_label = "Pseudogene"
  )
  stats_pc <- calc_overlap_fisher(
    de_genes = DEG_pc_genes,
    hmagma_genes = HMAGMA_gene,
    universe_genes = protein_coding_genes,
    disease_label = title,
    gene_type_label = "Protein-coding gene"
  )

  list(plot = p, stats = bind_rows(stats_pgene, stats_pc))
}

res_asd <- plot_UpSet_DEG_GWAS(ASD, ASD_p, ASD_HMAGMA, "ASD")
res_bd <- plot_UpSet_DEG_GWAS(BD, BD_p, BD_HMAGMA, "BD")
res_scz <- plot_UpSet_DEG_GWAS(SCZ, SCZ_p, SCZ_HMAGMA, "SCZ")

ggsave(file.path(base_dir, "DEG/MAGMA/ASD.pdf"), res_asd$plot, width = 8, height = 8)
ggsave(file.path(base_dir, "DEG/MAGMA/BD.pdf"), res_bd$plot, width = 8, height = 8)
ggsave(file.path(base_dir, "DEG/MAGMA/SCZ.pdf"), res_scz$plot, width = 8, height = 8)

stats_all <- bind_rows(res_asd$stats, res_bd$stats, res_scz$stats) %>%
  group_by(gene_type) %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.table(
  stats_all,
  file.path(base_dir, "DEG/MAGMA/deg_hmagma_fisher_stats.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  stats_all %>% filter(gene_type == "Pseudogene"),
  file.path(base_dir, "DEG/MAGMA/deg_hmagma_fisher_stats_pseudogene.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  stats_all %>% filter(gene_type == "Protein-coding gene"),
  file.path(base_dir, "DEG/MAGMA/deg_hmagma_fisher_stats_proteincoding.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)



