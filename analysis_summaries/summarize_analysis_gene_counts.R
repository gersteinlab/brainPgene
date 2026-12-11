#!/usr/bin/env Rscript


read_expr <- function(path) {
  read.table(path, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
}

clean_id <- function(x) sub("\\..*$", "", x)

rows <- data.frame(
  analysis = character(),
  comparison = character(),
  gene_class = character(),
  denominator_n = integer(),
  analyzed_or_retained_n = integer(),
  result_n = integer(),
  detail = character(),
  source = character(),
  stringsAsFactors = FALSE
)

add_row <- function(analysis, comparison, gene_class, denominator_n,
                    analyzed_or_retained_n = NA_integer_, result_n = NA_integer_,
                    detail = "", source = "") {
  rows <<- rbind(rows, data.frame(
    analysis = analysis,
    comparison = comparison,
    gene_class = gene_class,
    denominator_n = as.integer(denominator_n),
    analyzed_or_retained_n = as.integer(analyzed_or_retained_n),
    result_n = as.integer(result_n),
    detail = detail,
    source = source,
    stringsAsFactors = FALSE
  ))
}

rds_group_counts <- function(path) {
  obj <- readRDS(path)
  vapply(obj, length, integer(1))
}

td_unique <- function(path) {
  obj <- readRDS(path)
  unique(unlist(lapply(obj, rownames), use.names = FALSE))
}

format_counts <- function(x) {
  paste(paste(names(x), as.integer(x), sep = "="), collapse = "; ")
}

# Core expression matrices
human_pgene <- read_expr("quantification/BrainSpan/pgene_expression_BrainSpan.tsv")
human_pc <- read_expr("quantification/BrainSpan/pc_expression_BrainSpan.tsv")
macaque_pgene <- read_expr("quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv")
macaque_pc <- read_expr("quantification/NHP_macaque/pc_expression_NHP_macaque.tsv")

add_row("Input matrix", "human BrainSpan", "pseudogene", nrow(human_pgene), nrow(human_pgene), NA,
        paste0(ncol(human_pgene), " samples"), "quantification/BrainSpan/pgene_expression_BrainSpan.tsv")
add_row("Input matrix", "human BrainSpan", "protein-coding", nrow(human_pc), nrow(human_pc), NA,
        paste0(ncol(human_pc), " samples"), "quantification/BrainSpan/pc_expression_BrainSpan.tsv")
add_row("Input matrix", "macaque brain", "pseudogene", nrow(macaque_pgene), nrow(macaque_pgene), NA,
        paste0(ncol(macaque_pgene), " samples"), "quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv")
add_row("Input matrix", "macaque brain", "protein-coding", nrow(macaque_pc), nrow(macaque_pc), NA,
        paste0(ncol(macaque_pc), " samples"), "quantification/NHP_macaque/pc_expression_NHP_macaque.tsv")

# Brain vs non-brain expression filters
metadata_brainspan <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
adult_brain_samples <- metadata_brainspan$specimenID[metadata_brainspan$days > 6841]

pgene_brain <- read_expr("brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv")
pgene_entex <- read_expr("brain_vs._non-brain/data/pgene_expression_ENTEx.tsv")
pgene_tissue <- cbind(
  pgene_brain[, colnames(pgene_brain) %in% adult_brain_samples, drop = FALSE],
  pgene_entex
)
pgene_tissue_expressed <- rowSums(pgene_tissue > 0.5) / ncol(pgene_tissue) >= 1 / 3

pc_brain <- read_expr("brain_vs._non-brain/data/pc_expression_BrainSpan.tsv")
pc_entex <- read_expr("brain_vs._non-brain/data/pc_expression_ENTEx.tsv")
pc_tissue <- cbind(
  pc_brain[, colnames(pc_brain) %in% adult_brain_samples, drop = FALSE],
  pc_entex
)
pc_tissue_expressed <- rowSums(pc_tissue > 2) / ncol(pc_tissue) >= 1 / 3

pgene_parent <- read.table("parent/pgene_dist_HiC_filtered.txt", sep = "\t", header = TRUE)
dup_pro_pgene <- clean_id(pgene_parent$Pgene)
unitary_pgene <- clean_id(read.table("parent/fasta/unitary_pgene.bed", sep = "\t", header = FALSE)[, 28])
pgene_parent_or_unitary <- unique(c(dup_pro_pgene, unitary_pgene))
pgene_parent_subset <- intersect(rownames(pgene_tissue), pgene_parent_or_unitary)
parent_gene_subset <- intersect(rownames(pc_tissue), unique(pgene_parent$ParentGene))

add_row("Brain vs non-brain expression filter", "adult BrainSpan + EN-TEx", "pseudogene",
        nrow(pgene_tissue), sum(pgene_tissue_expressed), NA,
        "FPKM > 0.5 in at least one-third of samples",
        "brain_nonbrain_comparison/tissue_region_specificity.Rmd")
add_row("Brain vs non-brain expression filter", "adult BrainSpan + EN-TEx", "protein-coding",
        nrow(pc_tissue), sum(pc_tissue_expressed), NA,
        "FPKM > 2 in at least one-third of samples",
        "brain_nonbrain_comparison/tissue_region_specificity.Rmd")
add_row("Parent/unitary subset", "adult BrainSpan + EN-TEx", "pseudogene",
        length(pgene_parent_subset),
        length(intersect(rownames(pgene_tissue)[pgene_tissue_expressed], pgene_parent_subset)), NA,
        "pseudogenes with parent assignment plus unitary pseudogenes; same expression filter",
        "brain_nonbrain_comparison/tissue_region_specificity.Rmd")
add_row("Parent-gene subset", "adult BrainSpan + EN-TEx", "protein-coding",
        length(parent_gene_subset),
        length(intersect(rownames(pc_tissue)[pc_tissue_expressed], parent_gene_subset)), NA,
        "protein-coding parent genes; same expression filter",
        "brain_nonbrain_comparison/tissue_region_specificity.Rmd")

# Tissue and region specificity outputs
for (item in list(
  list("Tissue specificity", "pseudogene parent/unitary", "pseudogene", "brain_vs._non-brain/tissue_specificity/DEG_Pseudogene.rds"),
  list("Tissue specificity", "pseudogene no parent filter", "pseudogene", "brain_vs._non-brain/tissue_specificity/DEG_Pseudogene_nofilter.rds"),
  list("Tissue specificity", "all protein-coding", "protein-coding", "brain_vs._non-brain/tissue_specificity/DEG_Protein-coding_gene.rds"),
  list("Tissue specificity", "parent genes", "protein-coding parent subset", "brain_vs._non-brain/tissue_specificity/DEG_Parent_gene.rds"),
  list("Region specificity", "pseudogene parent/unitary", "pseudogene", "brain_vs._non-brain/region_specificity/DEG_Pseudogene.rds"),
  list("Region specificity", "pseudogene no parent filter", "pseudogene", "brain_vs._non-brain/region_specificity/DEG_Pseudogene_nofilter.rds"),
  list("Region specificity", "all protein-coding", "protein-coding", "brain_vs._non-brain/region_specificity/DEG_Protein-coding_gene.rds"),
  list("Region specificity", "parent genes", "protein-coding parent subset", "brain_vs._non-brain/region_specificity/DEG_Parent_gene.rds")
)) {
  counts <- rds_group_counts(item[[4]])
  add_row(item[[1]], item[[2]], item[[3]], sum(counts), sum(counts), sum(counts),
          format_counts(counts), item[[4]])
}

# Temporally dynamic genes
human_pgene_td <- td_unique("temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds")
human_pc_td <- td_unique("temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds")
macaque_pgene_td <- td_unique("temporal_dynamic_expression/macaque/pgene_temporallyDynamicGene.rds")
macaque_pc_td <- td_unique("temporal_dynamic_expression/macaque/protein_coding_temporallyDynamicGene.rds")

add_row("Temporally dynamic genes", "human BrainSpan", "pseudogene", nrow(human_pgene),
        nrow(human_pgene), length(intersect(human_pgene_td, rownames(human_pgene))),
        "TD = maSigPro FDR < 0.05 and R2 > 0.3; result is unique TD genes across regions",
        "temporally_dynamic_genes/TDG_human.R")
add_row("Temporally dynamic genes", "human BrainSpan", "protein-coding", nrow(human_pc),
        nrow(human_pc), length(intersect(human_pc_td, rownames(human_pc))),
        "TD = maSigPro FDR < 0.05 and R2 > 0.3; result is unique TD genes across regions",
        "temporally_dynamic_genes/TDG_human.R")
add_row("Temporally dynamic genes", "macaque brain", "pseudogene", nrow(macaque_pgene),
        nrow(macaque_pgene), length(intersect(macaque_pgene_td, rownames(macaque_pgene))),
        "TD = maSigPro FDR < 0.05 and R2 > 0.3; result is unique TD genes across regions",
        "temporally_dynamic_genes/TDG_macaque.R")
add_row("Temporally dynamic genes", "macaque brain", "protein-coding", nrow(macaque_pc),
        nrow(macaque_pc), length(intersect(macaque_pc_td, rownames(macaque_pc))),
        "TD = maSigPro FDR < 0.05 and R2 > 0.3; result is unique TD genes across regions",
        "temporally_dynamic_genes/TDG_macaque.R")

# WGCNA filters
human_pgene_wgcna <- rownames(human_pgene)[rowSums(human_pgene > 0.5) >= 200]
human_pc_wgcna <- rownames(human_pc)[rowSums(human_pc > 1) >= 200]
macaque_pgene_wgcna <- rownames(macaque_pgene)[rowSums(macaque_pgene > 0.5) >= 100]
macaque_pc_wgcna <- rownames(macaque_pc)[rowSums(macaque_pc > 1) >= 100]

add_row("WGCNA input filter", "human BrainSpan", "pseudogene", nrow(human_pgene), length(human_pgene_wgcna), NA,
        "FPKM > 0.5 in at least 200 of 603 samples", "weighted_gene_coexpression_network_analysis/wgcna_human.R")
add_row("WGCNA input filter", "human BrainSpan", "protein-coding", nrow(human_pc), length(human_pc_wgcna), NA,
        "FPKM > 1 in at least 200 of 603 samples", "weighted_gene_coexpression_network_analysis/wgcna_human.R")
add_row("WGCNA input filter", "macaque brain", "pseudogene", nrow(macaque_pgene), length(macaque_pgene_wgcna), NA,
        "FPKM > 0.5 in at least 100 of 430 samples", "weighted_gene_coexpression_network_analysis/wgcna_macaque.R")
add_row("WGCNA input filter", "macaque brain", "protein-coding", nrow(macaque_pc), length(macaque_pc_wgcna), NA,
        "FPKM > 1 in at least 100 of 430 samples", "weighted_gene_coexpression_network_analysis/wgcna_macaque.R")

# Psychiatric disorder DE
capstone_meta <- read.table("DEG_across_disorders/DEG/Capstone/Capstone_metadata.tsv",
                            header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
cap_pgene_fpkm <- read_expr("DEG_across_disorders/DEG/Capstone/pgene/Capstone_pgene_fpkm.tsv")
cap_pc_fpkm <- read_expr("DEG_across_disorders/DEG/Capstone/pc/Capstone_pc_fpkm.tsv")
disorders <- c(ASD = "Autism Spectrum Disorder", BD = "Bipolar Disorder", SCZ = "Schizophrenia")

for (short_name in names(disorders)) {
  case_name <- disorders[[short_name]]
  sample_meta <- capstone_meta[capstone_meta$diagnosis %in% c(case_name, "Control"), , drop = FALSE]
  fpkm_subset <- cap_pgene_fpkm[, colnames(cap_pgene_fpkm) %in% rownames(sample_meta), drop = FALSE]
  pgene_retained <- sum(apply(fpkm_subset, 1, function(x) quantile(x, 0.9, na.rm = TRUE) > 0.1))

  pgene_de <- read.table(file.path("DEG_across_disorders/DEG/Capstone/pgene/raw", paste0(short_name, "_DE.txt")),
                         header = TRUE, sep = "\t", check.names = FALSE)
  pc_de <- read.table(file.path("DEG_across_disorders/DEG/Capstone/pc/raw", paste0(short_name, "_DE.txt")),
                      header = TRUE, sep = "\t", check.names = FALSE)

  pgene_sig <- pgene_de[pgene_de$padj < 0.05 & abs(pgene_de$log2FoldChange) > 0, , drop = FALSE]
  pc_sig <- pc_de[pc_de$padj < 0.05 & abs(pc_de$log2FoldChange) > 0.2, , drop = FALSE]
  pgene_dir <- table(pgene_sig$type)
  pc_dir <- table(pc_sig$type)

  add_row("Psychiatric disorder DE", paste0(short_name, " vs control"), "pseudogene",
          nrow(cap_pgene_fpkm), pgene_retained, nrow(pgene_sig),
          paste0("expressed filter: 90th percentile FPKM > 0.1; DE tested output rows=", nrow(pgene_de),
                 "; significant direction counts: ", format_counts(pgene_dir)),
          "psychiatric_disorders_DEGs/DEG.R")
  add_row("Psychiatric disorder DE", paste0(short_name, " vs control"), "protein-coding",
          nrow(cap_pc_fpkm), nrow(pc_de), nrow(pc_sig),
          paste0("no explicit FPKM prefilter in DEG.R; significant filter padj < 0.05 and abs(log2FC) > 0.2; direction counts: ",
                 format_counts(pc_dir)),
          "psychiatric_disorders_DEGs/DEG.R")
}

# Cross-disorder overlap summaries
if (file.exists("DEG_across_disorders/DEG/Capstone/cross_disorder_overlap/summary_3way_all.tsv")) {
  overlap3 <- read.table("DEG_across_disorders/DEG/Capstone/cross_disorder_overlap/summary_3way_all.tsv",
                         header = TRUE, sep = "\t", check.names = FALSE)
  for (i in seq_len(nrow(overlap3))) {
    add_row("Cross-disorder DEG overlap", overlap3$direction[i], overlap3$gene_type[i],
            overlap3$n_universe[i], overlap3$n_universe[i], overlap3$observed[i],
            paste0("n_ASD=", overlap3$n_ASD[i], "; n_BD=", overlap3$n_BD[i],
                   "; n_SCZ=", overlap3$n_SCZ[i], "; observed 3-way overlap=", overlap3$observed[i]),
            "psychiatric_disorders_DEGs/rev_cross_disorder_DEG_overlap_tests.R")
  }
}

# eQTL and H-MAGMA overlap universes
for (path in c(
  "DEG_across_disorders/DEG/eQTL/deg_eqtl_fisher_stats_pseudogene.txt",
  "DEG_across_disorders/DEG/eQTL/deg_eqtl_fisher_stats_proteincoding.txt"
)) {
  if (file.exists(path)) {
    x <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE)
    cls <- if (grepl("pseudogene", path)) "pseudogene" else "protein-coding"
    for (i in seq_len(nrow(x))) {
      add_row("DEG-eQTL overlap", paste(x$disease[i], x$type[i]), cls,
              x$universe_n[i], x$universe_n[i], x$a_overlap[i],
              paste0("DEG-only=", x$b_deg_only[i], "; eGene-only=", x$c_egene_only[i],
                     "; neither=", x$d_neither[i]),
              "psychiatric_disorders_DEGs/overlap_eQTL.R")
    }
  }
}

for (path in c(
  "DEG_across_disorders/DEG/MAGMA/deg_hmagma_fisher_stats_pseudogene.txt",
  "DEG_across_disorders/DEG/MAGMA/deg_hmagma_fisher_stats_proteincoding.txt"
)) {
  if (file.exists(path)) {
    x <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE)
    for (i in seq_len(nrow(x))) {
      add_row("DEG-H-MAGMA overlap", x$disease[i], x$gene_type[i],
              x$universe_n[i], x$universe_n[i], x$a_overlap[i],
              paste0("DE-only=", x$b_de_only[i], "; H-MAGMA-only=", x$c_hmagma_only[i],
                     "; neither=", x$d_neither[i]),
              "psychiatric_disorders_DEGs/ovelap_HMAGMA.R")
    }
  }
}

out_path <- "analysis_gene_count_summary.tsv"
write.table(rows, out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
print(rows, row.names = FALSE)
message("Wrote: ", out_path)
