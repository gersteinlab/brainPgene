#!/usr/bin/env Rscript

# Summarize the fractions of quantifiable genes retained/expressed in the
# revised reviewer response. Run from the project root or directly with Rscript.


read_expr <- function(path) {
  read.table(path, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
}

percent <- function(n, denom) {
  sprintf("%.1f%%", 100 * n / denom)
}

summary_rows <- data.frame(
  analysis = character(),
  gene_class = character(),
  comparison = character(),
  denominator = integer(),
  retained_or_expressed = integer(),
  fraction = character(),
  filter = character(),
  stringsAsFactors = FALSE
)

add_row <- function(analysis, gene_class, comparison, denominator, retained, filter) {
  summary_rows <<- rbind(
    summary_rows,
    data.frame(
      analysis = analysis,
      gene_class = gene_class,
      comparison = comparison,
      denominator = denominator,
      retained_or_expressed = retained,
      fraction = percent(retained, denominator),
      filter = filter,
      stringsAsFactors = FALSE
    )
  )
}

# Human tissue/non-brain and adult brain analysis
metadata_brainspan <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
adult_brain_samples <- metadata_brainspan$specimenID[metadata_brainspan$days > 6841]

pgene_brain <- read_expr("brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv")
pgene_entex <- read_expr("brain_vs._non-brain/data/pgene_expression_ENTEx.tsv")
pgene_brain_adult <- pgene_brain[, colnames(pgene_brain) %in% adult_brain_samples, drop = FALSE]
pgene_tissue <- cbind(pgene_brain_adult, pgene_entex)
pgene_tissue_expressed <- rowSums(pgene_tissue > 0.5) / ncol(pgene_tissue) >= 1 / 3

add_row(
  analysis = "Tissue/non-brain expression",
  gene_class = "pseudogene",
  comparison = "adult BrainSpan + EN-TEx",
  denominator = nrow(pgene_tissue),
  retained = sum(pgene_tissue_expressed),
  filter = "FPKM > 0.5 in at least one-third of samples"
)

pc_brain <- read_expr("brain_vs._non-brain/data/pc_expression_BrainSpan.tsv")
pc_entex <- read_expr("brain_vs._non-brain/data/pc_expression_ENTEx.tsv")
pc_brain_adult <- pc_brain[, colnames(pc_brain) %in% adult_brain_samples, drop = FALSE]
pc_tissue <- cbind(pc_brain_adult, pc_entex)
pc_tissue_expressed <- rowSums(pc_tissue > 2) / ncol(pc_tissue) >= 1 / 3

add_row(
  analysis = "Tissue/non-brain expression",
  gene_class = "protein-coding",
  comparison = "adult BrainSpan + EN-TEx",
  denominator = nrow(pc_tissue),
  retained = sum(pc_tissue_expressed),
  filter = "FPKM > 2 in at least one-third of samples"
)

# Parent/unitary pseudogene subset used for Fig. 2-type comparisons
pgene_parent <- read.table("parent/pgene_dist_HiC_filtered.txt", sep = "\t", header = TRUE)
dup_pro_pgene <- sub("\\..*$", "", pgene_parent$Pgene)
unitary_pgene <- read.table("parent/fasta/unitary_pgene.bed", sep = "\t", header = FALSE)[, 28]
unitary_pgene <- sub("\\..*$", "", unitary_pgene)
pgene_with_parent_or_unitary <- unique(c(dup_pro_pgene, unitary_pgene))
pgene_parent_subset <- intersect(rownames(pgene_tissue), pgene_with_parent_or_unitary)

add_row(
  analysis = "Fig. 2 parent/unitary subset",
  gene_class = "pseudogene",
  comparison = "adult BrainSpan + EN-TEx",
  denominator = length(pgene_parent_subset),
  retained = length(intersect(rownames(pgene_tissue)[pgene_tissue_expressed], pgene_parent_subset)),
  filter = "subset with parent-gene assignment or unitary annotation; FPKM > 0.5 in at least one-third of samples"
)

parent_genes <- unique(pgene_parent$ParentGene)
parent_genes <- parent_genes[!is.na(parent_genes) & parent_genes != ""]
parent_genes_in_matrix <- intersect(rownames(pc_tissue), parent_genes)

add_row(
  analysis = "Fig. 2 parent-gene subset",
  gene_class = "protein-coding",
  comparison = "adult BrainSpan + EN-TEx",
  denominator = length(parent_genes_in_matrix),
  retained = length(intersect(rownames(pc_tissue)[pc_tissue_expressed], parent_genes_in_matrix)),
  filter = "pseudogene parent genes; FPKM > 2 in at least one-third of samples"
)

# Temporally dynamic genes: no additional expression filter beyond the final
# expression matrix used by maSigPro; TD status is defined by the TDG RDS files.
regions <- c(
  "DFC", "MFC", "OFC", "VFC", "M1C", "IPC", "S1C", "A1C",
  "ITC", "STC", "V1C", "AMY", "HIP", "STR", "CBC", "MD"
)

count_td <- function(rds_path) {
  td <- readRDS(rds_path)
  unique(unlist(lapply(regions, function(region) rownames(td[[region]])), use.names = FALSE))
}

human_pgene_expr <- read_expr("quantification/BrainSpan/pgene_expression_BrainSpan.tsv")
human_pc_expr <- read_expr("quantification/BrainSpan/pc_expression_BrainSpan.tsv")
macaque_pgene_expr <- read_expr("quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv")
macaque_pc_expr <- read_expr("quantification/NHP_macaque/pc_expression_NHP_macaque.tsv")

human_pgene_td <- count_td("temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds")
human_pc_td <- count_td("temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds")
macaque_pgene_td <- count_td("temporal_dynamic_expression/macaque/pgene_temporallyDynamicGene.rds")
macaque_pc_td <- count_td("temporal_dynamic_expression/macaque/protein_coding_temporallyDynamicGene.rds")

add_row(
  analysis = "Spatiotemporal/TD",
  gene_class = "pseudogene",
  comparison = "human BrainSpan",
  denominator = nrow(human_pgene_expr),
  retained = length(intersect(human_pgene_td, rownames(human_pgene_expr))),
  filter = "all genes in final expression matrix; TD by maSigPro FDR < 0.05 and R2 > 0.3"
)
add_row(
  analysis = "Spatiotemporal/TD",
  gene_class = "protein-coding",
  comparison = "human BrainSpan",
  denominator = nrow(human_pc_expr),
  retained = length(intersect(human_pc_td, rownames(human_pc_expr))),
  filter = "all genes in final expression matrix; TD by maSigPro FDR < 0.05 and R2 > 0.3"
)
add_row(
  analysis = "Spatiotemporal/TD",
  gene_class = "pseudogene",
  comparison = "macaque brain",
  denominator = nrow(macaque_pgene_expr),
  retained = length(intersect(macaque_pgene_td, rownames(macaque_pgene_expr))),
  filter = "all genes in final expression matrix; TD by maSigPro FDR < 0.05 and R2 > 0.3"
)
add_row(
  analysis = "Spatiotemporal/TD",
  gene_class = "protein-coding",
  comparison = "macaque brain",
  denominator = nrow(macaque_pc_expr),
  retained = length(intersect(macaque_pc_td, rownames(macaque_pc_expr))),
  filter = "all genes in final expression matrix; TD by maSigPro FDR < 0.05 and R2 > 0.3"
)

# WGCNA gene inclusion filters
add_row(
  analysis = "WGCNA",
  gene_class = "pseudogene",
  comparison = "human BrainSpan",
  denominator = nrow(human_pgene_expr),
  retained = sum(rowSums(human_pgene_expr > 0.5) >= 200),
  filter = "FPKM > 0.5 in at least 200 of 603 samples"
)
add_row(
  analysis = "WGCNA",
  gene_class = "protein-coding",
  comparison = "human BrainSpan",
  denominator = nrow(human_pc_expr),
  retained = sum(rowSums(human_pc_expr > 1) >= 200),
  filter = "FPKM > 1 in at least 200 of 603 samples"
)
add_row(
  analysis = "WGCNA",
  gene_class = "pseudogene",
  comparison = "macaque brain",
  denominator = nrow(macaque_pgene_expr),
  retained = sum(rowSums(macaque_pgene_expr > 0.5) >= 100),
  filter = "FPKM > 0.5 in at least 100 of 430 samples"
)
add_row(
  analysis = "WGCNA",
  gene_class = "protein-coding",
  comparison = "macaque brain",
  denominator = nrow(macaque_pc_expr),
  retained = sum(rowSums(macaque_pc_expr > 1) >= 100),
  filter = "FPKM > 1 in at least 100 of 430 samples"
)

# Psychiatric disorder DE analyses: the expression filter is applied separately
# in each case-control comparison in psychiatric_disorders_DEGs/DEG.R.
capstone_meta <- read.table(
  "DEG_across_disorders/DEG/Capstone/Capstone_metadata.tsv",
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)
capstone_pgene_fpkm <- read_expr("DEG_across_disorders/DEG/Capstone/pgene/Capstone_pgene_fpkm.tsv")

disorders <- c(
  ASD = "Autism Spectrum Disorder",
  BD = "Bipolar Disorder",
  SCZ = "Schizophrenia"
)

for (short_name in names(disorders)) {
  case_name <- disorders[[short_name]]
  sample_meta <- capstone_meta[capstone_meta$diagnosis %in% c(case_name, "Control"), , drop = FALSE]
  fpkm_subset <- capstone_pgene_fpkm[, colnames(capstone_pgene_fpkm) %in% rownames(sample_meta), drop = FALSE]
  retained <- sum(apply(fpkm_subset, 1, function(x) quantile(x, 0.9, na.rm = TRUE) > 0.1))

  add_row(
    analysis = "Psychiatric disorder DE",
    gene_class = "pseudogene",
    comparison = paste0(short_name, " vs control"),
    denominator = nrow(capstone_pgene_fpkm),
    retained = retained,
    filter = "90th percentile FPKM > 0.1 within the case-control subset"
  )
}

out_dir <- "analysis_summaries"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(out_dir, "expression_fraction_summary.tsv")
write.table(summary_rows, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_rows, row.names = FALSE)
message("Wrote: ", out_path)
