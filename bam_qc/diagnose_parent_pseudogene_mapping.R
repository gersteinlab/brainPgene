options(stringsAsFactors = FALSE)

out_dir <- "reviewer4_qc_analysis/parent_mapping_diagnostics"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

extract_attr <- function(x, key) {
  pattern <- paste0(key, ' "([^"]+)"')
  out <- rep(NA_character_, length(x))
  hit <- regexpr(pattern, x, perl = TRUE)
  ok <- hit > 0
  out[ok] <- sub(pattern, "\\1", regmatches(x, hit)[ok])
  out
}

clean_ensembl_id <- function(x) {
  sub("[._].*$", "", x)
}

read_gtf_tx_gene_map <- function(path, feature_type = NULL) {
  gtf <- read.delim(
    path,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "#"
  )
  if (!is.null(feature_type)) {
    gtf <- gtf[gtf[[3]] %in% feature_type, , drop = FALSE]
  }
  attrs <- gtf[[9]]
  out <- data.frame(
    transcript_id = clean_ensembl_id(extract_attr(attrs, "transcript_id")),
    gene_id = clean_ensembl_id(extract_attr(attrs, "gene_id")),
    gene_name = extract_attr(attrs, "gene_name"),
    gene_type = extract_attr(attrs, "gene_type")
  )
  unique(out[!is.na(out$transcript_id) & !is.na(out$gene_id), ])
}

pgene_expr <- read.delim("quantification/Capstone/pgene_expression_Capstone.tsv", check.names = FALSE)
pc_expr <- read.delim("quantification/Capstone/pc_expression_Capstone.tsv", check.names = FALSE)
pgene_ids <- pgene_expr[[1]]
pc_ids <- pc_expr[[1]]

current_map <- read.delim("parent/pgene_parent_mapping_GRCh37.txt", check.names = FALSE)
human103 <- read.delim("Human103.pgene.parent.ENSIDs.txt", check.names = FALSE)
human103$PgeneTxClean <- clean_ensembl_id(human103$PgeneEnsembl103ID)

pgene_gtf_map <- read_gtf_tx_gene_map("GTF/pgene/human/pexon_human.gtf", feature_type = "exon")
pc_gtf_map <- read_gtf_tx_gene_map("GTF/protein_coding/human/protein_coding_human.gtf", feature_type = "exon")

local_pgene_map <- merge(
  human103,
  pgene_gtf_map,
  by.x = "PgeneTxClean",
  by.y = "transcript_id"
)

candidate_direct_parent <- unique(data.frame(
  Pgene = local_pgene_map$gene_id,
  ParentGene = clean_ensembl_id(local_pgene_map$ParentGene)
))

candidate_direct_parent <- candidate_direct_parent[
  !is.na(candidate_direct_parent$Pgene) &
    !is.na(candidate_direct_parent$ParentGene),
]

candidate_parent_in_pc_gtf <- unique(data.frame(
  Pgene = local_pgene_map$gene_id,
  ParentGene = clean_ensembl_id(local_pgene_map$ParentGene)
))

human103_parent_ids <- unique(clean_ensembl_id(human103$ParentGene))
local_candidate_parent_ids <- unique(candidate_direct_parent$ParentGene)
pc_gtf_gene_ids <- unique(pc_gtf_map$gene_id)

summary_rows <- rbind(
  data.frame(metric = "quantifiable_pseudogenes", value = length(pgene_ids)),
  data.frame(metric = "protein_coding_expression_genes", value = length(pc_ids)),
  data.frame(metric = "current_mapping_rows", value = nrow(current_map)),
  data.frame(metric = "current_mapping_unique_pgenes", value = length(unique(current_map$Pgene))),
  data.frame(metric = "current_mapping_pgenes_overlapping_quantifiable", value = sum(pgene_ids %in% unique(current_map$Pgene))),
  data.frame(metric = "current_mapping_pairs_overlapping_pgene_and_parent_expression", value = nrow(current_map[current_map$Pgene %in% pgene_ids & current_map$ParentGene %in% pc_ids, ])),
  data.frame(metric = "human103_rows", value = nrow(human103)),
  data.frame(metric = "human103_unique_pseudogene_transcripts", value = length(unique(human103$PgeneTxClean))),
  data.frame(metric = "pexon_human_unique_transcript_ids", value = length(unique(pgene_gtf_map$transcript_id))),
  data.frame(metric = "pexon_human_unique_gene_ids", value = length(unique(pgene_gtf_map$gene_id))),
  data.frame(metric = "human103_transcripts_mapped_to_pexon_human_rows", value = nrow(local_pgene_map)),
  data.frame(metric = "human103_transcripts_mapped_to_pexon_human_unique_genes", value = length(unique(local_pgene_map$gene_id))),
  data.frame(metric = "local_candidate_rows", value = nrow(candidate_direct_parent)),
  data.frame(metric = "local_candidate_unique_pgenes", value = length(unique(candidate_direct_parent$Pgene))),
  data.frame(metric = "local_candidate_pgenes_overlapping_quantifiable", value = sum(pgene_ids %in% unique(candidate_direct_parent$Pgene))),
  data.frame(metric = "human103_unique_parent_genes", value = length(human103_parent_ids)),
  data.frame(metric = "human103_parent_genes_overlapping_pc_expression", value = sum(human103_parent_ids %in% pc_ids)),
  data.frame(metric = "human103_parent_genes_overlapping_protein_coding_gtf", value = sum(human103_parent_ids %in% pc_gtf_gene_ids)),
  data.frame(metric = "local_candidate_unique_parent_genes", value = length(local_candidate_parent_ids)),
  data.frame(metric = "local_candidate_parent_ids_overlapping_pc_expression", value = sum(unique(candidate_direct_parent$ParentGene) %in% pc_ids)),
  data.frame(metric = "local_candidate_parent_ids_overlapping_protein_coding_gtf", value = sum(local_candidate_parent_ids %in% pc_gtf_gene_ids)),
  data.frame(metric = "local_candidate_pairs_overlapping_pgene_and_parent_expression", value = nrow(candidate_direct_parent[candidate_direct_parent$Pgene %in% pgene_ids & candidate_direct_parent$ParentGene %in% pc_ids, ]))
)

write.table(
  summary_rows,
  file.path(out_dir, "parent_mapping_overlap_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  candidate_direct_parent,
  file.path(out_dir, "candidate_parent_mapping_from_Human103_and_pexon_human.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

current_pairs_for_expression <- unique(current_map[current_map$Pgene %in% pgene_ids & current_map$ParentGene %in% pc_ids, ])
local_pairs_for_expression <- unique(candidate_direct_parent[candidate_direct_parent$Pgene %in% pgene_ids & candidate_direct_parent$ParentGene %in% pc_ids, ])

write.table(
  current_pairs_for_expression,
  file.path(out_dir, "current_mapping_pairs_overlapping_expression.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  local_pairs_for_expression,
  file.path(out_dir, "local_candidate_pairs_overlapping_expression.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

missing_quantifiable <- data.frame(
  Pgene = setdiff(pgene_ids, unique(candidate_direct_parent$Pgene))
)
write.table(
  missing_quantifiable,
  file.path(out_dir, "quantifiable_pseudogenes_without_local_parent_mapping.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

parent_diagnostics <- data.frame(
  ParentGene = sort(local_candidate_parent_ids),
  in_pc_expression = sort(local_candidate_parent_ids) %in% pc_ids,
  in_protein_coding_gtf = sort(local_candidate_parent_ids) %in% pc_gtf_gene_ids
)
parent_diagnostics$status <- ifelse(
  parent_diagnostics$in_pc_expression,
  "in_pc_expression",
  ifelse(parent_diagnostics$in_protein_coding_gtf,
         "in_protein_coding_gtf_but_not_expression",
         "not_in_protein_coding_gtf_or_expression")
)

write.table(
  parent_diagnostics,
  file.path(out_dir, "local_candidate_parent_gene_overlap_diagnostics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  as.data.frame(table(parent_diagnostics$status)),
  file.path(out_dir, "local_candidate_parent_gene_overlap_status_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

message("Wrote diagnostics to: ", normalizePath(out_dir))
