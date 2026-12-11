#!/usr/bin/env Rscript
# Reproduce independent long-read support for the study's short-read gene sets.
# Rscript downstream_long_read_support.R [study_data_dir] [output_dir]
# Reads published Bambu transcript counts directly. Re-running replaces outputs.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Expected [study_data_dir] [output_dir]")
if (length(args)) {
  root <- normalizePath(args[1], mustWork = TRUE)
} else if (dir.exists("quantification/BrainSpan")) {
  root <- getwd()
} else {
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(script_arg)) stop("Supply the study data directory.")
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
  root <- normalizePath(file.path(script_dir, "../.."))
}
out <- if (length(args) == 2L) args[2] else file.path(
  root, "rev2/reviewer2_3_long_short_expression/downstream_support"
)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)

clean_id <- function(x) sub("\\.[0-9]+$", "", x)
read_expr <- function(path) {
  x <- as.data.frame(fread(path, sep = "\t", check.names = FALSE))
  ids <- clean_id(as.character(x[[1]]))
  x <- x[, -1, drop = FALSE]
  rownames(x) <- ids
  stopifnot(!anyDuplicated(ids), !anyNA(x),
            all(vapply(x, is.numeric, logical(1))))
  x
}
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}

paths <- c(
  pgene_expr = "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
  pc_expr = "quantification/BrainSpan/pc_expression_BrainSpan.tsv",
  brainspan_meta = "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv",
  adult_pgene = "brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv",
  entex_pgene = "brain_vs._non-brain/data/pgene_expression_ENTEx.tsv",
  adult_pc = "brain_vs._non-brain/data/pc_expression_BrainSpan.tsv",
  entex_pc = "brain_vs._non-brain/data/pc_expression_ENTEx.tsv",
  td_pgene = "temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds",
  td_pc = "temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds",
  td_calls_pgene = "temporal_dynamic_expression/human/pgene_TDG_nonTDG.txt",
  td_calls_pc = "temporal_dynamic_expression/human/pc_TDG_nonTDG.txt",
  tissue_calls_pgene = "brain_vs._non-brain/tissue_specificity/DEG_Pseudogene_nofilter.rds",
  tissue_calls_pc = "brain_vs._non-brain/tissue_specificity/DEG_Protein-coding_gene.rds",
  wgcna = "WGCNA/human_res.rds",
  transcript_counts = "long-read/Heberle/transcriptomic_analysis_output/bambu_raw_output/counts_transcript.txt"
)
inputs <- setNames(file.path(root, paths), names(paths))
missing <- paths[!file.exists(inputs)]
if (length(missing)) stop("Missing study inputs: ", paste(missing, collapse = ", "))

message("Recalculating gene-level support from all 12 transcript-count columns...")
tx <- as.data.frame(fread(inputs[["transcript_counts"]], sep = "\t", check.names = FALSE))
stopifnot(all(c("TXNAME", "GENEID") %in% names(tx)), !anyNA(tx$TXNAME), !anyNA(tx$GENEID))
sample_cols <- setdiff(names(tx), c("TXNAME", "GENEID"))
stopifnot(length(sample_cols) == 12L, !anyDuplicated(tx$TXNAME))
count_mat <- as.matrix(tx[, sample_cols])
stopifnot(all(is.finite(count_mat)), all(count_mat >= 0))
gene_mat <- rowsum(count_mat, clean_id(tx$GENEID), reorder = FALSE)
count_sum <- rowSums(gene_mat)
rm(tx, count_mat, gene_mat)

meta <- read.csv(inputs[["brainspan_meta"]])
adult <- meta$specimenID[!is.na(meta$days) & meta$days > 6841]

pgene <- read_expr(inputs[["pgene_expr"]])
pc <- read_expr(inputs[["pc_expr"]])
stopifnot(nrow(pgene) == 4065L, nrow(pc) == 17564L,
          ncol(pgene) == 603L, ncol(pc) == 603L)

make_tissue_set <- function(brain_path, entex_path, threshold) {
  brain <- read_expr(brain_path)
  entex <- read_expr(entex_path)
  stopifnot(identical(rownames(brain), rownames(entex)))
  combined <- cbind(brain[, names(brain) %in% adult, drop = FALSE], entex)
  rownames(combined)[rowSums(combined > threshold) / ncol(combined) >= 1/3]
}
td_ids <- function(path) {
  unique(clean_id(unlist(lapply(readRDS(path), rownames), use.names = FALSE)))
}
sets <- list(
  "Overall short-read-quantifiable set" = list(
    pseudogene = rownames(pgene), protein_coding = rownames(pc)),
  "Adult brain/non-brain expressed filter" = list(
    pseudogene = make_tissue_set(inputs[["adult_pgene"]], inputs[["entex_pgene"]], 0.5),
    protein_coding = make_tissue_set(inputs[["adult_pc"]], inputs[["entex_pc"]], 2)),
  "Human TD genes" = list(
    pseudogene = td_ids(inputs[["td_pgene"]]), protein_coding = td_ids(inputs[["td_pc"]])),
  "Human WGCNA input filter" = list(
    pseudogene = rownames(pgene)[rowSums(pgene > 0.5) >= 200],
    protein_coding = rownames(pc)[rowSums(pc > 1) >= 200])
)
rm(pgene, pc)

# Cross-check cohort definitions against the existing downstream outputs.
checks <- list()
for (cls in c("pseudogene", "protein_coding")) {
  biotype <- if (cls == "pseudogene") "pgene" else "pc"
  final_ids <- sets[[1]][[cls]]
  for (analysis in names(sets)) {
    ids <- sets[[analysis]][[cls]]
    stopifnot(!anyDuplicated(ids), all(ids %in% final_ids))
  }
  td_txt <- read.table(inputs[[paste0("td_calls_", biotype)]], header = TRUE, sep = "\t")
  stopifnot(setequal(sets[[3]][[cls]],
                    clean_id(td_txt$row[grepl("^TD", td_txt$Type)])))
  tissue_output_ids <- unique(clean_id(unlist(readRDS(inputs[[paste0("tissue_calls_", biotype)]]),
                                             use.names = FALSE)))
  stopifnot(setequal(sets[[2]][[cls]], tissue_output_ids))
  checks[[cls]] <- data.frame(
    check = c("TD gene set matches saved TD/Non-TD table",
              "Tissue expression-filter set matches saved specificity output"),
    gene_class = cls, passed = TRUE)
}

# The manuscript's 927 denominator refers to the WGCNA input filter.
# Record any further per-region gene exclusions separately.
wgcna_actual <- unique(clean_id(unlist(
  lapply(readRDS(inputs[["wgcna"]]), function(x) as.character(x$gene)),
  use.names = FALSE)))
wgcna_audit <- do.call(rbind, lapply(c("pseudogene", "protein_coding"), function(cls) {
  selected <- sets[[4]][[cls]]
  data.frame(gene_class = cls, n_input_filter = length(selected),
             n_present_in_at_least_one_region_output =
               length(intersect(selected, wgcna_actual)),
             n_input_absent_from_all_region_outputs =
               length(setdiff(selected, wgcna_actual)))
}))

summary_rows <- list()
detail_rows <- list()
for (analysis in names(sets)) {
  for (cls in c("pseudogene", "protein_coding")) {
    ids <- sets[[analysis]][[cls]]
    counts <- unname(count_sum[match(ids, names(count_sum))])
    present <- !is.na(counts)
    supported <- present & counts >= 1
    summary_rows[[paste(analysis, cls)]] <- data.frame(
      analysis = analysis, gene_class = cls, n_short_read_genes = length(ids),
      n_long_read_supported = sum(supported),
      support_pct = round(100 * sum(supported) / length(ids), 1),
      n_absent_from_long_read_transcript_matrix = sum(!present),
      n_present_but_count_below_1 = sum(present & !supported))
    detail_rows[[paste(analysis, cls)]] <- data.frame(
      analysis = analysis, gene_class = cls, gene_id = ids,
      present_in_long_read_transcript_matrix = present,
      long_read_count_sum_all12 = counts, long_read_supported_count_ge1 = supported)
  }
}
summary_table <- do.call(rbind, summary_rows)
rownames(summary_table) <- NULL
detail_table <- do.call(rbind, detail_rows)
rownames(detail_table) <- NULL
stopifnot(
  identical(summary_table$n_short_read_genes[summary_table$gene_class == "pseudogene"],
            c(4065L, 619L, 552L, 927L)),
  identical(summary_table$n_long_read_supported[summary_table$gene_class == "pseudogene"],
            c(2988L, 481L, 450L, 708L)),
  summary_table$n_long_read_supported[2] == 17254L
)

write_tsv(summary_table, "long_read_support_by_gene_class_and_analysis.tsv")
write_tsv(detail_table, "gene_level_support_details.tsv")
write_tsv(do.call(rbind, checks), "verification_checks.tsv")
write_tsv(wgcna_audit, "wgcna_input_vs_saved_output_audit.tsv")
write_tsv(data.frame(path = unname(paths), md5 = unname(tools::md5sum(inputs))),
          "input_checksums.tsv")
writeLines(c(
  "# Long-read support for downstream pseudogene and protein-coding gene sets",
  "",
  "Support: Bambu transcript-level counts are summed by cleaned Ensembl gene ID",
  "and across all 12 Heberle long-read samples (6 AD and 6 CT); sum >=1.",
  "These are independent transcriptional-support rates, not abundance accuracy estimates.",
  "",
  "The denominator is the full selected short-read set. A locus absent from the",
  "long-read transcript matrix remains in the denominator and has no observed support;",
  "its count is recorded as NA rather than as a measured biological zero.",
  "",
  "Original short-read selection rules:",
  "- Adult brain/non-brain: BrainSpan metadata days >6841 plus ENTEx samples;",
  "  FPKM >0.5 for pseudogenes and >2 for coding genes in >=1/3 of pooled samples.",
  "- Human TD: unique genes across brain regions in the saved maSigPro TD results.",
  "- Human WGCNA input: FPKM >0.5 for pseudogenes or >1 for coding genes",
  "  in at least 200 of the 603 BrainSpan samples.",
  "",
  "The short-read expression thresholds differ between classes as in the original",
  "analyses; the long-read support criterion is identical. Consequently the rates",
  "describe those selected sets and are not comparisons at matched expression levels.",
  "",
  "All original pseudogene support numbers were reproduced. Both TD sets and",
  "both tissue-filter sets match saved downstream outputs.",
  "",
  "Reproduce with: Rscript /path/to/downstream_long_read_support.R /path/to/study-data"
), file.path(out, "README.md"))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
print(summary_table, row.names = FALSE)
print(wgcna_audit, row.names = FALSE)
message("Saved support comparison and audit tables to ", out)
