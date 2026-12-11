#!/usr/bin/env Rscript
# Reproduce both sheets of Table S10 from the study's GENCODE v39lift37
# pseudogene exon annotation and the Figure 2 specificity assignments.
# Rscript specific_pgene_family_in_DEG_callset.R [study_data_dir] [output_dir]
# Writes one TSV per sheet, plus Table S10.xlsx when writexl is installed.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Expected [study_data_dir] [output_dir]")
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
out <- if (length(args) == 2L) args[2] else file.path(root, "brain_vs._non-brain", "tables", "S10")

# Apply patterns to the gene symbol in the original priority order.
rules <- c(
  Ribosomal = "^(RPL|RPS|MRPL|MRPS)",
  Olfactory = "^OR[0-9]",
  Histone = "^HIST",
  Keratin = "^KRT",
  Zinc_finger = "^ZNF",
  HLA = "^HLA",
  Immunoglobulin = "^IG[HKL]",
  Mitochondrial = "^(MTND|MTCO|MTCYB|MTATP|MTRNR)",
  Respiratory_chain = "^(COX|NDUF|UQCR|ATP5|SDHA|SDHB|SDHC|SDHD|SDHAP)",
  Cytoskeleton = "^(TUBA|TUBB|ACT[ABGEL]|MYL|MYH|TPM|PFN|CFL)",
  Translation_factor = "^(EEF|EIF|PABP)",
  RNA_processing = "^(SRSF|HNRNP|SNRP|RBM|LSM|SF3|DDX|PCBP|SRRM)",
  Chromatin_TF_related = "^(CBX|GTF|HMG|CHD|SMAR|KDM|SETD|HDAC)",
  Kinase_signaling = "^(PRK|MAPK|MAP2K|MAP3K|CDK[0-9]|CDKL[0-9]|ADCY|PPP|AKT|PIK3|SRC)",
  TMEM = "^TMEM",
  Transporter_channel = "^(SLC|FXYD)",
  ANK_repeat = "^ANKRD",
  LRR_related = "^LRRC",
  LDL_receptor_related = "^LRP[0-9]",
  Coiled_coil = "^(CCDC|CROCC)",
  Stress_chaperone = "^(PRDX|AHSA|HSBP|HSP|DNAJ)",
  Metabolic_enzyme = "^(PGAM|PKM|PPIA|DPY19L|CES|SMPD|GYG|GAPDH|ALDOA|ENO1|LDHA|TPI1)",
  Ferritin_related = "^(FTH1|FTL)",
  FER1_like = "^FER1L"
)

# Exon records repeat gene IDs. Collapse to one symbol per unversioned ID.
gtf <- file.path(root, "GTF", "pgene", "human", "pexon_human.gtf")
attrs <- read.delim(gtf, header = FALSE, quote = "", comment.char = "#",
                    colClasses = c(rep("NULL", 8), "character"))[[1]]
attribute <- function(key) {
  pattern <- paste0('(?:^|; *)', key, ' "([^"]+)"')
  matches <- regmatches(attrs, regexec(pattern, attrs, perl = TRUE))
  if (any(lengths(matches) != 2L)) stop("GTF records missing ", key)
  vapply(matches, `[[`, character(1), 2L)
}
annotation <- unique(data.frame(gene = sub("\\..*$", "", attribute("gene_id")),
                                symbol = attribute("gene_name")))
if (anyDuplicated(annotation$gene)) stop("Conflicting gene symbols for the same GTF gene ID")

family <- rep("Other", nrow(annotation))
for (name in names(rules)) {
  family[family == "Other" & grepl(rules[[name]], annotation$symbol)] <- name
}
names(family) <- annotation$gene
rule_text <- c(rules, Other = "No preceding rule matched")

summarize_sheet <- function(kind) {
  file <- file.path(root, "brain_vs._non-brain", paste0(kind, "_specificity"),
                    paste0("pgene_", kind, "_specificity.txt"))
  genes <- read.delim(file, stringsAsFactors = FALSE)
  stopifnot(all(c("row", "subtype") %in% names(genes)), !anyDuplicated(genes$row),
            !anyNA(genes$subtype), all(nzchar(genes$subtype)))
  group <- unname(family[genes$row])
  if (anyNA(group)) stop("Missing GTF annotation for ", paste(genes$row[is.na(group)], collapse = ", "))

  counts <- as.data.frame(table(category = genes$subtype, family = group),
                          stringsAsFactors = FALSE)
  counts <- counts[counts$Freq > 0, ]
  counts <- counts[order(counts$category, -counts$Freq, counts$family, method = "radix"), ]
  total <- as.integer(table(genes$subtype)[counts$category])
  data.frame("Expression category" = counts$category,
             "Family or functional group" = counts$family,
             "Classification rule" = unname(rule_text[counts$family]),
             "Count" = counts$Freq, "Total in category" = total,
             "Proportion" = counts$Freq / total, check.names = FALSE)
}

sheets <- list("Tissue-specificity" = summarize_sheet("tissue"),
               "Region-specificity" = summarize_sheet("region"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (sheet in names(sheets)) {
  write.table(sheets[[sheet]], file.path(out, paste0(sheet, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(sheets, file.path(out, "Table S10.xlsx"))
} else {
  message("The two TSVs contain the complete table. Install writexl for XLSX export.")
}
message("Wrote Table S10 to ", normalizePath(out))
