options(stringsAsFactors = FALSE)

# Create the sample list from the expression matrix in the study data directory.
# Run these two lines in the shell before running this script.
# mkdir -p reviewer4_qc_analysis
# head -n 1 brain_vs._non-brain/data/pgene_expression_ENTEx.tsv | cut -f2- | tr '\t' '\n' > reviewer4_qc_analysis/ENTEx_expression_samples_for_qc.txt
sample_list <- "reviewer4_qc_analysis/ENTEx_expression_samples_for_qc.txt"
metadata_file <- "metadata/ENTEx/meta_RNAseq_bam_ENTEx.csv"
out_file <- "reviewer4_qc_analysis/ENTEx_bam_manifest.tsv"

samples <- readLines(sample_list)
meta <- read.csv(metadata_file, check.names = FALSE)

required <- c("fileAccession", "fileName", "fileLink")
missing_cols <- setdiff(required, names(meta))
if (length(missing_cols) > 0) {
  stop("Missing required metadata columns: ", paste(missing_cols, collapse = ", "))
}

manifest <- meta[match(samples, meta$fileAccession), , drop = FALSE]
if (any(is.na(manifest$fileAccession))) {
  stop("Missing metadata rows for: ",
       paste(samples[is.na(manifest$fileAccession)], collapse = ", "))
}

keep_cols <- c(
  "fileAccession", "fileName", "fileLink", "tissue", "individualID",
  "experimentAccession", "libraryPrep", "isStranded", "runType"
)
keep_cols <- intersect(keep_cols, names(manifest))
manifest <- manifest[, keep_cols, drop = FALSE]
names(manifest)[names(manifest) == "fileAccession"] <- "sample"

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
write.table(manifest, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message("Wrote ", nrow(manifest), " ENTEx BAM records to: ", out_file)
