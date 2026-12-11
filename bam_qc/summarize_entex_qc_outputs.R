options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[[1]] else "reviewer4_qc_analysis/ENTEx_recomputed_qc"
manifest_file <- if (length(args) >= 2) args[[2]] else "reviewer4_qc_analysis/ENTEx_bam_manifest.tsv"

manifest <- read.delim(manifest_file, check.names = FALSE)
samples <- manifest$sample

num_from_sn <- function(lines, key) {
  hit <- grep(paste0("^SN\\t", key, ":"), lines, value = TRUE)
  if (length(hit) == 0) return(NA_real_)
  as.numeric(strsplit(hit[1], "\t")[[1]][3])
}

parse_percent <- function(line) {
  if (length(line) == 0) return(NA_real_)
  m <- regmatches(line, regexpr("[0-9.]+(?=%)", line, perl = TRUE))
  if (length(m) == 0) return(NA_real_)
  as.numeric(m)
}

parse_samtools_one <- function(sample) {
  stats_file <- file.path(outdir, "samtools", "stats", paste0(sample, ".stats.txt"))
  flagstat_file <- file.path(outdir, "samtools", "flagstat", paste0(sample, ".flagstat.txt"))
  idxstats_file <- file.path(outdir, "samtools", "idxstats", paste0(sample, ".idxstats.txt"))
  quickcheck_file <- file.path(outdir, "samtools", "quickcheck", paste0(sample, ".quickcheck.txt"))

  stats <- if (file.exists(stats_file)) readLines(stats_file, warn = FALSE) else character()
  flagstat <- if (file.exists(flagstat_file)) readLines(flagstat_file, warn = FALSE) else character()
  idxstats <- if (file.exists(idxstats_file)) read.delim(idxstats_file, header = FALSE) else data.frame()
  quickcheck <- if (file.exists(quickcheck_file)) readLines(quickcheck_file, warn = FALSE)[1] else NA

  total_reads <- num_from_sn(stats, "raw total sequences")
  mapped_reads <- num_from_sn(stats, "reads mapped")
  unmapped_reads <- num_from_sn(stats, "reads unmapped")
  mq0_reads <- num_from_sn(stats, "reads MQ0")
  duplicate_reads <- num_from_sn(stats, "reads duplicated")
  avg_length <- num_from_sn(stats, "average length")
  insert_size_average <- num_from_sn(stats, "insert size average")

  properly_paired_line <- grep("properly paired", flagstat, value = TRUE)
  properly_paired_rate <- parse_percent(properly_paired_line[1])

  chrM_mapped_reads <- NA_real_
  if (nrow(idxstats) > 0) {
    chrM_rows <- idxstats[idxstats[[1]] %in% c("chrM", "MT", "M"), , drop = FALSE]
    chrM_mapped_reads <- sum(chrM_rows[[3]], na.rm = TRUE)
  }

  data.frame(
    sample = sample,
    total_reads = total_reads,
    mapped_reads = mapped_reads,
    mapping_rate = 100 * mapped_reads / total_reads,
    unmapped_reads = unmapped_reads,
    properly_paired_rate = properly_paired_rate,
    duplicate_reads = duplicate_reads,
    duplicate_rate = 100 * duplicate_reads / mapped_reads,
    MQ0_reads = mq0_reads,
    MQ0_rate = 100 * mq0_reads / mapped_reads,
    average_read_length = avg_length,
    insert_size_average = insert_size_average,
    chrM_mapped_reads = chrM_mapped_reads,
    chrM_rate = 100 * chrM_mapped_reads / mapped_reads,
    quickcheck_status = quickcheck
  )
}

read_group_count <- function(lines, group) {
  hit <- grep(paste0("^", group, "\\s+"), lines, value = TRUE)
  if (length(hit) == 0) return(0)
  fields <- strsplit(trimws(hit[1]), "\\s+")[[1]]
  if (length(fields) < 3) return(0)
  suppressWarnings(as.numeric(fields[3]))
}

read_total_value <- function(lines, label) {
  hit <- grep(paste0("^", label, "\\b"), lines, value = TRUE)
  if (length(hit) == 0) return(NA_real_)
  fields <- strsplit(trimws(hit[1]), "\\s+")[[1]]
  suppressWarnings(as.numeric(tail(fields, 1)))
}

parse_infer <- function(lines) {
  failed <- grep("failed to determine", lines, value = TRUE)
  explained <- grep("Fraction of reads explained", lines, value = TRUE)
  failed_fraction <- suppressWarnings(as.numeric(tail(strsplit(trimws(failed[1]), "\\s+")[[1]], 1)))
  pattern_a <- suppressWarnings(as.numeric(tail(strsplit(trimws(explained[1]), "\\s+")[[1]], 1)))
  pattern_b <- suppressWarnings(as.numeric(tail(strsplit(trimws(explained[2]), "\\s+")[[1]], 1)))

  data_type <- if (any(grepl("PairEnd", lines, ignore.case = TRUE))) {
    "PairEnd"
  } else if (any(grepl("SingleEnd", lines, ignore.case = TRUE))) {
    "SingleEnd"
  } else {
    NA_character_
  }

  strandedness_call <- if (is.finite(pattern_a) && pattern_a >= 0.8) {
    "pattern_A"
  } else if (is.finite(pattern_b) && pattern_b >= 0.8) {
    "pattern_B"
  } else if (is.finite(pattern_a) || is.finite(pattern_b)) {
    "unstranded_or_ambiguous"
  } else {
    NA_character_
  }

  list(
    data_type = data_type,
    failed_fraction = failed_fraction,
    stranded_pattern_A_fraction = pattern_a,
    stranded_pattern_B_fraction = pattern_b,
    strandedness_call = strandedness_call
  )
}

parse_rseqc_one <- function(sample) {
  rd_file <- file.path(outdir, "rseqc", "read_distribution", paste0(sample, ".read_distribution.txt"))
  infer_file <- file.path(outdir, "rseqc", "infer_experiment", paste0(sample, ".infer_experiment.txt"))

  rd <- if (file.exists(rd_file)) readLines(rd_file, warn = FALSE) else character()
  infer <- if (file.exists(infer_file)) readLines(infer_file, warn = FALSE) else character()

  total_tags <- read_total_value(rd, "Total Tags")
  total_assigned_tags <- read_total_value(rd, "Total Assigned Tags")
  cds <- read_group_count(rd, "CDS_Exons")
  utr5 <- read_group_count(rd, "5'UTR_Exons")
  utr3 <- read_group_count(rd, "3'UTR_Exons")
  introns <- read_group_count(rd, "Introns")
  exonic <- cds + utr5 + utr3
  intergenic <- total_tags - total_assigned_tags
  infer_stats <- parse_infer(infer)

  data.frame(
    sample = sample,
    total_tags = total_tags,
    total_assigned_tags = total_assigned_tags,
    exonic_tags = exonic,
    exonic_fraction = 100 * exonic / total_tags,
    intronic_tags = introns,
    intronic_fraction = 100 * introns / total_tags,
    intergenic_or_unassigned_tags = intergenic,
    intergenic_or_unassigned_fraction = 100 * intergenic / total_tags,
    cds_exon_tags = cds,
    utr5_exon_tags = utr5,
    utr3_exon_tags = utr3,
    assigned_fraction = 100 * total_assigned_tags / total_tags,
    data_type = infer_stats$data_type,
    failed_fraction = infer_stats$failed_fraction,
    stranded_pattern_A_fraction = infer_stats$stranded_pattern_A_fraction,
    stranded_pattern_B_fraction = infer_stats$stranded_pattern_B_fraction,
    strandedness_call = infer_stats$strandedness_call,
    read_distribution_exit = as.integer(file.exists(rd_file)),
    infer_experiment_exit = as.integer(file.exists(infer_file))
  )
}

samtools_summary <- do.call(rbind, lapply(samples, parse_samtools_one))
rseqc_summary <- do.call(rbind, lapply(samples, parse_rseqc_one))

write.table(
  samtools_summary,
  file.path(outdir, "ENTEx_SAMtools_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  rseqc_summary,
  file.path(outdir, "ENTEx_RSeQC_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

message("Wrote summaries to: ", normalizePath(outdir))
