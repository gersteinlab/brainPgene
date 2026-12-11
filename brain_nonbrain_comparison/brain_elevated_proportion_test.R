# Figure 2B: compare the fraction of brain-elevated genes in the plotted cohorts.
# Each 2 x 2 table contrasts pseudogenes with one protein-coding reference cohort.
# Parent genes are included in the total protein-coding cohort, so the three
# cohorts are not treated as mutually exclusive rows of an omnibus test.

input_dir <- "brain_vs._non-brain/tissue_specificity"
output_file <- "brain_vs._non-brain/tables/brain_elevated_proportion_fisher_test.tsv"
input_files <- c(
  Pseudogene = "pgene_tissue_specificity.txt",
  Parent_gene = "parent_tissue_specificity.txt",
  Total_protein_coding = "pc_tissue_specificity.txt"
)
allowed_categories <- c(
  "Elevated in brain", "Elevated in non-brain", "Low tissue-specificity"
)
cohorts <- lapply(input_files, function(filename) {
  x <- read.delim(file.path(input_dir, filename), stringsAsFactors = FALSE)
  stopifnot(
    all(c("row", "subtype") %in% names(x)),
    !anyNA(x$row), !anyNA(x$subtype),
    !anyDuplicated(x$row),
    all(x$subtype %in% allowed_categories)
  )
  x
})
stopifnot(all(cohorts$Parent_gene$row %in% cohorts$Total_protein_coding$row))

results <- lapply(c("Parent_gene", "Total_protein_coding"), function(reference) {
  x <- cohorts$Pseudogene
  y <- cohorts[[reference]]
  stopifnot(length(intersect(x$row, y$row)) == 0L)
  elevated_x <- sum(x$subtype == "Elevated in brain")
  elevated_y <- sum(y$subtype == "Elevated in brain")
  counts <- matrix(
    c(elevated_x, nrow(x) - elevated_x,
      elevated_y, nrow(y) - elevated_y),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("Pseudogene", reference), c("Brain_elevated", "Other"))
  )
  test <- fisher.test(counts, alternative = "two.sided", conf.level = 0.95)
  data.frame(
    comparison = paste("Pseudogene vs", reference),
    pseudogene_brain_elevated = elevated_x,
    pseudogene_other = nrow(x) - elevated_x,
    pseudogene_total = nrow(x),
    reference_brain_elevated = elevated_y,
    reference_other = nrow(y) - elevated_y,
    reference_total = nrow(y),
    pseudogene_proportion = elevated_x / nrow(x),
    reference_proportion = elevated_y / nrow(y),
    difference_percentage_points = 100 * (elevated_x / nrow(x) - elevated_y / nrow(y)),
    odds_ratio_conditional_MLE = unname(test$estimate),
    odds_ratio_CI95_lower = test$conf.int[1],
    odds_ratio_CI95_upper = test$conf.int[2],
    P_value = test$p.value,
    test = "Two-sided Fisher's exact test",
    stringsAsFactors = FALSE
  )
})
results <- do.call(rbind, results)
# Adjust only the two Figure 2B comparisons stated in the manuscript.
results$BH_adjusted_P_value <- p.adjust(results$P_value, method = "BH")
results$adjustment_family <- "Two Figure 2B comparisons"
dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
write.table(results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
print(results, digits = 8, row.names = FALSE)
