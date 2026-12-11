# Figure 2D: compare the Low region-specificity fraction in the plotted cohorts.
# Two comparisons are adjusted together, separately from Figure 2B comparisons.
input_dir <- "brain_vs._non-brain/region_specificity"
output_file <- "brain_vs._non-brain/tables/broad_region_expression_proportion_fisher_test.tsv"
input_files <- c(
  Pseudogene = "pgene_region_specificity.txt",
  Parent_gene = "parent_region_specificity.txt",
  Total_protein_coding = "pc_region_specificity.txt"
)
allowed_categories <- c(
  "Elevated in at least one region", "Low region-specificity", "Not detected"
)
cohorts <- lapply(input_files, function(filename) {
  x <- read.delim(file.path(input_dir, filename), stringsAsFactors = FALSE)
  stopifnot(
    all(c("row", "subtype") %in% names(x)),
    !anyNA(x$row), !anyNA(x$subtype), !anyDuplicated(x$row),
    all(x$subtype %in% allowed_categories)
  )
  x
})
x <- cohorts$Pseudogene
stopifnot(all(cohorts$Parent_gene$row %in% cohorts$Total_protein_coding$row))
broad_x <- sum(x$subtype == "Low region-specificity")
results <- lapply(c("Parent_gene", "Total_protein_coding"), function(reference) {
y <- cohorts[[reference]]
stopifnot(length(intersect(x$row, y$row)) == 0L)
broad_y <- sum(y$subtype == "Low region-specificity")
counts <- matrix(
  c(broad_x, nrow(x) - broad_x, broad_y, nrow(y) - broad_y),
  nrow = 2, byrow = TRUE,
  dimnames = list(c("Pseudogene", reference), c("Low_region_specificity", "Other"))
)
test <- fisher.test(counts, alternative = "two.sided", conf.level = 0.95)
# Independently verify the two-sided P-value by summing probabilities of
# equally or less probable tables under the fixed-margin hypergeometric null.
support <- seq.int(max(0, sum(counts[1, ]) - sum(counts[, 2])),
                   min(sum(counts[1, ]), sum(counts[, 1])))
mass <- dhyper(support, sum(counts[, 1]), sum(counts[, 2]), sum(counts[1, ]))
observed_mass <- dhyper(broad_x, sum(counts[, 1]), sum(counts[, 2]), sum(counts[1, ]))
direct_P <- sum(mass[mass <= observed_mass * (1 + 1e-7)])
stopifnot(abs(direct_P / test$p.value - 1) < 1e-10)
print(counts)
data.frame(
  comparison = paste("Pseudogene vs", reference),
  category = "Low region-specificity",
  pseudogene_broad = broad_x,
  pseudogene_other = nrow(x) - broad_x,
  pseudogene_total = nrow(x),
  reference_broad = broad_y,
  reference_other = nrow(y) - broad_y,
  reference_total = nrow(y),
  pseudogene_proportion = broad_x / nrow(x),
  reference_proportion = broad_y / nrow(y),
  difference_percentage_points = 100 * (broad_x / nrow(x) - broad_y / nrow(y)),
  odds_ratio_conditional_MLE = unname(test$estimate),
  odds_ratio_CI95_lower = test$conf.int[1],
  odds_ratio_CI95_upper = test$conf.int[2],
  P_value = test$p.value,
  test = "Two-sided Fisher's exact test",
  stringsAsFactors = FALSE
)
})
results <- do.call(rbind, results)
results$BH_adjusted_P_value <- p.adjust(results$P_value, method = "BH")
results$adjustment_family <- "Two Figure 2D comparisons"
dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
write.table(results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
print(results, digits = 8, row.names = FALSE)
