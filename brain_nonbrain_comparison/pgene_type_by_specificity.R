suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# tissue-specificity
pgene_tissueSpec <- readRDS('brain_vs._non-brain/tissue_specificity/DEG_Pseudogene.rds')
pgene_tissueSpecDf <- data.frame(row = c(pgene_tissueSpec[[1]], pgene_tissueSpec[[2]], pgene_tissueSpec[[3]]),
                                 subtype = c(rep('Elevated in brain', length(pgene_tissueSpec[[1]])),
                                             rep('Elevated in non-brain', length(pgene_tissueSpec[[2]])),
                                             rep('Low tissue-specificity', length(pgene_tissueSpec[[3]]))),
                                 group = 'Tissue-specificity')
write.table(pgene_tissueSpecDf, 'brain_vs._non-brain/tissue_specificity/pgene_tissue_specificity2.txt', quote = F, sep = '\t', row.names = F)

#pgene_tissueSpec <- readRDS('brain_vs._non-brain/tissue_specificity/DEG_Pseudogene_nofilter.rds')
#pgene_tissueSpecDf <- data.frame(row = c(pgene_tissueSpec[[1]], pgene_tissueSpec[[2]], pgene_tissueSpec[[3]]),
#                                 subtype = c(rep('Elevated in brain', length(pgene_tissueSpec[[1]])),
#                                             rep('Elevated in non-brain', length(pgene_tissueSpec[[2]])),
#                                             rep('Low tissue-specificity', length(pgene_tissueSpec[[3]]))),
#                                 group = 'Tissue-specificity')
#write.table(pgene_tissueSpecDf, 'brain_vs._non-brain/tissue_specificity/pgene_tissue_specificity_nofilter.txt', quote = F, sep = '\t', row.names = F)

# region specificity
pgene_regionSpec <- readRDS('brain_vs._non-brain/region_specificity/DEG_Pseudogene.rds')
pgene_regionSpecDf <- data.frame(row = c(pgene_regionSpec[[1]], pgene_regionSpec[[2]], pgene_regionSpec[[3]]),
                                 subtype = c(rep('Elevated in at least one region', length(pgene_regionSpec[[1]])),
                                             rep('Low region-specificity', length(pgene_regionSpec[[2]])),
                                             rep('Not detected', length(pgene_regionSpec[[3]]))),
                                 group = 'Region-specificity')
write.table(pgene_regionSpecDf, 'brain_vs._non-brain/region_specificity/pgene_region_specificity.txt', quote = F, sep = '\t', row.names = F)

##
pgene_regionSpec <- readRDS('brain_vs._non-brain/region_specificity/DEG_Pseudogene_nofilter.rds')
pgene_regionSpecDf_nofilter <- data.frame(row = c(pgene_regionSpec[[1]], pgene_regionSpec[[2]], pgene_regionSpec[[3]]),
                                          subtype = c(rep('Elevated in at least one region', length(pgene_regionSpec[[1]])),
                                                      rep('Low region-specificity', length(pgene_regionSpec[[2]])),
                                                      rep('Not detected', length(pgene_regionSpec[[3]]))),
                                          group = 'Region-specificity')
write.table(pgene_regionSpecDf_nofilter, 'brain_vs._non-brain/region_specificity/pgene_region_specificity_nofilter.txt', quote = F, sep = '\t', row.names = F)


# Use the same parent mapping and unitary annotation as the Figure 2 analysis.
parent_pairs <- read.delim("parent/pgene_dist_HiC_filtered.txt")
unitary <- read.delim("parent/fasta/unitary_pgene.bed", header = FALSE,
                      quote = "", comment.char = "", fill = TRUE)
annotation <- bind_rows(
  transmute(parent_pairs, row = sub("\\..*$", "", Pgene), Type),
  transmute(unitary, row = sub("\\..*$", "", V28), Type = "Unitary")
) %>% distinct()

stopifnot(!anyDuplicated(pgene_tissueSpecDf$row),
          !anyDuplicated(pgene_regionSpecDf$row),
          setequal(pgene_tissueSpecDf$row, pgene_regionSpecDf$row))

# Each gene contributes once to each facet, even if it has multiple parent records.
cohort_annotation <- filter(annotation, row %in% pgene_tissueSpecDf$row)
stopifnot(!anyDuplicated(cohort_annotation$row),
          setequal(cohort_annotation$row, pgene_tissueSpecDf$row))

pgene_type_cols <- c(Duplicated = "#565DA8", Processed = "#9268AC", Unitary = "#749B58")
gene_classes <- bind_rows(pgene_regionSpecDf, pgene_tissueSpecDf) %>%
  left_join(cohort_annotation, by = "row") %>%
  mutate(Type = factor(Type, levels = names(pgene_type_cols)))
stopifnot(!anyNA(gene_classes$Type))

counts <- count(gene_classes, group, subtype, Type, name = "n")
counts$group <- factor(counts$group, levels = c("Region-specificity", "Tissue-specificity"))
stopifnot(all(xtabs(n ~ group, counts) == nrow(pgene_tissueSpecDf)))
bar_totals <- tapply(counts$n, counts$subtype, sum)
axis_max <- 5 * ceiling(max(bar_totals) * 1.04 / 5)

p <- ggplot(counts, aes(x = n, y = subtype, fill = Type)) +
  geom_col(width = 0.86, orientation = "y") +
  facet_wrap(vars(group), ncol = 1, scales = "free_y", axes = "all_x", axis.labels = "all_x") +
  scale_fill_manual(name = "Pseudogene type", values = pgene_type_cols) +
  scale_x_continuous(limits = c(0, axis_max), breaks = seq(0, axis_max, by = 25),
                     expand = expansion(mult = c(0.015, 0))) +
  labs(x = "Count", y = NULL) +
  theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(
    panel.grid.major = element_line(colour = "#E7E7E7", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#D9D9D9", colour = "#555555", linewidth = 0.4),
    strip.text = element_text(size = 11, colour = "black", margin = margin(2, 0, 2, 0)),
    panel.border = element_rect(colour = "#555555", linewidth = 0.4, fill = NA),
    axis.text = element_text(size = 11.5, colour = "black"),
    axis.title.x = element_text(size = 12),
    panel.spacing.y = grid::unit(5, "pt"),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.key.size = grid::unit(12, "pt"), legend.title = element_text(size = 11),
    legend.text = element_text(size = 11), legend.margin = margin(1, 0, 0, 0),
    plot.margin = margin(5, 8, 4, 5)
  )

ggsave("brain_vs._non-brain/pgene_subtype_by_specificity.pdf", plot = p,
       width = 11, height = 310 / 72, units = "in")
