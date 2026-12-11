#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(eulerr)
})

project_root <- getwd()
output_dir <- file.path(project_root, "DEG_across_disorders", "Figure5_log2FC_direction")

figure_dir <- file.path(output_dir, "figures")
table_dir <- file.path(output_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

input_root <- file.path(
  project_root, "DEG_across_disorders", "DEG", "Capstone"
)

read_de <- function(gene_class, disease_short) {
  subdir <- if (gene_class == "Pseudogene") "pgene" else "pc"
  path <- file.path(input_root, subdir, "raw", paste0(disease_short, "_DE.txt"))
  read.delim(path, stringsAsFactors = FALSE, check.names = FALSE) %>%
    transmute(
      gene,
      log2FoldChange,
      pvalue,
      padj,
      ratio,
      old_direction = if_else(
        ratio > 1, "Upregulated", "Downregulated"
      ),
      direction = case_when(
        log2FoldChange > 0 ~ "Upregulated",
        log2FoldChange < 0 ~ "Downregulated",
        TRUE ~ NA_character_
      ),
      gene_class = gene_class,
      disease_short = disease_short,
      abs_log2FC = abs(log2FoldChange)
    )
}

de_all <- bind_rows(
  read_de("Pseudogene", "ASD"),
  read_de("Pseudogene", "BD"),
  read_de("Pseudogene", "SCZ"),
  read_de("Protein-coding gene", "ASD"),
  read_de("Protein-coding gene", "BD"),
  read_de("Protein-coding gene", "SCZ")
) %>%
  filter(
    is.finite(log2FoldChange),
    is.finite(padj),
    !is.na(direction)
  ) %>%
  mutate(
    is_figure5a = padj < 0.05 & abs_log2FC > 0,
    is_final_deg = case_when(
      gene_class == "Pseudogene" ~ padj < 0.05 & abs_log2FC > 0,
      gene_class == "Protein-coding gene" ~
        padj < 0.05 & abs_log2FC > 0.2,
      TRUE ~ FALSE
    ),
    direction = factor(
      direction, levels = c("Upregulated", "Downregulated")
    ),
    gene_class = factor(
      gene_class, levels = c("Pseudogene", "Protein-coding gene")
    ),
    disease_short = factor(
      disease_short, levels = c("ASD", "BD", "SCZ")
    )
  )

write.table(
  de_all,
  file.path(table_dir, "all_DESeq2_results_with_revised_direction.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---------------------------------------------------------------------------
# Figure 5A: FDR-significant genes, no effect-size threshold for either class
# ---------------------------------------------------------------------------

fig5a_data <- de_all %>% filter(is_figure5a)

fig5a_summary <- fig5a_data %>%
  group_by(disease_short, direction, gene_class) %>%
  summarise(
    n = n(),
    median_abs_log2FC = median(abs_log2FC),
    mean_abs_log2FC = mean(abs_log2FC),
    .groups = "drop"
  )

split_5a <- split(
  fig5a_data,
  interaction(
    fig5a_data$disease_short,
    fig5a_data$direction,
    drop = TRUE
  )
)

fig5a_wilcoxon <- bind_rows(lapply(split_5a, function(d) {
  wt <- wilcox.test(
    abs_log2FC ~ gene_class,
    data = d,
    exact = FALSE
  )
  data.frame(
    disease_short = as.character(d$disease_short[1]),
    direction = as.character(d$direction[1]),
    n_pseudogene = sum(d$gene_class == "Pseudogene"),
    n_protein_coding = sum(d$gene_class == "Protein-coding gene"),
    statistic = unname(wt$statistic),
    p_value = wt$p.value,
    y_position = max(d$abs_log2FC) * 1.35,
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(
    p_adj_bh = p.adjust(p_value, method = "BH"),
    p_signif = case_when(
      p_adj_bh < 1e-4 ~ "****",
      p_adj_bh < 1e-3 ~ "***",
      p_adj_bh < 1e-2 ~ "**",
      p_adj_bh < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    disease_short = factor(
      disease_short, levels = c("ASD", "BD", "SCZ")
    ),
    direction = factor(
      direction, levels = c("Upregulated", "Downregulated")
    )
  )

write.table(
  fig5a_summary,
  file.path(table_dir, "Figure5A_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  fig5a_wilcoxon %>% select(-y_position),
  file.path(table_dir, "Figure5A_wilcoxon.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

class_fill_colors <- c(
  "Pseudogene" = "#E64B3566",
  "Protein-coding gene" = "#3C548866"
)
class_line_colors <- c(
  "Pseudogene" = "#E64B35",
  "Protein-coding gene" = "#3C5488"
)

p5a <- ggplot(
  fig5a_data,
  aes(
    x = disease_short,
    y = abs_log2FC,
    fill = gene_class,
    color = gene_class
  )
) +
  stat_boxplot(
    geom = "errorbar",
    width = 0.38,
    linewidth = 0.7,
    position = position_dodge(width = 0.9),
    show.legend = FALSE
  ) +
  geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    linewidth = 0.7,
    position = position_dodge(width = 0.9)
  ) +
  geom_text(
    data = fig5a_wilcoxon,
    aes(
      x = disease_short,
      y = y_position,
      label = p_signif
    ),
    inherit.aes = FALSE,
    size = 4.2
  ) +
  facet_grid(~direction) +
  scale_y_log10(expand = expansion(mult = c(0.03, 0))) +
  # Fix the displayed log-scale range without changing the data or tests.
  coord_cartesian(ylim = c(0.01, 100), expand = TRUE) +
  scale_fill_manual(values = class_fill_colors, guide = "none") +
  scale_color_manual(
    values = class_line_colors,
    guide = guide_legend(
      override.aes = list(fill = unname(class_fill_colors))
    )
  ) +
  labs(
    x = "Brain disorder",
    y = expression(group("|", log[2] * FoldChange, "|")),
    fill = NULL,
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    axis.text = element_text(color = "black"),
    strip.background = element_rect(fill = "white")
  )

ggsave(
  file.path(figure_dir, "Figure5A_log2FC_direction.pdf"),
  p5a, width = 10, height = 8
)
ggsave(
  file.path(figure_dir, "Figure5A_log2FC_direction.png"),
  p5a, width = 10, height = 8, dpi = 300
)

# ---------------------------------------------------------------------------
# Figure 5B: final DEG definitions and DESeq2 log2FC direction
# ---------------------------------------------------------------------------

fig5b_data <- de_all %>% filter(is_final_deg)

get_sets <- function(gene_class_name, direction_name) {
  d <- fig5b_data %>%
    filter(
      as.character(gene_class) == gene_class_name,
      as.character(direction) == direction_name
    )
  list(
    ASD = unique(as.character(d$gene[d$disease_short == "ASD"])),
    BD = unique(as.character(d$gene[d$disease_short == "BD"])),
    SCZ = unique(as.character(d$gene[d$disease_short == "SCZ"]))
  )
}

venn_region_table <- function(sets, gene_class_name, direction_name) {
  A <- sets$ASD
  B <- sets$BD
  C <- sets$SCZ
  abc <- Reduce(intersect, list(A, B, C))
  ab <- setdiff(intersect(A, B), C)
  ac <- setdiff(intersect(A, C), B)
  bc <- setdiff(intersect(B, C), A)
  data.frame(
    gene_class = gene_class_name,
    direction = direction_name,
    region = c(
      "ASD_only", "BD_only", "SCZ_only",
      "ASD_BD_only", "ASD_SCZ_only", "BD_SCZ_only",
      "ASD_BD_SCZ"
    ),
    count = c(
      length(setdiff(A, union(B, C))),
      length(setdiff(B, union(A, C))),
      length(setdiff(C, union(A, B))),
      length(ab), length(ac), length(bc), length(abc)
    ),
    stringsAsFactors = FALSE
  )
}

membership_table <- function(sets, gene_class_name, direction_name) {
  genes <- sort(unique(unlist(sets)))
  data.frame(
    gene = genes,
    gene_class = gene_class_name,
    direction = direction_name,
    ASD = genes %in% sets$ASD,
    BD = genes %in% sets$BD,
    SCZ = genes %in% sets$SCZ,
    stringsAsFactors = FALSE
  )
}

make_euler <- function(sets) {
  A <- sets$ASD
  B <- sets$BD
  C <- sets$SCZ
  abc <- Reduce(intersect, list(A, B, C))
  euler(c(
    ASD = length(setdiff(A, union(B, C))),
    BD = length(setdiff(B, union(A, C))),
    SCZ = length(setdiff(C, union(A, B))),
    "ASD&BD" = length(setdiff(intersect(A, B), C)),
    "ASD&SCZ" = length(setdiff(intersect(A, C), B)),
    "BD&SCZ" = length(setdiff(intersect(B, C), A)),
    "ASD&BD&SCZ" = length(abc)
  ))
}

venn_specs <- list(
  list("Pseudogene", "Upregulated"),
  list("Pseudogene", "Downregulated"),
  list("Protein-coding gene", "Upregulated"),
  list("Protein-coding gene", "Downregulated")
)

venn_sets <- lapply(venn_specs, function(spec) {
  get_sets(spec[[1]], spec[[2]])
})
venn_models <- lapply(venn_sets, make_euler)

fig5b_regions <- bind_rows(lapply(seq_along(venn_specs), function(i) {
  venn_region_table(
    venn_sets[[i]], venn_specs[[i]][[1]], venn_specs[[i]][[2]]
  )
}))
fig5b_membership <- bind_rows(lapply(seq_along(venn_specs), function(i) {
  membership_table(
    venn_sets[[i]], venn_specs[[i]][[1]], venn_specs[[i]][[2]]
  )
}))

write.table(
  fig5b_regions,
  file.path(table_dir, "Figure5B_overlap_regions.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  fig5b_membership,
  file.path(table_dir, "Figure5B_gene_membership.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

venn_fills <- c(
  ASD = "#8E63CECC",
  BD = "#E69F00CC",
  SCZ = "#009E73CC"
)

draw_euler_panel <- function(model, title_text, newpage = TRUE) {
  gram <- plot(
    model,
    quantities = TRUE,
    labels = list(font = 2),
    fills = list(fill = venn_fills, alpha = 0.82),
    edges = list(col = "grey20"),
    main = title_text
  )
  plot(gram, newpage = newpage)
}

for (i in seq_along(venn_specs)) {
  safe_class <- if (venn_specs[[i]][[1]] == "Pseudogene") {
    "Pseudogene"
  } else {
    "ProteinCoding"
  }
  safe_direction <- venn_specs[[i]][[2]]
  title_text <- paste(venn_specs[[i]][[1]], "-", safe_direction)
  pdf(
    file.path(
      figure_dir,
      paste0("Figure5B_", safe_class, "_", safe_direction, ".pdf")
    ),
    width = 5, height = 5
  )
  draw_euler_panel(venn_models[[i]], title_text)
  dev.off()
  png(
    file.path(
      figure_dir,
      paste0("Figure5B_", safe_class, "_", safe_direction, ".png")
    ),
    width = 1500, height = 1500, res = 300
  )
  draw_euler_panel(venn_models[[i]], title_text)
  dev.off()
}

draw_figure5b_combined <- function() {
  grid::grid.newpage()
  lay <- grid::grid.layout(2, 2)
  grid::pushViewport(grid::viewport(layout = lay))
  for (i in seq_along(venn_models)) {
    row <- if (i <= 2) 1 else 2
    col <- if (i %% 2 == 1) 1 else 2
    grid::pushViewport(
      grid::viewport(layout.pos.row = row, layout.pos.col = col)
    )
    title_text <- paste(venn_specs[[i]][[1]], "-", venn_specs[[i]][[2]])
    draw_euler_panel(venn_models[[i]], title_text, newpage = FALSE)
    grid::popViewport()
  }
  grid::popViewport()
}

pdf(
  file.path(figure_dir, "Figure5B_log2FC_direction.pdf"),
  width = 10, height = 10
)
draw_figure5b_combined()
dev.off()
png(
  file.path(figure_dir, "Figure5B_log2FC_direction.png"),
  width = 3000, height = 3000, res = 300
)
draw_figure5b_combined()
dev.off()

# ---------------------------------------------------------------------------
# Figure 5C: final DEG definitions, log2FC direction, and eGene overlap
# ---------------------------------------------------------------------------

eqtl_path <- file.path(
  project_root,
  "DEG_across_disorders", "DEG", "eQTL",
  "Brain_Frontal_Cortex_BA9.v7.signif_variant_gene_pairs.txt"
)
eqtl_df <- read.delim(eqtl_path, stringsAsFactors = FALSE)
eqtl_genes <- unique(sub("\\..*", "", eqtl_df$gene_id))

fig5c_data <- de_all %>%
  mutate(is_eGene = gene %in% eqtl_genes)

fig5c_summary <- fig5c_data %>%
  filter(is_final_deg) %>%
  group_by(disease_short, direction, gene_class) %>%
  summarise(
    total_DEG = n(),
    eGene_overlap_count = sum(is_eGene),
    percent_overlap = 100 * eGene_overlap_count / total_DEG,
    .groups = "drop"
  )

fig5c_fisher_counts <- fig5c_data %>%
  group_by(disease_short, direction, gene_class) %>%
  summarise(
    a_overlap = sum(is_final_deg & is_eGene),
    b_deg_only = sum(is_final_deg & !is_eGene),
    c_egene_only = sum(!is_final_deg & is_eGene),
    d_neither = sum(!is_final_deg & !is_eGene),
    universe_n = n(),
    .groups = "drop"
  )

fig5c_fisher <- bind_rows(lapply(
  seq_len(nrow(fig5c_fisher_counts)),
  function(i) {
    x <- fig5c_fisher_counts[i, ]
    ft <- fisher.test(
      matrix(
        c(
          x$a_overlap, x$b_deg_only,
          x$c_egene_only, x$d_neither
        ),
        nrow = 2, byrow = TRUE
      ),
      alternative = "greater"
    )
    x %>%
      mutate(
        odds_ratio = unname(ft$estimate),
        p_value = ft$p.value
      )
  }
)) %>%
  group_by(gene_class) %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.table(
  fig5c_summary,
  file.path(table_dir, "Figure5C_eGene_overlap_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  fig5c_fisher,
  file.path(table_dir, "Figure5C_eGene_fisher.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

direction_colors <- c(
  "Upregulated" = "#1F77B4",
  "Downregulated" = "#FF7F0E"
)

p5c <- ggplot(
  fig5c_summary,
  aes(x = disease_short, y = percent_overlap, fill = direction)
) +
  geom_col(position = "dodge", width = 0.72) +
  facet_wrap(~gene_class, nrow = 1) +
  scale_fill_manual(values = direction_colors) +
  labs(
    x = NULL,
    y = "Percentage of DEGs overlapping eGenes (%)",
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    axis.text = element_text(color = "black"),
    strip.background = element_rect(fill = "white")
  )

ggsave(
  file.path(figure_dir, "Figure5C_log2FC_direction.pdf"),
  p5c, width = 7, height = 4.5
)
ggsave(
  file.path(figure_dir, "Figure5C_log2FC_direction.png"),
  p5c, width = 7, height = 4.5, dpi = 300
)

# ---------------------------------------------------------------------------
# Audit: FPKM-ratio direction versus DESeq2 log2FC direction
# ---------------------------------------------------------------------------

discordant <- de_all %>%
  filter(old_direction != as.character(direction))

discordance_summary <- bind_rows(
  de_all %>%
    filter(is_figure5a) %>%
    group_by(disease_short, gene_class) %>%
    summarise(
      analysis_set = "Figure5A_FDR_significant_no_FC_cutoff",
      n_total = n(),
      n_discordant = sum(old_direction != as.character(direction)),
      fraction_discordant = n_discordant / n_total,
      .groups = "drop"
    ),
  de_all %>%
    filter(is_final_deg) %>%
    group_by(disease_short, gene_class) %>%
    summarise(
      analysis_set = "Figure5B_C_final_DEG",
      n_total = n(),
      n_discordant = sum(old_direction != as.character(direction)),
      fraction_discordant = n_discordant / n_total,
      .groups = "drop"
    )
)

write.table(
  discordance_summary,
  file.path(table_dir, "direction_discordance_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  discordant,
  file.path(table_dir, "direction_discordant_genes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---------------------------------------------------------------------------
# Canonical in-place outputs used by the original Figure 5 workflow
# ---------------------------------------------------------------------------

canonical_capstone_dir <- input_root
canonical_pgene_dir <- file.path(input_root, "pgene")
canonical_pc_dir <- file.path(input_root, "pc")
canonical_eqtl_dir <- file.path(
  project_root, "DEG_across_disorders", "DEG", "eQTL"
)

canonical_copies <- c(
  file.copy(
    file.path(figure_dir, "Figure5A_log2FC_direction.pdf"),
    file.path(canonical_capstone_dir, "log2FC_comparison.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5A_log2FC_direction.png"),
    file.path(canonical_capstone_dir, "log2FC_comparison.png"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_Pseudogene_Upregulated.pdf"),
    file.path(canonical_pgene_dir, "pgene_upregulated.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_Pseudogene_Downregulated.pdf"),
    file.path(canonical_pgene_dir, "pgene_downregulated.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_ProteinCoding_Upregulated.pdf"),
    file.path(canonical_pc_dir, "pc_upregulated.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_ProteinCoding_Downregulated.pdf"),
    file.path(canonical_pc_dir, "pc_downregulated.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_log2FC_direction.pdf"),
    file.path(canonical_capstone_dir, "Figure5B.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5B_log2FC_direction.png"),
    file.path(canonical_capstone_dir, "Figure5B.png"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5C_log2FC_direction.pdf"),
    file.path(canonical_eqtl_dir, "perc_DEG_overlap_eQTL.pdf"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(figure_dir, "Figure5C_log2FC_direction.png"),
    file.path(canonical_eqtl_dir, "perc_DEG_overlap_eQTL.png"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(table_dir, "Figure5A_wilcoxon.tsv"),
    file.path(canonical_capstone_dir, "wilcox_test.txt"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(table_dir, "Figure5B_overlap_regions.tsv"),
    file.path(canonical_capstone_dir, "Figure5B_overlap_regions.tsv"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(table_dir, "Figure5B_gene_membership.tsv"),
    file.path(canonical_capstone_dir, "Figure5B_gene_membership.tsv"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(table_dir, "Figure5C_eGene_overlap_summary.tsv"),
    file.path(canonical_eqtl_dir, "Figure5C_eGene_overlap_summary.tsv"),
    overwrite = TRUE
  ),
  file.copy(
    file.path(table_dir, "Figure5C_eGene_fisher.tsv"),
    file.path(canonical_eqtl_dir, "Figure5C_eGene_fisher.tsv"),
    overwrite = TRUE
  )
)

if (!all(canonical_copies)) {
  stop("At least one canonical Figure 5A-C output could not be replaced.")
}

message(
  "Completed revised Figure 5A-C outputs and replaced canonical files in ",
  canonical_capstone_dir, " and ", canonical_eqtl_dir
)
