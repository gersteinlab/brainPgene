#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

base_dir <- if (dir.exists("DEG_across_disorders/DEG")) {
  "DEG_across_disorders"
} else if (dir.exists("DEG")) {
  "."
} else {
  stop("Cannot locate the DEG directory. Run from the project root or DEG_across_disorders.")
}

read_de <- function(gene_class, disease_short) {
  subdir <- if (gene_class == "Pseudogene") "pgene" else "pc"
  read.table(
    file.path(
      base_dir,
      "DEG/Capstone",
      subdir,
      "raw",
      paste0(disease_short, "_DE.txt")
    ),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) %>%
    transmute(
      gene,
      disease_short,
      gene_class,
      log2FoldChange,
      padj,
      abs_log2FC = abs(log2FoldChange),
      direction = case_when(
        log2FoldChange > 0 ~ "Upregulated",
        log2FoldChange < 0 ~ "Downregulated",
        TRUE ~ NA_character_
      )
    )
}

# Figure 5A uses BH-adjusted P < 0.05 for both gene classes and does not apply
# an effect-size cutoff. Direction is defined by the DESeq2 log2FC sign.
fig5a_data <- bind_rows(
  read_de("Pseudogene", "ASD"),
  read_de("Pseudogene", "BD"),
  read_de("Pseudogene", "SCZ"),
  read_de("Protein-coding gene", "ASD"),
  read_de("Protein-coding gene", "BD"),
  read_de("Protein-coding gene", "SCZ")
) %>%
  filter(
    is.finite(log2FoldChange),
    !is.na(padj),
    padj < 0.05,
    abs_log2FC > 0,
    !is.na(direction)
  ) %>%
  mutate(
    disease_short = factor(disease_short, levels = c("ASD", "BD", "SCZ")),
    direction = factor(direction, levels = c("Upregulated", "Downregulated")),
    gene_class = factor(
      gene_class,
      levels = c("Pseudogene", "Protein-coding gene")
    )
  )

split_5a <- split(
  fig5a_data,
  interaction(fig5a_data$disease_short, fig5a_data$direction, drop = TRUE)
)

fig5a_wilcoxon <- bind_rows(lapply(split_5a, function(d) {
  wt <- wilcox.test(abs_log2FC ~ gene_class, data = d, exact = FALSE)
  data.frame(
    disease_short = as.character(d$disease_short[1]),
    direction = as.character(d$direction[1]),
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
    disease_short = factor(disease_short, levels = c("ASD", "BD", "SCZ")),
    direction = factor(direction, levels = c("Upregulated", "Downregulated"))
  )

class_fill_colors <- c(
  "Pseudogene" = "#E64B3566",
  "Protein-coding gene" = "#3C548866"
)
class_line_colors <- c(
  "Pseudogene" = "#E64B35",
  "Protein-coding gene" = "#3C5488"
)

log2FC <- ggplot(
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
    aes(x = disease_short, y = y_position, label = p_signif),
    inherit.aes = FALSE,
    size = 4.2
  ) +
  facet_grid(~direction) +
  scale_y_log10(expand = expansion(mult = c(0.03, 0))) +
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
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    axis.text = element_text(color = "black"),
    strip.background = element_rect(fill = "white")
  )

ggsave(
  file.path(base_dir, "DEG/Capstone/log2FC_comparison.pdf"),
  log2FC,
  width = 10,
  height = 8
)
