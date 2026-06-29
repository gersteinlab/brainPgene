# Visualize parameter-sensitivity analyses for the TD-gene classification.
#   r2-sweep      : produced by rev_TDG_parameter_sensitivity.R
#   vertex margin : produced by rev_TDG_vertex_margin.R
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggsci)
})
setwd("/Users/yzjiang/Desktop/brain_pgene")

IN_DIR  <- "temporal_dynamic_expression/parameter_sensitivity"
OUT_DIR <- IN_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- Region + category orderings ----------
region_order <- c("A1C","AMY","CBC","DFC","HIP","IPC","ITC","M1C",
                  "MD","MFC","OFC","S1C","STC","STR","V1C","VFC")

cat_order <- c("Falling","Rising","U-shaped","Inverted U-shaped")
cat_colors <- c(
  "Falling"           = "#E64B35",
  "Rising"            = "#3C5488",
  "U-shaped"          = "#00A087",
  "Inverted U-shaped" = "#F39B7F"
)

# ---------- Helpers ----------
read_long <- function(path, gene_label, sweep_var) {
  df <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE)
  df_long <- df %>%
    pivot_longer(cols = c("Rising","Falling","U-shaped","Inverted U-shaped"),
                 names_to = "category", values_to = "n") %>%
    group_by(region, .data[[sweep_var]]) %>%
    mutate(prop = if (sum(n) > 0) n / sum(n) else rep(0, dplyr::n())) %>%
    ungroup() %>%
    mutate(region   = factor(region, levels = region_order),
           !!sweep_var := factor(.data[[sweep_var]],
                                 levels = sort(unique(.data[[sweep_var]]))),
           category = factor(category, levels = cat_order),
           gene     = gene_label)
  list(wide = df, long = df_long)
}

make_stack <- function(d_long, title, sweep_var, x_lab) {
  total_per <- d_long %>%
    group_by(region, .data[[sweep_var]]) %>%
    summarise(n_TD = sum(n), .groups = "drop")
  ggplot(d_long, aes(x = .data[[sweep_var]], y = prop, fill = category)) +
    geom_bar(stat = "identity", position = "fill", width = 0.85) +
    geom_text(data = total_per,
              aes(x = .data[[sweep_var]], y = 1.02,
                  label = format(n_TD, big.mark = ",", trim = TRUE),
                  fill = NULL),
              size = 2.4, vjust = 0) +
    facet_wrap(~ region, nrow = 2) +
    scale_fill_simpsons() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = x_lab, y = "Proportion of TD genes",
         fill = NULL, title = title) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          axis.text = element_text(color = "black"),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"))
}

# ============================================================
# 1) r^2 sweep — proportional composition per region
# ============================================================
pg_r <- read_long(file.path(IN_DIR, "human_pgene_sensitivity.tsv"),
                  "Pseudogene", "rsq")
pc_r <- read_long(file.path(IN_DIR, "human_pc_sensitivity.tsv"),
                  "Protein-coding gene", "rsq")

p_stack_r <- make_stack(pg_r$long, "Human pseudogenes", "rsq",
                        expression(italic(r)^2 ~ "threshold")) /
             make_stack(pc_r$long, "Human protein-coding genes", "rsq",
                        expression(italic(r)^2 ~ "threshold")) +
             plot_layout(guides = "collect") &
             theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "rsq_sensitivity_stacked_bar.pdf"),
       p_stack_r, width = 14, height = 10)

# ============================================================
# 2) Vertex margin (per-gene deterministic robustness)
# ============================================================
read_margin <- function(path, gene_label) {
  if (!file.exists(path)) return(NULL)
  df <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE)
  df %>%
    mutate(region   = factor(region, levels = region_order),
           type     = factor(type, levels = cat_order),
           gene     = gene_label,
           # cap normalized margin at 1 for display; raw value preserved
           margin_capped = pmin(margin_norm, 1, na.rm = FALSE))
}

mg_pg <- read_margin(file.path(IN_DIR, "human_pgene_margin.tsv"), "Pseudogene")
mg_pc <- read_margin(file.path(IN_DIR, "human_pc_margin.tsv"),    "Protein-coding gene")

if (!is.null(mg_pg) && !is.null(mg_pc)) {
  margin_all <- bind_rows(mg_pg, mg_pc) %>%
    mutate(gene = factor(gene, levels = c("Pseudogene","Protein-coding gene")))

  # 2a) Per-region margin distributions
  p_margin_box <- ggplot(margin_all, aes(x = region, y = margin_norm, fill = gene)) +
    geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.4) +
    geom_hline(yintercept = 0.1, linetype = "dashed", color = "grey40") +
    coord_cartesian(ylim = c(0, 1.5)) +
    scale_fill_manual(values = c("Pseudogene" = "#3C5488",
                                 "Protein-coding gene" = "#E64B35")) +
    labs(x = NULL,
         y = "Vertex margin (normalized to time span)",
         fill = NULL,
         title = "Per-gene category-assignment margin") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          axis.text  = element_text(color = "black"),
          legend.position = "bottom")
  ggsave(file.path(OUT_DIR, "margin_per_region.pdf"), p_margin_box,
         width = 11, height = 5)

  # 2b) ECDF by category (show that U / Inv-U have lower margin than monotonic)
  p_ecdf <- ggplot(margin_all %>% filter(!is.na(margin_norm)),
                   aes(x = pmin(margin_norm, 1.5), color = type)) +
    stat_ecdf(geom = "step", linewidth = 0.8) +
    facet_wrap(~ gene) +
    scale_color_manual(values = cat_colors) +
    geom_vline(xintercept = 0.1, linetype = "dashed", color = "grey40") +
    labs(x = "Vertex margin (capped at 1.5 for display)",
         y = "Cumulative fraction of TD genes",
         color = NULL,
         title = "Margin ECDF by temporal category") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          axis.text  = element_text(color = "black"),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom")
  ggsave(file.path(OUT_DIR, "margin_ecdf_by_category.pdf"), p_ecdf,
         width = 10, height = 4.5)

  # 2c) Numerical summary: % high-confidence per region/gene/category,
  # restricted to genes with a quadratic fit (axis is defined). Genes whose
  # stepwise procedure dropped the quadratic term (axis = NA) have a
  # different boundary geometry (beta1 = 0) and are excluded from this
  # margin analysis; they are reported separately as n_linear_excluded.
  MARGIN_THRESH <- 0.1
  margin_summary <- margin_all %>%
    group_by(gene, region, type) %>%
    summarise(n_total           = n(),
              n_linear_excluded = sum(is.na(margin_norm)),
              n_quadratic       = sum(!is.na(margin_norm)),
              n_highmargin      = sum(!is.na(margin_norm) & margin_norm >= MARGIN_THRESH),
              pct_highmargin    = ifelse(n_quadratic > 0,
                                         round(100 * n_highmargin / n_quadratic, 1),
                                         NA_real_),
              median_margin     = round(median(margin_norm, na.rm = TRUE), 3),
              .groups = "drop")
  write.table(margin_summary,
              file.path(OUT_DIR, "margin_summary_by_region_category.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  message("Margin TSVs not found yet; run rev_TDG_vertex_margin.R first.")
}

cat("Done. Figures and tables written to:", OUT_DIR, "\n")
