suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})


regions <- c("DFC","MFC","OFC","VFC","M1C","IPC","S1C","A1C",
             "ITC","STC","V1C","AMY","HIP","STR","CBC","MD")

# WGCNA module assignments
hs_modules <- readRDS("WGCNA/human_res.rds") %>% bind_rows()
mm_modules <- readRDS("WGCNA/macaque_res.rds") %>% bind_rows()

# Per-region sample sizes (from metadata)
hs_meta <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv")
mm_meta <- read.csv("metadata/NHP_macaque/meta_RNAseq_bam_Macaque.csv")
hs_n <- hs_meta %>% filter(tissue %in% regions) %>% count(tissue, name = "n_samples")
mm_n <- mm_meta %>% filter(tissue %in% regions) %>% count(tissue, name = "n_samples")

# Per-region module statistics
mod_stats <- function(modules) {
  modules %>%
    filter(!grepl("_0$", module)) %>%
    group_by(region, module) %>% summarise(size = n(), .groups = "drop") %>%
    group_by(region) %>%
    summarise(n_modules = n(),
              median_size = median(size),
              mean_size = mean(size),
              total_size = sum(size),
              .groups = "drop")
}

hs_stats <- mod_stats(hs_modules) %>% inner_join(hs_n, by = c("region" = "tissue"))
mm_stats <- mod_stats(mm_modules) %>% inner_join(mm_n, by = c("region" = "tissue"))

run_cor <- function(d, sp) {
  metrics <- c("n_modules", "median_size", "mean_size")
  res <- lapply(metrics, function(m) {
    s <- cor.test(d$n_samples, d[[m]], method = "spearman", exact = FALSE)
    p <- cor.test(d$n_samples, d[[m]], method = "pearson")
    data.frame(species = sp, metric = m,
               spearman_rho = round(s$estimate, 3),
               spearman_p = signif(s$p.value, 3),
               pearson_r = round(p$estimate, 3),
               pearson_p = signif(p$p.value, 3))
  }) %>% bind_rows()
  return(res)
}

cor_results <- bind_rows(run_cor(hs_stats, "human"),
                         run_cor(mm_stats, "macaque"))

cat("\n=== Per-region module statistics: Human ===\n")
print(hs_stats)
cat("\n=== Per-region module statistics: Macaque ===\n")
print(mm_stats)
cat("\n=== Correlation: per-region sample size vs. module statistics ===\n")
print(cor_results, row.names = FALSE)

dir.create("WGCNA/module_size_vs_n", showWarnings = FALSE, recursive = TRUE)
write.table(cor_results, "WGCNA/module_size_vs_n/correlation_summary.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hs_stats, "WGCNA/module_size_vs_n/human_module_stats.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mm_stats, "WGCNA/module_size_vs_n/macaque_module_stats.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

metric_labels <- c(
  n_modules   = "Number of modules",
  median_size = "Median module size",
  mean_size   = "Mean module size"
)

plot_panel <- function(d, metric, sp, show_title = FALSE) {
  rho <- cor.test(d$n_samples, d[[metric]], method = "spearman", exact = FALSE)$estimate
  p   <- cor.test(d$n_samples, d[[metric]], method = "spearman", exact = FALSE)$p.value
  lab <- sprintf("rho==%.2f~~italic(P)==%.2f", round(rho, 2), round(p, 2))
  ggplot(d, aes(x = n_samples, y = .data[[metric]])) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15, color = "#1f78b4") +
    geom_point(size = 2, color = "#1f78b4") +
    annotate("text", x = min(d$n_samples), y = max(d[[metric]]),
             label = lab, parse = TRUE,
             hjust = 0, vjust = 1, size = 3.5, color = "black") +
    labs(title = if (show_title) sp else NULL,
         x = "Per-region sample size",
         y = metric_labels[[metric]]) +
    theme_bw(base_size = 11) +
    theme(axis.text = element_text(color = "black"),
          plot.title = element_text(face = "bold"))
}

plot_row <- function(d, sp) {
  p1 <- plot_panel(d, "n_modules",   sp, show_title = TRUE)
  p2 <- plot_panel(d, "median_size", sp)
  p3 <- plot_panel(d, "mean_size",   sp)
  p1 | p2 | p3
}

p <- plot_row(hs_stats, "Human") / plot_row(mm_stats, "Macaque")
ggsave("WGCNA/module_size_vs_n/scatter_module_vs_sample_size.pdf",
       p, width = 10, height = 6.5)

cat("\nSaved: WGCNA/module_size_vs_n/\n")
