#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

root <- "/Users/yzjiang/Desktop/brain_pgene"
setwd(root)

regions <- sort(c("DFC", "MFC", "OFC", "VFC", "M1C", "IPC", "S1C", "A1C",
                  "ITC", "STC", "V1C", "AMY", "HIP", "STR", "CBC", "MD"))

parse_gtf_attr <- function(x, key) {
  pattern <- paste0(key, " \"([^\"]+)\"")
  hit <- regmatches(x, regexec(pattern, x))
  vapply(hit, function(y) if (length(y) >= 2) y[2] else NA_character_, character(1))
}

message("Reading gene annotations...")
gtf <- readLines("GTF/gencode.v39lift37.annotation.gtf")
gtf <- gtf[!grepl("^#", gtf)]
gtf_fields <- strsplit(gtf, "\t", fixed = TRUE)
gene_lines <- gtf_fields[vapply(gtf_fields, function(x) length(x) >= 9 && x[3] == "gene", logical(1))]
gene_anno <- data.frame(
  gene_id = sub("\\..*$", "", parse_gtf_attr(vapply(gene_lines, `[`, "", 9), "gene_id")),
  gene_name = parse_gtf_attr(vapply(gene_lines, `[`, "", 9), "gene_name"),
  stringsAsFactors = FALSE
) %>%
  distinct(gene_id, .keep_all = TRUE)

parent <- read.table("parent/pgene_dist_HiC_filtered.txt",
                     header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  mutate(
    Pgene = sub("\\..*$", "", Pgene),
    ParentGene = sub("\\..*$", "", ParentGene)
  ) %>%
  distinct(Pgene, .keep_all = TRUE) %>%
  select(Pgene, ParentGene, pgene_biotype = Type)

pgene_td <- readRDS("temporal_dynamic_expression/human/pgene_temporallyDynamicGene.rds")
pc_td <- readRDS("temporal_dynamic_expression/human/protein_coding_temporallyDynamicGene.rds")

comparison <- bind_rows(lapply(regions, function(region) {
  pg <- data.frame(
    Pgene = rownames(pgene_td[[region]]),
    region = region,
    pgene_trajectory = pgene_td[[region]]$type,
    stringsAsFactors = FALSE
  )
  pc <- data.frame(
    ParentGene = rownames(pc_td[[region]]),
    parent_trajectory = pc_td[[region]]$type,
    stringsAsFactors = FALSE
  )

  pg %>%
    inner_join(parent, by = "Pgene") %>%
    left_join(pc, by = "ParentGene") %>%
    mutate(
      parent_status = case_when(
        is.na(parent_trajectory) ~ "Parent not TD in same region",
        pgene_trajectory == parent_trajectory ~ "Same TD trajectory",
        TRUE ~ "Different TD trajectory"
      )
    )
}))

comparison <- comparison %>%
  left_join(gene_anno %>% rename(Pgene = gene_id, pgene_symbol = gene_name), by = "Pgene") %>%
  left_join(gene_anno %>% rename(ParentGene = gene_id, parent_symbol = gene_name), by = "ParentGene")

out_tsv <- "temporal_dynamic_expression/human/pgene_parent_TD_trajectory_comparison.tsv"
write.table(comparison, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

status_levels <- c("Same TD trajectory", "Different TD trajectory", "Parent not TD in same region")
status_colors <- c(
  "Same TD trajectory" = "#0072B2",
  "Different TD trajectory" = "#CC79A7",
  "Parent not TD in same region" = "#009E73"
)

status_df <- comparison %>%
  count(parent_status) %>%
  mutate(
    parent_status = factor(parent_status, levels = status_levels),
    fraction = n / sum(n),
    label = sprintf("%d (%.1f%%)", n, fraction * 100),
    plot_status = recode(
      as.character(parent_status),
      "Same TD trajectory" = "Same",
      "Different TD trajectory" = "Different",
      "Parent not TD in same region" = "Non-TD"
    ),
    plot_status = factor(plot_status, levels = c(
      "Same",
      "Different",
      "Non-TD"
    ))
  )

p_status <- ggplot(status_df, aes(x = plot_status, y = n, fill = parent_status)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.25) +
  geom_text(aes(label = label), vjust = -0.45, size = 3.6, color = "black") +
  scale_fill_manual(values = status_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.13))) +
  labs(x = "Parent protein-coding gene TD pattern",
       y = "Number of TD pseudogene across regions") +
  theme_bw(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

selected_pgenes <- c("CEND1P1", "DRAXINP1", "TUBB4BP3", "DNM1P51")
selected_info <- parent %>%
  left_join(gene_anno %>% rename(Pgene = gene_id, pgene_symbol = gene_name), by = "Pgene") %>%
  left_join(gene_anno %>% rename(ParentGene = gene_id, parent_symbol = gene_name), by = "ParentGene") %>%
  filter(pgene_symbol %in% selected_pgenes) %>%
  mutate(
    pair = paste0(pgene_symbol, " / ", parent_symbol),
    pair = factor(pair, levels = paste0(
      selected_pgenes, " / ",
      parent_symbol[match(selected_pgenes, pgene_symbol)]
    ))
  ) %>%
  arrange(pair)

lookup_td <- function(td_list, region, gene_id) {
  if (gene_id %in% rownames(td_list[[region]])) {
    td_list[[region]][gene_id, "type"]
  } else {
    "Non-TD"
  }
}

tile_df <- bind_rows(lapply(seq_len(nrow(selected_info)), function(i) {
  bind_rows(lapply(regions, function(region) {
    data.frame(
      pair = as.character(selected_info$pair[i]),
      region = region,
      gene_role = c("Pseudogene", "Parent gene"),
      trajectory = c(
        lookup_td(pgene_td, region, selected_info$Pgene[i]),
        lookup_td(pc_td, region, selected_info$ParentGene[i])
      ),
      stringsAsFactors = FALSE
    )
  }))
})) %>%
  mutate(
    pair = factor(pair, levels = rev(levels(selected_info$pair))),
    region = factor(region, levels = regions),
    x_center = as.numeric(region),
    y_center = as.numeric(pair),
    cell_id = paste(pair, region, gene_role, sep = "__")
  )

make_triangle <- function(x, y, role) {
  if (role == "Pseudogene") {
    data.frame(x = c(x - 0.5, x + 0.5, x - 0.5),
               y = c(y + 0.5, y + 0.5, y - 0.5))
  } else {
    data.frame(x = c(x - 0.5, x + 0.5, x + 0.5),
               y = c(y - 0.5, y - 0.5, y + 0.5))
  }
}

triangle_df <- bind_rows(lapply(seq_len(nrow(tile_df)), function(i) {
  coords <- make_triangle(tile_df$x_center[i], tile_df$y_center[i], tile_df$gene_role[i])
  cbind(tile_df[i, c("pair", "region", "gene_role", "trajectory", "cell_id")], coords)
}))

trajectory_colors <- c(
  "Falling" = "#FED439FF",
  "Rising" = "#709AE1FF",
  "U-shaped" = "#8A9197FF",
  "Inverted U-shaped" = "#D2AF81FF",
  "Non-TD" = "#000000"
)

p_examples <- ggplot(triangle_df, aes(x = x, y = y, group = cell_id, fill = trajectory)) +
  geom_polygon(color = "white", linewidth = 0.35) +
  scale_x_continuous(breaks = seq_along(regions), labels = regions, expand = c(0, 0)) +
  scale_y_continuous(
    breaks = seq_along(levels(tile_df$pair)),
    labels = levels(tile_df$pair),
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = trajectory_colors, drop = FALSE) +
  coord_fixed(ratio = 1) +
  labs(x = NULL, y = NULL, fill = "TD pattern") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black", size = 8.6),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(color = "black"),
    legend.text = element_text(color = "black")
  )

fig <- p_status + p_examples + plot_layout(widths = c(0.9, 1.8))

out_pdf <- "temporal_dynamic_expression/human/pgene_parent_TD_trajectory_comparison.pdf"
ggsave(out_pdf, fig, width = 12, height = 5.2, device = cairo_pdf)

message("Wrote: ", out_tsv)
message("Wrote: ", out_pdf)
