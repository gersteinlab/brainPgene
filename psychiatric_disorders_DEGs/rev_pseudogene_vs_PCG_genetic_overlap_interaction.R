#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})

root <- "/Users/yzjiang/Desktop/brain_pgene"
setwd(root)

out_dir <- "DEG_across_disorders/genetic_overlap_interaction"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

interaction_from_table <- function(pg, pc, analysis, subtype = NA_character_) {
  get1 <- function(x, col, alt = NULL) {
    use_col <- if (col %in% names(x)) col else alt
    as.numeric(x[[use_col]][1])
  }

  pa <- get1(pg, "a_overlap")
  pb <- get1(pg, "b_de_only", "b_deg_only")
  pc_only <- get1(pg, "c_hmagma_only", "c_egene_only")
  pd <- get1(pg, "d_neither")
  ca <- get1(pc, "a_overlap")
  cb <- get1(pc, "b_de_only", "b_deg_only")
  cc <- get1(pc, "c_hmagma_only", "c_egene_only")
  cd <- get1(pc, "d_neither")

  df <- data.frame(
    implicated = c(rep(1, pa), rep(0, pb), rep(1, pc_only), rep(0, pd),
                   rep(1, ca), rep(0, cb), rep(1, cc), rep(0, cd)),
    DEG = c(rep(1, pa), rep(1, pb), rep(0, pc_only), rep(0, pd),
            rep(1, ca), rep(1, cb), rep(0, cc), rep(0, cd)),
    gene_class = c(rep("pseudogene", pa + pb + pc_only + pd),
                   rep("protein_coding", ca + cb + cc + cd))
  )

  df$gene_class <- relevel(factor(df$gene_class), ref = "protein_coding")
  fit <- glm(implicated ~ DEG * gene_class, data = df, family = binomial())
  coef_name <- "DEG:gene_classpseudogene"

  data.frame(
    analysis = analysis,
    disease = pg$disease_short[1],
    subtype = subtype,
    pseudogene_OR = pg$odds_ratio[1],
    protein_coding_OR = pc$odds_ratio[1],
    interaction_OR = exp(coef(fit)[coef_name]),
    interaction_p_value = summary(fit)$coefficients[coef_name, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
}

# H-MAGMA overlap: DEGs are combined across up- and downregulated directions.
hmagma_stats <- read.delim("DEG_across_disorders/DEG/MAGMA/deg_hmagma_fisher_stats.txt") %>%
  mutate(
    gene_class = ifelse(gene_type == "Pseudogene", "pseudogene", "protein_coding"),
    disease_short = disease
  )

hmagma_interaction <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  pg <- hmagma_stats %>% filter(disease_short == dis, gene_class == "pseudogene")
  pc <- hmagma_stats %>% filter(disease_short == dis, gene_class == "protein_coding")
  interaction_from_table(pg, pc, analysis = "H-MAGMA")
})) %>%
  mutate(interaction_p_adj_bh = p.adjust(interaction_p_value, method = "BH"))

# eGene overlap: the existing analysis is separated by DEG direction.
eqtl_stats <- bind_rows(
  read.delim("DEG_across_disorders/DEG/eQTL/deg_eqtl_fisher_stats_pseudogene.txt") %>%
    mutate(gene_class = "pseudogene"),
  read.delim("DEG_across_disorders/DEG/eQTL/deg_eqtl_fisher_stats_proteincoding.txt") %>%
    mutate(gene_class = "protein_coding")
) %>%
  mutate(
    disease_short = recode(disease,
                           "Autism Spectrum Disorder" = "ASD",
                           "Bipolar Disorder" = "BD",
                           "Schizophrenia" = "SCZ")
  )

egene_interaction <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  bind_rows(lapply(c("upregulated", "downregulated"), function(direction) {
    pg <- eqtl_stats %>%
      filter(disease_short == dis, type == direction, gene_class == "pseudogene")
    pc <- eqtl_stats %>%
      filter(disease_short == dis, type == direction, gene_class == "protein_coding")
    interaction_from_table(pg, pc, analysis = "eGene", subtype = direction)
  }))
})) %>%
  mutate(interaction_p_adj_bh = p.adjust(interaction_p_value, method = "BH"))

write.table(hmagma_interaction,
            file.path(out_dir, "hmagma_pseudogene_vs_protein_coding_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(egene_interaction,
            file.path(out_dir, "egene_pseudogene_vs_protein_coding_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nH-MAGMA pseudogene vs protein-coding interaction:\n")
print(hmagma_interaction)
cat("\neGene pseudogene vs protein-coding interaction:\n")
print(egene_interaction)
