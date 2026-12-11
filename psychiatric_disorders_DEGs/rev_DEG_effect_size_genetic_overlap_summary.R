#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})


out_dir <- "revision_text"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

clean_id <- function(x) sub("\\..*$", "", x)

parse_gtf_attr <- function(x, key) {
  pattern <- paste0(key, " \"([^\"]+)\"")
  hit <- regmatches(x, regexec(pattern, x))
  vapply(hit, function(y) if (length(y) >= 2) y[2] else NA_character_, character(1))
}

read_gene_anno <- function(path) {
  gtf <- read.delim(path, header = FALSE, sep = "\t", quote = "",
                    comment.char = "#", stringsAsFactors = FALSE)
  data.frame(
    gene = clean_id(parse_gtf_attr(gtf$V9, "gene_id")),
    gene_name = parse_gtf_attr(gtf$V9, "gene_name"),
    gene_type = parse_gtf_attr(gtf$V9, "gene_type"),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(gene)) %>%
    group_by(gene) %>%
    summarise(
      gene_name = first(gene_name[!is.na(gene_name)]),
      gene_type = first(gene_type[!is.na(gene_type)]),
      .groups = "drop"
    )
}

read_de <- function(path, gene_class, disease_short) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    mutate(
      gene = clean_id(gene),
      gene_class = gene_class,
      disease_short = disease_short,
      abs_log2FC = abs(log2FoldChange),
      direction = case_when(
        log2FoldChange > 0 ~ "upregulated",
        log2FoldChange < 0 ~ "downregulated",
        TRUE ~ NA_character_
      )
    )
}

de_files <- list(
  ASD = list(
    pseudogene = "DEG_across_disorders/DEG/Capstone/pgene/raw/ASD_DE.txt",
    protein_coding = "DEG_across_disorders/DEG/Capstone/pc/raw/ASD_DE.txt"
  ),
  BD = list(
    pseudogene = "DEG_across_disorders/DEG/Capstone/pgene/raw/BD_DE.txt",
    protein_coding = "DEG_across_disorders/DEG/Capstone/pc/raw/BD_DE.txt"
  ),
  SCZ = list(
    pseudogene = "DEG_across_disorders/DEG/Capstone/pgene/raw/SCZ_DE.txt",
    protein_coding = "DEG_across_disorders/DEG/Capstone/pc/raw/SCZ_DE.txt"
  )
)

de_all <- bind_rows(lapply(names(de_files), function(dis) {
  bind_rows(
    read_de(de_files[[dis]]$pseudogene, "pseudogene", dis),
    read_de(de_files[[dis]]$protein_coding, "protein_coding", dis)
  )
}))

de_all <- de_all %>%
  mutate(
    is_figure5a = padj < 0.05 & abs_log2FC > 0,
    is_final_DEG = case_when(
      gene_class == "pseudogene" ~ padj < 0.05,
      gene_class == "protein_coding" ~ padj < 0.05 & abs_log2FC > 0.2,
      TRUE ~ FALSE
    )
  )

# Effect-size summaries across all tested genes and DEGs.
effect_summary <- bind_rows(
  de_all %>%
    group_by(disease_short, gene_class) %>%
    summarise(
      comparison_set = "all_tested",
      n = n(),
      n_final_DEG = sum(is_final_DEG),
      median_abs_log2FC = median(abs_log2FC, na.rm = TRUE),
      mean_abs_log2FC = mean(abs_log2FC, na.rm = TRUE),
      .groups = "drop"
    ),
  de_all %>%
    filter(is_figure5a) %>%
    group_by(disease_short, gene_class) %>%
    summarise(
      comparison_set = "Figure5A_FDR_significant_no_FC_cutoff",
      n = n(),
      n_final_DEG = sum(is_final_DEG),
      median_abs_log2FC = median(abs_log2FC, na.rm = TRUE),
      mean_abs_log2FC = mean(abs_log2FC, na.rm = TRUE),
      .groups = "drop"
    ),
  de_all %>%
    filter(is_final_DEG) %>%
    group_by(disease_short, gene_class) %>%
    summarise(
      comparison_set = "downstream_final_DEG",
      n = n(),
      n_final_DEG = n(),
      median_abs_log2FC = median(abs_log2FC, na.rm = TRUE),
      mean_abs_log2FC = mean(abs_log2FC, na.rm = TRUE),
      .groups = "drop"
    )
)

effect_wilcox <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  d_all <- de_all %>% filter(disease_short == dis)
  d_figure5a <- d_all %>% filter(is_figure5a)
  bind_rows(
    data.frame(
      disease_short = dis,
      comparison_set = "all_tested",
      p_value = wilcox.test(abs_log2FC ~ gene_class, data = d_all)$p.value
    ),
    data.frame(
      disease_short = dis,
      comparison_set = "Figure5A_FDR_significant_no_FC_cutoff",
      p_value = wilcox.test(
        abs_log2FC ~ gene_class,
        data = d_figure5a
      )$p.value
    )
  )
})) %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH"))

# Existing eQTL/H-MAGMA Fisher results.
hmagma_stats <- read.delim("DEG_across_disorders/DEG/MAGMA/deg_hmagma_fisher_stats.txt") %>%
  mutate(
    gene_class = ifelse(gene_type == "Pseudogene", "pseudogene", "protein_coding"),
    disease_short = disease
  )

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

interaction_from_table <- function(pg, pc, label, subtype = NA_character_) {
  get1 <- function(x, col, alt = NULL) {
    use_col <- if (col %in% names(x)) col else alt
    as.numeric(x[[use_col]][1])
  }
  pa <- get1(pg, "a_overlap")
  pb <- get1(pg, "b_de_only", "b_deg_only")
  pc_only <- get1(pg, "c_hmagma_only")
  pd <- get1(pg, "d_neither")
  ca <- get1(pc, "a_overlap")
  cb <- get1(pc, "b_de_only", "b_deg_only")
  cc <- get1(pc, "c_hmagma_only")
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
    analysis = label,
    disease_short = pg$disease_short[1],
    subtype = subtype,
    pseudogene_OR = pg$odds_ratio,
    protein_coding_OR = pc$odds_ratio,
    interaction_OR = exp(coef(fit)[coef_name]),
    interaction_p_value = summary(fit)$coefficients[coef_name, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
}

hmagma_interaction <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  pg <- hmagma_stats %>% filter(disease_short == dis, gene_class == "pseudogene")
  pc <- hmagma_stats %>% filter(disease_short == dis, gene_class == "protein_coding")
  interaction_from_table(pg, pc, "H-MAGMA")
})) %>% mutate(interaction_p_adj_bh = p.adjust(interaction_p_value, method = "BH"))

eqtl_interaction <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  bind_rows(lapply(c("upregulated", "downregulated"), function(dir) {
    pg <- eqtl_stats %>% filter(disease_short == dis, type == dir, gene_class == "pseudogene") %>%
      rename(c_hmagma_only = c_egene_only)
    pc <- eqtl_stats %>% filter(disease_short == dis, type == dir, gene_class == "protein_coding") %>%
      rename(c_hmagma_only = c_egene_only)
    interaction_from_table(pg, pc, "eGene", subtype = dir)
  }))
})) %>% mutate(interaction_p_adj_bh = p.adjust(interaction_p_value, method = "BH"))

# Candidate pseudogenes that are both DEG and H-MAGMA implicated.
pgene_anno <- read_gene_anno("GTF/pgene/human/pexon_human.gtf")
parent_map <- read.delim("parent/pgene_parent_mapping_GRCh37.txt", stringsAsFactors = FALSE) %>%
  rename(gene = Pgene, parent_gene = ParentGene) %>%
  mutate(across(everything(), clean_id))

hmagma_candidate_rows <- bind_rows(lapply(c("ASD", "BD", "SCZ"), function(dis) {
  up <- read.delim(file.path("DEG_across_disorders/DEG/MAGMA", paste0(dis, ".txt"))) %>%
    filter(Type == "Pseudogene", DE, HMAGMA) %>%
    select(gene = Gene) %>%
    mutate(disease_short = dis)
  up
}))

candidate_details <- hmagma_candidate_rows %>%
  left_join(de_all %>% filter(gene_class == "pseudogene") %>%
              select(
                gene,
                disease_short,
                log2FoldChange,
                pvalue,
                padj,
                DEG_type = direction
              ),
            by = c("gene", "disease_short")) %>%
  left_join(pgene_anno, by = "gene")

candidate_details <- candidate_details %>% left_join(parent_map, by = "gene")

candidate_details <- candidate_details %>%
  arrange(disease_short, padj, desc(abs(log2FoldChange)))

write.table(effect_summary, file.path(out_dir, "reviewer3_3_effect_size_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(effect_wilcox, file.path(out_dir, "reviewer3_3_effect_size_wilcox.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hmagma_stats, file.path(out_dir, "reviewer3_3_hmagma_fisher_existing.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(eqtl_stats, file.path(out_dir, "reviewer3_3_eqtl_fisher_existing.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hmagma_interaction, file.path(out_dir, "reviewer3_3_hmagma_pgene_vs_pc_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(eqtl_interaction, file.path(out_dir, "reviewer3_3_eqtl_pgene_vs_pc_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(candidate_details, file.path(out_dir, "reviewer3_3_deg_hmagma_pseudogene_candidates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nEffect-size summary:\n")
print(effect_summary)
cat("\nEffect-size Wilcoxon tests:\n")
print(effect_wilcox)
cat("\nH-MAGMA pseudogene vs protein-coding enrichment interaction:\n")
print(hmagma_interaction)
cat("\neGene pseudogene vs protein-coding enrichment interaction:\n")
print(eqtl_interaction)
cat("\nDEG + H-MAGMA pseudogene candidates:\n")
print(candidate_details)
