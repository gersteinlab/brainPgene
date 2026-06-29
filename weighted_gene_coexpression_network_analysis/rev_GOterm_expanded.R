suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
})

setwd("/Users/yzjiang/Desktop/brain_pgene")

KEYWORDS <- "brain|neuron|axon|synaptic|synapse|learning|memory|microglia|astrocyte|oligodendrocyte|glia|glial|myelin"

regions <- c("DFC", "MFC", "OFC", "VFC", "M1C", "IPC", "S1C", "A1C",
             "ITC", "STC", "V1C", "AMY", "HIP", "STR", "CBC", "MD")

GOenrichment_hs <- readRDS("WGCNA/human_wgcna_BP_enrichment.rds")
hs_modules <- readRDS("WGCNA/human_res.rds") %>% bind_rows()
pgene_expr <- read.table("quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
                         header = TRUE, row.names = 1, sep = "\t")

GOenrichment_hs_subset <- GOenrichment_hs %>%
  filter(grepl(KEYWORDS, Description, ignore.case = TRUE))

out_dir <- "WGCNA/rev_GOterm_expanded"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 4C-equivalent: Heatmap of GO term enrichment across regions
metadata <- sapply(unique(GOenrichment_hs_subset$ID), function(x) {
  GOenrichment_hs_subset %>% filter(ID == x) %>% pull(region) %>% unique() %>% length()
}, USE.NAMES = TRUE) %>% as.list() %>% data.frame(check.names = FALSE) %>% t() %>%
  data.frame(check.names = FALSE) %>% tibble::rownames_to_column("ID")
colnames(metadata)[2] <- "tissue"
metadata$ID <- fct_reorder(metadata$ID, metadata$tissue, .desc = TRUE)
GOenrichment_hs_subset <- merge(GOenrichment_hs_subset, metadata, by = "ID")

GO_terms <- unique(GOenrichment_hs_subset$ID)
wide_table <- data.frame(matrix(ncol = length(regions), nrow = length(GO_terms)))
colnames(wide_table) <- regions
rownames(wide_table) <- sapply(regions, function(x)
  GOenrichment_hs_subset %>% filter(region == x) %>% pull(ID)) %>% unlist() %>% unique()

for (i in seq_len(ncol(wide_table))) {
  for (j in seq_len(nrow(wide_table))) {
    region_name <- colnames(wide_table)[i]
    GO_name <- rownames(wide_table)[j]
    matched <- GOenrichment_hs_subset %>% filter(ID == GO_name, region == region_name)
    wide_table[j, i] <- ifelse(nrow(matched) != 0,
                               -log10(min(matched$p.adjust)),
                               NA)
  }
}

index <- rowSums(!is.na(wide_table)) == 1
col <- colorRamp2(seq(min(wide_table, na.rm = TRUE), max(wide_table, na.rm = TRUE), length = 3),
                  c("blue", "#EEEEEE", "red"))

pdf(file.path(out_dir, "Fig4C_rev_GOterm_expanded.pdf"), width = 8, height = 10)
draw(Heatmap(wide_table[index, ], column_names_side = "top", cluster_columns = FALSE,
             show_row_names = FALSE, show_row_dend = FALSE, cluster_rows = FALSE,
             column_names_rot = 0, column_names_centered = TRUE,
             col = col, na_col = "gray90", name = "-log10(p.adj)",
             column_title = "Region-specific GO terms"))
draw(Heatmap(wide_table[!index, ], column_names_side = "top", cluster_columns = FALSE,
             show_row_names = FALSE, show_row_dend = FALSE, cluster_rows = FALSE,
             column_names_rot = 0, column_names_centered = TRUE,
             col = col, na_col = "gray90", name = "-log10(p.adj)",
             column_title = "Shared GO terms"))
dev.off()

# 4D-equivalent: pseudogene x GO term annotation matrix
hs_modules_pgene <- hs_modules %>%
  mutate(type = ifelse(gene %in% rownames(pgene_expr), "Pseudogene", "Protein-coding")) %>%
  filter(type == "Pseudogene") %>%
  merge(GOenrichment_hs_subset, by = "module") %>%
  dplyr::select(gene, ID)

GO_terms <- unique(hs_modules_pgene$ID)
pgenes <- unique(hs_modules_pgene$gene)

df <- data.frame(matrix(0, ncol = length(pgenes), nrow = length(GO_terms)))
colnames(df) <- pgenes
rownames(df) <- GO_terms
for (g in pgenes) {
  ids <- hs_modules_pgene %>% filter(gene == g) %>% pull(ID) %>% unique()
  df[ids, g] <- 1
}

saveRDS(df, file.path(out_dir, "Fig4_pgene_anno_rev_GOterm_expanded.rds"))

go_meta_full <- GOenrichment_hs %>% dplyr::select(ID, Description) %>% distinct(ID, .keep_all = TRUE)

top25_ids <- data.frame(ID = rownames(df), n = rowSums(df), stringsAsFactors = FALSE) %>%
  arrange(desc(n)) %>% slice_head(n = 25) %>% pull(ID)

label_idx <- match(top25_ids, rownames(df))
label_text <- go_meta_full$Description[match(top25_ids, go_meta_full$ID)]
label_text <- paste0(top25_ids, "  ", label_text)

row_anno <- rowAnnotation(
  link = anno_mark(at = label_idx, labels = label_text,
                   labels_gp = grid::gpar(fontsize = 8),
                   side = "right",
                   extend = unit(c(20, 5), "mm"),
                   padding = unit(1, "mm"))
)

pdf(file.path(out_dir, "Fig4D_rev_GOterm_expanded.pdf"), width = 14, height = 10)
Heatmap(as.matrix(df), col = c("white", "black"),
        column_names_side = "top", row_names_side = "right",
        cluster_columns = TRUE, show_row_names = FALSE, show_column_names = FALSE,
        show_row_dend = TRUE, cluster_rows = TRUE,
        width = unit(15, "cm"), height = unit(15, "cm"),
        row_title = "GO terms (BP)", column_title = "Pseudogenes",
        right_annotation = row_anno,
        heatmap_legend_param = list(title = "Annotated"))
dev.off()

# 4E-equivalent: top 25 GO terms by number of pseudogenes annotated
go_meta <- GOenrichment_hs %>% dplyr::select(ID, Description) %>% distinct(ID, .keep_all = TRUE)

top25 <- data.frame(
  ID = rownames(df),
  n_pseudogenes_annotated = rowSums(df),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(n_pseudogenes_annotated)) %>%
  slice_head(n = 25) %>%
  left_join(go_meta, by = "ID") %>%
  mutate(rank = dplyr::row_number()) %>%
  dplyr::select(rank, ID, Description, n_pseudogenes_annotated)

write.table(top25, file.path(out_dir, "Fig4E_top25_GO_terms_rev_GOterm_expanded.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

glia_pattern <- "microglia|astrocyte|oligodendrocyte|glia|glial|myelin"

p1 <- data.frame(id = rownames(df), count = rowSums(df), stringsAsFactors = FALSE) %>%
  slice_max(count, n = 25) %>%
  left_join(go_meta_full, by = c("id" = "ID")) %>%
  mutate(is_glia = grepl(glia_pattern, Description, ignore.case = TRUE)) %>%
  ggplot(aes(x = fct_reorder(id, -count), y = count, fill = is_glia)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("FALSE" = "#4f6d7a", "TRUE" = "#c74b50"),
                    labels = c("FALSE" = "Neuronal", "TRUE" = "Glial / myelin"),
                    name = "") +
  labs(x = "Biological Process", y = "Number of pseudogenes annotated") +
  geom_hline(yintercept = mean(rowSums(df)), linetype = "dashed",
             color = "#fde4cf", linewidth = 0.5) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.text = element_text(colour = "black"),
        legend.position = "top")

ggsave(file.path(out_dir, "Fig4E_rev_GOterm_expanded.pdf"), p1, width = 6, height = 4.5)

# Full GO term list for the supplementary table
all_terms <- data.frame(
  ID = rownames(df),
  n_pseudogenes_annotated = rowSums(df),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(n_pseudogenes_annotated)) %>%
  left_join(go_meta, by = "ID") %>%
  dplyr::select(ID, Description, n_pseudogenes_annotated)

write.table(all_terms, file.path(out_dir, "Fig4_full_GO_term_list_rev_GOterm_expanded.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== summary ===\n")
cat("Number of GO terms (expanded keyword filter):", nrow(df), "\n")
cat("Number of pseudogenes annotated:", ncol(df), "\n")
cat("Median pseudogenes per GO term:", median(rowSums(df)), "\n")
cat("Mean pseudogenes per GO term:", round(mean(rowSums(df)), 2), "\n")

cat("\nTop 25 GO terms (expanded):\n")
print(top25)

cat("\nNew terms (glial/immune-related) introduced:\n")
glia_pattern <- "microglia|astrocyte|oligodendrocyte|glia|glial|myelin"
glia_terms <- GOenrichment_hs %>%
  filter(grepl(glia_pattern, Description, ignore.case = TRUE)) %>%
  dplyr::select(ID, Description) %>% distinct()
print(glia_terms)
