#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(ineq)})
pgene_parent <- read.table('parent/pgene_dist_HiC_filtered.txt', sep = '\t', header = T)
metadata_brainspan <- read.csv('metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv')
# filter genes and samples (only adults are kept in the BrainSpan)
dup_pro_pgene <- unlist(lapply(pgene_parent$Pgene, function(x) strsplit(x, '\\.')[[1]][1]))
unitary_pgene <- read.table('parent/fasta/unitary_pgene.bed', sep = '\t', header = F) %>% dplyr::select(V28) %>% pull()
unitary_pgene <- unlist(lapply(unitary_pgene, function(x) strsplit(x, '\\.')[[1]][1]))
pgene_filtered_by_parent <- c(dup_pro_pgene, unitary_pgene)
pc_filtered_by_parent <- unique(unlist(lapply(pgene_parent$ParentGene, function(x) strsplit(x, '\\.')[[1]][1])))
sample_filtered <- metadata_brainspan %>% filter(days > 6841) %>% pull(specimenID)
## protein-coding (fpkm)
pc_fpkm_brainspan <- read.table('brain_vs._non-brain/data/pc_expression_BrainSpan.tsv', sep = '\t', header = T, row.names = 1)
pc_fpkm_brainspan <- pc_fpkm_brainspan[, colnames(pc_fpkm_brainspan) %in% sample_filtered]
pc_fpkm_entex <- read.table('brain_vs._non-brain/data/pc_expression_ENTEx.tsv', sep = '\t', header = T, row.names = 1)
pc_fpkm_combined <- cbind(pc_fpkm_brainspan, pc_fpkm_entex)
pc_index_by_fpkm <- apply(pc_fpkm_combined, 1, function(x) sum(x > 2) / ncol(pc_fpkm_combined)) >= 1/3
pc_combined_transcribed <- rownames(pc_fpkm_combined[pc_index_by_fpkm,])
## pgene (fpkm)
pgene_fpkm_brainspan <- read.table('brain_vs._non-brain/data/pgene_expression_BrainSpan.tsv', sep = '\t', header = T, row.names = 1)
pgene_fpkm_brainspan <- pgene_fpkm_brainspan[,colnames(pgene_fpkm_brainspan) %in% sample_filtered]
pgene_fpkm_entex <- read.table('brain_vs._non-brain/data/pgene_expression_ENTEx.tsv', sep = '\t', header = T, row.names = 1)
pgene_fpkm_combined <- cbind(pgene_fpkm_brainspan, pgene_fpkm_entex)
pgene_index_by_fpkm <- apply(pgene_fpkm_combined, 1, function(x) sum(x > 0.5) / ncol(pgene_fpkm_combined)) >= 1/3
pgene_combined_transcribed <- rownames(pgene_fpkm_combined[pgene_index_by_fpkm,])

tissue_gini <- function(a, b, bg) apply(cbind(a[rownames(a) %in% bg,,drop=FALSE], b[rownames(b) %in% bg,,drop=FALSE]), 1, ineq)
region_gini <- function(a, bg, threshold) {
 a <- a[rownames(a) %in% bg,,drop=FALSE]
 a <- a[rowMeans(a >= threshold) >= 0.8,,drop=FALSE]
 apply(a, 1, ineq)
}
bgs <- list('Protein-coding gene' = pc_combined_transcribed,
 'Parent gene' = intersect(pc_filtered_by_parent, pc_combined_transcribed),
 'Pseudogene' = intersect(pgene_filtered_by_parent, pgene_combined_transcribed))
make_data <- function(region = FALSE) {
 do.call(rbind, lapply(names(bgs), function(group) {
 a <- if(group == 'Pseudogene') pgene_fpkm_brainspan else pc_fpkm_brainspan
 b <- if(group == 'Pseudogene') pgene_fpkm_entex else pc_fpkm_entex
 g <- if(region) region_gini(a, bgs[[group]], if(group == 'Pseudogene') 0.5 else 2) else tissue_gini(a,b,bgs[[group]])
 data.frame(gene = names(g), gini = as.numeric(g), group = group)
 }))
}
alpha_values <- c('Protein-coding gene' = 0.25, 'Parent gene' = 0.55, 'Pseudogene' = 0.90)
plots <- list()
for(panel in c('2A','2C')) {
 dat <- make_data(panel == '2C')
 stopifnot(all(is.finite(dat$gini)))
 dat$group <- factor(dat$group, levels = names(alpha_values))
 p <- ggplot(dat, aes(x = gini, group = group, alpha = group)) +
 geom_density(fill = if(panel == '2A') '#3182BD' else '#DE2D26', colour = NA) +
 scale_alpha_manual(values = alpha_values) +
 labs(x = 'Gini Coefficient', y = 'Density', title = 'Expression Inequality') +
 xlim(c(0,1)) + theme_bw(base_size = 14) + theme(legend.title = element_blank())
 plots[[panel]] <- p
 target_dir <- file.path('brain_vs._non-brain', if(panel=='2A') 'tissue_specificity' else 'region_specificity')
 prefix <- if(panel=='2A') 'tissue' else 'region'
 ggsave(file.path(target_dir,paste0(prefix,'_expression_inequality.pdf')),p,width=6,height=5)
 write.table(dat,file.path(target_dir,paste0(prefix,'_gini_values.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
 print(dat %>% group_by(group) %>% summarise(n=n(), median_gini=median(gini), .groups='drop'))
}
