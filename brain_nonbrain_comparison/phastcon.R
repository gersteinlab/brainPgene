# load the GTF file
suppressPackageStartupMessages(library(rtracklayer))
grch37_gtf <- import('GTF/gencode.v39lift37.annotation.gtf')
grch37_exon <- as.data.frame(grch37_gtf) %>% dplyr::filter(type == 'exon') %>% dplyr::select(seqnames, start, end, strand, gene_id)
grch37_exon <- grch37_exon %>% dplyr::mutate(row = unlist(lapply(grch37_exon$gene_id, function(x) strsplit(x, '\\.')[[1]][1]))) %>% dplyr::select(-gene_id)
# data
pgene_tissueSpecDf <- read.table('brain_vs._non-brain/tissue_specificity/pgene_tissue_specificity.txt', sep = '\t', header = T)
parent_tissueSpecDf <-read.table('brain_vs._non-brain/tissue_specificity/parent_tissue_specificity.txt', sep = '\t', header = T)
pc_tissueSpecDf <- read.table('brain_vs._non-brain/tissue_specificity/pc_tissue_specificity.txt', sep = '\t', header = T)

pgene_regionSpecDf <- read.table('brain_vs._non-brain/region_specificity/pgene_region_specificity.txt', sep = '\t', header = T)
parent_regionSpecDf <-read.table('brain_vs._non-brain/region_specificity/parent_region_specificity.txt', sep = '\t', header = T)
pc_regionSpecDf <- read.table('brain_vs._non-brain/region_specificity/pc_region_specificity.txt', sep = '\t', header = T)

# Optional test mode: limit to the first N genes present in your specificity tables.
# Only meant for quick connectivity/logic checks.
if (exists("TEST_N_ROWS") && !is.na(TEST_N_ROWS) && is.numeric(TEST_N_ROWS) && TEST_N_ROWS > 0) {
  keep_rows <- unique(c(
    pgene_tissueSpecDf$row,
    pgene_regionSpecDf$row,
    parent_tissueSpecDf$row,
    parent_regionSpecDf$row,
    pc_tissueSpecDf$row,
    pc_regionSpecDf$row
  ))
  keep_rows <- head(keep_rows, as.integer(TEST_N_ROWS))
  grch37_exon <- grch37_exon %>% dplyr::filter(row %in% keep_rows)
}

cols <- c(
  "Elevated in brain" = "#b5dfcc",
  "Elevated in non-brain" = "#fdcdac",
  "Low tissue-specificity" = "#cbd5e8",  
  "Elevated in at least one region" = "#f2e8db",
  "Low region-specificity" = "#bf8552",  
  "Not detected" = "#5e3023"
)

# Choose PhastCons track:
# - "100way": vertebrate-wide conservation (default; widely used UCSC track)
# - "46wayPrimates": UCSC phastCons 46-way primates bigWig
# - "46wayPlacental": UCSC phastCons 46-way placental mammals bigWig
if (!exists("PHASTCONS_TRACK")) PHASTCONS_TRACK <- "100way"

library(GenomicScores)
library(GenomicRanges)
library(dplyr)
if (is.character(PHASTCONS_TRACK) && file.exists(PHASTCONS_TRACK)) {
  phastcons_gs <- PHASTCONS_TRACK
  bw_base <- basename(PHASTCONS_TRACK)
  if (grepl("primates\\.phastCons46way\\.bw$", bw_base)) {
    phastcons_label <- "phastCons 46-way primates score"
    phastcons_out_tag <- "phastcons46way_primates"
  } else if (grepl("placentalMammals\\.phastCons46way\\.bw$", bw_base)) {
    phastcons_label <- "phastCons 46-way placental score"
    phastcons_out_tag <- "phastcons46way_placental"
  } else {
    phastcons_label <- paste0("phastCons bigWig: ", bw_base)
    phastcons_out_tag <- tools::file_path_sans_ext(bw_base)
  }
} else if (PHASTCONS_TRACK == "100way") {
  suppressPackageStartupMessages(library(phastCons100way.UCSC.hg19))
  phastcons_gs <- phastCons100way.UCSC.hg19
  phastcons_label <- "phastCons 100-way score"
  phastcons_out_tag <- "phastcons100way"
} else if (PHASTCONS_TRACK == "46wayPrimates") {
  phastcons_gs <- "http://hgdownload.soe.ucsc.edu/goldenPath/hg19/phastCons46way/primates.phastCons46way.bw"
  phastcons_label <- "phastCons 46-way primates score"
  phastcons_out_tag <- "phastcons46way_primates"
} else if (PHASTCONS_TRACK == "46wayPlacental") {
  phastcons_gs <- "http://hgdownload.soe.ucsc.edu/goldenPath/hg19/phastCons46way/placentalMammals.phastCons46way.bw"
  phastcons_label <- "phastCons 46-way placental score"
  phastcons_out_tag <- "phastcons46way_placental"
} else {
  stop("Unsupported PHASTCONS_TRACK: ", PHASTCONS_TRACK, " (use \"100way\", \"46wayPrimates\", or \"46wayPlacental\")")
}

grch37_exon_gr <- makeGRangesFromDataFrame(grch37_exon, starts.in.df.are.0based = F, keep.extra.columns = T)
is_bigwig <- startsWith(phastcons_gs, "http") || file.exists(phastcons_gs)
if (is_bigwig) {
  # Compute per-gene exon-length weighted mean conservation from UCSC bigWig.
  # We import per chromosome to avoid re-downloading/re-importing for each gene.
  bw <- BigWigFile(phastcons_gs)
  exons_by_chr <- split(grch37_exon_gr, as.character(seqnames(grch37_exon_gr)))
  chr_names <- names(exons_by_chr)

  res_list <- vector("list", length(chr_names))
  for (i in seq_along(chr_names)) {
    chr <- chr_names[[i]]
    ex_ch <- exons_by_chr[[chr]]
    if (i %% 2 == 0) message("Imported chr: ", chr, " (", i, "/", length(chr_names), ")")

    bw_gr <- tryCatch(import(bw, which = ex_ch), error = function(e) NULL)
    if (is.null(bw_gr) || length(bw_gr) == 0) next

    ov <- findOverlaps(ex_ch, bw_gr, ignore.strand = TRUE)
    if (length(ov) == 0) next

    qh <- queryHits(ov)
    sh <- subjectHits(ov)
    ov_width <- width(pintersect(ex_ch[qh], bw_gr[sh]))
    score <- mcols(bw_gr)$score[sh]
    gene_rows <- mcols(ex_ch)$row[qh]

    res_chr <- data.frame(row = gene_rows, score = score, w = ov_width, stringsAsFactors = FALSE) %>%
      group_by(row) %>%
      summarise(weighted_phastcons = sum(score * w) / sum(w), .groups = "drop")
    res_list[[i]] <- res_chr
  }

  res <- dplyr::bind_rows(res_list)
} else {
  res <- gscores(phastcons_gs, grch37_exon_gr)
  res <- as.data.frame(res) %>% na.omit()
  res <- res %>% dplyr::group_by(row) %>%
    summarise(weighted_phastcons = sum(default * width) / sum(width))
}

pgene <- rbind(pgene_tissueSpecDf, pgene_regionSpecDf)
pgene <- pgene %>% as.data.frame() %>% merge(., y = res, by = 'row') %>% distinct()

tbl1 <- pgene %>%
  group_by(group) %>%
  filter(dplyr::n_distinct(subtype) >= 2) %>%
  wilcox_test(weighted_phastcons ~ subtype, p.adjust.method = 'fdr')
p1 <- ggplot(pgene, aes(x = subtype, y = weighted_phastcons, fill = subtype)) + 
  geom_boxplot(notch = T, notchwidth = 0.7)  + facet_wrap(~group, scales = 'free', nrow = 1)+ scale_fill_manual(values = cols)+
  labs(x = '', y = phastcons_label, title = 'Pseudogene') + theme_bw(base_size = 12) +
  theme(legend.position = "none")  + coord_flip() 

# parent
parent <- rbind(parent_tissueSpecDf, parent_regionSpecDf)
parent <- parent %>% as.data.frame() %>% merge(., y = res, by = 'row') %>% distinct()
tbl2 <- parent %>%
  group_by(group) %>%
  filter(dplyr::n_distinct(subtype) >= 2) %>%
  wilcox_test(weighted_phastcons ~ subtype, p.adjust.method = 'fdr')
p2 <- ggplot(parent, aes(x = subtype, y = weighted_phastcons, fill = subtype)) + geom_boxplot(notch = T, notchwidth = 0.7) + facet_wrap(~group, scales = 'free', nrow = 1) + scale_fill_manual(values = cols) + labs(x = '', y = phastcons_label, title = 'Parent Gene') + theme_bw(base_size = 14) + theme(legend.position = "none") + coord_flip()

# protein-coding
pc <- rbind(pc_tissueSpecDf, pc_regionSpecDf)
pc <- pc %>% as.data.frame() %>% merge(., y = res, by = 'row') %>% distinct()
tbl3 <- pc %>%
  group_by(group) %>%
  filter(dplyr::n_distinct(subtype) >= 2) %>%
  wilcox_test(weighted_phastcons~subtype, p.adjust.method = 'fdr')
p3 <- ggplot(pc, aes(x = subtype, y = weighted_phastcons, fill = subtype)) + geom_boxplot(notch = T, notchwidth = 0.7) + facet_wrap(~group, scales = 'free', nrow = 1) + scale_fill_manual(values = cols) + labs(x = '', y = phastcons_label, title = 'Protein-coding Gene') + theme_bw(base_size = 14) + theme(legend.position = "none") + coord_flip()

p <- p1 + p2 + p3
ggsave(sprintf('brain_vs._non-brain/%s.pdf', phastcons_out_tag), p, width = 24, height = 4)

write.table(tbl1, sprintf('brain_vs._non-brain/tables/%s_pgene_wilcox_test.txt', phastcons_out_tag), quote = F, row.names = F, sep = '\t')
write.table(tbl2, sprintf('brain_vs._non-brain/tables/%s_parent_wilcox_test.txt', phastcons_out_tag), quote = F, row.names = F, sep = '\t')
write.table(tbl3, sprintf('brain_vs._non-brain/tables/%s_pc_wilcox_test.txt', phastcons_out_tag), quote = F, row.names = F, sep = '\t')
