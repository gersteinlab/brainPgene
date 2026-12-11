suppressPackageStartupMessages({library(dplyr)})

cat("====== Capstone (PsychENCODE psychiatric disorders) ======\n")
cap <- read.csv("metadata/Capstone/Capstone_RNAseq_meta.csv", check.names=FALSE)
# only used samples
if ("isUsed" %in% colnames(cap)) {
  cat(sprintf("Total rows: %d, isUsed=TRUE: %d\n", nrow(cap), sum(cap$isUsed, na.rm=TRUE)))
  cap_u <- cap %>% filter(isUsed)
} else {
  cap_u <- cap
}
cat("\n-- Diagnosis x Tissue (used) --\n")
print(cap_u %>% count(diagnosis, tissue) %>% arrange(diagnosis, tissue))
cat("\n-- Diagnosis (used) --\n")
print(cap_u %>% count(diagnosis))
cat("\n-- Diagnosis x Study (used) --\n")
print(cap_u %>% count(diagnosis, study) %>% arrange(diagnosis, study))

cat("\n\n====== BrainSpan (developmental) ======\n")
bs <- read.csv("metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv", check.names=FALSE)
cat(sprintf("Total rows: %d\n", nrow(bs)))
cat("\n-- Tissue counts --\n")
print(bs %>% count(tissue) %>% arrange(desc(n)))
cat(sprintf("\nTotal samples: %d ; total tissues: %d\n", nrow(bs), n_distinct(bs$tissue)))

cat("\n\n====== EN-TEx (non-brain tissues) ======\n")
en <- read.csv("metadata/ENTEx/meta_RNAseq_bam_ENTEx.csv", check.names=FALSE)
cat(sprintf("Total rows: %d\n", nrow(en)))
cat("\n-- Tissue counts (top 35) --\n")
print(en %>% count(tissue) %>% arrange(desc(n)) %>% head(35))
cat(sprintf("\nUnique tissues: %d\n", n_distinct(en$tissue)))
