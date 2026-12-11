library(biomaRt)
library(dplyr)
metadata <- read.table('./Human103.pgene.parent.ENSIDs.txt', header = T)
metadata$PgeneEnsembl103ID <- sub("\\..*", "", metadata$PgeneEnsembl103ID)

ensembl_grch38 <- useMart("ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl")
ensembl_grch37 <- useMart("ENSEMBL_MART_ENSEMBL",
                          dataset = "hsapiens_gene_ensembl",
                          host="https://grch37.ensembl.org")
##
pgene_tx_name_grch38 <- getBM(attributes = c("ensembl_transcript_id", "external_gene_name"),
                       filters = "ensembl_transcript_id",
                       values = metadata$PgeneEnsembl103ID,
                       mart = ensembl_grch38)

res <- getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
             filters = "external_gene_name",
             values = pgene_tx_name_grch38$external_gene_name,
             mart = ensembl_grch37)

pgene <- pgene_tx_name_grch38 %>% merge(res, by = 'external_gene_name') %>% rename('ensembl_tx_id_38' = 'ensembl_transcript_id', 'ensembl_gene_id_37' = 'ensembl_gene_id')
##
parent_gene_name_grch38 <- getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
                              filters = "ensembl_gene_id",
                              values = metadata$ParentGene,
                              mart = ensembl_grch38) %>% rename(ensembl_gene_id_38 = ensembl_gene_id) %>% distinct()

res <- getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
             filters = "external_gene_name",
             values = parent_gene_name_grch38$external_gene_name,
             mart = ensembl_grch37) %>% rename(ensembl_gene_id_37 = ensembl_gene_id)

parent <- parent_gene_name_grch38 %>% merge(res, by = 'external_gene_name')

tbl <- pgene %>% merge(metadata, by.x = 'ensembl_tx_id_38', by.y = 'PgeneEnsembl103ID') %>%
  dplyr::select(ensembl_gene_id_37, ParentGene) %>% rename(Pgene = ensembl_gene_id_37) %>%
  merge(parent, by.x = 'ParentGene', by.y = 'ensembl_gene_id_38') %>%
  dplyr::select(Pgene, ensembl_gene_id_37) %>% rename(ParentGene = ensembl_gene_id_37) %>% distinct()

write.table(tbl, 'parent/pgene_parent_mapping_GRCh37.txt', sep = '\t', quote = F, row.names = F)
