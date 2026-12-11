#!/usr/bin/env Rscript
# Use fixed expression rules to distinguish zero removal from abundance filtering.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
out <- 'rev2/reviewer2_3_long_short_expression'
sr_meta <- fread(file.path(out,'short_read_samples.tsv'))
lr_meta <- fread(file.path(out,'long_read_samples.tsv'))
clean_id <- function(x) sub('\\.[0-9]+$', '', x)
lr_cols <- lr_meta$matrix_column
tx <- fread('long-read/Heberle/transcriptomic_analysis_output/bambu_raw_output/CPM_transcript.txt')
tx[,gene_id:=clean_id(GENEID)]
lr <- tx[,lapply(.SD,sum),by=gene_id,.SDcols=lr_cols]
rm(tx)
data <- list(); stats <- list()
for(cls in c('pseudogene','protein_coding')) {
  tag <- if(cls=='pseudogene') 'pgene' else 'pc'
  sr <- fread(sprintf('quantification/BrainSpan/%s_expression_BrainSpan.tsv',tag))
  setnames(sr,1,'gene_id'); sr[,gene_id:=clean_id(gene_id)]
  stopifnot(!anyDuplicated(sr$gene_id),all(sr_meta$specimenID %in% names(sr)))
  cols <- sr_meta$specimenID
  sm <- as.matrix(sr[,..cols])
  donors <- unique(sr_meta$individualID)
  dm <- sapply(donors,function(id) rowMeans(sm[,sr_meta[individualID==id,specimenID],drop=FALSE]))
  lm <- as.matrix(lr[match(sr$gene_id,lr$gene_id),..lr_cols])
  cohort_cols <- setdiff(names(sr),'gene_id')
  full <- as.matrix(sr[,..cohort_cols])
  # Existing article WGCNA expression filter; sample range and class cutoffs differ.
  wgcna_mask <- rowSums(full>if(cls=='pseudogene') .5 else 1)>=200
  for(cmp in c('adult_frontal_vs_CT','adult_frontal_vs_all12')) {
    long_cols <- if(cmp=='adult_frontal_vs_CT') lr_meta[condition=='CT',matrix_column] else lr_cols
    z <- data.table(gene_id=sr$gene_id,gene_class=cls,comparison=cmp,
      short_read_mean_FPKM=rowMeans(dm),long_read_mean_CPM=rowMeans(lm[,long_cols,drop=FALSE]),
      n_short_samples_FPKM_ge0_5=rowSums(sm>=.5),n_short_samples_FPKM_ge1=rowSums(sm>=1),
      n_short_samples_FPKM_ge2=rowSums(sm>=2),article_WGCNA_input=wgcna_mask)
    z[, `:=`(log_short=log10(1+short_read_mean_FPKM),log_long=log10(1+long_read_mean_CPM))]
    mapped <- is.finite(z$long_read_mean_CPM)
    masks <- list(
      all_mapped=mapped,
      short_mean_gt0=mapped & z$short_read_mean_FPKM>0,
      both_means_gt0=mapped & z$short_read_mean_FPKM>0 & z$long_read_mean_CPM>0,
      short_FPKM_ge0_5_in_one_third=mapped & z$n_short_samples_FPKM_ge0_5>=ceiling(ncol(sm)/3),
      short_FPKM_ge1_in_one_third=mapped & z$n_short_samples_FPKM_ge1>=ceiling(ncol(sm)/3),
      short_FPKM_ge2_in_one_third=mapped & z$n_short_samples_FPKM_ge2>=ceiling(ncol(sm)/3),
      article_WGCNA_input=mapped & wgcna_mask)
    for(rule in names(masks)) {
      v<-z[masks[[rule]]]
      stopifnot(nrow(v)>2)
      stats[[paste(cls,cmp,rule)]]<-data.table(comparison=cmp,gene_class=cls,filter_rule=rule,
        n_genes=nrow(v),long_mean_zero=sum(v$long_read_mean_CPM==0),
        spearman_rho=cor(v$short_read_mean_FPKM,v$long_read_mean_CPM,method='spearman'),
        pearson_log_r=cor(v$log_short,v$log_long,method='pearson'))
      z[,(rule):=masks[[rule]]]
    }
    data[[paste(cls,cmp)]]<-z
  }
}
d<-rbindlist(data); s<-rbindlist(stats)
fwrite(d,file.path(out,'expression_filter_gene_details.tsv'),sep='\t',na='NA')
fwrite(s,file.path(out,'expression_filter_correlations.tsv'),sep='\t')

# A single explicit short-read criterion for the new scatter plot, both classes.
rule <- 'short_FPKM_ge0_5_in_one_third'
panels<-lapply(c('pseudogene','protein_coding'),function(cls) {
  z<-d[comparison=='adult_frontal_vs_CT' & gene_class==cls & get(rule)==TRUE]
  st<-s[comparison=='adult_frontal_vs_CT' & gene_class==cls & filter_rule==rule]
  xmax<-ceiling(max(z$log_short)*2)/2; ymax<-ceiling((max(z$log_long)+.5)*2)/2
  ggplot(z,aes(log_short,log_long))+
    geom_point(color=if(cls=='pseudogene') '#B25A37' else '#276A91',size=.9,alpha=.3)+
    annotate('text',x=xmax*.035,y=ymax*.96,
      label=sprintf('n = %s genes\nSpearman rho = %.3f\nPearson r = %.3f',format(nrow(z),big.mark=','),st$spearman_rho,st$pearson_log_r),
      hjust=0,vjust=1,size=3.65,lineheight=1.2)+
    scale_x_continuous(limits=c(0,xmax),breaks=pretty(c(0,xmax),n=5))+
    scale_y_continuous(limits=c(0,ymax),breaks=pretty(c(0,ymax),n=5))+
    labs(title=if(cls=='pseudogene') 'Pseudogenes' else 'Protein-coding genes',
      x=expression('Short-read expression: ' * log[10]*'(mean FPKM + 1)'),
      y=expression('Long-read expression: ' * log[10]*'(mean CPM + 1)'))+
    theme_classic(base_size=11)+theme(plot.title=element_text(face='bold',size=13),
      axis.title=element_text(size=10),plot.margin=margin(8,12,8,8))
})
p<-wrap_plots(panels,nrow=1)+plot_annotation(title='Expression concordance after short-read expression filtering',
  subtitle=sprintf('FPKM >= 0.5 in >= %d of %d adult frontal short-read samples | Long reads: 6 controls',ceiling(nrow(sr_meta)/3),nrow(sr_meta)),
  caption='Same short-read expression criterion for both gene classes; long-read zeros retained.\nIndependent cohorts; panel scales differ. Pearson r uses log values; Spearman rho uses ranks.',
  tag_levels='A',theme=theme(plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=10.5),
    plot.caption=element_text(hjust=0,size=9)))
ggsave(file.path(out,'scatter_adult_frontal_vs_CT_short_expressed.png'),p,width=10,height=5.7,dpi=300,bg='white')
ggsave(file.path(out,'scatter_adult_frontal_vs_CT_short_expressed.pdf'),p,width=10,height=5.7,device=grDevices::pdf,useDingbats=FALSE)
print(s[comparison=='adult_frontal_vs_CT'])
