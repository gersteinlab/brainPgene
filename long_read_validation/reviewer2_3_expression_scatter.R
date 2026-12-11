#!/usr/bin/env Rscript
# Cross-cohort expression concordance, not paired-sample accuracy validation.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
out <- 'rev2/reviewer2_3_long_short_expression'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
clean_id <- function(x) sub('\\.[0-9]+$', '', x)
meta <- fread('metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv')
meta[, age_years := suppressWarnings(as.numeric(sub('Y$', '', ageDeath)))]
sr_meta <- meta[grepl('Y$', ageDeath) & age_years >= 18 & tissue %in% c('DFC','MFC','OFC','VFC')]
stopifnot(!anyDuplicated(sr_meta$specimenID), uniqueN(sr_meta$individualID)>=2)
lr_meta <- fread('long-read/Heberle/sample_metadata.tsv')
lr_meta[, matrix_column := paste0(sample_id, '_mapped_filtered_sorted')]
fwrite(sr_meta, file.path(out,'short_read_samples.tsv'), sep='\t')
fwrite(lr_meta, file.path(out,'long_read_samples.tsv'), sep='\t')

message('Aggregating published long-read transcript CPM to genes...')
lr_path <- 'long-read/Heberle/transcriptomic_analysis_output/bambu_raw_output/CPM_transcript.txt'
tx <- fread(lr_path)
stopifnot(all(lr_meta$matrix_column %in% names(tx)), !anyDuplicated(tx$TXNAME))
tx[, gene_id := clean_id(GENEID)]
lr_cols <- lr_meta$matrix_column
stopifnot(all(is.finite(as.matrix(tx[,..lr_cols]))), min(as.matrix(tx[,..lr_cols]))>=0)
lr <- tx[, lapply(.SD,sum), by=gene_id, .SDcols=lr_cols]
fwrite(data.table(sample_column=lr_cols, total_published_CPM=colSums(tx[,..lr_cols])),
       file.path(out,'long_read_normalization_audit.tsv'),sep='\t')
rm(tx)
details <- fread('long-read/Heberle/benchmark/long_read_gene_level_details.tsv')
stopifnot(!anyDuplicated(lr$gene_id), !anyDuplicated(details$gene_id))

all_data <- list(); matrices <- list(); audits <- list()
for(cls in c('pseudogene','protein_coding')) {
  tag <- if(cls=='pseudogene') 'pgene' else 'pc'
  sr <- fread(sprintf('quantification/BrainSpan/%s_expression_BrainSpan.tsv',tag))
  setnames(sr,1,'gene_id'); sr[, gene_id:=clean_id(gene_id)]
  stopifnot(!anyDuplicated(sr$gene_id),all(sr_meta$specimenID %in% names(sr)))
  samples <- sr_meta$specimenID
  sm <- as.matrix(sr[,..samples]); rownames(sm)<-sr$gene_id
  stopifnot(all(is.finite(sm)),min(sm)>=0)
  donors <- unique(sr_meta$individualID)
  # Average regions within each donor first, then give each donor equal weight.
  dm <- sapply(donors,function(d) rowMeans(sm[,sr_meta[individualID==d,specimenID],drop=FALSE]))
  dfc <- sm[,sr_meta[tissue=='DFC',specimenID],drop=FALSE]
  idx <- match(sr$gene_id,lr$gene_id)
  lm <- as.matrix(lr[idx,..lr_cols]); rownames(lm)<-sr$gene_id
  audit <- data.table(gene_class=cls,gene_id=sr$gene_id,present_in_long_read_matrix=!is.na(idx))
  audit <- merge(audit,details[,.(gene_id,gene_name,gene_type)],by='gene_id',all.x=TRUE,sort=FALSE)
  audits[[cls]]<-audit
  matrices[[cls]]<-list(sr=dm,dfc=dfc,lr=lm)
  for(cmp in c('adult_frontal_vs_CT','adult_frontal_vs_all12','adult_DFC_vs_CT')) {
    short <- if(cmp=='adult_DFC_vs_CT') dfc else dm
    long_cols <- if(cmp=='adult_frontal_vs_all12') lr_cols else lr_meta[condition=='CT',matrix_column]
    d <- data.table(gene_id=sr$gene_id,gene_class=cls,comparison=cmp,
      short_read_mean_FPKM=rowMeans(short),long_read_mean_CPM=rowMeans(lm[,long_cols,drop=FALSE]),
      long_read_samples_gt0=rowSums(lm[,long_cols,drop=FALSE]>0),
      short_read_samples_gt0=rowSums(sm[,if(cmp=='adult_DFC_vs_CT') sr_meta[tissue=='DFC',specimenID] else samples,drop=FALSE]>0),present_in_long_read_matrix=!is.na(idx))
    d[, both_detected:=short_read_mean_FPKM>0 & long_read_mean_CPM>0]
    d[, `:=`(log_short=log10(1+short_read_mean_FPKM),log_long=log10(1+long_read_mean_CPM))]
    all_data[[paste(cls,cmp)]]<-d
  }
}
d <- rbindlist(all_data)
fwrite(rbindlist(audits),file.path(out,'gene_mapping_audit.tsv'),sep='\t',na='NA')
fwrite(d,file.path(out,'gene_expression_comparison.tsv'),sep='\t',na='NA')
stats <- rbindlist(lapply(unique(d$comparison),function(cmp) rbindlist(lapply(unique(d$gene_class),function(cls) {
  x<-d[comparison==cmp & gene_class==cls & present_in_long_read_matrix]
  rbindlist(lapply(c('all_mapped_genes','both_detected'),function(subset) {
    z<-if(subset=='both_detected') x[both_detected==TRUE] else x
    sp<-cor.test(z$short_read_mean_FPKM,z$long_read_mean_CPM,method='spearman',exact=FALSE)
    pe<-cor.test(z$log_short,z$log_long,method='pearson')
    data.table(comparison=cmp,gene_class=cls,gene_subset=subset,n_genes=nrow(z),
      n_missing_long_read=sum(d$comparison==cmp & d$gene_class==cls & !d$present_in_long_read_matrix),
      short_read_zero=sum(z$short_read_mean_FPKM==0),long_read_zero=sum(z$long_read_mean_CPM==0),
      spearman_rho=unname(sp$estimate),spearman_p=sp$p.value,pearson_log_r=unname(pe$estimate),pearson_log_p=pe$p.value)
  }))
}))))
message('Computing donor-bootstrap intervals for the primary comparison...')
set.seed(230917)
for(cls in names(matrices)) {
  m<-matrices[[cls]]; keep<-complete.cases(m$lr)
  a<-m$sr[keep,,drop=FALSE]; b<-m$lr[keep,lr_meta[condition=='CT',matrix_column],drop=FALSE]
  boot<-replicate(500,{
    av<-rowMeans(a[,sample.int(ncol(a),ncol(a),replace=TRUE),drop=FALSE])
    bv<-rowMeans(b[,sample.int(ncol(b),ncol(b),replace=TRUE),drop=FALSE])
    cor(av,bv,method='spearman')
  })
  ci<-quantile(boot,c(.025,.975))
  stats[comparison=='adult_frontal_vs_CT' & gene_class==cls & gene_subset=='all_mapped_genes',
        `:=`(donor_bootstrap_rho_low=ci[1],donor_bootstrap_rho_high=ci[2],bootstrap_replicates=500L)]
}
fwrite(stats,file.path(out,'correlation_statistics.tsv'),sep='\t',na='NA')

colors<-c(pseudogene='#B25A37',protein_coding='#276A91')
make_plot<-function(cmp,subset='all_mapped_genes',suffix='') {
  panels<-lapply(c('pseudogene','protein_coding'),function(cls) {
    z<-d[comparison==cmp & gene_class==cls & present_in_long_read_matrix]
    if(subset=='both_detected') z<-z[both_detected==TRUE]
    s<-stats[comparison==cmp & gene_class==cls & gene_subset==subset]
    label<-sprintf('n = %s genes\nSpearman rho = %.3f\nPearson r = %.3f',format(nrow(z),big.mark=','),s$spearman_rho,s$pearson_log_r)
    xmax<-ceiling(max(z$log_short)*2)/2
    ymax<-ceiling((max(z$log_long)+.5)*2)/2
    ggplot(z,aes(log_short,log_long))+
      geom_point(color=colors[cls],alpha=.23,size=.8,shape=16)+
      annotate('text',x=xmax*.035,y=ymax*.96,label=label,hjust=0,vjust=1,size=3.65,lineheight=1.2)+
      scale_x_continuous(limits=c(0,xmax),breaks=pretty(c(0,xmax),n=5),expand=expansion(mult=c(.025,.02)))+
      scale_y_continuous(limits=c(0,ymax),breaks=pretty(c(0,ymax),n=5),expand=expansion(mult=c(.025,.02)))+
      labs(title=if(cls=='pseudogene') 'Pseudogenes' else 'Protein-coding genes',
        x=expression('Short-read expression: ' * log[10]*'(mean FPKM + 1)'),
        y=expression('Long-read expression: ' * log[10]*'(mean CPM + 1)'))+
      theme_classic(base_size=11)+theme(plot.title=element_text(face='bold',size=13),
        axis.title=element_text(size=10),plot.margin=margin(8,12,8,8))
  })
  subtitle<-switch(cmp,
    adult_frontal_vs_CT=sprintf('BrainSpan: %d frontal samples / %d adult donors | Heberle: 6 control donors',nrow(sr_meta),uniqueN(sr_meta$individualID)),
    adult_frontal_vs_all12=sprintf('BrainSpan: %d frontal samples / %d adult donors | Heberle: 12 donors (6 CT + 6 AD)',nrow(sr_meta),uniqueN(sr_meta$individualID)),
    adult_DFC_vs_CT=sprintf('BrainSpan: %d adult DFC donors | Heberle: 6 control donors',sr_meta[tissue=='DFC',uniqueN(individualID)]))
  p<-wrap_plots(panels,nrow=1)+plot_annotation(title='Short- and long-read expression concordance',subtitle=subtitle,
    caption=paste0('Independent cohorts; ',if(subset=='all_mapped_genes') 'mapped genes retained, including zero expression.' else 'restricted to genes with positive mean expression in both cohorts.',
      '\nPanel scales differ. Pearson r uses the plotted log values; Spearman rho uses expression ranks.'),
    tag_levels='A',theme=theme(plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=10.5),plot.caption=element_text(hjust=0,size=9)))
  stem<-file.path(out,paste0('scatter_',cmp,suffix))
  ggsave(paste0(stem,'.png'),p,width=10,height=5.7,dpi=300,bg='white')
  ggsave(paste0(stem,'.pdf'),p,width=10,height=5.7,device=grDevices::pdf,useDingbats=FALSE)
  invisible(p)
}
for(cmp in unique(d$comparison)) make_plot(cmp)
make_plot('adult_frontal_vs_CT','both_detected','_both_detected')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
inputs<-c('metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv','long-read/Heberle/sample_metadata.tsv',lr_path,
 'long-read/Heberle/benchmark/long_read_gene_level_details.tsv',
 'quantification/BrainSpan/pgene_expression_BrainSpan.tsv','quantification/BrainSpan/pc_expression_BrainSpan.tsv')
fwrite(data.table(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(out,'input_checksums.tsv'),sep='\t')
print(stats)
message('Saved figures and tables to ',out)
