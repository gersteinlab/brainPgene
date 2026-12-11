suppressPackageStartupMessages(library(dplyr))
# tissue
pgene_parent <- read.table('parent/pgene_dist_HiC_filtered.txt', sep = '\t', header = T)
pgene_tissueSpecDf <- read.table('brain_vs._non-brain/tissue_specificity/pgene_tissue_specificity.txt', sep = '\t', header = T)
parent_tissueSpecDf <-read.table('brain_vs._non-brain/tissue_specificity/parent_tissue_specificity.txt', sep = '\t', header = T)

pgene_parent <- pgene_parent %>% merge(y = pgene_tissueSpecDf, by.x = 'Pgene', by.y = 'row') %>% mutate(Pseudogene = Pgene, Pseudogene_type = subtype) %>% 
  dplyr::select(-Pgene, -subtype, -group)
pgene_parent <- pgene_parent %>% merge(y = parent_tissueSpecDf, by.x = 'ParentGene', by = 'row') %>% mutate(Parent = ParentGene, Parent_type = subtype) %>% 
  dplyr::select(-ParentGene, -subtype, -group)


pgene_parent <- pgene_parent %>% mutate(name = interaction(pgene_parent$Pseudogene_type, pgene_parent$Parent_type, sep = '/'),
                                        Type = ifelse(Pseudogene_type == Parent_type, 'Consensus', 'Non-consensus')) %>% group_by(name, Type) %>% summarise(n = n())

pgene_parent$name <- factor(pgene_parent$name, levels = c('Elevated in brain/Elevated in brain', 'Elevated in non-brain/Elevated in non-brain', 'Low tissue-specificity/Low tissue-specificity', 'Elevated in brain/Elevated in non-brain', 'Elevated in brain/Low tissue-specificity', 'Elevated in non-brain/Elevated in brain', 'Elevated in non-brain/Low tissue-specificity', 'Low tissue-specificity/Elevated in brain', 'Low tissue-specificity/Elevated in non-brain'))

write.table(pgene_parent,'brain_vs._non-brain/tables/concord_tissue.txt',sep='\t',quote=FALSE,row.names=FALSE)
# region
pgene_parent <- read.table('parent/pgene_dist_HiC_filtered.txt', sep = '\t', header = T)
pgene_regionSpecDf <- read.table('brain_vs._non-brain/region_specificity/pgene_region_specificity.txt', sep = '\t', header = T)
parent_regionSpecDf <-read.table('brain_vs._non-brain/region_specificity/parent_region_specificity.txt', sep = '\t', header = T)

pgene_parent <- pgene_parent %>% merge(y = pgene_regionSpecDf, by.x = 'Pgene', by.y = 'row') %>% mutate(Pseudogene = Pgene, Pseudogene_type = subtype) %>% 
  dplyr::select(-Pgene, -subtype, -group)
pgene_parent <- pgene_parent %>% merge(y = parent_regionSpecDf, by.x = 'ParentGene', by = 'row') %>% mutate(Parent = ParentGene, Parent_type = subtype) %>% 
  dplyr::select(-ParentGene, -subtype, -group)
pgene_parent <- pgene_parent %>% mutate(name = interaction(pgene_parent$Pseudogene_type, pgene_parent$Parent_type, sep = '/'),
                                        Type = ifelse(Pseudogene_type == Parent_type, 'Consensus', 'Non-consensus')) %>% group_by(name, Type) %>% summarise(n = n())

pgene_parent$name <- factor(pgene_parent$name, levels = c('Elevated in at least one region/Elevated in at least one region', 'Low region-specificity/Low region-specificity', 'Not detected/Not detected', 'Elevated in at least one region/Low region-specificity', 'Elevated in at least one region/Not detected', 'Low region-specificity/Elevated in at least one region', 'Low region-specificity/Not detected', 'Not detected/Elevated in at least one region', 'Not detected/Low region-specificity'))

write.table(pgene_parent,'brain_vs._non-brain/tables/concord_region.txt',sep='\t',quote=FALSE,row.names=FALSE)

out <- 'brain_vs._non-brain/concord_pgene_parent'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_matrix <- function(path,states) {
 d <- read.delim(path); m <- matrix(0,3,3)
 for(i in 1:3) for(j in 1:3) {
  v <- d$n[d$name==paste(states[i],states[j],sep='/')]
  if(length(v)) m[i,j] <- v
 }
 m
}
r <- read_matrix('brain_vs._non-brain/tables/concord_region.txt',c('Elevated in at least one region','Low region-specificity','Not detected'))
t <- read_matrix('brain_vs._non-brain/tables/concord_tissue.txt',c('Elevated in brain','Elevated in non-brain','Low tissue-specificity'))
stopifnot(sum(r)==134,sum(t)==134)
draw <- function(view="full") {
 par(mar=rep(0,4),family='sans',xaxs='i',yaxs='i')
 plot.new();plot.window(xlim=if(view=="region") c(0,7.8) else if(view=="tissue") c(7.8,15.6) else c(0,15.6),ylim=c(-.8,6.2),asp=1)
 text(.25,5.9,'F',font=2,cex=2.4)
 panel <- function(x,m,title,labels,colors) {
  size <- 1.25; top <- 4.05; left <- x+2.05
  text(x+3.92,5.7,title,font=2,cex=1.6)
  text(left+1.5*size,5.02,'Parent',font=2,cex=1.15)
  text(x+.17,top-1.5*size,'Pseudogene',srt=90,font=2,cex=1.15)
  for(j in 1:3) {
   text(left+(j-.5)*size,4.65,labels[j],cex=.96)
   symbols(left+(j-.5)*size,4.20,circles=.075,inches=FALSE,add=TRUE,fg=NA,bg=colors[j])
  }
  for(i in 1:3) {
   yy <- top-(i-.5)*size
   text(left-.35,yy,labels[i],adj=1,cex=.96)
   symbols(left-.16,yy,circles=.075,inches=FALSE,add=TRUE,fg=NA,bg=colors[i])
   for(j in 1:3) {
    xx <- left+(j-1)*size; ybottom <- top-i*size
    rect(xx,ybottom,xx+size,ybottom+size,col='white',border='grey70',lwd=.7)
    text(xx+size/2,ybottom+size/2,m[i,j],cex=1.9,font=if(i==j) 2 else 1)
   }
  }
  for(i in 1:3) {
   xx <- left+(i-1)*size; yy <- top-i*size
   rect(xx,yy,xx+size,yy+size,border='black',lwd=2.4)
  }
  text(left+1.5*size,-.02,paste0('Total pairs: ',sum(m)),cex=.95)
 }
 panel(.3,r,'Region-specificity',c('Elevated in\n≥1 region','Low region-\nspecificity','Not detected'),c('#F5EBDC','#C18550','#603022'))
 panel(8.05,t,'Tissue-specificity',c('Elevated\nin brain','Elevated in\nnon-brain','Low tissue-\nspecificity'),c('#B3DFCE','#FFCCAB','#CBD5ED'))
 if(view=='full') {
 rect(4.5,-.58,4.74,-.34,border='black',lwd=2.1)
 text(4.86,-.46,'Consensus (matching states)',adj=0,cex=1)
 rect(9.4,-.58,9.64,-.34,border='grey70',lwd=.7)
 text(9.76,-.46,'Non-consensus',adj=0,cex=1)
 } else {
 left <- if(view=='region') 0 else 7.8
 rect(left+2.3,-.58,left+2.54,-.34,border='black',lwd=2.1)
 text(left+2.65,-.46,'Consensus',adj=0,cex=1)
 }
}
pdf(file.path(out,'concord_pgene_parent.pdf'),width=15.6,height=7);draw();dev.off()
for(part in c('region','tissue')) {
 pdf(file.path('brain_vs._non-brain',paste0('concord_',part,'.pdf')),width=7.8,height=7)
 draw(part);dev.off()
}
