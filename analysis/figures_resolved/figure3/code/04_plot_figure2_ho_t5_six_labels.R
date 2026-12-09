#!/usr/bin/env Rscript
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_plot_figure2_ho_t5_six_labels.R
# (2026-12-04). Changes vs original:
#   * Working directory and output stem from the command line:
#       Rscript 04_plot_figure2_ho_t5_six_labels.R <out_dir> <output_stem>
#   * The cohort size (hard-coded as 9945 in the NA-fill denominators, panel
#     titles and subtitle) is now read from FIGURE2_HO_T5_COVERAGE.tsv
#     (original 9,945; predictions_resolved 9,844). Text format unchanged.
#   * The *_WITH_AXES duplicate copies are no longer written; the source-data
#     table is written as <output_stem>_SOURCE_DATA.tsv.
# No other change (labels, sizes, fonts, colours, layout unchanged).
# Figure 2: fixed UniProt-negative cohort, HO only versus HO plus ProtT5.
suppressPackageStartupMessages({library(ggplot2); library(AnnotationDbi)})
cli <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(cli[1])
cohort_n <- unique(read.delim(file.path(out,'FIGURE2_HO_T5_COVERAGE.tsv'),check.names=FALSE)$cohort_genes)
stopifnot(length(cohort_n)==1)
cohort_lab <- formatC(cohort_n,format='d',big.mark=',')
reduced <- read.delim(file.path(out,'FIGURE2_HO_T5_RESELECTED_TERMS.tsv'))
dat <- reduced[reduced$go == reduced$parent,]
stopifnot(!anyNA(dat$term), !anyDuplicated(dat$go))
sim <- readRDS(file.path(out,'FIGURE2_HO_T5_WANG_SIM.rds'))
coords <- cmdscale(as.dist(1-sim[dat$go,dat$go]),k=2)
dat$x <- coords[,1]*1.8; dat$y <- coords[,2]*1.8
classify <- function(x) {
 x <- tolower(x)
 if(grepl('defen|immun|melani|pathogen|virus|bacter|fung|toll|stress|heat|wound|killing|encapsul',x)) return('Defense & stress')
 if(grepl('axon|neuron|synap|neuropep|mapk|receptor|signal|sensory|nervous',x)) return('Neural & signaling')
 if(grepl('develop|differentiat|cell fate|morphogen|growth|embryo|larval|oogen|spermat|fertili|egg|cuticle|adult|cell polarity',x)) return('Development')
 if(grepl('dna|rna|transcript|telomere|chromatin|repair|splic|translation|meiotic|gene expression',x)) return('Genome & RNA')
 if(grepl('proteasom|proteol|protein catabol|ubiquitin|protein folding',x)) return('Proteostasis')
 if(grepl('metabol|biosynth|catabol|respiration|lipid|mitochond|oxidation|glycol|pyruvate',x)) return('Metabolism')
 if(grepl('transport|localiz|membrane|cytoskel|adhesion|vesicle|endocyt|exocyt|cell organization',x)) return('Transport & organization')
 'Other processes'
}
levels <- c('Defense & stress','Neural & signaling','Development','Genome & RNA','Proteostasis','Metabolism','Transport & organization','Other processes')
cols <- setNames(c('#B54952','#7658A4','#D58B43','#3677A6','#6F9D52','#B27AA0','#3B9B98','#89939A'),levels)
dat$theme <- factor(vapply(dat$term,classify,character(1)),levels=levels)
counts <- read.delim(file.path(out,'FIGURE2_HO_T5_ALL_BP_COUNTS.tsv'),check.names=FALSE)
panels <- c('A · Homology only','B · Homology + ProtT5')
PUB <- Sys.getenv('FIG3_PUBLICATION', '0') == '1'   # 6 Dec 2026: publication layout (no title/subtitle/caption; legend 'Genes with GO'), as in the published Fig. 3
grid <- expand.grid(go=dat$go,panel=panels,stringsAsFactors=FALSE)
grid <- merge(grid,counts,by=c('go','panel'),all.x=TRUE,sort=FALSE)
grid$genes_with_direct_assignment[is.na(grid$genes_with_direct_assignment)] <- 0
grid$percent_of_genes[is.na(grid$percent_of_genes)] <- 0
grid$denominator_genes[is.na(grid$denominator_genes)&grid$panel==panels[1]] <- cohort_n
grid$denominator_genes[is.na(grid$denominator_genes)&grid$panel==panels[2]] <- cohort_n
dat <- merge(grid,dat,by='go',sort=FALSE)
a <- dat[dat$panel==panels[1],c('go','percent_of_genes')]
b <- dat[dat$panel==panels[2],c('go','percent_of_genes')]
delta <- merge(a,b,by='go',suffixes=c('_A','_B'))
delta$change_pp <- delta$percent_of_genes_B - delta$percent_of_genes_A
dat <- merge(dat,delta[,c('go','change_pp')],by='go',sort=FALSE)
dat$changed <- dat$change_pp >= 0.5
new_ids <- delta$go[delta$percent_of_genes_A == 0 & delta$percent_of_genes_B > 0]
dat$new_in_B <- dat$go %in% new_ids
dat$existing_increase <- dat$changed & !dat$new_in_B
stopifnot(length(new_ids)>0)
offset <- 2.8
dat$plot_x <- dat$x+ifelse(dat$panel==panels[2],offset,0)
# Six shared contextual labels between panels and six user-selected ProtT5-added terms at right.
middle_ids <- c('GO:0030154','GO:0006508','GO:0007165',
                'GO:0031146','GO:0045087','GO:0031640')
right_ids <- c('GO:0006954','GO:0046740','GO:0010951',
               'GO:0031103','GO:0033674','GO:0018108')
stopifnot(all(c(middle_ids,right_ids) %in% dat$go))
middle_pos <- data.frame(go=middle_ids,label_x=rep(1.18,length(middle_ids)),
 label_y=c(.75,.45,.15,-.18,-.52,-.82))
middle_text <- c('GO:0030154'='cell differentiation',
 'GO:0006508'='proteolysis',
 'GO:0007165'='signal transduction',
 'GO:0031146'='SCF-dependent proteasomal\nubiquitin-dependent protein\ncatabolic process',
 'GO:0045087'='innate immune response',
 'GO:0031640'='killing of cells of\nanother organism')
middle_lab <- dat[dat$go %in% middle_ids & dat$genes_with_direct_assignment>0,]
middle_lab <- merge(middle_lab,middle_pos,by='go',sort=FALSE)
middle_lab$short_term <- unname(middle_text[middle_lab$go])
middle_boxes <- middle_lab[!duplicated(middle_lab$go),]
right_pos <- data.frame(go=right_ids,label_x=rep(4.10,length(right_ids)),
 label_y=c(.70,.42,.14,-.14,-.42,-.70))
right_text <- c('GO:0006954'='inflammatory response',
 'GO:0046740'='transport of virus in host,\ncell to cell',
 'GO:0010951'='negative regulation of\nendopeptidase activity',
 'GO:0031103'='axon regeneration',
 'GO:0033674'='positive regulation of\nkinase activity',
 'GO:0018108'='peptidyl-tyrosine\nphosphorylation')
right_lab <- dat[dat$go %in% right_ids & dat$panel==panels[2],]
stopifnot(nrow(right_lab)==6,all(right_lab$new_in_B))
right_lab <- merge(right_lab,right_pos,by='go',sort=FALSE)
right_lab$short_term <- paste0(unname(right_text[right_lab$go]), ' (', right_lab$genes_with_direct_assignment, ')')
lab <- rbind(middle_lab,right_lab)
label_boxes <- rbind(middle_boxes,right_lab)
dat$outline_class <- ifelse(dat$theme=='Other processes','Gray-filled bubble','Colored bubble')
dat <- dat[order(dat$genes_with_direct_assignment),]
x_limits <- c(-1.35,4.95)
y_limits <- c(min(-1.36,min(dat$y)-.10),max(1.25,max(dat$y)+.12))
axis_starts <- c(-1.02,offset-1.02)
panel_boxes <- data.frame(xmin=axis_starts,xmax=axis_starts+1.6,
                          ymin=-.93,ymax=.83)
axis_lines <- rbind(
 data.frame(x=axis_starts,y=-.93,xend=axis_starts+1.6,yend=-.93),
 data.frame(x=axis_starts,y=-.93,xend=axis_starts,yend=.83))
x_ticks <- expand.grid(start=axis_starts,value=c(-.5,0,.5))
x_ticks$x <- x_ticks$value + ifelse(x_ticks$start==axis_starts[1],0,offset)
y_ticks <- data.frame(start=axis_starts[1],value=c(-.5,0,.5))
grid_y <- expand.grid(start=axis_starts,value=c(-.5,0,.5))
p <- ggplot(dat[dat$genes_with_direct_assignment>0,],aes(plot_x,y))+
 geom_rect(data=panel_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
           inherit.aes=FALSE,fill='#F7F9FA',colour='#D5DEE3',linewidth=.3)+
 geom_segment(data=x_ticks,aes(x=x,y=-.93,xend=x,yend=.83),inherit.aes=FALSE,colour='#E0E8EC',linewidth=.22)+
 geom_segment(data=grid_y,aes(x=start,y=value,xend=start+1.6,yend=value),inherit.aes=FALSE,colour='#E0E8EC',linewidth=.22)+
 geom_segment(data=axis_lines,aes(x=x,y=y,xend=xend,yend=yend),inherit.aes=FALSE,colour='#82939D',linewidth=.38)+
 geom_segment(data=x_ticks,aes(x=x,y=-.93,xend=x,yend=-.97),inherit.aes=FALSE,colour='#82939D',linewidth=.38)+
 geom_segment(data=y_ticks,aes(x=start,y=value,xend=start-.04,yend=value),inherit.aes=FALSE,colour='#82939D',linewidth=.38)+
 geom_text(data=x_ticks,aes(x=x,y=-1.035,label=value),inherit.aes=FALSE,family='Arial',size=2.82,colour='#65747B')+
 geom_text(data=y_ticks,aes(x=start-.09,y=value,label=value),inherit.aes=FALSE,family='Arial',size=2.82,colour='#65747B')+
 annotate('text',x=axis_starts+.8,y=-1.17,label='Principal coordinate 1',family='Arial',size=2.82,colour='#65747B')+
 annotate('text',x=axis_starts[1]-.22,y=-.05,label='Principal coordinate 2',angle=90,family='Arial',size=2.82,colour='#65747B')+
 geom_segment(data=lab,aes(x=plot_x,y=y,xend=label_x,yend=label_y),inherit.aes=FALSE,colour='#ABB5BA',linewidth=.22)+
 geom_point(aes(size=genes_with_direct_assignment,fill=theme,colour=outline_class),
            shape=21,alpha=.82,stroke=.43)+
 geom_point(data=dat[dat$new_in_B & dat$panel==panels[2],],
            aes(size=genes_with_direct_assignment),shape=21,fill=NA,
            colour='#15191C',stroke=.95,show.legend=FALSE)+
 geom_label(data=label_boxes,aes(x=label_x,y=label_y,label=short_term),inherit.aes=FALSE,fill='white',colour='#263540',family='Arial',size=2.82,lineheight=.94,label.size=.15,label.padding=grid::unit(.07,'lines'))+
 annotate('text',x=-.98,y=1.17,label=if (PUB) 'A  Homology only' else paste0('A  Homology only (',cohort_lab,' genes)'),hjust=0,family='Arial',fontface='bold',size=3.45,colour='#263540')+
 annotate('text',x=offset-.98,y=1.17,label=if (PUB) 'B  Homology + ProtT5' else paste0('B  Homology + ProtT5 (',cohort_lab,' genes)'),hjust=0,family='Arial',fontface='bold',size=3.45,colour='#263540')+
 scale_fill_manual(values=cols,name='Functional theme',drop=FALSE)+
 scale_colour_manual(values=c('Colored bubble'='#8C969C','Gray-filled bubble'='#515D64'),guide='none')+
 scale_size_area(max_size=6.5,breaks=c(25,100,250,500),name=if (PUB) 'Genes with GO' else 'Genes with direct\nGO assignment')+
 guides(fill=guide_legend(order=1,nrow=2,byrow=TRUE,override.aes=list(size=3.5,alpha=1)),size=guide_legend(order=2,nrow=1))+
 scale_x_continuous(limits=x_limits,expand=expansion(mult=0))+
 scale_y_continuous(limits=y_limits,expand=expansion(mult=0))+
 coord_equal(clip='off')+
 labs(title=if (PUB) NULL else 'Biological Process annotations added beyond UniProt',
      subtitle=if (PUB) NULL else paste0('The same ',cohort_lab,' genes in both panels; ProtT5 fills BP gaps after homology'),
      caption=if (PUB) NULL else 'Positions: principal coordinates of Wang GO similarity; nearby terms tend to be related.\nBubble area: direct gene count. Gray outlines: terms present with homology (darker on gray bubbles).\nBlack outlines in B: terms first appearing after ProtT5 integration.',
      x=NULL,y=NULL)+
 theme_minimal(base_size=9,base_family='Arial')+
 theme(panel.grid=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),
 plot.title=element_text(face='bold',size=12,colour='#263540',margin=margin(b=8)),
 plot.subtitle=element_text(size=8.5,colour='#55636B'),
 plot.caption=element_text(size=8,colour='#46545C',hjust=0,margin=margin(t=7)),
 legend.position='bottom',legend.box='vertical',legend.title=element_text(size=9,face='bold'),
 legend.text=element_text(size=8.2),legend.key.height=grid::unit(.3,'cm'),plot.margin=margin(5,4,5,4))
stem <- cli[2]
ggsave(paste0(stem,'.pdf'),p,width=7.2,height=5.3,units='in',device=cairo_pdf,bg='white')
ggsave(paste0(stem,'.png'),p,width=7.2,height=5.3,units='in',dpi=600,bg='white')
svg(paste0(stem,'.svg'),width=7.2,height=5.3,bg='white');print(p);dev.off()
write.table(dat[,c('panel','go','term','theme','genes_with_direct_assignment',
                   'denominator_genes','percent_of_genes','change_pp','changed',
                   'new_in_B','existing_increase','outline_class','x','y','plot_x')],
 paste0(stem,'_SOURCE_DATA.tsv'),
 sep='\t',row.names=FALSE,quote=FALSE)
cat('Plotted',length(unique(dat$go)),'shared representatives in two panels;',
    length(new_ids),'black-outlined B-only terms, six middle and six right labels\n')
