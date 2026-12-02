args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_plot_from_ratios.R F4C_RATIO_RDS F4F_RATIO_RDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
names(args) <- c('F4C_RATIO_RDS', 'F4F_RATIO_RDS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)),"h2_core.R"))
suppressPackageStartupMessages(library(ggplot2))
colors <- c(m6a='#00ad47',m5c='#ee6d61',psu='#448bee','m6a & m5c'='#ed9f36','m6a & psu'='#8f75b1','m5c & psu'='#5a8c9b','m6a & m5c & psu'='#f5cf79',other_pattern='#d9cd30',none='#a1a1a1')
labels <- c(m6a='m6A',m5c='m5C',psu='Ψ','m6a & m5c'='m6A – m5C','m6a & psu'='m6A – Ψ','m5c & psu'='m5C – Ψ','m6a & m5c & psu'='m6A – m5C – Ψ',other_pattern='Other modification combinations',none='No candidate modification detected')
base <- theme_bw(base_size=9)+theme(panel.grid=element_blank(),legend.position='bottom',strip.text=element_text(face='bold'),panel.spacing=grid::unit(2,'mm'),axis.title.x=element_blank())
write_plot <- function(n,p,w,h) ggsave(file.path(out,paste0(n,'.pdf')),p,device=cairo_pdf,width=w,height=h)
ratio_plot <- function(d,title) ggplot(d,aes(x=slot,y=ratio,fill=category,group=slot)) + geom_violin(trim=TRUE,linewidth=.22) + geom_boxplot(width=.07,outlier.shape=NA,linewidth=.23) + scale_fill_manual(values=colors,labels=labels,drop=TRUE) + scale_y_continuous(breaks=seq(0,1,.25),limits=c(0,1),expand=expansion(mult=c(.03,.03))) + labs(y='Expression ratio',fill=NULL,title=title) + base + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())
single <- readRDS(args[["F4C_RATIO_RDS"]])[branch=='C']
stopifnot(nrow(single)==1442195L)
single[,`:=`(slot=factor(ifelse(arm=='none','2','1')),category=arm,ase=factor(ase,levels=ase_types),chemistry=factor(labels[chemistry],levels=labels[chemistries]))]
p <- ratio_plot(single,'Figure 4C') + facet_grid(chemistry~ase) + theme(strip.background.x=element_rect(fill='#dbb100',color=NA),strip.text.x=element_text(color='white'))
write_plot('Figure4C',p,10,6.8)
rm(single); gc()
combined <- readRDS(args[["F4F_RATIO_RDS"]])[branch=='C']
stopifnot(nrow(combined)>0L)
# Each event-pattern row appears once in each historical focal-pattern view.
panels <- rbindlist(lapply(plot_patterns,function(focal) combined[,.(ase,ratio,category=ifelse(pattern %chin% c(focal,'none'),pattern,'other_pattern'),focal=focal,slot=ifelse(pattern==focal,'1',ifelse(pattern=='none','3','2')))]))
panels[,`:=`(ase=factor(ase,levels=ase_types),focal=factor(labels[focal],levels=labels[plot_patterns]),slot=factor(slot))]
p <- ratio_plot(panels,'Figure 4F') + facet_grid(ase~focal) + guides(fill=guide_legend(nrow=2,byrow=TRUE))
write_plot('Figure4F',p,11,10)
rm(combined,panels); gc()
