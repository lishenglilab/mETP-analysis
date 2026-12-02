args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_plot_heart.R HEART_MEMBERSHIP_RDS HEART_TESTS_TSV OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
names(args) <- c('HEART_MEMBERSHIP_RDS', 'HEART_TESTS_TSV', "output")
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

members <- as.data.table(readRDS(args[["HEART_MEMBERSHIP_RDS"]]))
s18_tests <- fread(args[["HEART_TESTS_TSV"]])
stopifnot(any(members$tissue=="Heart" & members$branch=="C"),nrow(s18_tests[tissue=="Heart" & branch=="C"])==14L)
  t <- "Heart"
    m <- members[tissue==t & branch=='C']
    m[,ase:=factor(ase,levels=ase_types)]
    d <- melt(m,id.vars=c('event_id','ase','stage'),measure.vars=c('adult_PSI','neonatal_PSI'),variable.name='age',value.name='psi')
    d[,age:=factor(age,levels=c('adult_PSI','neonatal_PSI'),labels=c('Adult','Neonatal'))]
    d[,position:=ifelse(stage=='Adult',0,2.25)+as.integer(age)]
    a <- s18_tests[tissue==t & branch=='C']; a[,ase:=factor(ase,levels=ase_types)]
    a[,label:=ifelse(is.na(p),'NA',ifelse(p<.Machine$double.eps,'P < 2.22e-16',paste0('P = ',formatC(p,digits=2,format='g'))))]
    a[,position:=ifelse(stage=='Adult',1.5,3.75)]
    stages <- data.table(stage=factor(c('Modified in adult','Modified in neonatal'),levels=c('Modified in adult','Modified in neonatal')),x=c(1.5,3.75))
    p <- ggplot(d,aes(x=position,y=psi,fill=age,group=position)) +
      geom_boxplot(outlier.shape=NA,linewidth=.3,width=.7) + facet_grid(~ase) +
      geom_vline(xintercept=2.625,linetype='dotted',linewidth=.3) +
      geom_point(data=stages,aes(x=x,y=-.045,color=stage),inherit.aes=FALSE,shape=15,size=3) +
      geom_text(data=a,aes(x=position,y=1.065,label=label),inherit.aes=FALSE,size=2.35) +
      scale_fill_manual(values=c(Adult='#e31a1c',Neonatal='#243bce')) +
      scale_color_manual(values=c('Modified in adult'='#de68ea','Modified in neonatal'='#f5bd60')) +
      scale_x_continuous(breaks=c(1,2,3.25,4.25),labels=rep(c('Adult','Neonatal'),2)) +
      scale_y_continuous(breaks=seq(0,1,.25),limits=c(-.075,1.125)) +
      labs(title=paste('Supplementary Figure S18C',t),y='PSI',fill=NULL,color=NULL) + base +
      theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),strip.background=element_rect(fill='#71ded9',color=NA))
    write_plot('S18C_Heart',p,12,2.6)
