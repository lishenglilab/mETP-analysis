args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure2d_plot.R SOURCE_TSV OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('SOURCE_TSV', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(ggplot2))
d <- read.delim(args[['SOURCE_TSV']],check.names=FALSE)
d$tissue <- factor(d$tissue,levels=d$tissue)
cols <- c('#C5B0D5','#FF7F0E','#17BECF','#BCBD22','#8C564B','#F7B6D2','#D62728','#AEC7E8','#98DF8A','#DBDB8D','#C49C94','#FDD0A2','#FF9896','#C7C7C7','#9EDAE5','#9467BD','#BCBCBD','#E377C2','#2CA02C','#1F77B4','#7F7F7F')
base <- ggplot(d,aes(x=tissue,fill=tissue))+scale_fill_manual(values=cols,guide='none')+theme_classic(base_size=12)+theme(axis.text.x=element_text(angle=50,hjust=1,vjust=1),axis.title.x=element_blank(),plot.margin=margin(10,12,10,14))
stopifnot(nrow(d)==21L, !anyDuplicated(d$tissue), sum(d$corrected_dominant_genes)==139258L)
pdf(file.path(out,"Figure2D.pdf"),height=5,width=12,useDingbats=FALSE,title='Figure 2D')
print(base+geom_col(aes(y=corrected_dominant_genes),alpha=.55,width=.83)+geom_text(aes(y=corrected_dominant_genes,label=format(corrected_dominant_genes,big.mark=',')),vjust=-.4,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.13)))+labs(y='Number of genes with a dominant isoform'))
print(base+geom_col(aes(y=corrected_percent),alpha=.55,width=.83)+geom_text(aes(y=corrected_percent,label=sprintf('%.2f%%',corrected_percent)),vjust=-.4,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.13)))+labs(y='Eligible genes with a dominant isoform (%)'))
invisible(dev.off())
if(exists('input_text')) { system2('cat',out); unlink(out) }
