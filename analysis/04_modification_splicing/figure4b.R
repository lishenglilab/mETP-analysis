args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure4b.R JULY4_COUNTS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('JULY4_COUNTS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
ma_stat <- readRDS(args[["JULY4_COUNTS"]])
mod_colors <- c(
  "(0,0.2]" = "#E41A1C",
  "(0.2,0.4]" = "#377EB8",
  "(0.4,0.6]" = "#4DAF4A",
  "(0.6,0.8]" = "#984EA3",
  "(0.8,1]" = "#FF7F00"
)

pdf(file.path(out,"Figure4B.pdf"),height = 12,width = 14)
for (i in names(ma_stat)) {
  p <- ggplot(ma_stat[[i]],aes(x=Freq,y=Var1,fill=Var2))+
    geom_bar(stat = 'identity',
             position = 'dodge',
             width = 0.8,
             color='black')+
    geom_text(aes(label=Freq),size=4,
              position = position_dodge(width = 0.8),
              vjust=0.5)+
    scale_fill_manual(values = mod_colors) +
    labs(x=NULL)+
    theme_classic()+
    ggtitle(i)
  print(p)
}
dev.off()
