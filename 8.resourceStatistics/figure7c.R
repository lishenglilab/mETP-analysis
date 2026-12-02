args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure7c.R TISSUE_MEAN_TPM OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('TISSUE_MEAN_TPM', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
transcript <- read.table(args[["TISSUE_MEAN_TPM"]],
                         header = T,row.names = 1,sep = "\t",check.names = F)
transcript_stat <- apply(transcript, 2, function(x){
  transcript_id <- names(x[x > 0])
  return(
    data.frame(
      annatated = length(transcript_id[grep("ENS",transcript_id)]),
      unannotated = length(transcript_id[-grep("ENS",transcript_id)])
    )
  )
})
for (i in names(transcript_stat)) {
  rownames(transcript_stat[[i]]) <- i
}
transcript_stat <- bind_rows(transcript_stat)
transcript_stat <- reshape2::melt(as.matrix(transcript_stat))
transcript_stat <- transcript_stat %>% group_by(Var1) %>% arrange(desc(Var2)) %>% mutate(loc = cumsum(value))
pdf(file.path(out,"Figure7C.pdf"),height = 12,width = 10)
ggplot(transcript_stat) +
  geom_col(aes(x = value,y = Var1,fill = Var2)) +
  geom_text(aes(x = loc,y = Var1,label = value)) +
  scale_fill_manual(values = c("red","blue")) +
  theme_classic()
dev.off()
