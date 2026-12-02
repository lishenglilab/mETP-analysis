# Archived manuscript branch. Start with the named stored inputs.
args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3b.R MOD_CLASSIFY_RDS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggsci))
mod_classify <- readRDS(args[1L])

ratio <- lapply(mod_classify, function(x){
  x %>% mutate(ratio = Freq/sum(Freq))
})
pdf(file.path(out,"Figure3B.pdf"))
for (i in names(ratio)) {
  ratioSub <- ratio[[i]]
  ratioSub$Var1 <- factor(ratioSub$Var1,levels = c("protein_coding","lncRNA","pseudogene","ncRNA","overlap_with_pc","Unannotated"))
  ratioSub <- ratioSub[order(ratioSub$Var1),]
  myLabel <- as.vector(ratioSub$Var1)
  myLabel <- paste0(myLabel, "(",ratioSub$Freq," ",round(ratioSub$ratio * 100, 2), "%)")
  p <- ggplot(data = ratioSub, mapping = aes(x = 'Content', y = Freq, fill = Var1)) +
    geom_bar(stat = 'identity', position = 'stack',width = 1) +
    coord_polar(theta = 'y')+theme_classic()+
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          line = element_blank())+
    scale_fill_nejm(labels = myLabel) +
    ggtitle(i)
  print(p)
}
dev.off()
cells <- bind_rows(ratio,.id="caller")
write.table(cells,file.path(out,"Figure3B_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
