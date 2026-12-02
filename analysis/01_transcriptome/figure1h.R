# Paired 70 gene and transcript cor0 values; the upstream masks are in figure1h_compute.R.
# Source: A05:4-22
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript figure1h.R F1H_CORRELATION_ARCHIVE META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
correlation <- readRDS(args[1L])
group <- openxlsx::read.xlsx(args[2L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
correlation <- lapply(correlation, function(x)mutate(x,sample = rownames(x)))

correlation_table <- merge(correlation[["gene"]][,c("cor0","sample")],
                           correlation[["transcript"]][,c("cor0","sample")],by = "sample")
names(correlation_table) <- c("sample","geneCor","transcriptCor")

correlation_table <- left_join(correlation_table,group[,c("Sample_id","Organ_name")],
                               by = c("sample" = "Sample_id"))
color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")
pdf(file.path(out,"0.3.sampleCorrelationShortLong.pdf"),height = 6,width = 9)
print(ggplot(correlation_table,aes(x = geneCor, y = transcriptCor)) +
  geom_point(aes(color = Organ_name),size = 3) + scale_color_manual(values = color)+
  theme_classic() + xlim(0.65,1) + ylim(0.3,0.8))
dev.off()
write.table(correlation_table,file.path(out,"Figure1H_correlations.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
