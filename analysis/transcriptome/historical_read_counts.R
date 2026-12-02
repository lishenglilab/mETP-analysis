# Historical per-sample counts and mapped/raw proportions. TS1 read lengths and final file identity are separate.
# Source: A01:105-120, A01:423-444
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript historical_read_counts.R DRS_READ_COUNTS DRS_MAPPED_READ_COUNTS META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
readsNum <- readRDS(args[1L])
group <- openxlsx::read.xlsx(args[3L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
readsNum <- left_join(readsNum,group[,c("Sample_id","Organ_name")],by = c("Var1" = "Sample_id"))
readsNum <- readsNum[order(readsNum$Organ_name,readsNum$Freq),]
readsNum$Var1 <- factor(readsNum$Var1,levels = readsNum$Var1)
color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")


pdf(file.path(out,"0.1.totalReads.pdf"),height = 5,width = 7)
print(ggplot(readsNum,aes(x = Var1,y=(Freq)/1000000,fill = Organ_name)) +
  geom_bar(stat = 'identity') + scale_fill_manual(values = color)+theme_classic()+
  theme(axis.text.x = element_blank(),axis.ticks.x = element_blank()))
dev.off()
readsNum <- readRDS(args[1L])
mapNum <- read.table(args[2L])
names(readsNum) <- c("sample","raw")
names(mapNum) <- c("sample","mapping")
readsMap <- merge(mapNum,readsNum,by = "sample")
readsMap$ratio <- readsMap$mapping / readsMap$raw
group <- openxlsx::read.xlsx(args[3L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
readsMap <- left_join(readsMap,group[,c("Sample_id","Organ_name")],by = c("sample" = "Sample_id"))
readsMap <- readsMap[order(readsMap$Organ_name,readsMap$ratio),]
readsMap$sample <- factor(readsMap$sample,levels = readsMap$sample)

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")

pdf(file.path(out,"0.5.mappingRatio.pdf"),height = 6,width = 18)
print(ggplot(readsMap,aes(x = sample, y = ratio))+
  geom_bar(aes(fill = Organ_name),stat = "identity") +
  scale_fill_manual(values = color)+
  theme_classic() + ylim(0,1) + theme(axis.text.x = element_text(angle = 45,hjust = 1)))
dev.off()
write.table(readsMap,file.path(out,"DRS_sample_mapped_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
