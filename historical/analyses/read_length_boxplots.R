# Saved read lengths and GENCODE exon-summed comparator. Exact final read-length branch unverified.
# Source: A01:379-419
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
library(rtracklayer)
group <- openxlsx::read.xlsx("inputs/META-F2B")
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
#len <- left_join(len,group[,c("Sample_id","Organ_name")],by = c("V1" = "Sample_id"))

len <- readRDS("inputs/DRS_READ_LENGTHS")

mid <- len %>% group_by(V1) %>% summarise(median = median(V2))
mid <- left_join(mid,group[,c("Sample_id","Organ_name")],by = c("V1" = "Sample_id"))
mid <- mid[order(mid$Organ_name,mid$median),]

openxlsx::write.xlsx(mid,"outputs/0.2.lengthMedianPerSample.xlsx")

anno <- import("inputs/HISTORICAL_M29_GTF") %>% as.data.frame()
transcriptLen <- anno[anno$type == "exon",c("transcript_id","exon_id","width")] %>% na.omit()
transcriptLen <- transcriptLen %>% group_by(transcript_id) %>% summarise(length = sum(width))
transcriptLen$transcript_id <- "Gencode_vM29"
names(transcriptLen) <- c("V1","V2")
transcriptLen$Organ_name <- "Gencode_vM29"

len <- rbind(len,transcriptLen)

len$V1 <- factor(len$V1,levels = c(mid$V1,"Gencode_vM29"))
tmp <- sort(unique(len$Organ_name))
len$Organ_name <- factor(len$Organ_name,levels = tmp[c(1:4,6:22,5)])

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF","yellow")
ylim1 <- boxplot.stats(len$V2)$stats[c(1, 5)]
pdf("outputs/0.4.rawReadLengthDistribution.pdf",height = 10,width = 20)
ggplot(len,aes(x = V1, y = V2,fill = Organ_name)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = color)+
  theme_classic() + theme(axis.text.x = element_text(angle = 45,hjust = 1)) +
  coord_cartesian(ylim = c(0,5100))
dev.off()

pdf("outputs/0.4.rawReadLengthDistributionDensity.pdf",height = 6,width = 12)
ggplot(len,aes(x=V2,fill=V1))+geom_density(position="fill")+
  theme_classic()
dev.off()
