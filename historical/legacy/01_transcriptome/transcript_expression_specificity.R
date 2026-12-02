# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
library(plyr)
library(tidyverse)
library(rtracklayer)
library(ComplexHeatmap)
library(circlize)

TPM <- readRDS("data/1.Expression/TPM.RDS")

transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
rownames(transcript) <- transcript$ID
transcript$ID <- NULL

transcript <- transcript[rowSums(transcript > 0.1) >= 3,]

group <- openxlsx::read.xlsx("data/Samples.xlsx")
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
transcript <- t(transcript[,group$Sample_id])

rownames(transcript) <- group$Organ_name
transcript <- limma::avereps(transcript) %>% t()

transcript <- transcript[rowSums(transcript > 1) >= 1,]

transcript <- reshape2::melt(transcript)

rt <- ddply(transcript,"Var1",function(x){
  x <- x %>% mutate(Pig = value/sum(value)) %>% 
    arrange(desc(Pig)) %>% 
    mutate(int=(Pig)*log2(Pig))
  ratio <- x$Pig[1]/x$Pig[2]
  x$int[x$int == "NaN"] <- 0
  Sgt <- log2(21) + sum(x$int)
  Sgt <- data.frame(Specificity_Score = Sgt, Ratio = ratio, Tissue_Type = x$Var2[1])
  return(Sgt)
})

names(rt)[1] <- "transcriptID"


rt$transcriptType <- "Unannotated"
rt$transcriptType[grep("^ENSMU",rt$transcriptID)] <- "Annotated"
rt$Ratio[rt$Ratio == Inf] <- max(rt$Ratio[rt$Ratio != Inf])
rt$log2_Ratio <- log2(rt$Ratio)
rt$log2_Ratio[rt$log2_Ratio > 7] <- 7

saveRDS(rt,"data/process/rt.RDS")
rt <- readRDS("data/process/rt.RDS")

rt$score_sec <- cut(rt$Specificity_Score,breaks = c(-Inf,1,Inf),labels = c("<1",">=1"))
rt$ratio_sec <- cut(rt$Ratio,breaks = c(-Inf,2,Inf),labels = c("<2",">=2"))

section <- table(rt$score_sec,rt$ratio_sec) %>% as.data.frame()
names(section) <- c("Specificity_Score","Ratio","Freq")
section$ratio <- section$Freq / nrow(TPM[["transcript"]][["L"]])

pdf("result/plot/2.0.specificityScore.pdf",height = 5,width = 6)
ggplot(rt,aes(y = Specificity_Score,x = log2_Ratio)) + 
  stat_density_2d(
    geom = "raster",
    aes(fill = after_stat(density)),
    contour = FALSE) + 
  geom_hline(aes(yintercept=1),
             colour="red", 
             linetype="dashed") + 
  geom_vline(xintercept=1,
             colour="red", 
             linetype="dashed") + 
  scale_fill_distiller(palette = "Spectral") + 
  theme_classic() + ggtitle("total transcript")

ggplot(rt[rt$transcriptType == "Annotated",],aes(y = Specificity_Score,x = log2_Ratio)) + 
  stat_density_2d(
    geom = "raster",
    aes(fill = after_stat(density)),
    contour = FALSE) + 
  geom_hline(aes(yintercept=1),
             colour="red", 
             linetype="dashed") + 
  geom_vline(xintercept=1,
             colour="red", 
             linetype="dashed") + 
  scale_fill_distiller(palette = "Spectral") + 
  theme_classic() + ggtitle("annotated transcript")

ggplot(rt[rt$transcriptType == "Unannotated",],aes(y = Specificity_Score,x = log2_Ratio)) + 
  stat_density_2d(
    geom = "raster",
    aes(fill = after_stat(density)),
    contour = FALSE) + 
  geom_hline(aes(yintercept=1),
             colour="red", 
             linetype="dashed") + 
  geom_vline(xintercept=1,
             colour="red", 
             linetype="dashed") + 
  scale_fill_distiller(palette = "Spectral") + 
  theme_classic() + ggtitle("unannotated transcript")
dev.off()
