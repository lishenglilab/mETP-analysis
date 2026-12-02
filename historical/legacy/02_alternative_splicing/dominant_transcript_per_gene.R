# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
library(tidyverse)

TPM <- readRDS("data/1.Expression/TPM.RDS")

genes <- substring(TPM[["transcript"]][["L"]]$ID,regexpr("_",TPM[["transcript"]][["L"]]$ID) + 1)
transcript <- cbind(genes,TPM[["transcript"]][["L"]])
transcript$ID <- substr(TPM[["transcript"]][["L"]]$ID,1,regexpr("_",TPM[["transcript"]][["L"]]$ID) - 1)
names(transcript)[2] <- "transcript"
transcript <- reshape2::melt(transcript,id.vars = c("genes","transcript"))
names(transcript)[3:4] <- c("samples","tpm")

group <- openxlsx::read.xlsx("data/Samples.xlsx")
group$group <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)

transcript <- left_join(transcript,group[,c("Sample_id","group")],by = c("samples" = "Sample_id"))
tissue_mean <- transcript %>% group_by(group,genes,transcript) %>% summarise(tpm = mean(tpm))

dominant <- plyr::ddply(tissue_mean,"group",function(x){
  plyr::ddply(x,"genes",function(xx){
    xx <- xx[order(xx$tpm,decreasing = T),] %>% filter(tpm > 0.1)
    if (nrow(xx) <= 1) {
      return(NULL)
    } else if (nrow(xx) > 1) {
      res <- xx[1,] %>% mutate(FC = xx$tpm[1] / xx$tpm[2]) %>% 
        mutate(expRatio = xx$tpm[1] / sum(xx$tpm))
      return(res)
    }
  })
})

saveRDS(dominant,"data/process/dominantTranscriptPerGene.RDS")

dominant <- readRDS("data/process/dominantTranscriptPerGene.RDS")
pdf("result/plot/1.5.DominantTranscriptTotalView.pdf",height = 6,width = 7)
for (i in unique(dominant$group)) {
  dominantSub <- dominant[dominant$group == i,]
  dominantSub$label <- ifelse(dominantSub$FC >= 2 & dominantSub$expRatio >= 0.5,"sig","not sig")
  p1 <- ggplot(dominantSub,aes(x= log2(FC),y = expRatio,color = label)) + 
    geom_point() + theme_bw() + 
    scale_color_manual(values = c("lightgrey","#F8766D"))+
    geom_hline(aes(yintercept=0.5),
               colour="black", 
               linetype="dashed") + 
    geom_vline(xintercept=1,
               colour="black", 
               linetype="dashed")+
    theme(panel.grid = element_blank(),
          legend.position = "none")
  p2 <- ggplot(dominantSub,aes(x = log2(FC))) + 
    geom_density(fill = "lightgrey") + 
    geom_vline(xintercept=1,
               colour="black", 
               linetype="dashed") +
    theme_minimal() + xlab(NULL) +
    theme(panel.grid.major =element_blank(), 
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks=element_blank(),
          legend.position = "none")
  p3 <- ggplot(dominantSub,aes(x = expRatio)) + 
    geom_density(fill = "lightgrey") + 
    geom_vline(xintercept=0.5,
               colour="black", 
               linetype="dashed")+
    theme_minimal() + xlab(NULL) +
    theme(panel.grid.major =element_blank(), 
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks=element_blank(),
          legend.position = "none")+
    coord_flip()
  empty <- ggplot() +
    theme(panel.background=element_blank(),
          axis.title.x=element_blank(), 
          axis.title.y=element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks=element_blank())
  p <- ggpubr::ggarrange(p2, empty, p1, p3,
                         ncol=2, nrow=2, 
                         widths=c(4,1), 
                         heights=c(1,4),
                         labels = i)
  print(p)
}
dev.off()

