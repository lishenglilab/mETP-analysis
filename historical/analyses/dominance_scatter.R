# Historical fold-change and within-gene proportion. The inclusive-only frozen point remains unresolved.
# Source: B02:54-112
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
dominant <- readRDS("inputs/CT-DOM")
pdf("outputs/1.5.DominantTranscriptTotalView.pdf",height = 6,width = 7)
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
