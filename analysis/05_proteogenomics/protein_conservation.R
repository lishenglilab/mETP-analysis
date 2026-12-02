# Retain original mean0 score archive, and historical rounded display lines 0.129 and 0.141.
# Source: E14:44-90
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_conservation.R PROT_CONSERVATION OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
dat <- readRDS(args[1L])
median(dat$phastcons)
median(dat$phylop)
pdf(file.path(out,"conservationPhastConsPhylopScore.pdf"),height = 8,width = 10)
p1 <- ggplot(dat,aes(x = phastcons,y = phylop)) +
  geom_point() +
  theme_classic()
p2 <- ggplot(dat,aes(x = phastcons)) +
  geom_density(fill = "lightgrey") +
  geom_vline(xintercept=0.129,
             colour="black",
             linetype="dashed") +
  theme_minimal() + xlab(NULL) +
  theme(#panel.grid.major =element_blank(),
        legend.position = "none")
p3 <- ggplot(dat,aes(x = phylop)) +
  geom_density(fill = "lightgrey") +
  geom_vline(xintercept=0.141,
             colour="black",
             linetype="dashed")+
  theme_minimal() + xlab(NULL) +
  theme(#panel.grid.major =element_blank(),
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
                       heights=c(1,4))
print(p)
dev.off()
write.table(data.frame(stat=c("PhastCons","PhyloP"),median=c(median(dat$phastcons),median(dat$phylop))),file.path(out,"F5H_medians.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
