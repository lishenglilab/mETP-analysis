# A08 lines 46–153. The historical density annotation and six categories have separate denominators.
args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript specificity_plots.R RT_RDS TPM_CURRENT OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
out <- tail(args, 1L)
stopifnot(all(file.exists(head(args, -1L))), !file.exists(out))
stopifnot(dir.create(out, recursive = TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggsci))
rt <- readRDS(args[1L])
cohort_size <- nrow(readRDS(args[2L])$transcript$L)
stopifnot(!anyDuplicated(rt$transcriptID), cohort_size >= nrow(rt))
rt$score_sec <- cut(rt$Specificity_Score,breaks = c(-Inf,1,Inf),labels = c("<1",">=1"))
rt$ratio_sec <- cut(rt$Ratio,breaks = c(-Inf,2,Inf),labels = c("<2",">=2"))

section <- table(rt$score_sec,rt$ratio_sec) %>% as.data.frame()
names(section) <- c("Specificity_Score","Ratio","Freq")
section$ratio <- section$Freq / cohort_size

pdf(file.path(out, "Figure1L_and_S6_density.pdf"),height = 5,width = 6)
print(ggplot(rt,aes(y = Specificity_Score,x = log2_Ratio)) +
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
  theme_classic() + ggtitle("total transcript"))

print(ggplot(rt[rt$transcriptType == "Annotated",],aes(y = Specificity_Score,x = log2_Ratio)) +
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
  theme_classic() + ggtitle("annotated transcript"))

print(ggplot(rt[rt$transcriptType == "Unannotated",],aes(y = Specificity_Score,x = log2_Ratio)) +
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
  theme_classic() + ggtitle("unannotated transcript"))
dev.off()

rt$scoreSection <- cut(rt$Specificity_Score,breaks = c(0,0.3,1,Inf),
                       labels = c("specificity score <= 0.3",
                                  "0.3 < specificity score <= 1",
                                  "specificity score > 1"))
rt$ratioSection <- cut(rt$Ratio,breaks = c(0,2,Inf),
                       labels = c("ratio <= 2",
                                  "ratio > 2"))
rt$section <- paste0(rt$scoreSection," & ",rt$ratioSection)

ratio <- table(rt$section) %>% as.data.frame()
ratio$ratio <- ratio$Freq / sum(ratio$Freq)
myLabel <- as.vector(ratio$Var1)
myLabel <- paste0(myLabel, "(",ratio$Freq," ",round(ratio$ratio * 100, 2), "%)")

ratioAnno <- table(rt$section[rt$transcriptType == "Annotated"]) %>% as.data.frame()
ratioAnno$ratio <- ratioAnno$Freq / sum(ratioAnno$Freq)
myLabelAnno <- as.vector(ratioAnno$Var1)
myLabelAnno <- paste0(myLabelAnno, "(",ratioAnno$Freq," ",round(ratioAnno$ratio * 100, 2), "%)")

ratioNovel <- table(rt$section[rt$transcriptType == "Unannotated"]) %>% as.data.frame()
ratioNovel$ratio <- ratioNovel$Freq / sum(ratioNovel$Freq)
myLabelNovel <- as.vector(ratioNovel$Var1)
myLabelNovel <- paste0(myLabelNovel, "(",ratioNovel$Freq," ",round(ratioNovel$ratio * 100, 2), "%)")

pdf(file.path(out, "Figure1M_and_S6_composition.pdf"),height = 4,width = 7)
print(ggplot(data = ratio, mapping = aes(x = 'Content', y = Freq, fill = Var1)) +
  geom_bar(stat = 'identity', position = 'stack',width = 1) +
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3(labels = myLabel) +
  ggtitle("all transcript"))
print(ggplot(data = ratioAnno, mapping = aes(x = 'Content', y = Freq, fill = Var1)) +
  geom_bar(stat = 'identity', position = 'stack',width = 1) +
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3(labels = myLabelAnno) +
  ggtitle("annotated transcript"))
print(ggplot(data = ratioNovel, mapping = aes(x = 'Content', y = Freq, fill = Var1)) +
  geom_bar(stat = 'identity', position = 'stack',width = 1) +
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3(labels = myLabelNovel) +
  ggtitle("unannotated transcript"))
dev.off()
write.table(section, file.path(out, "specificity_density_cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
composition <- rbind(transform(ratio, scope="All"), transform(ratioAnno, scope="Annotated"),
                     transform(ratioNovel, scope="Unannotated"))
write.table(composition, file.path(out, "specificity_composition_cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
