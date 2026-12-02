# Historical lcl master IDs; any nonmissing sample intensity contributes. Counts and overlaps separated from Search-U/C group recurrence.
# Source: E15:3-66
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_tissue_detection.R PROT_QUANT_HISTORICAL OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
quant_mat <- readRDS(args[1L])
quant_lcl <- quant_mat[grep("^lcl",rownames(quant_mat)),]

quant_dat <- reshape2::melt(as.matrix(quant_lcl)) %>% na.omit()
quant_dat$group <- substring(quant_dat$Var2,3)
quant_dat$group <- Hmisc::capitalize(quant_dat$group)
quant_dat$group[grep("^N",quant_dat$Var2)] <- paste0(quant_dat$group[grep("^N",quant_dat$Var2)],"_Neonatal")
quant_dat <- quant_dat %>% group_by(Var1,group) %>% summarise(mean = mean(value))

pepId <- split(as.character(quant_dat$Var1),quant_dat$group)
tissues <- names(table(quant_dat$group))
tissues <- t(combn(tissues,2))
tissues <- rbind(tissues,data.frame(V1 = names(table(quant_dat$group)),V2 = names(table(quant_dat$group))))

pro_stat <- apply(tissues, 1, function(x){
  data.frame(
    group1 = x[[1]],
    group2 = x[[2]],
    pro_num = length(unique(intersect(pepId[[x[[1]]]],pepId[[x[[2]]]])))
  )
})
pro_stat <- bind_rows(pro_stat)

pdf(file.path(out,"proteinNumHeatmapTissueIntersect.pdf"),height = 12,width = 13)
print(ggplot(data=pro_stat,aes(x=group1,y=group2))+
  geom_tile(aes(fill=pro_num)) +
  coord_equal(clip = "off") +
  geom_text(aes(label = pro_num)) +
  scale_fill_gradient(low = "white",high = "purple") +
  theme_classic())
dev.off()

quant_mat <- reshape2::acast(quant_dat,Var1~group,value.var = "mean")
pepFreq <- rowSums(! is.na(quant_mat))
pepFreq <- as.data.frame(table(pepFreq))

pdf(file.path(out,"proteinFrequencyInTissues.pdf"),height = 8,width = 16)
print(ggplot(pepFreq,aes(x = pepFreq,y = Freq)) +
  geom_col() + theme_classic() +
  xlab("Freq in tissues") +
  ylab("Counts"))
dev.off()

tissueFreq <- as.data.frame(colSums(! is.na(quant_mat)))
colnames(tissueFreq) <- "Freq"
tissueFreq$tissue <- rownames(tissueFreq)

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")
names(color) <- tissueFreq$tissue

tissueFreq <- tissueFreq[order(tissueFreq$Freq,decreasing = T),]
color <- color[tissueFreq$tissue]
tissueFreq$tissue <- factor(tissueFreq$tissue,levels = tissueFreq$tissue)

pdf(file.path(out,"proteinDetectedInTissueTotalNumber.pdf"),height = 5,width = 8)
print(ggplot(tissueFreq,aes(x = tissue,y = Freq,fill = tissue)) +
  geom_col() + theme_classic() +
  xlab("tissues") +
  ylab("Counts") +
  scale_fill_manual(values = color) +
  theme(axis.text.x = element_text(angle = 45,hjust = 1)))
dev.off()
write.table(pro_stat,file.path(out,"Protein_tissue_intersections.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(pepFreq,file.path(out,"Protein_tissue_recurrence.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(tissueFreq,file.path(out,"Protein_tissue_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
