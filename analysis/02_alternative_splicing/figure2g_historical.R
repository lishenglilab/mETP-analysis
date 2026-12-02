# B02 lines 125 and 154–210. Historical five-organ branch; separate from Figure 2D/E.
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript figure2g_historical.R DOMINANT_RDS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L,file.exists(args[1L]),!file.exists(args[2L]))
out <- args[2L]
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
dominant <- readRDS(args[1L])
dominant$index <- log2(dominant$FC) * dominant$expRatio
tissue <- c("Heart","Kidney","Liver","Lung","Spleen")

dominantTypeStat <- list()
geneInfo <- list()
for (i in tissue) {
  dominant_sub_tissue <- dominant[grep(i,dominant$group),]
  gene_group <- data.frame(gene = unique(dominant_sub_tissue$genes))
  notDom <- dominant_sub_tissue[!(dominant_sub_tissue$FC > 2 & dominant_sub_tissue$expRatio > 0.5),]
  notDom <- unique(notDom$genes[duplicated(notDom$genes)])
  dominant_sub_tissue <- dominant_sub_tissue[!(dominant_sub_tissue$genes %in% notDom),]
  adultDom <- dominant_sub_tissue$genes[(dominant_sub_tissue$FC > 2 & dominant_sub_tissue$expRatio > 0.5) &
                                          dominant_sub_tissue$group == i &
                                          (!(dominant_sub_tissue$genes %in% dominant_sub_tissue$genes[duplicated(dominant_sub_tissue$genes)]))]
  neonatalDom <- dominant_sub_tissue$genes[(dominant_sub_tissue$FC > 2 & dominant_sub_tissue$expRatio > 0.5) &
                                             dominant_sub_tissue$group == paste0(i,"_Neonatal") &
                                             (!(dominant_sub_tissue$genes %in% dominant_sub_tissue$genes[duplicated(dominant_sub_tissue$genes)]))]
  dominant_sub_tissue <- dominant_sub_tissue[!(dominant_sub_tissue$genes %in% c(adultDom,neonatalDom)),]
  index <- reshape2::acast(dominant_sub_tissue,genes ~ group,value.var = "index")
  adultDom <- c(adultDom,unique(rownames(index[is.na(index[,i]),]))) %>% unique()
  neonatalDom <- c(neonatalDom,rownames(index[is.na(index[,paste0(i,"_Neonatal")]),])) %>% unique()
  dominant_sub_tissue <- dominant_sub_tissue[!(dominant_sub_tissue$genes %in% c(adultDom,neonatalDom)),]
  dominant_stat <- table(dominant_sub_tissue$genes,dominant_sub_tissue$transcript) %>%
    as.data.frame() %>% filter(Freq > 0)
  commonTranscriptDom <- dominant_stat$Var1[dominant_stat$Freq == 2]
  transcriptSwitchDom <- unique(dominant_stat$Var1[dominant_stat$Freq == 1 & dominant_stat$Var1 %in% dominant_stat$Var1[duplicated(dominant_stat$Var1)]])
  gene_group$group <- ifelse(gene_group$gene %in% notDom,"notDominant",NA) %>%
    ifelse(gene_group$gene %in% adultDom,"adultDominant",.) %>%
    ifelse(gene_group$gene %in% neonatalDom,"neonatalDominant",.) %>%
    ifelse(gene_group$gene %in% commonTranscriptDom,"commonTranscriptDomoninant",.) %>%
    ifelse(gene_group$gene %in% transcriptSwitchDom,"transcriptSwitchDomoninant",.)
  gene_group$group <- factor(gene_group$group,levels = c("notDominant","adultDominant","neonatalDominant",
                                                         "commonTranscriptDomoninant","transcriptSwitchDomoninant"))
  geneInfo[[i]] <- gene_group
  dominantTypeStat[[i]] <- table(gene_group$group) %>% as.data.frame() %>% mutate(ratio=Freq/sum(Freq))
}

stats <- bind_rows(dominantTypeStat,.id="tissue")
write.table(stats,file.path(out,"Figure2G_dominant_categories.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
pdf(file.path(out,"Figure2G_dominant_index.pdf"),height = 6,width = 6.5)
for (i in tissue) {
  dominant_sub_tissue <- dominant[grep(i,dominant$group),]
  dominant_sub_tissue <- reshape2::acast(dominant_sub_tissue,genes ~ group,value.var = "index")
  dominant_sub_tissue[is.na(dominant_sub_tissue)] <- 0
  colnames(dominant_sub_tissue) <- c("Adult","Neonatal")
  lim <- ceiling(max(dominant_sub_tissue))
  dominant_sub_tissue <- as.data.frame(dominant_sub_tissue)
  p <- ggplot(dominant_sub_tissue,aes(x = Adult,y = Neonatal)) +
    geom_point() + geom_smooth(method = lm) +
    ggpubr::stat_cor(method = "spearman") +
    theme_classic() + ggtitle(i) + xlim(0,lim) + ylim(0,lim)
  print(p)
}
dev.off()
