# Historical top-50 and two-per-tissue branches. Random labels and final four-panel selection are separate.
# Source: A08:155-202, A08:205-256
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript specificity_examples.R CT-RT TPM_CURRENT META-F2B HISTORICAL_M29_GTF OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==5L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(circlize))
TPM <- readRDS(args[2L])
rt <- readRDS(args[1L])
rt$Tissue_Type <- as.character(rt$Tissue_Type)
id <- rt[rt$Specificity_Score > 1 & rt$Ratio > 2,] %>%
  arrange(Tissue_Type,-Specificity_Score,-Ratio) %>%
  plyr::ddply("Tissue_Type",function(x)head(x,50)) %>%
  .$transcriptID %>% as.character()
transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
rownames(transcript) <- transcript$ID
transcript$ID <- NULL

group <- openxlsx::read.xlsx(args[3L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
transcript <- t(transcript[,group$Sample_id])

rownames(transcript) <- group$Organ_name
transcript <- limma::avereps(transcript) %>% t()

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")

transcriptDetec <- colSums(transcript > 0)
transcriptDetec <- transcriptDetec[order(names(transcriptDetec))]
transcriptSpec <- table(rt$Tissue_Type)
specRatio <- transcriptSpec/transcriptDetec
anno <- ComplexHeatmap::anno_barplot(as.numeric(specRatio),gp = grid::gpar(fill = color,col = NA),bar_width = 0.9)
ComplexHeatmap::draw(anno, test = "a vector")

transcript <- transcript[id,order(colnames(transcript))]
transcript <- t(scale(t(transcript)))

openxlsx::write.xlsx(as.data.frame(transcript),file.path(out,"2.1.specificifyExpTranscript.xlsx"),rowNames = T)

id_select <- plyr::ddply(rt[rt$transcriptID %in% id,],"Tissue_Type",function(x){
  sample(as.character(x$transcriptID),1)
})
id_select <- c(id_select$V1)

col_fun <- colorRamp2(
  c(-1, 0, 5),
  c("#8787FFFF", "white", "red")
)

pdf(file.path(out,"2.2.heatmapSpecificityTranscript.pdf"),height = 8,width = 6)
print(Heatmap(transcript,show_row_dend = F,show_column_dend = F,show_row_names = F,
        cluster_rows = F,cluster_columns = F,name = "z.score",col = col_fun,
        top_annotation = HeatmapAnnotation(tissue = anno)))
dev.off()

transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
rownames(transcript) <- transcript$ID
transcript$ID <- NULL
transcript <- as.matrix(transcript)
rownames(transcript) <- rownames(transcript) %>% gsub("-1","",.) %>% gsub("-2","",.) %>% gsub("-3","",.)
transcript <- limma::avereps(transcript)

id <- rt[rt$Specificity_Score > 1 & rt$Ratio > 2,] %>% .[grep("^ENSMU",.$transcriptID),] %>%
  arrange(Tissue_Type,-Specificity_Score,-Ratio) %>%
  plyr::ddply("Tissue_Type",function(x)head(x,2))
id$transcriptID <- as.character(id$transcriptID)
id$transcriptID <- id$transcriptID %>% gsub("-1","",.) %>% gsub("-2","",.) %>% gsub("-3","",.)

group <- openxlsx::read.xlsx(args[3L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)

transcriptSub <- transcript[rownames(transcript) %in% id$transcriptID,] %>% reshape2::melt() %>%
  rename("ID" = "Var1","variable" = "Var2")
transcriptSub <- left_join(transcriptSub,group[,c("Sample_id","Organ_name")],by = c("variable" = "Sample_id"))
aov.mean <- transcriptSub %>% group_by(ID,Organ_name) %>% summarise(mean = mean(value),)
aov.sd <- transcriptSub %>% group_by(ID,Organ_name) %>% summarise(sd = sd(value),)
aov <- data.frame(aov.mean,sd = aov.sd$sd)
aov <- aov %>% mutate(errorBar = 2 * sd) %>%
  mutate(barRatio = ifelse(mean == 0,NA,errorBar / mean))
id_show <- aov %>% group_by(ID) %>% top_n(1,mean)
id_show <- id_show[order(id_show$barRatio),]
anno <- rtracklayer::import(args[4L]) %>% as.data.frame()
anno_sub <- unique(anno[anno$transcript_id %in% id_show$ID,c("transcript_id","transcript_name","gene_name")])
anno_sub$id_merge <- paste(anno_sub$transcript_id,anno_sub$transcript_name,anno_sub$gene_name,sep = "|")
id_show <- left_join(id_show,anno_sub[,c("transcript_id","id_merge","gene_name")],by=c("ID" = "transcript_id"))
id_show <- id_show[order(id_show$barRatio,id_show$gene_name),]

pdf(file.path(out,"2.3.specificTranscriptExample.pdf"),height = 5,width = 7)
for (i in id_show$ID) {
  p <- ggplot(aov[aov$ID == i,],aes(x = Organ_name, y = mean)) +
    geom_bar(stat = "identity",position="dodge",fill = "lightgrey")+
    geom_errorbar(aes(ymax=mean+sd,ymin=mean-sd),
                  position=position_dodge(0.9),
                  width=0.15) +
    geom_point(data = transcriptSub[transcriptSub$ID == i,],
                mapping = aes(x = Organ_name,y = value)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45,hjust = 1)) +
    ggtitle(as.character(id_show[id_show$ID == i,"id_merge"])) + ylab("TPM")
  print(p)
}
dev.off()
write.table(aov,file.path(out,"Specificity_example_means.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
