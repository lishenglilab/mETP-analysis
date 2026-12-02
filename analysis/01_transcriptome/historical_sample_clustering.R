# Annotation-based ONT Spearman heatmaps; check selected cohort and final panel geometry separately.
# Source: A01:57-102
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript historical_sample_clustering.R TPM_CURRENT META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(ggsci))
suppressPackageStartupMessages(library(circlize))
TPM <- readRDS(args[1L])
gene <- TPM[["gene"]][["L"]]
gene <- gene[grep("^ENSMU",gene$ID),]

gene <- gene[rowSums(gene[,2:71] >= 1) >= 3,]

transcript <- TPM[["transcript"]][["L"]]
transcript <- transcript[grep("^ENSMU",transcript$ID),]

transcript <- transcript[rowSums(transcript[,2:71] >= 1) >= 3,]

group <- openxlsx::read.xlsx(args[2L])
group$group <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)

gene <- gene[,c("ID",group$Sample_id)]
rownames(gene) <- gene$ID
gene <- gene[,-1]
gene <- as.matrix(gene)
colnames(gene) <- group$group

transcript <- transcript[,c("ID",group$Sample_id)]
rownames(transcript) <- transcript$ID
transcript <- transcript[,-1]
transcript <- as.matrix(transcript)
colnames(transcript) <- group$group

cor_gene <- cor(gene,method = "spearman")
cor_transcript <- cor(transcript,method = "spearman")

color <- c(pal_d3("category20")(16),pal_gsea()(5))
names(color) <- unique(colnames(cor_gene))
ha <- HeatmapAnnotation(
  bar = colnames(cor_gene),
  col = list(bar = color)
)

col_fun <- colorRamp2(breaks = c(0,0.5,1),colors = c("#fddc01","white","#f59701"))

pdf(file.path(out,"0.2.correlationHeatmap.pdf"),height = 8,width = 10)
print(Heatmap(cor_gene,name = "correlation",top_annotation = ha,show_row_names = F,
        column_title = "gene",column_names_rot = 45,show_column_names = F,
        col = col_fun,heatmap_legend_param = list(at = seq(0,1,0.2))))
print(Heatmap(cor_transcript,name = "correlation",top_annotation = ha,show_row_names = F,
        column_title = "transcript",column_names_rot = 45,show_column_names = F,
        col = col_fun,heatmap_legend_param = list(at = seq(0,1,0.2))))
dev.off()
saveRDS(list(gene=cor_gene,transcript=cor_transcript),file.path(out,"sample_correlation.RDS"))
