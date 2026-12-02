# Historical per-class maximum OR with ties and FDR marks. Saved test table is the starting point.
# Source: E06:44-64
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_abundance_enrichment.R PROT_FISHER_ARCHIVE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
fisher.res <- readRDS(args[1L])
fisher.res$group <- Hmisc::capitalize(fisher.res$group)
fisher.res.sub <- fisher.res %>% group_by(group,protein_type) %>% top_n(1,OR)
for_label <- fisher.res.sub[fisher.res.sub$fdr < 0.05,]
pdf(file.path(out,"recognizedProteinTypeExpressionLevelEnrichFisherTest.pdf"),height = 6,width = 14)
print(ggplot() +
  geom_point(
    mapping = aes(x = group,y = protein_type,fill = log2(OR),size = exp_level),
    data = fisher.res.sub,
    shape = 23,color = "white"
  ) +
  scale_fill_gradient2(low = "blue",mid = "white", high = "red") +
  geom_point(
    mapping = aes(x = group,y = protein_type,size = exp_level),
    data = for_label,
    shape = 5
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5)) +
  ggtitle("FDR < 0.05"))
dev.off()
write.table(fisher.res.sub,file.path(out,"F5F_plot_data.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
