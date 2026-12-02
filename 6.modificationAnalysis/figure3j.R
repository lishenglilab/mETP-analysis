# C03 lines 631–718. Historical expression-bin chi-square plot from archived tests.
args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3j.R EXPRESSION_BIN_TESTS_RDS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, file.exists(args[1L]), !file.exists(args[2L]))
out <- args[2L]
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
chisq.tab <- readRDS(args[1L])
level_colors <- c(
  "level_1" = "#1F77B4",
  "level_2" = "#FF7F0E",
  "level_3" = "#2CA02C",
  "level_4" = "#D62728",
  "level_5" = "#9467BD"
)
pdf(file.path(out,"Figure3J_by_tissue.pdf"),height = 6,width = 7)
for (i in sort(unique(chisq.tab$group))) {
  dat_sub <- chisq.tab %>% filter(group == i)
  roe <- reshape2::acast(dat_sub,exp_level ~ mod_stat,value.var = "roe")
  roe <- roe[,c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu","none")]
  fdr <- reshape2::acast(dat_sub,exp_level ~ mod_stat,value.var = "fdr")
  fdr <- fdr[rownames(roe),colnames(roe)]
  fdr <- as.data.frame(fdr)
  ht_dat <- data.frame(row.names = rownames(fdr))
  for (j in colnames(fdr)) {
    ht_dat[[j]] <- paste0(
      round(roe[,j],2),"\n",
      case_when(
        fdr[,j] >= 0.05 ~ "ns",
        (fdr[,j] < 0.05 & fdr[,j] >= 0.01) ~ "*",
        (fdr[,j] < 0.01 & fdr[,j] >= 0.001) ~ "**",
        (fdr[,j] < 0.001 & fdr[,j] >= 0.0001) ~ "***",
        fdr[,j] < 0.0001 ~ "****"
      )
    )
  }
  anno_dat <- reshape2::acast(dat_sub,exp_level ~ mod_stat,value.var = "num")
  anno_dat <- apply(anno_dat, 2, function(x)x/sum(x))
  anno_dat <- anno_dat[paste0("level_",1:5),c(c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu","none"))]
  anno_dat <- t(anno_dat)
  top_anno <- ComplexHeatmap::HeatmapAnnotation(
    Composition = ComplexHeatmap::anno_barplot(
      anno_dat,
      gp = grid::gpar(
        fill = level_colors[colnames(anno_dat)],
        col = "white",
        lwd = 0.5
      ),
      bar_width = 0.8,
      height = grid::unit(3, "cm"),
      axis_param = list(gp = grid::gpar(fontsize = 10))
    ),
    annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontsize = 10)
  )
  col_fun <- circlize::colorRamp2(c(0,1,max(roe)), c("blue","white","red"))
  level_lgd <- ComplexHeatmap::Legend(
    labels = c("Level 1", "Level 2", "Level 3", "Level 4", "Level 5"),
    title = "Expression Level",
    legend_gp = grid::gpar(fill = level_colors),
    labels_gp = grid::gpar(fontsize = 10),
    title_gp = grid::gpar(fontsize = 12, fontface = "bold")
  )
  ComplexHeatmap::draw(ComplexHeatmap::Heatmap(
    roe,
    cluster_rows = F,
    cluster_columns = F,
    col = col_fun,
    name = i,
    cell_fun = function(j, i, x, y, w, h, col) {
      grid::grid.text(ht_dat[i, j], x, y)
    },
    top_annotation = top_anno,
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 10)
    )
  ),
  annotation_legend_list = level_lgd,
  annotation_legend_side = "right",
  heatmap_legend_side = "left",
  padding = grid::unit(c(2, 20, 2, 2), "mm")
  )
}
dev.off()

chisq.tab.sub <- chisq.tab %>% group_by(group,mod_stat) %>% top_n(1,roe)
chisq.tab.sub$mod_stat <- factor(chisq.tab.sub$mod_stat,levels = c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu","none"))
pdf(file.path(out,"Figure3J_overview.pdf"),height = 6,width = 14)
print(ggplot(chisq.tab.sub,aes(x = group,y = mod_stat,color = log2(roe),size = exp_level)) +
  geom_point() + scale_color_gradient2(low = "blue",mid = "white", high = "red") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5)))
dev.off()
write.table(chisq.tab,file.path(out,"Figure3J_tests.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
