args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3i.R STORED_REGION_TESTS_RDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('STORED_REGION_TESTS_RDS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
chisq.tab <- readRDS(args[["STORED_REGION_TESTS_RDS"]])
mod_colors <- c(
  "m6a" = "#E41A1C",
  "m5c" = "#377EB8",
  "psu" = "#4DAF4A",
  "m6a & m5c" = "#984EA3",
  "m6a & psu" = "#FF7F00",
  "m5c & psu" = "#FFFF33",
  "m6a & m5c & psu" = "#A65628"
)

pdf(file.path(out,"Figure3I.pdf"),height = 10,width = 16)
for (i in c("5UTR","CDS","3UTR")) {
  dat_sub <- chisq.tab %>% filter(loc_type == i)
  roe <- reshape2::acast(dat_sub,mod_stat ~ group,value.var = "roe")
  roe <- roe[c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu"),]
  fdr <- reshape2::acast(dat_sub,mod_stat ~ group,value.var = "fdr")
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
  anno_dat <- reshape2::acast(dat_sub,mod_stat ~ group,value.var = "num")
  anno_dat <- apply(anno_dat, 2, function(x)x/sum(x))
  anno_dat <- anno_dat[c(c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu")),colnames(ht_dat)]
  anno_dat <- t(anno_dat)
  top_anno <- ComplexHeatmap::HeatmapAnnotation(
    Composition = ComplexHeatmap::anno_barplot(
      anno_dat,
      gp = grid::gpar(
        fill = mod_colors[colnames(anno_dat)],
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
  col_fun <- circlize::colorRamp2(c(0,1,2), c("blue","white","red"))
  level_lgd <- ComplexHeatmap::Legend(
    labels = c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu"),
    title = "Expression Level",
    legend_gp = grid::gpar(fill = mod_colors),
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
