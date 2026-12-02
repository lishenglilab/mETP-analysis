args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure2e_plot.R SOURCE_TSV OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('SOURCE_TSV', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(ComplexHeatmap))
cells <- read.delim(args[['SOURCE_TSV']], check.names = FALSE)
cells <- cells[cells$version == 'conditional_corrected', ]
cells$tissue_group_count <- as.integer(cells$tissue_group_count)
cells$dominant_transcript_count <- as.integer(cells$dominant_transcript_count)
num_stat <- matrix(NA_integer_, nrow = 4L, ncol = 21L)
for (row_index in seq_len(nrow(cells))) {
  num_stat[cells$dominant_transcript_count[row_index], cells$tissue_group_count[row_index]] <- cells$gene_count[row_index]
}
stopifnot(nrow(cells) == 84L, !anyDuplicated(cells[c("tissue_group_count", "dominant_transcript_count")]), sum(num_stat) == 22550L, !anyNA(num_stat))
num_stat <- num_stat[4:1, , drop = FALSE]
rownames(num_stat) <- as.character(4:1)
colnames(num_stat) <- as.character(seq_len(21L))
ha_left <- rowAnnotation(
  `log2(#gene)` = anno_barplot(
    log2(rowSums(num_stat)), width = unit(1.2, 'cm'), bar_width = 1,
    axis_param = list(side = 'top', at = c(0, 5, 10), labels = c('0', '5', '10'))
  ),
  annotation_name_side = 'bottom', annotation_name_gp = gpar(fontsize = 10),
  annotation_legend_param = list(title = NULL)
)
ha_top <- columnAnnotation(
  `log2(#gene)` = anno_barplot(
    log2(colSums(num_stat)), height = unit(1.2, 'cm'), bar_width = 1,
    axis_param = list(side = 'right', at = c(0, 5, 10), labels = c('0', '5', '10'))
  ),
  annotation_name_side = 'right', annotation_name_gp = gpar(fontsize = 10),
  annotation_legend_param = list(title = NULL)
)
col_fun <- circlize::colorRamp2(breaks = c(0, max(num_stat)), colors = c('white', 'red'))
pdf(file.path(out,'Figure2E.pdf'), height = 10, width = 11,
    title = 'Figure 2E')
draw(
  Heatmap(
    num_stat, name = 'count', col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_labels = rownames(num_stat), column_labels = colnames(num_stat),
    column_names_rot = 0, row_names_side = 'left',
    width = unit(20, 'cm'), height = unit(15, 'cm'),
    row_title = 'Number of dominant transcripts', row_title_gp = gpar(fontsize = 14),
    column_title = 'Number of tissue groups', column_title_gp = gpar(fontsize = 14),
    left_annotation = ha_left, top_annotation = ha_top,
    heatmap_legend_param = list(title = 'gene count', at = c(0, 2000, 4000, 6000, 8000)),
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(num_stat[i, j], x, y, rot = 90, gp = gpar(fontsize = 10))
    }
  ),
  heatmap_legend_side = 'top', annotation_legend_side = 'top',
  padding = unit(c(10, 10, 10, 10), 'mm')
)
dev.off()
