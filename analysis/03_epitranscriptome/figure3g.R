args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3g.R SPECIFICITY_RDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('SPECIFICITY_RDS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_stat <- readRDS(args[["SPECIFICITY_RDS"]])
mod_stat <- reshape2::acast(mod_stat,group ~ mod_stat,value.var = "ratio")
mod_stat <- mod_stat[,c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu")]
mod_stat <- round(mod_stat*100,2)

col_fun <- circlize::colorRamp2(c(0, 30), c("white", "blue"))
pdf(file.path(out,"Figure3G.pdf"),height = 6,width = 7)
ComplexHeatmap::draw(ComplexHeatmap::Heatmap(
  mod_stat,
  cluster_rows = F,
  cluster_columns = F,
  col = col_fun,
  name = "ratio %",
  cell_fun = function(j, i, x, y, w, h, col) {
    grid::grid.text(mod_stat[i, j], x, y)
  }
))
dev.off()
