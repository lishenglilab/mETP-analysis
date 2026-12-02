# Each modification-combination row is normalized over the ten signed 100 bp bins.
# Source: D13:96-125
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s18a_windows.R S18A_WINDOW_ARCHIVE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_stat <- readRDS(args[1L])
mod_stat <- as.data.frame(table(mod_stat$bins,mod_stat$mod_stat))
mod_stat$Var2 <- as.character(mod_stat$Var2)
mod_stat$Var2 <- case_when(
  mod_stat$Var2 == "m5c_m6a" ~ "m6a_m5c",
  mod_stat$Var2 == "m5c_m6a_psu" ~ "m6a_m5c_psu",
  TRUE ~ mod_stat$Var2
)
mod_stat$Var2 <- factor(
  mod_stat$Var2,levels = c(
    "m6a","m5c","psu","m6a_m5c","m6a_psu","m5c_psu","m6a_m5c_psu"
  )
)
mod_stat <- mod_stat %>% group_by(Var2) %>% mutate(ratio = Freq/sum(Freq))
mod_stat_mat <- reshape2::acast(mod_stat,Var2 ~ Var1,value.var = "ratio")
mod_stat_mat <- round(mod_stat_mat * 100,2)

col_fun <- circlize::colorRamp2(c(0, 35), c("white", "red"))
pdf(file.path(out,"modification_pattern_ratio_diff_dist_sec.pdf"),height = 6,width = 7)
print(ComplexHeatmap::Heatmap(
  mod_stat_mat,
  cluster_rows = F,
  cluster_columns = F,
  col = col_fun,
  name = "ratio %",
  cell_fun = function(j, i, x, y, w, h, col) {
    grid::grid.text(mod_stat_mat[i, j], x, y)
  }
))
dev.off()
write.table(mod_stat,file.path(out,"S18A_windows.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
