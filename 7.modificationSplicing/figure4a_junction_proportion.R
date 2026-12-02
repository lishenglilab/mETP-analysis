# Pooled and separate historical LOESS on proportion of overlap observations with level >0.5; PSU probability.
# Source: C02:414-431
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript figure4a_junction_proportion.R F4A_JUNCTION_SUMMARY OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
overlap_stat <- readRDS(args[1L])
color <- scales::hue_pal()(3)
names(color) <- c("m5c","m6a","psu")
pdf(file.path(out,"modification_distance_to_splicing_junction_tot_frac_0.5_ratio.pdf"),
    height = 7,width = 8)
print(ggplot(overlap_stat,aes(x = junction_dist,y = ratio,color = mod_type)) +
  geom_point() +
  geom_smooth(method = "loess",span = .2) +
  theme_classic())
for (i in c("m6a","m5c","psu")) {
  p <- ggplot(overlap_stat %>% filter(mod_type == i),aes(x = junction_dist,y = ratio)) +
    geom_point(color = color[i]) +
    geom_smooth(method = "loess",span = .2) +
    theme_classic() +
    ggtitle(i)
  print(p)
}
dev.off()
