# Caller levels within 200 bp on saved overlap observations. PSU level is predicted probability. Exact frozen contours and upstream overlap remain open.
# Source: C02:351-392
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript junction_level_gam.R JUNCTION_OVERLAP_ARCHIVE H2_GROUPS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
overlap <- readRDS(args[1L])


overlap_sub <- overlap %>% filter(abs(junction_dist) <= 200)
groupInfo <- readRDS(args[2L])
overlap_sub <- overlap_sub %>% left_join(groupInfo[,c("Sample_id","group")],by = c("sample_id" = "Sample_id"))

pdf(file.path(out,"modification_distance_to_splicing_junction_tot.pdf"))
print(ggplot(overlap_sub,aes(x = junction_dist,y = fraction,color = mod_type)) +
  geom_smooth(method = "gam") +
  geom_vline(xintercept=0,
             colour="black",
             linetype="dashed") +
  theme_classic())
dev.off()

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")

pdf(file.path(out,"modification_distance_to_splicing_junction_tissue.pdf"),height = 6,width = 10)
for (i in c("m6a","m5c","psu")) {
  overlap_tmp <- overlap_sub %>% filter(mod_type == i)
  p <- ggplot(overlap_tmp,aes(x = junction_dist,y = fraction,color = group)) +
    geom_smooth(method = "gam") +
    scale_color_manual(values = color) +
    geom_vline(xintercept=0,
               colour="black",
               linetype="dashed") +
    theme_classic()
  print(p)
}
dev.off()
