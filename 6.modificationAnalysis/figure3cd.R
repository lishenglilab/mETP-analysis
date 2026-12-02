# C02 lines 188–231. Start at the archived joined relative-position tables.
args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3cd.R POOLED_REGION_RDS TISSUE_REGION_RDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
out <- tail(args, 1L)
stopifnot(all(file.exists(head(args, -1L))), !file.exists(out))
stopifnot(dir.create(out, recursive = TRUE))
suppressPackageStartupMessages(library(ggplot2))
mod_region_mer <- readRDS(args[1L])[, c("relative_loc", "mod_type")]
stopifnot(nrow(mod_region_mer) > 0L)
pdf(file.path(out, "Figure3C.pdf"),height = 6,width = 10)
print(ggplot(mod_region_mer,aes(x = relative_loc,color = mod_type)) +
  geom_density(adjust = 6) +
  geom_vline(xintercept=c(1,2),
             colour="black",
             linetype="dashed") +
  theme_classic())
dev.off()
rm(mod_region_mer)
invisible(gc())
mod_region <- lapply(readRDS(args[2L]), function(x) x[, c("relative_loc", "group")])
stopifnot(length(mod_region) > 0L)
color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")
pdf(file.path(out, "Figure3D.pdf"),height = 6,width = 10)
for (i in names(mod_region)) {
  p <- ggplot(mod_region[[i]],aes(x = relative_loc,color = group)) +
    geom_density(adjust = 6) +
    scale_color_manual(values = color) +
    geom_vline(xintercept=c(1,2),
               colour="black",
               linetype="dashed") +
    theme_classic() +
    ggtitle(i)
  print(p)
}
dev.off()
