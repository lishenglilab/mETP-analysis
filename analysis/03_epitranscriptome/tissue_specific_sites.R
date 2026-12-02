# Two saved scoring families use different thresholds. Exact frozen branch and upstream EMR policy remain open.
# Source: C03:873-924
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript tissue_specific_sites.R SITE_SPECIFICITY_READS SITE_SPECIFICITY_LEVELS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
rt <- list(reads = readRDS(args[1L]),
           fraction = readRDS(args[2L]))
rt_specific <- list()
for (i in c("m6a","m5c","psu")) {
  rt_specific[["reads"]][[i]] <- rt[["reads"]][[i]] %>% filter(Specificity_Score >= 1 & Ratio >= 2)
  rt_specific[["fraction"]][[i]] <- rt[["fraction"]][[i]] %>% filter(Specificity_Score >= 17)
}


rt_num <- list()
for (i in c("m6a","m5c","psu")) {
  rt_num[["reads"]][[i]] <- table(rt_specific[["reads"]][[i]]$Tissue_Type) %>% as.data.frame() %>% mutate(mod_type = i)
  rt_num[["fraction"]][[i]] <- table(rt_specific[["fraction"]][[i]]$tissue) %>% as.data.frame() %>% mutate(mod_type = i)
}
saveRDS(rt_num,file.path(out,"rt_num.RDS"))



color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")
plotlist <- list()
for (i in names(rt_num)) {
  for (j in names(rt_num[[i]])) {
    if (j == "m6a") {
      plotlist[[i]][[j]] <- ggplot(rt_num[[i]][[j]],aes(x = Freq/1e4,y = Var1,fill = Var1)) +
        geom_col() +
        facet_grid(~mod_type) +
        theme_classic() +
        scale_fill_manual(values = color) +
        theme(legend.position = "none")
    } else {
      plotlist[[i]][[j]] <- ggplot(rt_num[[i]][[j]],aes(x = Freq/1e4,y = Var1,fill = Var1)) +
        geom_col() +
        facet_grid(~mod_type) +
        theme_classic() +
        scale_fill_manual(values = color) +
        theme(axis.title.y = element_blank(),
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              legend.position = "none")
    }
  }
}

pdf(file.path(out,"modification_site_detected_number_per_tissue.pdf"))
print(ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = plotlist[["reads"]],nrow = 1,widths = c(1.7,1,1)),
                        top = ggpubr::text_grob("Specific score calculated by modified reads")))
print(ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = plotlist[["fraction"]],nrow = 1,widths = c(1.7,1,1)),
                        top = ggpubr::text_grob("Specific score calculated by modification fraction")))
dev.off()
