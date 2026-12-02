args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3a.R ANY_SAMPLE_COUNTS ALL_SAMPLE_COUNTS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
names(args) <- c('ANY_SAMPLE_COUNTS', 'ALL_SAMPLE_COUNTS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_tot <- readRDS(args[["ANY_SAMPLE_COUNTS"]])
mod_all <- readRDS(args[["ALL_SAMPLE_COUNTS"]])
for (i in names(mod_tot)) {
  mod_tot[[i]]$mod_type <- i
  mod_all[[i]]$mod_type <- i
}

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")


plotlist <- list()
plotlist[["tot"]][["m6a"]] <- ggplot(mod_tot[["m6a"]],aes(x = mod_num/1e5,y = group,fill = group)) + geom_col() +
  facet_grid(~mod_type) + theme_classic() + scale_fill_manual(values = color) + theme(legend.position = "none")
plotlist[["all"]][["m6a"]] <- ggplot(mod_all[["m6a"]],aes(x = mod_num/1e5,y = group,fill = group)) + geom_col() +
  facet_grid(~mod_type) + theme_classic() + scale_fill_manual(values = color) + theme(legend.position = "none")
plotlist[["tot"]][["m5c"]] <- ggplot(mod_tot[["m5c"]],aes(x = mod_num/1e5,y = group,fill = group)) +
  geom_col() +
  scale_fill_manual(values = color) +
  facet_grid(~mod_type) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")
plotlist[["all"]][["m5c"]] <- ggplot(mod_all[["m5c"]],aes(x = mod_num/1e5,y = group,fill = group)) +
  geom_col() +
  scale_fill_manual(values = color) +
  facet_grid(~mod_type) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")
plotlist[["tot"]][["psu"]] <- ggplot(mod_tot[["psu"]],aes(x = mod_num/1e5,y = group,fill = group)) +
  geom_col() +
  scale_fill_manual(values = color) +
  facet_grid(~mod_type) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")
plotlist[["all"]][["psu"]] <- ggplot(mod_all[["psu"]],aes(x = mod_num/1e5,y = group,fill = group)) +
  geom_col() +
  scale_fill_manual(values = color) +
  facet_grid(~mod_type) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")


pdf(file.path(out,"Figure3A.pdf"))
ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = plotlist[["tot"]],nrow = 1,widths = c(1.7,1,1)),
                        top = ggpubr::text_grob("Detected in at least one sample"))
ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = plotlist[["all"]],nrow = 1,widths = c(1.7,1,1)),
                        top = ggpubr::text_grob("Detected in all samples"))
