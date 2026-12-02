# Normalize each caller/tissue separately. PSU bins are probabilities, others retain original caller levels.
# Source: D13:23-75
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s16a_level_bins.R S16A_LEVEL_BINS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_stat <- readRDS(args[1L])
for (i in names(mod_stat)) {
  mod_stat[[i]] <- mod_stat[[i]] %>%
    group_by(Var1) %>%
    mutate(ratio = Freq/sum(Freq)) %>%
    mutate(mod_type = i)
}
mod_colors <- c(
  "(0,0.2]" = "#E41A1C",
  "(0.2,0.4]" = "#377EB8",
  "(0.4,0.6]" = "#4DAF4A",
  "(0.6,0.8]" = "#984EA3",
  "(0.8,1]" = "#FF7F00"
)

p <- list()
p[["m6a"]] <- ggplot(mod_stat[["m6a"]],aes(x = ratio,y = Var1,fill = Var2)) +
  geom_bar(stat = 'identity',
           position = 'dodge',
           width = 0.8,
           color='black') +
  theme_classic() +
  facet_grid(~mod_type) +
  theme(legend.position = "none") +
  scale_fill_manual(values = mod_colors)
p[["m5c"]] <- ggplot(mod_stat[["m5c"]],aes(x = ratio,y = Var1,fill = Var2)) +
  geom_bar(stat = 'identity',
           position = 'dodge',
           width = 0.8,
           color='black') +
  theme_classic() +
  facet_grid(~mod_type) +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none") +
  scale_fill_manual(values = mod_colors)
p[["psu"]] <- ggplot(mod_stat[["psu"]],aes(x = ratio,y = Var1,fill = Var2)) +
  geom_bar(stat = 'identity',
           position = 'dodge',
           width = 0.8,
           color='black') +
  theme_classic() +
  facet_grid(~mod_type) +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank()) +
  scale_fill_manual(values = mod_colors)

pdf(file.path(out,"modification_fraction_ratio_per_tissue.pdf"),height = 20,width = 10)
print(ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = p,nrow = 1,widths = c(1.65,1,1.6)),
                        top = ggpubr::text_grob("Modification fraction ratio")))
dev.off()
write.table(bind_rows(mod_stat),file.path(out,"S16A_level_bins.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
