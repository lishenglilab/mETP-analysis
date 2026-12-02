# Historical ASE-associated region widths with original event roles and plot crop, independent of corrected S18B.
# Source: D01:215-264
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript figure4e_region_lengths.R F4E_REGIONAL_WIDTHS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
e_m_stat <- readRDS(args[1L])
e_m_stat$mod_stat <- factor(e_m_stat$mod_stat,levels = c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu"))
color <- c(
  "m6a" = "#00BA38",
  "m5c" = "#F8766D",
  "psu" = "#619CFF",
  "m6a & m5c" = "#E18727FF",
  "m6a & psu" = "#7876B1FF",
  "m5c & psu" = "#6F99ADFF",
  "m6a & m5c & psu" = "#FFDC91FF"
)
pdf(file.path(out,"coModification_diff_AS_type_exon_length.pdf"),height = 6,width = 10)
ylim1 <- plyr::ddply(e_m_stat,"mod_stat",function(x){
  boxplot.stats(x$exon_length)$stats[c(1, 5)]
})
p <- ggplot(e_m_stat,aes(x = mod_stat, y = exon_length,fill = mod_stat)) +
  geom_violin(adjust = 5) +
  geom_boxplot(width = 0.05,outlier.shape = NA) +
  scale_fill_manual(values = color) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5)) +
  ggtitle("total")
print(p + coord_cartesian(ylim = c(min(ylim1$V1),max(ylim1$V2))*1.05))
for (i in c("A3","A5","AF","AL","MX","RI","SE")) {
  dat <- e_m_stat %>% filter(event_type == i)
  ylim1 <- plyr::ddply(dat,"mod_stat",function(x){
    boxplot.stats(x$exon_length)$stats[c(1, 5)]
  })
  p <- ggplot(dat,aes(x = mod_stat, y = exon_length,fill = mod_stat)) +
    geom_violin(adjust = 5) +
    geom_boxplot(width = 0.05,outlier.shape = NA) +
    scale_fill_manual(values = color) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5)) +
    ggtitle(i)
  p <- p + coord_cartesian(ylim = c(min(ylim1$V1),max(ylim1$V2))*1.05)
  print(p)
}
dev.off()
len_m <- e_m_stat %>% group_by(mod_stat) %>% summarise(median_len = median(exon_length))
len_m <- cbind(event_type = "total",len_m)
len_m <- rbind(
  len_m,
  e_m_stat %>%
    group_by(event_type,mod_stat) %>%
    summarise(median_len = median(exon_length))
)
len_m$median_len <- ceiling(len_m$median_len)
write.table(len_m,file.path(out,"Figure4E_region_medians.tsv"),
            col.names = T,row.names = F,sep = "\t")
