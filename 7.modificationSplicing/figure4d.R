args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure4d.R JUNE24_MOD_STAT OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('JUNE24_MOD_STAT', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_stat <- readRDS(args[["JUNE24_MOD_STAT"]])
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
pdf(file.path(out,"Figure4D.pdf"),
    height = 5,width = 14)
ggplot(mod_stat,aes(x = Var1,y = Freq,fill = Var2)) +
  geom_col() + theme_classic() +
  theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5)) +
  scale_fill_manual(values = c("#00BA38","#F8766D","#619CFF","#E18727FF","#7876B1FF","#6F99ADFF","#FFDC91FF"))
dev.off()
stopifnot(nrow(mod_stat)==700L, sum(mod_stat$Freq)==8137304L)
write.table(mod_stat,file.path(out,"Figure4D_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
