args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript table_s4_historical.R DOMINANT_RDS M29_TABLE_REFERENCE METP_TRANSCRIPT_IDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('DOMINANT_RDS', 'M29_TABLE_REFERENCE', 'METP_TRANSCRIPT_IDS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
anno <- as.data.frame(rtracklayer::import(args[["M29_TABLE_REFERENCE"]]))
transcript_id <- read.csv(args[["METP_TRANSCRIPT_IDS"]])


dominant <- readRDS(args[["DOMINANT_RDS"]])
sup_dat <- dominant %>% left_join(
  unique(anno[,c("gene_name","transcript_id")]),
  by = c("transcript" = "transcript_id")
) %>% left_join(
  transcript_id,by = c("transcript" = "transcript_id")
)
sup_dat <- sup_dat[,c("transcript_id_new","transcript","gene_name","expRatio","FC","group")]
sup_dat$transcript[is.na(sup_dat$gene_name)] <- NA
colnames(sup_dat) <- c("mETP_id","ensemble_id","gene_name","expression_ratio","fold_change","dominant_tissue")
write.csv(
  sup_dat,
  file.path(out,"Supplementary_Table_S4_historical.csv"),
  quote = F,
  row.names = F
)
