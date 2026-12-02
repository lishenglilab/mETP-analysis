args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript table_s2.R RT_RDS TPM_CURRENT M29_TABLE_REFERENCE METP_TRANSCRIPT_IDS SAMPLES_XLSX OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 6L) stop("See --help")
names(args) <- c('RT_RDS', 'TPM_CURRENT', 'M29_TABLE_REFERENCE', 'METP_TRANSCRIPT_IDS', 'SAMPLES_XLSX', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
rt <- readRDS(args[["RT_RDS"]])
TPM <- readRDS(args[["TPM_CURRENT"]])
anno <- rtracklayer::import(args[["M29_TABLE_REFERENCE"]]) %>% as.data.frame()
transcript_id <- read.csv(args[["METP_TRANSCRIPT_IDS"]])

transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
rownames(transcript) <- transcript$ID
transcript$ID <- NULL

transcript <- transcript[rowSums(transcript > 0.1) >= 3,]

group <- openxlsx::read.xlsx(args[["SAMPLES_XLSX"]])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
transcript <- t(transcript[,group$Sample_id])

rownames(transcript) <- group$Organ_name
transcript <- limma::avereps(transcript) %>% t()

transcript <- transcript[rowSums(transcript > 1) >= 1,]
transcript <- reshape2::melt(transcript)

transcript <- transcript %>% group_by(Var1) %>%
  mutate(ratio = value/sum(value))
transcript$label <- paste(transcript$Var2,transcript$Var1)

rt$label <- paste(rt$Tissue_Type,rt$transcriptID)

sup_dat <- left_join(
  rt[,c("label","Tissue_Type","transcriptID","Specificity_Score")],
  transcript[,c("label","ratio")],by = "label"
) %>% left_join(
  unique(anno[,c("gene_name","transcript_id")]),
  by = c("transcriptID" = "transcript_id")
) %>% left_join(
  transcript_id,by = c("transcriptID" = "transcript_id")
)
sup_dat <- sup_dat[,c("transcript_id_new","transcriptID","gene_name","ratio","Specificity_Score","Tissue_Type")]
sup_dat$transcriptID[is.na(sup_dat$gene_name)] <- NA

colnames(sup_dat) <- c("mETP_id","ensemble_id","gene_name","expression_ratio","specificity_ccore","specific_tissue")
write.csv(
  sup_dat,
  file.path(out,"Supplementary_Table_S2.csv"),
  quote = F,
  row.names = F
)
