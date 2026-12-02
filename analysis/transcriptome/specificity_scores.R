# Historical eligibility TPM >0.1 in >=3 samples and at least one tissue mean >1. Preserve ratio cap and entropy.
# Source: A08:7-47
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript specificity_scores.R TPM_CURRENT META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(plyr))
TPM <- readRDS(args[1L])

transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
rownames(transcript) <- transcript$ID
transcript$ID <- NULL

transcript <- transcript[rowSums(transcript > 0.1) >= 3,]

group <- openxlsx::read.xlsx(args[2L])
group$Organ_name <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)
transcript <- t(transcript[,group$Sample_id])

rownames(transcript) <- group$Organ_name
transcript <- limma::avereps(transcript) %>% t()

transcript <- transcript[rowSums(transcript > 1) >= 1,]

transcript <- reshape2::melt(transcript)

rt <- ddply(transcript,"Var1",function(x){
  x <- x %>% mutate(Pig = value/sum(value)) %>%
    arrange(desc(Pig)) %>%
    mutate(int=(Pig)*log2(Pig))
  ratio <- x$Pig[1]/x$Pig[2]
  x$int[x$int == "NaN"] <- 0
  Sgt <- log2(21) + sum(x$int)
  Sgt <- data.frame(Specificity_Score = Sgt, Ratio = ratio, Tissue_Type = x$Var2[1])
  return(Sgt)
})

names(rt)[1] <- "transcriptID"


rt$transcriptType <- "Unannotated"
rt$transcriptType[grep("^ENSMU",rt$transcriptID)] <- "Annotated"
rt$Ratio[rt$Ratio == Inf] <- max(rt$Ratio[rt$Ratio != Inf])
rt$log2_Ratio <- log2(rt$Ratio)
rt$log2_Ratio[rt$log2_Ratio > 7] <- 7

saveRDS(rt,file.path(out,"rt.RDS"))
