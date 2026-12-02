# Strict per-sample >0.1 historical plotted cohort. The single-exon proportion uses the separate unified cohort; historical hand-entered counts excluded.
# Source: A01:447-469, A01:478-481, A01:559-560
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
# The last two expressions reuse isoformsState and transcript from the SQANTI source context.
TPM <- readRDS("inputs/TPM_CURRENT")
isoforms <- rtracklayer::import("inputs/CT-GTF") %>% as.data.frame()

transcript <- TPM[["transcript"]][["L"]] %>% .[rowSums(.[,2:71] > 0.1) > 0,"ID"] %>%
  substr(.,1,regexpr("_",.) - 1)
transcript <- filter(isoforms,type == "exon" & transcript_id %in% transcript)

transcriptNum <- table(transcript$transcript_id) %>% as.data.frame()
transcriptNum$FreqMerge <- ifelse(transcriptNum$Freq > 50,50,transcriptNum$Freq)
transcriptNumSub <- transcriptNum[transcriptNum$Freq > 1,]

gene <- TPM[["transcript"]][["L"]] %>% .[rowSums(.[,2:71] > 0.1) > 0,"ID"] %>%
  strsplit(.,"_")

gene <- data.frame(transcript = lapply(gene, function(x)x[1]) %>% unlist(),
                   gene = lapply(gene, function(x)x[2]) %>% unlist())
gene$transcript <- gene$transcript %>% gsub("-1","",.) %>% gsub("-2","",.) %>% gsub("-3","",.)
gene <- unique(gene)
gene <- gene %>% filter(transcript %in% transcriptNumSub$Var1)

geneNum <- table(gene$gene) %>% as.data.frame()
geneNum$FreqMerge <- ifelse(geneNum$Freq > 20,20,geneNum$Freq)
#geneNumSub <- geneNum[geneNum$Freq > 1,]
pdf("outputs/0.6.1.geneTranscriptStatRemoveSingleExonTranscript.pdf",height = 5,width = 8)
ggplot(geneNum,aes(x = FreqMerge)) + geom_bar() +
  theme_classic() + xlab("transcriptNum") + ggtitle("geneTranscriptStat")
dev.off()
isoformsStateSub <- isoformsState[isoformsState$V1 == 1,]
nrow(isoformsStateSub[isoformsStateSub$transcript_id %in% transcript$ID,])/nrow(transcript)
