# Trim coordinate Canonical for main class plot, preserve historical complete cases for codon and >100 aa plots.
# Source: E16:2-43
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_abundance.R ORF_CLASS_V2 PEP_INFO_HISTORICAL PROT_ARITHMETIC_ABUNDANCE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
filtered_orf <- readRDS(args[1L])
filtered_orf$orfname <- gsub("[|]","_",gsub(":","_",filtered_orf$orfname))
pepInfo <- readRDS(args[2L])
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)
pepInfo$pepLen <- ifelse(nchar(pepInfo$pepSeq) > 100,">100AA","<=100AA")

prot_mean <- readRDS(args[3L])
prot_mean <- left_join(prot_mean,filtered_orf[,c("orfname","classification_v2")],by = c("Var1" = "orfname"))
prot_mean$classification_v2[is.na(prot_mean$classification_v2)] <- "Uniprot"
prot_mean$classification_v2 <- factor(
  prot_mean$classification_v2,
  levels = c("Uniprot","Canonical","dORF","Extended","iORF","lncRNA","novel","odORF","ouORF","pseudogene","Truncated","uORF")
)
prot_mean <- left_join(prot_mean,pepInfo[,c("pepID","ini_codon","pepLen")],by = c("Var1" = "pepID"))

pdf(file.path(out,"recognizedProteinExpressionCompareDiffType.pdf"),height = 5,width = 8)
print(ggplot(prot_mean[prot_mean$classification_v2 != "Canonical",],aes(x = classification_v2,y = log2(Mean),fill = classification_v2)) +
  geom_violin() +
  scale_fill_manual(values = c("red",RColorBrewer::brewer.pal(10, "Set3"))) +
  xlab("Recognized protein classification") +
  ylab("log2(Expression mean of tissue)") +
  theme_classic())
dev.off()

pdf(file.path(out,"recognizedProteinExpressionCompareDiffInitiationCodon.pdf"),height = 5,width = 7)
print(ggplot(na.omit(prot_mean),aes(x = ini_codon,y = log2(Mean),fill = ini_codon)) +
  geom_violin() +
  scale_fill_manual(values = RColorBrewer::brewer.pal(4, "Set3")) +
  xlab("Initiation codon") +
  ylab("log2(Expression mean of tissue)") +
  theme_classic())
dev.off()

pdf(file.path(out,"recognizedProteinExpressionComparePepLength.pdf"),height = 5,width = 5)
print(ggplot(na.omit(prot_mean),aes(x = pepLen,y = log2(Mean),fill = pepLen)) +
  geom_violin() +
  scale_fill_manual(values = c("blue","red")) +
  xlab("Initiation codon") +
  ylab("log2(Expression mean of tissue)") +
  theme_classic())
dev.off()
