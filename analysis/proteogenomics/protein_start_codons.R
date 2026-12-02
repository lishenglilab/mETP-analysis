# Representative ORF initiation annotation for named master IDs.
# Source: E17:20-36
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_start_codons.R PEP_INFO_HISTORICAL PROT_QUANT_GROUPS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
pepInfo <- readRDS(args[1L])
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)
quant_mat <- readRDS(args[2L])

ini_codon <- pepInfo$ini_codon[pepInfo$pepID %in% rownames(quant_mat)] %>% table %>% as.data.frame
colnames(ini_codon)[1] <- "ini_codon"
ini_codon <- ini_codon %>% mutate(Percentage = Freq / sum(Freq) * 100)
ini_codon <- ini_codon %>% mutate(Legend = paste(ini_codon, ": ", Freq, " (", round(Percentage, 1), "%)", sep = ""))
pdf(file.path(out,"recognizedUnannotatedProteinInitiationCodonRatioPie.pdf"),height = 5,width = 7)
print(ggplot(ini_codon, aes(x = "", y = Freq, fill = Legend)) +
  geom_bar(stat = 'identity', width = 1) +
  coord_polar(theta = "y") +
  scale_fill_brewer(palette = "Set3") +
  theme_void() +  # 使图形背景简洁
  labs(fill = "Type") +
  ggtitle("Recognized unannotated protein initiation codon ratio"))
dev.off()
write.table(ini_codon,file.path(out,"S22B_codon_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
