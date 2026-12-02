# Representative protein lengths, uncapped quartiles and historical 1,500 aa display cap.
# Source: E03:3-39
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_length.R PROT_QUANT_GROUPS PEP_INFO_HISTORICAL UNIPROT_MOUSE_HISTORICAL OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
quant_mat <- readRDS(args[1L])
pepInfo <- readRDS(args[2L])
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)
pepInfo$pepLen <- nchar(pepInfo$pepSeq)
uniprot <- Biostrings::readBStringSet(
  args[3L],
  format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE
) %>% as.data.frame()
uniprot$pepID <- substr(rownames(uniprot),1,regexpr(" ",rownames(uniprot)) - 1) %>%
  gsub("[|]","_",.)
uniprot$pepLen <- nchar(uniprot$x)

pepLen <- rbind(
  pepInfo[pepInfo$pepID %in% rownames(quant_mat),c("pepID","pepLen")],
  uniprot[uniprot$pepID %in% rownames(quant_mat),c("pepID","pepLen")]
)
pepLen$source <- "unannotated"
pepLen$source[grep("^sp",pepLen$pepID)] <- "annotated"
pepLen$pepLen_bk <- pepLen$pepLen
pepLen$pepLen[pepLen$pepLen > 1500] <- 1500

quantile(pepLen$pepLen_bk[pepLen$source == "annotated"],seq(.25,.75,.25))
quantile(pepLen$pepLen_bk[pepLen$source == "unannotated"],seq(.25,.75,.25))

pdf(file.path(out,"recognizedProteinLengthDensity.pdf"),height = 5,width = 9)
print(ggplot(pepLen,aes(x = pepLen,color = source)) +
  geom_density() +
  geom_vline(xintercept=c(290,459,735),
             colour="red",
             linetype="dashed") +
  geom_vline(xintercept=c(33,84,446),
             colour="blue",
             linetype="dashed") +
  scale_color_manual(values = c("red","blue")) +
  theme_classic() +
  xlab("Recognized protein length (AA)"))
dev.off()
write.table(pepLen,file.path(out,"F5D_length_inputs.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
