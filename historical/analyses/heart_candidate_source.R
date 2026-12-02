# Original stage mean and master-to-ORF support. The ranked plot does not identify the exact seven-candidate nomination algorithm.
# Source: F01:4-21, F01:36-72, F01:114-132
# Historical source. Run from a scratch working directory with inputs/ and pass one new output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[1L])) stop("Usage: Rscript heart_candidate_source.R NEW_OUTPUT_DIR")
out <- args[1L]
stopifnot(!file.exists(out), dir.create(out, mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
library(rtracklayer)
quant_mat <- readRDS("inputs/PROT_QUANT_HISTORICAL")
#quant_mat <- log2(quant_mat)
quant_heart <- quant_mat[grep("^lcl",rownames(quant_mat)),grep("heart",colnames(quant_mat))]
quant_heart <- quant_heart[rowSums(!is.na(quant_heart)) > 0,]
quant_heart_mean <- cbind(rowMeans(quant_heart[,1:4],na.rm = T),rowMeans(quant_heart[,5:6],na.rm = T))
colnames(quant_heart_mean) <- c("Adult","Neonatal")

#quant_heart_median <- cbind(apply(quant_heart[,1:4], 1, function(x)median(x,na.rm = T)),
#                            apply(quant_heart[,5:6], 1, function(x)median(x,na.rm = T)))
#colnames(quant_heart_median) <- c("Adult","Neonatal")

heart_dat <- na.omit(as.data.frame(quant_heart_mean))
peptide_unique <- as.data.frame(quant_heart_mean[! rownames(quant_heart_mean) %in% rownames(heart_dat),])
peptide_unique$existIn <- ifelse(is.na(peptide_unique$Adult),"Neonatal","Adult")

heart_dat$existIn <- "Both"
heart_dat$FC <- heart_dat$Adult / heart_dat$Neonatal

heart_dat <- bind_rows(heart_dat,peptide_unique)

recog_pep <- readLines("inputs/PROT_PUBLIC_SUPPORT_IDS") %>%
  gsub("[|]","_",.) %>% gsub(":","_",.)
heart_dat$publicDataValidation <- ifelse(rownames(heart_dat) %in% recog_pep,"Yes","No")

heart_dat <- cbind(pepId = rownames(heart_dat),heart_dat)

pepInfo <- readRDS("inputs/PEP_INFO_HISTORICAL")
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)

heart_dat <- left_join(heart_dat,pepInfo,by = c("pepId" = "pepID"))

anno <- import("inputs/M29_TABLE_REFERENCE") %>% as.data.frame()
transcript_anno <- anno[,c("transcript_id","transcript_type")] %>% na.omit() %>% unique()

repl <- c("ENSMUST00000003714.13-1","ENSMUST00000070725.11-1","ENSMUST00000102499.8-1",
          "ENSMUST00000052602.6-1","ENSMUST00000105847.8-1","ENSMUST00000162645.8-1",
          "ENSMUST00000038210.12-1","ENSMUST00000123708.8-1","ENSMUST00000051665.9-1",
          "ENSMUST00000006952.9-1","ENSMUST00000152575.2-1","ENSMUST00000114349.9-1",
          "ENSMUST00000019268.11-1")

heart_dat$transcriptID[heart_dat$transcriptID %in% repl] <- gsub("-1","",heart_dat$transcriptID[heart_dat$transcriptID %in% repl])
heart_dat <- left_join(heart_dat,transcript_anno,by = c("transcriptID" = "transcript_id"))
heart_dat$transcript_type <- ifelse(is.na(heart_dat$transcript_type),"Novel",heart_dat$transcript_type)

isoform <- import("inputs/ASSEMBLED_PROTEOGENOMIC_GTF") %>% as.data.frame()
loc <- isoform[isoform$type == "transcript",c("transcript_id","seqnames","start","end","strand")]
loc <- rbind(unique(anno[(anno$type == "transcript")&(! anno$transcript_id %in% loc$transcript_id),
                         c("transcript_id","seqnames","start","end","strand")]),loc)
loc <- unique(loc)

#heart_dat <- heart_dat[,1:13]
heart_dat <- left_join(heart_dat,loc,by = c("transcriptID" = "transcript_id"))

heart_master_path <- file.path(out, "HEART_PROT_MASTER_TABLE")
write.table(heart_dat,heart_master_path,
            col.names = T,row.names = F,quote = F,sep = "\t")
heart_dat <- read.table(heart_master_path,
                        header = T,quote = "",sep = "\t")
pepGroup <- na.omit(heart_dat[,c("pepId","FC")]) %>% mutate(log2FC = log2(FC)) %>% arrange(-log2FC) %>% mutate(rank = 1:nrow(.))
pdf(file.path(out, "proteinFCbetweenAdult&Neonatal.pdf"))
ggplot(pepGroup,aes(x = rank,y = log2FC,color = log2FC)) +
  geom_point() + theme_classic() +
  geom_point(mapping = aes(x = rank,y = log2FC),color = "yellow",size = 3,
             data = pepGroup[c(1:10,(nrow(pepGroup)-10):nrow(pepGroup)),]) +
  geom_point(mapping = aes(x = rank,y = log2FC),shape = 1,color = "black",size = 3,stroke = 1,
             data = pepGroup[c(1:10,(nrow(pepGroup)-10):nrow(pepGroup)),]) +
  scale_color_gradient2(high="red",mid = "grey",low ="blue")
dev.off()

####adult neonatal
pepID <- list(Adult = rownames(quant_heart_mean)[!is.na(quant_heart_mean[,"Adult"])],
              Neonatal = rownames(quant_heart_mean)[!is.na(quant_heart_mean[,"Neonatal"])])
pdf(file.path(out, "proteinDetectedInHeatAdultNeonatal.pdf"))
ggvenn::ggvenn(pepID)+scale_fill_manual(values = c("red","blue"))
dev.off()
