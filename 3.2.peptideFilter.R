library(tidyverse)
library(Biostrings)

TPM <- readRDS("~/Project/mouseDRS/data/1.Expression/TPM.RDS")
transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
seqdata <- readBStringSet("~/Project/mouseDRS/data/refPep/Pep/ONT/ORF_unmatch_ref.fa",
                          format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
seqdata$ID <- substr(rownames(seqdata),regexpr("[|]",rownames(seqdata)) + 1,regexpr(":",rownames(seqdata)) - 1)
seqdataSub <- seqdata[seqdata$ID %in% transcript$ID,]
writeLines(paste0(">",rownames(seqdataSub),"\n",seqdataSub$x),
           "~/Project/mouseDRS/data/refPep/Pep/ONT/ORF_no_redundancy_transcript_expressed.fa")

system("cat /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT/ORF_no_redundancy_transcript_expressed.fa /home/yvzeng/Project/mouseDRS/data/refPep/Pep/uniprot_sprot_mouse.fasta > /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT/mouseDRS_Pep_unipro.fa")

