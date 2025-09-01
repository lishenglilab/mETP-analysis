library(tidyverse)
library(Biostrings)

gencode <- readBStringSet("~/Project/mouseDRS/data/refPep/Pep/gencode/ORF_unmatch_ref.fa",
                          format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
gencode$ID <- substr(rownames(gencode),regexpr("[|]",rownames(gencode)) + 1,regexpr(":",rownames(gencode)) - 1)

ont <- readBStringSet("~/Project/mouseDRS/data/refPep/Pep/ONT/ORF_no_redundancy_transcript_expressed.fa",
                      format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
ont$ID <- substr(rownames(ont),regexpr("[|]",rownames(ont)) + 1,regexpr(":",rownames(ont)) - 1)

ont$ID[grep("ENSMU",ont$ID)] <- ont$ID[grep("ENSMU",ont$ID)] %>% gsub("-1","",.) %>% gsub("-2","",.)

gencode <- gencode[!(gencode$ID %in% ont$ID),,drop = F]
gencode <- gencode[!(rownames(gencode) %in% rownames(ont)),,drop = F]

seqdata <- rbind(ont,gencode)
seqdata$ID <- rownames(seqdata)
redundancy_id <- seqdata %>% group_by(x) %>% summarise(redundancy_id = paste0(ID,collapse = ";"))
writeLines(redundancy_id$redundancy_id,"~/Project/mouseDRS/data/refPep/Pep/merge/redundancy_id.txt")
seqdataSub <- seqdata[!duplicated(seqdata$x),]
writeLines(paste0(">",rownames(seqdataSub),"\n",seqdataSub$x),"~/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_no_redundancy.fa")

system("cat /home/yvzeng/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_no_redundancy.fa /home/yvzeng/Project/mouseDRS/data/refPep/Pep/uniprot_sprot_mouse.fasta > /home/yvzeng/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_unipro.fa")

pepInfo <- readRDS("~/Project/mouseDRS/data/refPep/Pep/pepInfo.RDS")

seqdata <- pepInfo[pepInfo$ini_codon %in% c("ATG","CTG","GTG","TTG"),]
writeLines(paste0(">",seqdata$pepID,"\n",seqdata$pepSeq),
           "/home/yvzeng/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_no_redundancy_NTG.fa")
system("cat /home/yvzeng/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_no_redundancy_NTG.fa /home/yvzeng/Project/mouseDRS/data/refPep/Pep/uniprot_sprot_mouse.fasta > /home/yvzeng/Project/mouseDRS/data/refPep/Pep/merge/ONT_gencode_pep_NTG_unipro.fa")
