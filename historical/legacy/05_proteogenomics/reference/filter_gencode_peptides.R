# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
####gencode
seqdata <- readBStringSet("data/refPep/Pep/gencode/ORF_unmatch_ref.fa",
                          format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
seqdata$transcriptID <- substr(rownames(seqdata),regexpr("[|]",rownames(seqdata)) + 1,regexpr(":",rownames(seqdata)) - 1)
seqdata$pepID <- rownames(seqdata)
cutpoint <- gregexpr(":",rownames(seqdata))
cutpoint <- lapply(cutpoint,function(x)x[2]) %>% unlist()
seqdata$ORF_start <- substr(seqdata$pepID,regexpr(":",seqdata$pepID) + 1,cutpoint - 1) %>% as.numeric()
seqdata$ORF_start <- seqdata$ORF_start + 1
seqdata$ORF_end <- substring(seqdata$pepID,cutpoint + 1) %>% as.numeric()
names(seqdata)[1] <- "pepSeq"
transcript <- readBStringSet("data/refPep/Pep/gencode/gencode.vM29.primary_assembly.annotation.fa",
                             format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
names(transcript)[1] <- "RNAseq"
transcript$transcriptID <- rownames(transcript)
transcript$transcriptID[grep(" ",transcript$transcriptID)] <- substr(transcript$transcriptID[grep(" ",transcript$transcriptID)],1,
                                                                     regexpr(" ",transcript$transcriptID[grep(" ",transcript$transcriptID)])-1)
seqdata <- left_join(seqdata,transcript,by = "transcriptID")
seqdata$RNAseq <- substr(seqdata$RNAseq,seqdata$ORF_start,seqdata$ORF_end)
seqdata$ini_codon <- substr(seqdata$RNAseq,1,3)

seqdata_NTG <- seqdata[grep("TG$",seqdata$ini_codon),]
writeLines(paste0(">",seqdata_NTG$pepID,"\n",seqdata_NTG$pepSeq),
           "data/refPep/Pep/gencode/gencode_M29_NTG_protein.fa")
system("cat data/refPep/Pep/gencode/gencode_M29_NTG_protein.fa data/refPep/Pep/uniprot_sprot_mouse.fasta > data/refPep/Pep/gencode/gencode_M29_NTG_unipro.fa")

