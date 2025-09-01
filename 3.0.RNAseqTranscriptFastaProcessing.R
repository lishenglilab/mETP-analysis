library(Biostrings)
library(tidyverse)

seqdata <- readBStringSet("~/Project/mouseDRS/data/RNAseq/isoforms.fa",
                          format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
seqdata$seqID <- substr(rownames(seqdata),1,regexpr("_",rownames(seqdata)) - 1)
writeLines(paste0(">",seqdata$seqID,"\n",seqdata$x),"~/Project/mouseDRS/data/refPep/RNA/isoforms.fa")
