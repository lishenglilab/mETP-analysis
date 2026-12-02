# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
library(Biostrings)
library(tidyverse)

seqdata <- readBStringSet("data/RNAseq/isoforms.fa",
                          format = "fasta",nrec = -1L,skip=0L, seek.first.rec=TRUE, use.names=TRUE) %>% 
  as.data.frame()
seqdata$seqID <- substr(rownames(seqdata),1,regexpr("_",rownames(seqdata)) - 1)
writeLines(paste0(">",seqdata$seqID,"\n",seqdata$x),"data/refPep/RNA/isoforms.fa")
