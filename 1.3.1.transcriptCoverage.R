# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
library(tidyverse)
isoforms <- rtracklayer::import("alignment/ONT/old/isoforms.gtf") %>% as.data.frame

exon <- isoforms[isoforms$type == "exon",]
transcript_len <- exon %>% group_by(transcript_id) %>% summarise(transcript_len = sum(width))
saveRDS(transcript_len,"data/transcriptCoverage/transcript_len.RDS")

system("gtfToGenePred alignment/ONT/old/isoforms.gtf data/transcriptCoverage/isoforms.genePred")
system("genePredToBed data/transcriptCoverage/isoforms.genePred data/transcriptCoverage/isoforms.bed12")
system("bash script/transcriptCoverage/bedTools.sh")

bed_sub=bed %>% group_by(V4) %>% top_n(1,V25)