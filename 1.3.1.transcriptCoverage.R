library(tidyverse)
isoforms <- rtracklayer::import("/mnt/data/yvzeng/mouseDRS/alignment/ONT/old/isoforms.gtf") %>% as.data.frame

exon <- isoforms[isoforms$type == "exon",]
transcript_len <- exon %>% group_by(transcript_id) %>% summarise(transcript_len = sum(width))
saveRDS(transcript_len,"/mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/transcript_len.RDS")

system("/mnt/data/software/ucsc/gtfToGenePred /mnt/data/yvzeng/mouseDRS/alignment/ONT/old/isoforms.gtf /mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/isoforms.genePred")
system("/mnt/data/software/ucsc/genePredToBed /mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/isoforms.genePred /mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/isoforms.bed12")
system("bash /mnt/data/yvzeng/mouseDRS/script/transcriptCoverage/bedTools.sh")

bed_sub=bed %>% group_by(V4) %>% top_n(1,V25)