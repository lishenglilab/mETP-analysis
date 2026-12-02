# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
library(tidyverse)

samples <- list.files("data/transcriptCoverage")
names(samples) <- gsub(".RDS","",samples)

coverage <- lapply(samples, function(x){
  readRDS(paste0("data/transcriptCoverage/",x))
}) %>% bind_rows()
colnames(coverage) <- c("read_id","transcript_id","cov_length","transcript_len","cov_ratio")
saveRDS(coverage,"data/transcriptCoverage/coverage.RDS")

coverage <- readRDS("data/transcriptCoverage/coverage.RDS")
coverage$transcript_length_section <- cut(coverage$transcript_len,breaks = c(seq(0,2000,500),Inf),
                                          labels = c("<500","500-1000","1000-1500","1500-2000",">2000"))

coverage_anno <- coverage[grep("^ENSMUST",coverage$transcript_id),]
coverage_novel <- coverage[-grep("^ENSMUST",coverage$transcript_id),]

pdf("result/plot/readTranscriptCoverageDensity.pdf",height = 6,width = 12)
ggplot(coverage,aes(x = cov_ratio,color = transcript_length_section,fill = transcript_length_section)) + 
  geom_density(alpha = 0.5) + theme_classic() + ggsci::scale_color_nejm() + ggsci::scale_fill_nejm() + 
  ggtitle("total transcript")
dev.off()
pdf("result/plot/readTranscriptCoverageDensity_anno.pdf",height = 6,width = 12)
ggplot(coverage_anno,aes(x = cov_ratio,color = transcript_length_section,fill = transcript_length_section)) + 
  geom_density(alpha = 0.5) + theme_classic() + ggsci::scale_color_nejm() + ggsci::scale_fill_nejm() + 
  ggtitle("annotated transcript")
dev.off()
pdf("result/plot/readTranscriptCoverageDensity_novel.pdf",height = 6,width = 12)
ggplot(coverage_novel,aes(x = cov_ratio,color = transcript_length_section,fill = transcript_length_section)) + 
  geom_density(alpha = 0.5) + theme_classic() + ggsci::scale_color_nejm() + ggsci::scale_fill_nejm() + 
  ggtitle("novel transcript")
dev.off()
