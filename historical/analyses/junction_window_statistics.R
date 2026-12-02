# Historic saved-overlap algorithms. Per-distance observation denominator and exon-interval-by-window membership differ.
# Source: C02:395-412, D13:78-94
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
overlap <- readRDS("inputs/JUNCTION_OVERLAP_ARCHIVE")
overlap_sub <- overlap %>% filter(abs(junction_dist) <= 500)
groupInfo <- readRDS("inputs/H2_GROUPS")
overlap_sub <- overlap_sub %>% left_join(groupInfo[,c("Sample_id","group")],by = c("sample_id" = "Sample_id"))

overlap_stat <- plyr::ddply(overlap_sub,"mod_type",function(x){
  plyr::ddply(x,"junction_dist",function(xx){
    counts <- table(xx$fraction > 0.5)[["TRUE"]]
    return(
      data.frame(
        ratio = counts / nrow(xx),
        counts = counts
      )
    )
  })
})

saveRDS(overlap_stat,"outputs/overlap_stat.RDS")
overlap <- readRDS("inputs/JUNCTION_OVERLAP_ARCHIVE")
overlap_sub <- overlap %>% filter(abs(junction_dist) <= 500)
groupInfo <- readRDS("inputs/H2_GROUPS")
overlap_sub <- overlap_sub %>% left_join(groupInfo[,c("Sample_id","group")],by = c("sample_id" = "Sample_id"))
overlap_sub <- overlap_sub %>%
  mutate(
    bins = cut(
      junction_dist,
      breaks = c(-501,seq(-400,501,100))
    )
  )
overlap_sub$exon_id <- paste(overlap_sub$transcript_id,overlap_sub$exon_start,overlap_sub$exon_end,sep = "_")
overlap_state <- overlap_sub %>% group_by(bins,exon_id,mod_type) %>%
  summarise(Freq = sum(fraction > 0.5)) %>% filter(Freq > 0)
mod_stat <- overlap_state %>% group_by(bins,exon_id) %>%
  summarise(mod_stat = paste(sort(mod_type),collapse = "_"))
saveRDS(mod_stat,"outputs/mod_stat_100bp.RDS")
