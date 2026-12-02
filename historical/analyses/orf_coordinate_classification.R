# Coordinate-exact Canonical takes priority; fallback uses longest CDS and historical gene-biotype recoding. Excerpts of the original branch.
# Source: E02:279-301, E02:404-425
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
# In each joined ORF/CDS branch the original chose an exact Canonical match first, else the first longest CDS (E02:344-374).
classify_orf <- function(orf, cds_region) {
  classification <- case_when(
    orf$gcoord == cds_region$start & orf$gstop == cds_region$end ~ "Canonical",
    orf$strand == "+" & (orf$gcoord <= cds_region$start & orf$gstop >= cds_region$end) ~ "Extended",
    orf$strand == "-" & (orf$gcoord >= cds_region$start & orf$gstop <= cds_region$end) ~ "Extended",
    orf$strand == "+" & ((orf$gcoord == cds_region$start & orf$gstop < cds_region$end) |
                           (orf$gstop == cds_region$end & orf$gcoord > cds_region$start)) ~ "Truncated",
    orf$strand == "-" & ((orf$gcoord == cds_region$start & orf$gstop > cds_region$end) |
                           (orf$gstop == cds_region$end & orf$gcoord < cds_region$start)) ~ "Truncated",
    orf$strand == "+" & orf$gstop < cds_region$start ~ "uORF",
    orf$strand == "-" & orf$gstop > cds_region$start ~ "uORF",
    orf$strand == "+" & orf$gcoord < cds_region$start & orf$gstop > cds_region$start ~ "ouORF",
    orf$strand == "-" & orf$gcoord > cds_region$start & orf$gstop < cds_region$start ~ "ouORF",
    orf$strand == "+" & orf$gcoord > cds_region$start & orf$gstop < cds_region$end ~ "iORF",
    orf$strand == "-" & orf$gcoord < cds_region$start & orf$gstop > cds_region$end ~ "iORF",
    orf$strand == "+" & orf$gcoord < cds_region$end & orf$gstop > cds_region$end ~ "odORF",
    orf$strand == "-" & orf$gcoord > cds_region$end & orf$gstop < cds_region$end ~ "odORF",
    orf$strand == "+" & orf$gcoord > cds_region$end ~ "dORF",
    orf$strand == "-" & orf$gcoord < cds_region$end ~ "dORF",
    TRUE ~ 'novel'
  )
  return(classification)
}
filtered_orf <- readRDS("inputs/orf_type.RDS")

transcript <- rtracklayer::import("inputs/ASSEMBLED_PROTEOGENOMIC_GTF") %>% as.data.frame()
transcript_2 <- rtracklayer::import("inputs/M29_TABLE_REFERENCE") %>%
  as.data.frame()
transcript <- transcript[-grep("^EN",transcript$transcript_id),]
transcript <- left_join(transcript,unique(transcript_2[,c("gene_id","gene_type")]),by = "gene_id")
transcript$gene_type <- ifelse(is.na(transcript$gene_type),"unannatated",transcript$gene_type)
transcript$transcript_type <- "unannotated"
geneInfo <- rbind(transcript[,c("gene_id","transcript_id","gene_type","transcript_type")],
                  transcript_2[,c("gene_id","transcript_id","gene_type","transcript_type")]) %>%
  unique()
geneInfo$gene_id = gsub('\\..*','',geneInfo$gene_id)
geneInfo$transcript_id = gsub('\\..*','',geneInfo$transcript_id)

filtered_orf <- left_join(filtered_orf,geneInfo,by = c("tid_s"="transcript_id"))
filtered_orf$classification_v2 <- ifelse(str_detect(filtered_orf$gene_type, 'lncRNA|noncoding'), 'lncRNA',
                                         ifelse(str_detect(filtered_orf$gene_type, 'pseudogene'), 'pseudogene',
                                                filtered_orf$classification))
#filtered_orf$classification_v2 <- gsub("Canonical","novel",filtered_orf$classification_v2)
table(filtered_orf$classification_v2)
saveRDS(filtered_orf,"outputs/orf_type_v2.RDS")
