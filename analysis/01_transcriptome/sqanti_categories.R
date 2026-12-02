# SQANTI3 five bin classes after removal of single-exon transcripts from unannotated singleton genes.
# Source: A01:505-543
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript sqanti_categories.R TPM_CURRENT SQANTI_CLASSIFICATION CT-GTF OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
TPM <- readRDS(args[1L])

transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)

category <- read.table(args[2L],header = T,check.names = F,quote = "",sep = "\t")

categorySub <- category[category$isoform %in% transcript$ID,]
categorySub$category <- ifelse(categorySub$structural_category %in%
                                 c("full-splice_match","incomplete-splice_match","novel_in_catalog","novel_not_in_catalog"),
                               categorySub$structural_category,"other")

isoforms <- rtracklayer::import(args[3L]) %>% as.data.frame()
isoformsInfo <- unique(isoforms[isoforms$type == "exon",c("gene_id","transcript_id","exon_number")])
isoformsState <- plyr::ddply(isoformsInfo,"gene_id",function(x){
  plyr::ddply(x,"transcript_id",nrow)
})

isoformsStateSub <- isoformsState[!(isoformsState$gene_id %in% isoformsState$gene_id[duplicated(isoformsState$gene_id)]) &
                                    !(isoformsState$transcript_id %in% isoformsState$transcript_id[duplicated(isoformsState$transcript_id)]) &
                                    isoformsState$V1 == 1,]

categorySub <- categorySub[!(categorySub$isoform %in% isoformsStateSub$transcript_id[-grep("^ENSMU",isoformsStateSub$gene_id)]),]

categoryFreq <- table(categorySub$category) %>% as.data.frame()
categoryFreq$ratio <- categoryFreq$Freq / sum(categoryFreq$Freq)

myLabel <- paste0(categoryFreq$Var1, "(",categoryFreq$Freq," ",round(categoryFreq$ratio * 100, 2), "%)")

pdf(file.path(out,"1.1.transcriptStructureCategory.pdf"),height = 4,width = 6)
print(ggplot(data = categoryFreq, mapping = aes(x = 'Content', y = Freq, fill = Var1)) +
  geom_bar(stat = 'identity', position = 'stack',width = 1) +
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  ggsci::scale_fill_d3(labels = myLabel))
dev.off()
write.table(categoryFreq,file.path(out,"Figure1B_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
