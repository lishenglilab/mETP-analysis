####transcription activity
options(scipen = 200)
bed <- data.table::fread("/home/public/reference/fantom/mm9.cage_peak_phase1and2combined_coord.bed", 
                         header = F, data.table = F, check.names = F)
# modify format
bed <- bed[, c(1:6)]
bed$V4 <- "CAGE"
bed$V5 <- 0
write.table(bed, "~/Project/mouseDRS/data/process/cage_chromatin_state/mm9.cage_peak_modify.bed", sep = "\t", row.names = F, col.names = F, quote = F)

gtf <- import("~/Project/mouseDRS/data/RNAseq/isoforms.gtf")

# extract transcript information
index <- which(gtf$type == "transcript") # extract transcript index
gtf <- data.frame(Gene_id = gtf$gene_id[index],
                  Transcript_Id = gtf$transcript_id[index],
                  gtf@seqnames[index],
                  gtf@ranges[index],
                  gtf@strand[index])
colnames(gtf)[3:7] <- c("Chr","Start","End","Width","Strand")

# extract transcript TSS
transcript_positive_TSS <- gtf[gtf$Strand == "+",]
transcript_positive_TSS_bed <- data.frame(transcript_positive_TSS$Chr, 
                                          transcript_positive_TSS$Start - 500,
                                          transcript_positive_TSS$Start + 500,
                                          transcript_positive_TSS$Transcript_Id,
                                          0,
                                          transcript_positive_TSS$Strand)
transcript_positive_TSS_bed$transcript_positive_TSS.Start...500[transcript_positive_TSS_bed$transcript_positive_TSS.Start...500 < 0] <- 1

transcript_negative_TSS <- gtf[gtf$Strand == "-",]
transcript_negative_TSS$TSS <- transcript_negative_TSS$End
transcript_negative_TSS_bed <- data.frame(transcript_negative_TSS$Chr, 
                                          transcript_negative_TSS$End - 500,
                                          transcript_negative_TSS$End + 500,
                                          transcript_negative_TSS$Transcript_Id,
                                          0,
                                          transcript_negative_TSS$Strand)
transcript_negative_TSS_bed$transcript_negative_TSS.End...500[transcript_negative_TSS_bed$transcript_negative_TSS.End...500 < 0] <- 1

# merge data
colnames(transcript_positive_TSS_bed) <- ""
colnames(transcript_negative_TSS_bed) <- ""
transcript_TSS_bed <- rbind(transcript_positive_TSS_bed, transcript_negative_TSS_bed)

# export bed
write.table(transcript_TSS_bed, "~/Project/mouseDRS/data/process/cage_chromatin_state/gtf_transcript_TSS.bed", 
            sep = "\t", col.names = F, row.names = F, quote = F)

# extract transcript information
gtf <- import("~/Project/mouseDRS/data/RNAseq/isoforms.gtf")
index <- which(gtf$type == "transcript") # extract transcript index
gtf <- data.frame(Gene_Id = gtf$gene_id[index],
                  Transcript_Id = gtf$transcript_id[index],
                  gtf@seqnames[index],
                  gtf@ranges[index],
                  gtf@strand[index])
colnames(gtf)[3:7] <- c("Chr","Start","End","Width","Strand")

# extract gene TSS
gene_positive_TSS <- gtf[gtf$Strand == "+",] %>% 
  group_by(Gene_Id) %>% 
  arrange(Start) %>% 
  summarise(TSS = .data$Start[1])

gene_negative_TSS <- gtf[gtf$Strand == "-",] %>% 
  group_by(Gene_Id) %>% 
  arrange(desc(End)) %>% 
  summarise(TSS = .data$End[1])

#intersect(gene_positive_TSS$Gene_Id, gene_negative_TSS$Gene_Id) # check gene strand

# build gene bed
gene_positive_TSS <- left_join(gene_positive_TSS, unique(gtf[gtf$Strand == "+", c(1, 3, 7)]), by = "Gene_Id")
gene_positive_TSS_bed <- data.frame(gene_positive_TSS$Chr, gene_positive_TSS$TSS - 500, gene_positive_TSS$TSS + 500, 
                                    gene_positive_TSS$Gene_Id, 0, gene_positive_TSS$Strand)
gene_positive_TSS_bed$gene_positive_TSS.TSS...500[gene_positive_TSS_bed$gene_positive_TSS.TSS...500 < 0] <- 1
# gene_positive_TSS_bed <- gene_positive_TSS_bed[grepl("MSTRG", gene_positive_TSS_bed$gene_positive_TSS.Gene_Id),]

gene_negative_TSS <- left_join(gene_negative_TSS, unique(gtf[gtf$Strand == "-", c(1, 3, 7)]), by = "Gene_Id")
gene_negative_TSS_bed <- data.frame(gene_negative_TSS$Chr, gene_negative_TSS$TSS - 500, gene_negative_TSS$TSS + 500, 
                                    gene_negative_TSS$Gene_Id, 0, gene_negative_TSS$Strand)
gene_negative_TSS_bed$gene_negative_TSS.TSS...500[gene_negative_TSS_bed$gene_negative_TSS.TSS...500 < 0] <- 1

# gene_negative_TSS_bed <- gene_negative_TSS_bed[grepl("MSTRG", gene_negative_TSS_bed$gene_negative_TSS.Gene_Id),]

# merge data
colnames(gene_positive_TSS_bed) <- ""
colnames(gene_negative_TSS_bed) <- ""
gene_TSS_bed <- rbind(gene_positive_TSS_bed, gene_negative_TSS_bed)

# export bed
write.table(gene_TSS_bed, "~/Project/mouseDRS/data/process/cage_chromatin_state/gtf_gene_TSS.bed", sep = "\t", col.names = F, row.names = F, quote = F)

#chromatin state bed export
stateAnno <- data.table::fread("/home/public/reference/roadMap/mouse/state_annotation_processed.tsv", 
                               header = T, data.table = F, check.names = F)
stateAnno$state_order_by_group <- stateAnno$state_order_by_group + 1
stateAnno$mneumonics <- paste0(stateAnno$state_order_by_group,"_",stateAnno$mneumonics)
transcript_activation <- c("OpenC","enhancers","WkEnh","TxEnh","Tx","TxEx","TxWk","BivProm","Prom","TSS")
transcript_activation <- stateAnno$mneumonics[stateAnno$group %in% transcript_activation]

data <- data.table::fread("/home/public/reference/roadMap/mouse/mm10_100_segments_segments.bed.gz", 
                          header = F, data.table = F, check.names = F)
active_transcription <- c("1_TssA", "5_Tx5'", "6_Tx", "7_Tx3'", "9_TxReg", "10_TxEnh5'", "11_TxEnh3'", "13_EnhA1", "14_EnhA2", "23_PromBiv")
data_filtered <- data[data$V4 %in% transcript_activation,]
data_filtered$V2 <- data_filtered$V2 + 1
data_filtered$V3 <- data_filtered$V3 + 1
write.table(data_filtered, "~/Project/mouseDRS/data/process/cage_chromatin_state/mm10_chromatin_state.bed", 
            sep = "\t", col.names = F, row.names = F, quote = F)


# import transcript intersect data
gtf_transcript_cage <- data.table::fread("~/Project/mouseDRS/data/process/cage_chromatin_state/gtf_transcript_TSS_CAGE_intersect", header = F, data.table = F, check.names = F)
chromatin <- data.table::fread("~/Project/mouseDRS/data/process/cage_chromatin_state/gtf_gene_TSS_chromatin_intersect", header = F, data.table = F, check.names = F)

## CAGE intersection
transcript_cage <- gtf_transcript_cage
transcript_cage$id <- paste0(transcript_cage$V7, ":", transcript_cage$V8, "|", transcript_cage$V9, ":", transcript_cage$V12)

transcript_cage_summary <- transcript_cage %>% 
  group_by(V4) %>% 
  summarise(Intersected_CAGE_peaks = paste(id, collapse = "; "))
colnames(transcript_cage_summary)[1] <- "Transcript_id"

## gene chromatin state intersection
gene_roadmap_summary <- chromatin %>% 
  group_by(V4, V6) %>% 
  summarise(Intersected_chromatin_state = paste(unique(V10), collapse = "; "))
colnames(gene_roadmap_summary)[1:2] <- c("Gene_id", "Strand")
#names(which(table(gene_roadmap_summary$Gene_id) > 1))

gene_roadmap_summary <- gene_roadmap_summary %>% 
  group_by(Gene_id) %>% 
  summarise(Intersected_chromatin_state = paste(unique(Intersected_chromatin_state), collapse = "; "))

gtf <- import("~/Project/mouseDRS/data/RNAseq/isoforms.gtf") %>% as.data.frame()
gtf <- gtf[grep("^chr",gtf$seqnames),]

transcript_info <- gtf[,c("gene_id","transcript_id")] %>% na.omit() %>% unique()

TPM <- readRDS("~/Project/mouseDRS/data/1.Expression/TPM.RDS")
transcript <- TPM[["transcript"]][["L"]]
transcript$ID <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
transcript_info <- transcript_info[transcript_info$transcript_id %in% transcript$ID,]

transcript_info <- left_join(transcript_info,transcript_cage_summary,by = c("transcript_id" = "Transcript_id"))
transcript_info <- left_join(transcript_info,gene_roadmap_summary[,c("Gene_id","Intersected_chromatin_state")],
                             by = c("gene_id" = "Gene_id"))

transcript_info$CAGE_status <- ifelse(!is.na(transcript_info$Intersected_CAGE_peaks), "CAGE", "")
transcript_info$chromatin_status <- ifelse(!is.na(transcript_info$Intersected_chromatin_state), "Transcript_activation", "")
transcript_info$Status <- paste(transcript_info$CAGE_status, transcript_info$chromatin_status)
transcript_info$Status[transcript_info$Status == " "] <- "None"

info <- list(gene = list(known = transcript_info[grep("^ENSMU",transcript_info$gene_id),
                                                 c("gene_id","Status")] %>% 
                           unique(),
                         novel = transcript_info[grep("^chr",transcript_info$gene_id),
                                                 c("gene_id","Status")] %>% 
                           unique()),
             transcript = list(known = transcript_info[grep("^ENSMU",transcript_info$transcript_id),
                                                       c("transcript_id","Status")] %>% 
                                 unique(),
                               novel = transcript_info[-grep("^ENSMU",transcript_info$transcript_id),
                                                       c("transcript_id","Status")] %>% 
                                 unique()))

saveRDS(transcript_info,"~/Project/mouseDRS/data/process/cage_chromatin_state/transcript_info.RDS")
saveRDS(info,"~/Project/mouseDRS/data/process/cage_chromatin_state/info.RDS")

info <- readRDS("~/Project/mouseDRS/data/process/cage_chromatin_state/info.RDS")

known_trans <- table(info[["transcript"]][["known"]]$Status) %>% 
  as.data.frame() %>% mutate(ratio = Freq / sum(Freq))
novel_trans <- table(info[["transcript"]][["novel"]]$Status) %>% 
  as.data.frame() %>% mutate(ratio = Freq / sum(Freq))

myLabel_novel <- as.vector(novel_trans$Var1)
myLabel_novel <- paste0(myLabel_novel, "(",novel_trans$Freq," ",round(novel_trans$ratio * 100, 2), "%)") 

myLabel_known <- as.vector(known_trans$Var1)
myLabel_known <- paste0(myLabel_known, "(",known_trans$Freq," ",round(known_trans$ratio * 100, 2), "%)") 


pdf("~/Project/mouseDRS/result/plot/1.4.cage_chromatin_state.pdf",height = 4,width = 7)
ggplot(data = novel_trans, mapping = aes(x = 'Content', y = Freq, fill = Var1)) + 
  geom_bar(stat = 'identity', position = 'stack',width = 1) + 
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3(labels = myLabel_novel) + 
  ggtitle("Unannotated transcript")
ggplot(data = known_trans, mapping = aes(x = 'Content', y = Freq, fill = Var1)) + 
  geom_bar(stat = 'identity', position = 'stack',width = 1) + 
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3(labels = myLabel_known)+ 
  ggtitle("Annotated transcript")
dev.off()

known_trans$type <- "Annotate"
novel_trans$type <- "Unannotate"
cage_chromatin <- rbind(known_trans,novel_trans)

pdf("~/Project/mouseDRS/result/plot/1.4.1.cage_chromatin_state.pdf",height = 4,width = 6)
ggplot(data = cage_chromatin, mapping = aes(x = type, y = ratio, fill = Var1)) + 
  geom_bar(stat = 'identity', position = 'stack',width = 1,color = "white") + 
  coord_polar(theta = 'y')+theme_classic()+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        line = element_blank())+
  scale_fill_d3()
dev.off()
