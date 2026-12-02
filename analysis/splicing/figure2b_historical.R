args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure2b_historical.R EVENT_IOE EVENT_PSI SAMPLES_XLSX OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('EVENT_IOE', 'EVENT_PSI', 'SAMPLES_XLSX', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
ioe <- read.table(args[["EVENT_IOE"]],
                  header = T,sep = "\t",quote = "",check.names = F)

transcript <- strsplit(ioe$alternative_transcripts,",")
transcript_stat <- lapply(transcript, function(x){
  data.frame(anno = length(grep("^ENSMUST",x)),unanno = (length(x) - length(grep("^ENSMUST",x))))
}) %>% bind_rows()
transcript_stat <- cbind(ioe[,"event_id",drop = F],transcript_stat)
transcript_stat$group <- ifelse(transcript_stat$unanno == 0,"Annotated","Novel")
transcript_stat$group <- ifelse(transcript_stat$anno != 0 & transcript_stat$group == "Novel",
                                "Mix",transcript_stat$group)

psi <- read.table(args[["EVENT_PSI"]],
                  header = T,sep = "\t",quote = "",check.names = F)
psi[is.na(psi)] <- 0
group <- openxlsx::read.xlsx(args[["SAMPLES_XLSX"]])
group$group <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)

tissue_stat <- plyr::ddply(group,"group",function(x){
  rowSums(psi[,x$Sample_id] > 0)
})
rownames(tissue_stat) <- tissue_stat$group
tissue_stat$group <- NULL

tissue_stat <- apply(tissue_stat, 1, function(x){
  names(x[x>1])
})
tissue_stat <- lapply(tissue_stat, function(x){
  transcript_stat[transcript_stat$event_id %in% x,]
})
for (i in names(tissue_stat)) {
  tissue_stat[[i]]$tissue <- i
}
tissue_stat <- bind_rows(tissue_stat)
asType <- table(tissue_stat$tissue[grep("chr",tissue_stat$event_id)],
                tissue_stat$group[grep("chr",tissue_stat$event_id)]) %>%
  as.data.frame()

asType$Var2 <- factor(asType$Var2,levels = c("Annotated","Novel","Mix"))

asType <- asType %>% group_by(Var1) %>% mutate(ratio = Freq / sum(Freq))

write.csv(asType,file.path(out,"Figure2B_historical.csv"),row.names = F,quote = F)

pdf(file.path(out,"Figure2B_historical.pdf"),height = 6,width = 14)
ggplot(asType,aes(x = Var1, y = ratio))+
  geom_bar(aes(fill = Var2),stat = "identity",
           position = position_dodge2(preserve = 'single'))+
  geom_text(aes(label=Freq),size=4,vjust=-0.5,position = position_dodge2(0.9))+
  theme_classic() + theme(axis.text.x = element_text(angle = 45,hjust = 1)) +
  xlab(NULL) + ylab("ASE Ratio")
dev.off()
