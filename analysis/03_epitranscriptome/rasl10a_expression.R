# Rasl10a means are not substituted for the historical plotted tissue sums. Plot source and exact frozen membership separate.
# Source: D03:17-18, D03:35-89
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript rasl10a_expression.R F3H_PATTERN METP_TRANSCRIPT_IDS H2_TPM H2_GROUPS CT-GTF OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==6L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
isoforms <- as.data.frame(rtracklayer::import(args[5L]))
mod_dat <- readRDS(args[1L])
mod_dat$label <- paste(mod_dat$group,mod_dat$transcript_id)
transcript_id <- read.csv(args[2L])
TPM <- readRDS(args[3L])
groupInfo <- readRDS(args[4L])

exp <- TPM[["transcript"]][["L"]]
exp$ID <- substr(exp$ID,1,regexpr("_",exp$ID) - 1)

c("ENSMUSG00000097652.3","ENSMUSG00000003872.10","ENSMUSG00000027016.18")
genes <- c("ENSMUSG00000034209.5")
transcript <- unique(isoforms$transcript_id[isoforms$gene_id == genes])
select_transcript <- "ENSMUST00000037218.2"

exp_dat <- reshape2::melt(exp[exp$ID %in% transcript,],id.vars = "ID")
exp_dat <- left_join(exp_dat,groupInfo[,c("Sample_id","group")],by = c("variable" = "Sample_id"))
exp_dat$ID <- exp_dat$ID %>% gsub("-1$","",.) %>% gsub("-2$","",.) %>% gsub("-3$","",.)

exp_dat <- exp_dat %>% group_by(group,ID) %>% summarise(tpm = sum(value))
exp_dat$label <- paste(exp_dat$group,exp_dat$ID)
exp_dat <- left_join(exp_dat,mod_dat[,c("label","mod_stat")],by = "label")
exp_dat$label <- NULL
exp_dat$mod_stat[is.na(exp_dat$mod_stat)] <- "none"
exp_dat <- exp_dat %>% group_by(group) %>% mutate(ratio = (tpm / sum(tpm)))
exp_dat$ratio[is.na(exp_dat$ratio)] <- 0
exp_dat <- plyr::ddply(exp_dat,"group",function(x)x[order(x$ratio,decreasing = T),])
exp_dat <- left_join(exp_dat,transcript_id,by = c("ID" = "transcript_id"))
exp_dat$mod_stat <- factor(exp_dat$mod_stat,levels = c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu","none"))
mod_colors <- c(
  "m6a" = "#E41A1C",
  "m5c" = "#377EB8",
  "psu" = "#4DAF4A",
  "m6a & m5c" = "#984EA3",
  "m6a & psu" = "#FF7F00",
  "m5c & psu" = "#FFFF33",
  "m6a & m5c & psu" = "#A65628",
  "none" = "grey"
)

pdf(file.path(out,"co_modification_transcript_example.pdf"),height = 4,width = 8)
print(ggplot(exp_dat,aes(x = group,y = transcript_id_new,color = mod_stat,size = ratio)) +
  geom_point() + theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(values = mod_colors) +
  ggtitle("Rasl10a"))
print(ggplot(exp_dat,aes(x = group,y = transcript_id_new,color = mod_stat,size = tpm)) +
  geom_point() + theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(values = mod_colors) +
  ggtitle("Rasl10a"))
dev.off()
write.table(exp_dat,file.path(out,"Rasl10a_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
