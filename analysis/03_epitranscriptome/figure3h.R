# Archived manuscript branch. Start with the named stored inputs.
args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure3h.R MOD_PATTERN_RDS TPM_CURRENT GROUPS_RDS BIOTYPE_RDS PC_OVERLAP_LIST OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==6L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
mod_dat <- readRDS(args[1L])
TPM <- readRDS(args[2L])
transcript <- TPM[["transcript"]][["L"]]
groupInfo <- readRDS(args[3L])
rownames(transcript) <- substr(transcript$ID,1,regexpr("_",transcript$ID) - 1)
transcript$ID <- NULL
transcript <- t(transcript)[groupInfo$Sample_id,]
rownames(transcript) <- groupInfo$group
transcript <- limma::avereps(transcript)
transcript <- t(transcript)
exp_dat <- reshape2::melt(transcript)
exp_dat$identify <- paste(exp_dat$Var2,exp_dat$Var1)
colnames(exp_dat)[3] <- "transcript"

mod_dat$identify <- paste(mod_dat$group,mod_dat$transcript_id)
mod_dat <- merge(mod_dat,exp_dat[,c("identify","transcript")],by = "identify")
mod_dat$identify <- NULL
mod_dat <- mod_dat %>% filter(transcript > 0)
colnames(mod_dat)[7] <- "tpm"
mod_dat$transcript_id <- mod_dat$transcript_id %>% gsub("-1$","",.) %>% gsub("-2$","",.) %>% gsub("-3$","",.)

transcript_type <- readRDS(args[4L])
transcript_id <- readLines(args[5L])

mod_dat <- mod_dat %>% left_join(transcript_type,by = "transcript_id")
mod_dat$transcript_type <- ifelse(is.na(mod_dat$transcript_type),"Unannotated",mod_dat$transcript_type)
mod_dat$transcript_type <- ifelse(mod_dat$transcript_id %in% transcript_id,"overlap_with_pc",mod_dat$transcript_type)
mod_stat <- table(mod_dat$group,mod_dat$transcript_type,mod_dat$mod_stat) %>% as.data.frame()

noMod <- plyr::ddply(exp_dat,"Var2",function(x){
  x[,1:3] %>% filter(transcript > 0 & !(Var1 %in% mod_dat$transcript_id[mod_dat$group == unique(x$Var2)]))
})
colnames(noMod) <- c("transcript_id","group","tpm")
noMod$transcript_id <- noMod$transcript_id %>% gsub("-1$","",.) %>% gsub("-2$","",.) %>% gsub("-3$","",.)
noMod <- noMod %>% left_join(transcript_type,by = "transcript_id")
noMod$transcript_type <- ifelse(is.na(noMod$transcript_type),"Unannotated",noMod$transcript_type)
noMod$transcript_type <- ifelse(noMod$transcript_id %in% transcript_id,"overlap_with_pc",noMod$transcript_type)
noMod_stat <- table(noMod$group,noMod$transcript_type) %>% as.data.frame()
noMod_stat$Var3 <- "none"
mod_stat <- rbind(
  mod_stat,
  noMod_stat[,colnames(mod_stat)]
)
colnames(mod_stat) <- c("group","transcript_type","mod_type","Freq")
mod_stat$mod_type <- factor(mod_stat$mod_type,levels = c("m6a","m5c","psu","m6a & m5c","m6a & psu","m5c & psu","m6a & m5c & psu","none"))

library(scales)

plot_data <- mod_stat %>%
  complete(group, transcript_type, mod_type, fill = list(Freq = 0)) %>%
  group_by(group, transcript_type) %>%
  mutate(
    total = sum(Freq),
    perc = ifelse(total > 0, Freq / total, 0)
  ) %>%
  ungroup()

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

pdf(file.path(out,"Figure3H.pdf"),height = 10,width = 24)
print(ggplot(plot_data, aes(x = 1, y = perc, fill = mod_type)) +
  geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.2) +
  coord_polar(theta = "y", start = 0) +
  facet_grid(
    rows = vars(transcript_type),
    cols = vars(group),
    switch = "both"
  ) +
  scale_fill_manual(values = mod_colors) +
  theme_void() +
  theme(
    strip.text.x = element_text(angle = 90, vjust = 0.5, margin = margin(1,0,1,0)),
    strip.text.y = element_text(angle = 0, hjust = 0, margin = margin(0,1,0,1)),
    strip.placement = "outside",
    legend.position = "bottom",
    legend.margin = margin(t = -10),
    panel.spacing = unit(0.5, "mm"),
    plot.margin = margin(5, 5, 0, 5)
  ) +
  guides(fill = guide_legend(
    title = "Modification Type",
    nrow = 1,
    keywidth = unit(3, "mm"),
    keyheight = unit(3, "mm"))
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)))
dev.off()
write.table(plot_data,file.path(out,"Figure3H_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
