# MA replaces zero by 1 and fills missing display FC. Bar counts use stored FC only, strict >1 or <-1. No new inference.
# Source: E05:355-361, E05:385-456
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_stage_abundance.R PEP_INFO_HISTORICAL PROT_ID_MAP PROT_DEP_HISTORICAL OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
pepInfo <- readRDS(args[1L])
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)
prot_id_new <- read.csv(args[2L])

protein_id <- c("lcl_ENSMUST00000182528.2_645_762","lcl_ENSMUST00000179088.3_532_670","lcl_ENSMUST00000120677.2_0_168",
                "lcl_6dea9654-ec17-4a54-b222-75a13db41da5_894_1095","lcl_ENSMUST00000215683.2_868_1117",
                "lcl_ENSMUST00000120059.2_0_588","lcl_cdc55a02-f2f4-4353-85d7-507c682da1cd_1_1417")
dep <- readRDS(args[3L])
pdf(file.path(out,"DEP_Adult_vs_Neonatal_MA_Plot.pdf"),height = 6,width = 8)
for (i in names(dep)) {
  dep_sub <- dep[[i]][-grep("^sp",rownames(dep[[i]])),]
  dep_sub$protein <- rownames(dep_sub)
  dep_sub$Adult <- ifelse(dep_sub$Adult == 0,1,dep_sub$Adult)
  dep_sub$Neonatal <- ifelse(dep_sub$Neonatal == 0,1,dep_sub$Neonatal)
  dep_sub$log2_FC <- ifelse(is.na(dep_sub$log2_FC),log2(dep_sub$Adult/dep_sub$Neonatal),dep_sub$log2_FC)
  dep_sub <- left_join(dep_sub,pepInfo[,c("pepID","ini_codon")],by = c("protein" = "pepID"))
  dep_sub <- left_join(dep_sub,prot_id_new[,c("protein_id_new","protein_id")],by = c("protein" = "protein_id"))
  if (i == "heart") {
    for_label <- dep_sub %>% filter(protein %in% protein_id)
    p <- ggplot(dep_sub,aes(x = (log2(Adult) + log2(Neonatal))/2,y = log2_FC)) +
      geom_point(aes(color = ini_codon)) +
      geom_point(
        aes(x = (log2(Adult) + log2(Neonatal))/2,
            y = log2_FC),
        data = for_label,
        shape = 1,size = 2
      ) +
      ggrepel::geom_text_repel(
        aes(x = (log2(Adult) + log2(Neonatal))/2,
            y = log2_FC,
            label = protein_id_new),
        data = for_label,
        color="black",size=5
      ) +
      theme_classic() +
      ggtitle(i)
    print(p)
  } else {
    p <- ggplot(dep_sub,aes(x = (log2(Adult) + log2(Neonatal))/2,y = log2_FC)) +
      geom_point(aes(color = ini_codon)) +
      theme_classic() +
      ggtitle(i)
    print(p)
  }
}
dev.off()

dep <- readRDS(args[3L])
dep_num <- lapply(dep, function(x){
  x[-grep("^sp",rownames(x)),] %>% mutate(
    label = case_when(
      log2_FC > 1 ~ "Adult",
      log2_FC < -1 ~ "Neonatal",
      TRUE ~ NA
    )
  ) %>% .$label %>% table %>% as.data.frame()
})
for (i in names(dep_num)) {
  colnames(dep_num[[i]])[1] <- "sig"
  dep_num[[i]]$tissue <- i
}
dep_num <- bind_rows(dep_num)

pdf(file.path(out,"DEPnumberUnannotatedBarplot.pdf"),height = 6,width = 10)
print(ggplot(dep_num,aes(x=tissue,y=Freq,fill=sig))+
  geom_bar(stat = 'identity',
           position = 'dodge', #使用position=position_dodge(width=0.9),可使组内柱子间隔,自行试一下。
           width = 0.8,      #设置柱子宽度,使变量之间分开
           color='black')+
  geom_text(aes(label=Freq),size=4,
            position = position_dodge(width = 0.8), #相应的注释宽度也调整
            vjust=-0.3)+    #调节注释高度
  labs(x=NULL,y="protein number") +
  scale_fill_manual(values = c("red","blue")) +
  theme_classic(base_size = 18)+
  theme(axis.text = element_text(colour = 'black')))
dev.off()
write.table(dep_num,file.path(out,"F5I_stage_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
