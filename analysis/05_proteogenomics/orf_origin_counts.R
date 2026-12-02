# Use historical representative master membership and coordinate class; excludes 77 Canonical records in the 5,050 displayed rows.
# Source: E02:751-792
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript orf_origin_counts.R ORF_CLASS_V2 PROT_QUANT_GROUPS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
filtered_orf <- readRDS(args[1L])
filtered_orf$orfname <- gsub("[|]","_",gsub(":","_",filtered_orf$orfname))

quant_mat <- readRDS(args[2L])


plot_df = as.data.frame(table(filtered_orf$classification_v2[filtered_orf$orfname %in% rownames(quant_mat)]))
colnames(plot_df) = c('Type','Num')
length(grep("^sp_",rownames(quant_mat)))
plot_df$Group = 'Recognized protein'
bar <- ggplot(plot_df,aes(Group,Num,fill = Type))+
  geom_bar(stat = 'identity')+
  scale_fill_brewer(palette = "Set3")+
  theme_classic()
ggsave(file.path(out,"orf_type_recognized_protein.pdf"),plot=bar,width = 3,height = 6)

plot_df <- plot_df[plot_df$Type != "Canonical",] %>%
  group_by(Group, Type) %>%
  summarise(Num = sum(Num)) %>%
  ungroup() %>%
  mutate(Percentage = Num / sum(Num) * 100)

plot_df <- plot_df %>%
  mutate(Legend = paste(Type, ": ", Num, " (", round(Percentage, 1), "%)", sep = ""))

pie <- ggplot(plot_df, aes(x = "", y = Num, fill = Legend)) +
  geom_bar(stat = 'identity', width = 1) +
  coord_polar(theta = "y") +
  scale_fill_brewer(palette = "Set3") +
  theme_void() +  # 使图形背景简洁
  facet_wrap(~ Group) +  # 按 Group 分面绘制多个饼图
  labs(fill = "Type")
ggsave(file.path(out,"orf_type_pie_recognized_protein.pdf"),plot=pie,width = 6,height = 6)
write.table(plot_df,file.path(out,"F5C_origin_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
