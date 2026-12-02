args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure7d.R PD_TISSUE_QUANT OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('PD_TISSUE_QUANT', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
quant <- readRDS(args[["PD_TISSUE_QUANT"]])
quant_mat <- quant %>%
  as.matrix() %>%
  reshape2::melt() %>%
  na.omit()
quant_mat$group <- substring(quant_mat$Var2,3) %>%
  Hmisc::capitalize() %>%
  gsub("_"," ",.) %>%
  gsub("marrow","Marrow",.)
quant_mat$group[grep("^N",quant_mat$Var2)] <- paste0(quant_mat$group[grep("^N",quant_mat$Var2)],"_Neonatal")
quant_mat_mean <- quant_mat %>% group_by(group,Var1) %>% summarise(Geo_Mean=log2(exp(mean(log(value)))))
quant_mat_mean <- reshape2::acast(quant_mat_mean,Var1 ~ group,value.var = "Geo_Mean")

prot_stat <- apply(quant_mat_mean, 2, function(x){
  prot_id <- names(x[!is.na(x)])
  return(
    data.frame(
      annotated = length(prot_id[grep("^sp",prot_id)]),
      unannotated = length(prot_id[grep("^lcl",prot_id)])
    )
  )
})
for (i in names(prot_stat)) {
  rownames(prot_stat[[i]]) <- i
}
prot_stat <- bind_rows(prot_stat)
prot_stat <- reshape2::melt(as.matrix(prot_stat))
prot_stat <- prot_stat %>% group_by(Var1) %>% arrange(desc(Var2)) %>% mutate(loc = cumsum(value))
id_level <- prot_stat %>% group_by(Var1) %>% summarise(tot_prot = sum(value)) %>% arrange(tot_prot)
prot_stat$Var1 <- factor(prot_stat$Var1,levels = id_level$Var1)
pdf(file.path(out,"Figure7D.pdf"),height = 12,width = 12)
ggplot(prot_stat, aes(x = Var1, y = value, fill = Var2)) +
  geom_col(position = "stack", width = 1,color = "white") +
  coord_polar(theta = "x", start = 0) +
  geom_text(aes(y = loc, label = value)) +
  scale_fill_manual(values = c("annotated" = "red", "unannotated" = "blue")) +
  theme_minimal() +
  theme(
    panel.background = element_blank(),
    panel.grid.major = element_line(colour = "grey80", size = 0.25),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
    axis.title = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank()
  )
dev.off()
