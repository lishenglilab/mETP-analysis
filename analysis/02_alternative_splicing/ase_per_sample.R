# Actual per-sample number of positive-PSI events and genes with detectable events; final panel not verified.
# Source: B17:128-155
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript ase_per_sample.R CT-PSI META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
psi <- read.table(args[1L],
                  header = T,sep = "\t",quote = "",check.names = F)
psi[is.na(psi)] <- 0
group <- openxlsx::read.xlsx(args[2L])
group$group <- ifelse(group$Gender == "Neonatal",paste0(group$Organ_name,"_",group$Gender),group$Organ_name)

asStat <- apply(psi, 2, function(x){
  x <- x[x > 0]
  return(
    c(
      geneNum = length(unique(substr(names(x),1,regexpr(";",names(x)) - 1))),
      AS_Num = length(names(x))
    )
  )
})

asStat <- cbind(Sample_id = colnames(asStat),as.data.frame(t(asStat)))
asStat <- left_join(asStat,group[,c("Sample_id","group")], by = "Sample_id")

color <- c("#C5B0D5FF","#FF7F0EFF","#2CA02CFF","#17BECFFF","#1F77B4FF","#4500ACFF","#FFBB78FF","#C6C0FFFF",
           "#D62728FF","#7F7F7FFF","#2600D1FF","#BCBD22FF","#8787FFFF","#8C564BFF","#AEC7E8FF","#9467BDFF",
           "#98DF8AFF","#6B58EEFF","#FF9896FF","#C49C94FF","#E377C2FF")

pdf(file.path(out,"alternativeSplicingDensity.pdf"),height = 6,width = 9)
print(ggplot(asStat,aes(x = geneNum / 10000, y = AS_Num / 10000, color = group)) +
  geom_point(size = 3) + scale_color_manual(values = color) +
  theme_classic())
dev.off()
write.table(asStat,file.path(out,"ASE_per_sample.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
