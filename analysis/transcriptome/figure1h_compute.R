# Historical annotated shared ID Spearman: TPM >=1 in >=3 samples in both platforms, both >k in each plotted sample.
# Source: A01:127-171
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript figure1h_compute.R TPM_CURRENT META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(Hmisc))
TPM <- readRDS(args[1L])

TPM[["transcript"]][["L"]]$ID <- substr(TPM[["transcript"]][["L"]]$ID,1,
                                        regexpr("_",TPM[["transcript"]][["L"]]$ID) - 1)
TPM <- lapply(TPM,function(x){
  lapply(x, function(xx){
    xx[rowSums(xx[,2:71] >= 1) >= 3,]
  })
})
group <- openxlsx::read.xlsx(args[2L])

correlation <- list()
for (i in names(TPM)) {
  corSum <- data.frame()
  for (j in group$Sample_id) {
    Exp <- merge(TPM[[i]][["S"]][,c("ID",j)],TPM[[i]][["L"]][,c("ID",j)],by = "ID")
    names(Exp)[2:3] <- c("short","long")
    Exp <- Exp[grep("^ENSMU",Exp$ID),]
    cors <- c()
    pval <- c()
    for (k in c(0,1,3,5)) {
      Exp_sub <- filter(Exp,short > k & long > k)
      summa <- rcorr(as.matrix(Exp_sub[,2:3]),type = "spearman")
      cors <- c(cors,summa[["r"]][1,2])
      pval <- c(pval,summa[["P"]][1,2])
    }
    corSum <- rbind(corSum,c(cors,pval))
    names(corSum) <- c("cor0","cor1","cor3","cor5","pval0","pval1","pval3","pval5")
  }
  rownames(corSum) <- group$Sample_id
  correlation[[i]] <- corSum
}
saveRDS(correlation,file.path(out,"correlation.RDS"))
