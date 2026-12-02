# Within-tissue quintiles and Fisher contrasts with per-tissue BH adjustment. Historical tie handling retained.
# Source: E06:3-42
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
filtered_orf <- readRDS("inputs/ORF_CLASS_V2")
filtered_orf$orfname <- gsub("[|]","_",gsub(":","_",filtered_orf$orfname))
#filtered_orf_sup <- readRDS("inputs/orf_type_v2_sup.RDS")

protExp <- readRDS("inputs/PROT_ARITHMETIC_ABUNDANCE")
protExp <- left_join(protExp,filtered_orf[,c("orfname","classification_v2")],by = c("Var1" = "orfname"))

protExp_sub <- protExp[protExp$classification_v2 != "Canonical" & !is.na(protExp$classification_v2),]
protExp_sub <- protExp_sub %>% group_by(group) %>%
  mutate(
    exp_level = cut(
      Mean,breaks = c(0,quantile(Mean,seq(.2,1,.2))),
      labels = paste0("Level_",1:5)
    )
  )
fisher.res <- plyr::ddply(protExp_sub,"group",function(x){
  dat <- data.frame()
  for (i in sort(unique(as.character(x$exp_level)))) {
    for (j in sort(unique(as.character(x$classification_v2)))) {
      x$class_c <- ifelse(x$classification_v2 == j,j,"other")
      x$class_e <- ifelse(x$exp_level == i,i,"other")
      x$class_c <- factor(x$class_c,levels = c(j,"other"))
      x$class_e <- factor(x$class_e,levels = c(i,"other"))
      fr <- table(x$class_e,x$class_c) %>% fisher.test()
      dat <- rbind(
        dat,
        data.frame(
          exp_level = i,
          protein_type = j,
          OR = fr[["estimate"]][["odds ratio"]],
          pvalue = fr[["p.value"]]
        )
      )
    }
  }
  dat$fdr <- p.adjust(dat$pvalue,method = "fdr")
  return(dat)
})

saveRDS(fisher.res,"outputs/orf_type_expression_enrich_fisher_test.RDS")
