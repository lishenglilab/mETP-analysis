args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure4g_liver.R SAVED_PSI_MEANS LIVER_PATTERNS EVENT_TRANSCRIPT_ROLES OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('SAVED_PSI_MEANS', 'LIVER_PATTERNS', 'EVENT_TRANSCRIPT_ROLES', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
psi_mean <- readRDS(args[["SAVED_PSI_MEANS"]])
em_dat <- readRDS(args[["LIVER_PATTERNS"]])
em_dat$label <- paste(em_dat$event_id,em_dat$transcript_id)
event <- readRDS(args[["EVENT_TRANSCRIPT_ROLES"]])
event$label <- paste(event$event_id,event$transcript_id)
em_dat <- left_join(em_dat,event[,c("label","transcript_type")],by = "label")

tissues <- "Liver"
em_dat_sub <- list()
for (i in tissues) {
  em_dat_sub[[i]] <- em_dat[grep(i,em_dat$group),]
}


em_stat <- lapply(em_dat_sub, function(x){
  x %>% group_by(group,event_id) %>%
    summarise(
      black = sum(mod_stat != "none" & transcript_type == "black"),
      grey = sum(mod_stat != "none" & transcript_type == "grey")
    ) %>%
    {.$group <- .$group %>% substring(regexpr("_",.) + 1) %>% ifelse(.=="Neonatal",.,"Adult");.} %>%
    mutate(stat = ifelse(black > 0 & grey == 0,1,0)) %>%
    reshape2::dcast(event_id ~ group,value.var = "stat")
})
em_stat_sub <- lapply(em_stat, function(x){
  x$Adult[is.na(x$Adult)] <- 0
  x$Neonatal[is.na(x$Neonatal)] <- 0
  x <- x %>% filter(!((Adult == 0 & Neonatal == 0)|(Adult != 0 & Neonatal != 0)))
  return(x)
})
compaire <- list(c("Adult","Neonatal"))
pdf(file.path(out,"Figure4G_Liver.pdf"),height = 20,width = 18)
p <- list()
for (i in names(em_stat_sub)) {
  psi_tissue <- data.frame()
  for (j in c("Adult","Neonatal")) {
    event_id <- em_stat_sub[[i]]$event_id[em_stat_sub[[i]][[j]] > 0]
    psi_sub <- reshape2::melt(psi_mean[event_id,grep(i,colnames(psi_mean))])
    psi_sub$Var2 <- substring(psi_sub$Var2,regexpr("_",psi_sub$Var2) + 1)
    psi_sub$Var2 <- ifelse(psi_sub$Var2 =="Neonatal",psi_sub$Var2,"Adult")
    psi_sub$AS_type <- substr(psi_sub$Var1,regexpr(";",psi_sub$Var1) + 1,regexpr(";",psi_sub$Var1) + 2)
    psi_sub$group <- j
    psi_tissue <- rbind(
      psi_tissue,psi_sub
    )
  }
  p[[i]] <- ggplot(psi_tissue,aes(x = Var2,y = value,fill = Var2)) +
    geom_boxplot(outlier.shape = NA) +
    xlab(NULL) + ylab("psi") +
    theme_classic() +
    scale_fill_manual(values = c("red","blue")) +
    facet_grid(vars(AS_type),vars(group)) +
    ggsignif::geom_signif(data=dplyr::filter(psi_tissue, AS_type!="SE"),
                           comparisons=compaire, test="wilcox.test") +
    ggsignif::geom_signif(data=data.frame(AS_type="SE",group=c("Adult","Neonatal"),
                           xmin="Adult",xmax="Neonatal",
                           annotations=c("P = 5.9E-08","P < 2.22E-16"),y_position=1.08),
                           aes(xmin=xmin,xmax=xmax,annotations=annotations,y_position=y_position),
                           inherit.aes=FALSE,manual=TRUE) +
    ggtitle(i) +
    theme(legend.position = "none")
}
p <- ggpubr::ggarrange(plotlist = p,nrow = 1)
print(p)
dev.off()
