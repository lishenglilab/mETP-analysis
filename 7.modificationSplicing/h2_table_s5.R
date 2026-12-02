args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_table_s5.R F4F_RATIO_RDS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('F4F_RATIO_RDS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)),"h2_core.R"))

combined <- as.data.table(readRDS(args[["F4F_RATIO_RDS"]]))
stopifnot(all(c("branch","ase","pattern","ratio") %in% names(combined)), any(combined$branch=="C"))
combined <- combined[branch=="C"]
s5 <- list()
for(a in ase_types) {
  d <- combined[ase==a]
  for(focal_pattern in plot_patterns) {
    groups <- list(d[pattern==focal_pattern,ratio],d[!pattern %chin% c(focal_pattern,'none'),ratio],d[pattern=='none',ratio]); labels <- c(focal_pattern,'other_pattern','none')
    for(pair in list(c(1L,2L),c(1L,3L),c(2L,3L))) {
      s5[[length(s5)+1L]] <- wilcox_summary(groups[[pair[1]]],groups[[pair[2]]])[,`:=`(event_type=a,mod_stat=focal_pattern,group1=labels[pair[1]],group2=labels[pair[2]])]
    }
  }
}
st <- rbindlist(s5)
stopifnot(nrow(st)==147L,!anyDuplicated(st,by=c('event_type','mod_stat','group1','group2')))
st[,FDR:=p.adjust(p,'BH')]
st[,sig:=as.character(cut(FDR,breaks=c(-Inf,.001,.01,.05,1),labels=c('***','**','*','ns')))]

stopifnot(sum(st$FDR<=.05)==137L)
st <- st[,.(event_type,mod_stat,group1,group2,n_group1=n1,n_group2=n2,p_value=p,FDR,sig)]
fwrite(st,file.path(out,"Supplementary_Table_S5.csv"),na="NA")
