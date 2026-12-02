args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_heart_membership.R C_AGGREGATE_DIR SAVED_PSI_MEANS EVENT_TRANSCRIPT_ROLES OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('C_AGGREGATE_DIR', 'SAVED_PSI_MEANS', 'EVENT_TRANSCRIPT_ROLES', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)),"h2_core.R"))

manifest <- fread(file.path(args[["C_AGGREGATE_DIR"]],"slice_groups.tsv"))
psi <- readRDS(args[["SAVED_PSI_MEANS"]])
events <- as.data.table(readRDS(args[["EVENT_TRANSCRIPT_ROLES"]]))
roles <- unique(events[,.(event_id=as.character(event_id),transcript_id=as.character(transcript_id),role=as.character(transcript_type))])
stopifnot(!anyDuplicated(roles,by=c('event_id','transcript_id')), !anyDuplicated(rownames(psi)))
t <- "Heart"
tissue_groups <- c(t,paste0(t,"_Neonatal"))
index <- manifest$slice_index[match(tissue_groups,manifest$group)]
stopifnot(!anyNA(index),all(tissue_groups %chin% colnames(psi)))
current <- rbindlist(lapply(index,function(i) readRDS(file.path(args[["C_AGGREGATE_DIR"]],sprintf("C_patterns_%02d.rds",i)))))
all_tests <- membership <- list()
  frames <- list(C=current)
  status <- list()
  for (k in names(frames)) {
    d <- roles[frames[[k]],on=.(event_id,transcript_id)]
    stopifnot(all(is.na(d$role) | d$role %chin% c('black','grey')))
    status_by_group <- d[,.(black=sum(pattern!='none' & role=='black'),grey=sum(pattern!='none' & role=='grey'),positive_unmatched_role=sum(pattern!='none' & is.na(role))),by=.(group,event_id)]
    eligible <- lapply(tissue_groups,function(g) status_by_group[group==g & black>0 & grey==0,event_id])
    status[[k]] <- rbindlist(lapply(1:2,function(i) data.table(event_id=setdiff(eligible[[i]],eligible[[3-i]]),stage=c('Adult','Neonatal')[i])))
    stopifnot(all(status[[k]]$event_id %chin% rownames(psi)),!anyDuplicated(status[[k]]$event_id))
    d <- status[[k]][,`:=`(ase=ase(event_id),adult_PSI=psi[event_id,tissue_groups[1]],neonatal_PSI=psi[event_id,tissue_groups[2]],tissue=t)]
    membership[[paste(t,k)]] <- copy(d)[,branch:=k]
    for (a in ase_types) for (stage_name in c('Adult','Neonatal')) {
      g <- d[ase==a & stage==stage_name]
      all_tests[[length(all_tests)+1L]] <- wilcox_summary(g$adult_PSI,g$neonatal_PSI,exact=NULL,min_n=1L)[,`:=`(branch=k,tissue=t,ase=a,stage=stage_name)]
    }
  }
saveRDS(membership[["Heart C"]],file.path(out,"S18C_Heart_membership.rds"),compress=FALSE)
fwrite(rbindlist(all_tests),file.path(out,"S18C_Heart_tests.tsv"),sep="\t",na="NA")
