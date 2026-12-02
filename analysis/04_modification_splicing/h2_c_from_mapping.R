args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_c_from_mapping.R MAPPING_RDS EVENT_ROLE_BED ELIGIBILITY_PSI H2_TPM H2_SAMPLE_GROUPS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 6L) stop("See --help")
names(args) <- c('MAPPING_RDS', 'EVENT_ROLE_BED', 'ELIGIBILITY_PSI', 'H2_TPM', 'H2_SAMPLE_GROUPS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)),"h2_core.R"))

ids <- as.data.table(readRDS(args[["H2_SAMPLE_GROUPS"]]))[,.(sample_id=as.character(Sample_id),group=as.character(group))]
stopifnot(!anyNA(ids), uniqueN(ids$group)==21L)
stopifnot(!anyDuplicated(ids$sample_id), nrow(ids)==70L)
groups <- split(ids$sample_id,ids$group)
chemistries <- c('m6a','m5c','psu')
read_psi <- function(path, missing_header=FALSE) {
  if (missing_header) {
    header <- strsplit(readLines(path,n=1L),'\t',fixed=TRUE)[[1L]]
    z <- fread(path,skip=1L,header=FALSE,sep='\t',na.strings=c('nan','NaN','NA'),col.names=c('event_id',header))
  } else z <- fread(path,sep='\t',na.strings=c('nan','NaN','NA'))
  stopifnot(!anyDuplicated(names(z)),!anyDuplicated(z$event_id),setequal(names(z)[-1],ids$sample_id))
  z
}
psi_a <- read_psi(args[["ELIGIBILITY_PSI"]],TRUE)
psi_mask <- lapply(groups, function(samples) {
  a <- as.matrix(psi_a[, ..samples])
  support <- rowSums(is.finite(a) & a > 0)
  psi_a$event_id[support == max(support) & support > 0]
})
rm(psi_a); gc()
expr <- as.data.table(readRDS(args[["H2_TPM"]])$transcript$L)
stopifnot(setequal(setdiff(names(expr),'ID'),ids$sample_id))
expr[,ID:=substr(ID,1L,regexpr('_',ID,fixed=TRUE)-1L)]
stopifnot(!anyDuplicated(expr$ID),all(nzchar(expr$ID)))
tpm <- lapply(groups,function(samples) data.table(transcript_id=expr$ID,tpm=rowMeans(as.matrix(expr[,..samples]))))
rm(expr); gc()
structure <- fread(args[["EVENT_ROLE_BED"]],select=c(1,4),col.names=c('transcript_id','event_role'))
structure[, exon_type:=sub('^.*\\(([^()]*)\\)$','\\1',event_role)]
structure[, event_id:=sub('\\([^()]*\\)$','',event_role)]
stopifnot(all(structure$event_id!=structure$event_role))
structure[,event_role:=NULL]
setkey(structure,event_id)

raw <- readRDS(args[["MAPPING_RDS"]])
mean_key <- c('event_id','exon_type','transcript_id','mod_id')
composition <- c('event_id','transcript_id')
retain <- c('group','event_id','transcript_id','mod_id','fraction','tpm')
stopifnot(setequal(names(raw),chemistries))
for (chem in chemistries) {
  z <- as.data.table(raw[[chem]]); raw[[chem]] <- NULL
  for (n in c('event_id','exon_type','transcript_id','mod_id','sample_id')) {
    if (is.factor(z[[n]])) set(z,j=n,value=as.character(z[[n]]))
  }
  z[,group:=ids$group[match(sample_id,ids$sample_id)]]
  stopifnot(!anyNA(z$group), !any(grepl('\\([^)]+\\)$',z$event_id)), all(endsWith(z$mod_id,chem)))
  indices <- split(seq_len(nrow(z)), z$group)
  for (g in names(groups)) {
    x <- z[indices[[g]]]
    stopifnot(nrow(x)>0L, all(x$sample_id %chin% groups[[g]]))
    event_support <- unique(x[,.(sample_id,event_id,exon_type)])[, .N,by=.(event_id,exon_type)]
    site_support <- unique(x[,.(sample_id,mod_id)])[, .N,by=mod_id]
    y <- x[event_support[N==max(N),.(event_id,exon_type)],on=.(event_id,exon_type),nomatch=0L]
    y <- y[mod_id %chin% site_support[N==max(N),mod_id]]
    mean <- y[,.(fraction=mean(fraction),joint_samples=uniqueN(sample_id)),by=mean_key]
    pm <- mean[event_id %chin% psi_mask[[g]]]
    # L100 reload leaves event_id unsuffixed, just as in the BED complement.
    mapped <- unique(x[,..composition]); present <- unique(pm[,..composition]);
    bed <- structure[.(unique(pm$event_id)),nomatch=0L]
    complement <- bed[!present,on=composition]
    background <- complement[!mapped,on=composition]
    stopifnot(nrow(background[mapped,on=composition,nomatch=0L])==0L)
    background[,`:=`(mod_id='none',fraction=0)]
    tm <- tpm[[g]]
    joined <- tm[rbindlist(list(pm[,c(mean_key,'fraction'),with=FALSE],background),use.names=TRUE),on='transcript_id',nomatch=0L]
    stopifnot(!any(!is.finite(joined$tpm)),!any(joined$tpm<0),!anyNA(joined$fraction))
    joined[,group:=g]
    jc <- joined[mod_id=='none'|fraction>0.5]
    saveRDS(jc[,..retain], file.path(out,sprintf("C_%s_%02d.rds",chem,match(g,names(groups)))),compress=FALSE)
  }
  rm(z,x); gc()
}
write.table(data.frame(slice_index=seq_along(groups),group=names(groups)),file.path(out,"slice_groups.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
