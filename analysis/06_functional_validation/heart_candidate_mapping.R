# Replays the saved key and abundance check for a supplied selection. Selection criteria and primer writer remain open.
# Source: F02:1-3
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript heart_candidate_mapping.R HEART_CANDIDATE_KEYS PROT_ID_MAP HEART_CANDIDATE_QUANT OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
ids <- read.delim(args[1L],stringsAsFactors=FALSE)$protein_id_new
stopifnot(length(ids)>0,!anyNA(ids),!anyDuplicated(ids))
x<-read.csv(args[2L]); cat('protein_map_fields',names(x),'\n'); x$norm<-gsub('[|:]','_',x$protein_id); x<-x[x$protein_id_new%in%ids,]; cat('map_counts',nrow(x),length(unique(x$protein_id_new)),'\n'); q<-readRDS(args[3L]); k<-grep('heart',colnames(q),ignore.case=TRUE,value=TRUE); a<-k[!grepl('^N',k)]; n<-setdiff(k,a); cat('columns',paste(a,collapse=','),paste(n,collapse=','),'\n');
for(i in seq_len(nrow(x))) { j<-match(x$norm[i],rownames(q)); if(is.na(j)) { cat(x$protein_id_new[i],'no match\n'); next }; qa<-as.numeric(q[j,a]); qn<-as.numeric(q[j,n]); cat(x$protein_id_new[i],sum(is.finite(qa)),sum(is.finite(qn)),mean(qa,na.rm=TRUE),mean(qn,na.rm=TRUE),log2(mean(qn,na.rm=TRUE)/mean(qa,na.rm=TRUE)),'\n',sep='\t') }
write.table(x,file.path(out,"Heart_candidate_id_map.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
