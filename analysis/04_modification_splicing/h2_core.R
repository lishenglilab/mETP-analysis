suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
ase <- function(e) sub('^[^;]+;([A-Z0-9]{2}):.*','\\1',e)
# Use base R sum per group as in the historical summarise calls.
options(datatable.optimize=1L)
patterns <- c('none','m6a','m5c','m6a & m5c','psu','m6a & psu','m5c & psu','m6a & m5c & psu')
chemistries <- c('m6a','m5c','psu')
plot_patterns <- patterns[c(2L,3L,5L,4L,6:8)]
ase_types <- c('A3','A5','AF','AL','MX','RI','SE')
expr_keys <- c('group','event_id','transcript_id')
compute_ratios <- function(d, category) {
  setorder(d,group,event_id,transcript_id)
  h <- d[,.(arm_tpm=sum(tpm),transcripts=.N),by=c('group','event_id',category)]
  setorderv(h,c('group','event_id',category))
  h[,denominator:=sum(arm_tpm),by=.(group,event_id)]
  h[,ratio:=fifelse(denominator==0,0,arm_tpm/denominator)]
  stopifnot(all(h$ratio>=0&h$ratio<=1),all(h[,abs(sum(ratio)-as.integer(first(denominator)>0))<1e-12,by=.(group,event_id)]$V1))
  h[,ase:=ase(event_id)]
  h
}
from_expression <- function(d,chem) {
  t <- d[,.(tpm=first(tpm),unique_tpm=uniqueN(tpm),arm=if(any(mod_id!='none')) chem else 'none'),by=expr_keys]
  stopifnot(all(t$unique_tpm==1L))
  compute_ratios(t,'arm')[,chemistry:=chem]
}
combine <- function(pieces) {
  pieces <- Map(function(chem,d) d[,.(any_mod=any(mod_id!='none'),any_none=any(mod_id=='none'),tpm=first(tpm),unique_tpm=uniqueN(tpm)),by=expr_keys][,chemistry:=chem],chemistries,pieces)
  z <- rbindlist(pieces)
  stopifnot(all(z$unique_tpm==1L))
  ans <- z[,.(tpm=first(tpm),unique_tpm=uniqueN(tpm),code=sum(c(m6a=1L,m5c=2L,psu=4L)[chemistry]*any_mod),none_source=sum(any_none)),by=expr_keys]
  stopifnot(all(ans$unique_tpm==1L),all(ans$code>0|ans$none_source>0))
  ans[,pattern:=patterns[code+1L]]
}
wilcox_summary <- function(a,b,exact=FALSE,min_n=2L) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  q <- function(x,p) if(length(x)) as.numeric(quantile(x,p)) else NA_real_
  result <- if(min(length(a),length(b))>=min_n) suppressWarnings(wilcox.test(a,b,exact=exact)) else NULL
  p <- if(is.null(result)) NA_real_ else result$p.value
  data.table(n1=length(a),n2=length(b),q1_1=q(a,.25),median1=q(a,.5),q3_1=q(a,.75),q1_2=q(b,.25),median2=q(b,.5),q3_2=q(b,.75),median_difference=q(a,.5)-q(b,.5),rank_biserial=if(is.null(result)) NA_real_ else 2*as.numeric(result$statistic)/(as.double(length(a))*length(b))-1,p=p,underflow=is.finite(p)&p==0)
}
