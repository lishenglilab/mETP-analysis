args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript s5c_export.R CALLS CHECKPOINT OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 3L) stop("See --help")
names(args) <- c('CALLS', 'CHECKPOINT', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
outfile <- file.path(out,"S5C_dominant_transcript_calls.tsv")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
prior <- fread(args[["CALLS"]])
src <- setDT(readRDS(args[["CHECKPOINT"]])$ont_long)
stopifnot(identical(names(prior),c('gene_id','sample_id','top_transcript','top_tpm')), !anyDuplicated(prior,by=c('sample_id','gene_id')))
corrected <- copy(prior)
stats <- lapply(sort(unique(prior$sample_id)),function(s) {
  idx <- which(prior$sample_id==s)
  a <- src[sample_id==s,.(gene_id,transcript_id,tpm)]
  stopifnot(!anyDuplicated(a,by=c('gene_id','transcript_id')))
  j <- a[prior[idx],on=.(gene_id,transcript_id=top_transcript),.(tpm)]$tpm
  stopifnot(length(j)==length(idx),all(is.finite(j)),all(j>=.1))
  set(corrected,i=idx,j='top_tpm',value=j)
  old <- prior$top_tpm[idx]
  data.table(sample_id=s,rows=length(idx),mismatch_gt_1e12=sum(abs(j-old)>1e-12),old_below_point1=sum(old<.1),corrected_below_point1=sum(j<.1),max_abs_difference=max(abs(j-old)),min_corrected=min(j))
})
stopifnot(nrow(corrected)==2050063L,identical(corrected[,1:3],prior[,1:3]))
if (!is.null(outfile)) {
  tmp <- tempfile(pattern='.S5C_corrected_',tmpdir=dirname(outfile))
  fwrite(corrected,tmp,sep='\t')
  roundtrip <- fread(tmp)
  stopifnot(identical(roundtrip[,1:3],prior[,1:3]), isTRUE(all.equal(roundtrip$top_tpm,corrected$top_tpm,tolerance=1e-14)))
  # A hard link fails if the destination exists and publishes the fully checked file atomically.
  stopifnot(file.link(tmp,outfile))
  unlink(tmp)
}
fwrite(rbindlist(stats),'',sep='\t')
