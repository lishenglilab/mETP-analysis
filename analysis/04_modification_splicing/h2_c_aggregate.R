args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript h2_c_aggregate.R C_SLICE_DIR OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('C_SLICE_DIR', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)),"h2_core.R"))

manifest <- fread(file.path(args[["C_SLICE_DIR"]],"slice_groups.tsv"))
stopifnot(nrow(manifest)==21L, identical(manifest$slice_index,1:21), !anyDuplicated(manifest$group))
single <- pooled <- vector("list",nrow(manifest))
for (i in manifest$slice_index) {
  pieces <- lapply(chemistries,function(ch) readRDS(file.path(args[["C_SLICE_DIR"]],sprintf("C_%s_%02d.rds",ch,i))))
  stopifnot(all(vapply(pieces,function(p) nrow(p)>0 && all(p$group==manifest$group[i]),logical(1))))
  single[[i]] <- rbindlist(Map(from_expression,pieces,chemistries))
  combined <- combine(pieces)
  saveRDS(combined,file.path(out,sprintf("C_patterns_%02d.rds",i)),compress=FALSE)
  pooled[[i]] <- compute_ratios(combined,"pattern")
}
single <- rbindlist(single)
stopifnot(nrow(single)==1442195L)
saveRDS(single[,branch:="C"],file.path(out,"Figure4C_C_plot_data.rds"),compress=FALSE)
saveRDS(rbindlist(pooled)[,branch:="C"],file.path(out,"Figure4F_C_plot_data.rds"),compress=FALSE)
file.copy(file.path(args[["C_SLICE_DIR"]],"slice_groups.tsv"),out)
