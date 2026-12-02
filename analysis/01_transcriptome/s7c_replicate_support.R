args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript s7c_replicate_support.R RT_RDS TPM_CURRENT TPM_GROUPS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(args[1:3])), !file.exists(args[4L]))
rt <- readRDS(args[1L])
tpm <- readRDS(args[2L])$transcript$L
meta <- readRDS(args[3L])
ids <- sub("_.*$", "", tpm$ID)
stopifnot(!anyDuplicated(ids), !anyDuplicated(rt$transcriptID), !anyDuplicated(meta$Sample_id),
          setequal(meta$Sample_id, setdiff(names(tpm), "ID")))
groups <- split(meta$Sample_id, meta$group)
selected <- rt[rt$Specificity_Score > 1 & rt$Ratio > 2 & !grepl("^ENSMU", rt$transcriptID), ]
stopifnot(all(selected$Tissue_Type %in% names(groups)), all(selected$transcriptID %in% ids))
summary <- do.call(rbind, lapply(names(groups), function(g) {
  index <- match(selected$transcriptID[selected$Tissue_Type == g], ids)
  support <- rowSums(tpm[index, groups[[g]], drop=FALSE] >= 0.1)
  n <- length(index)
  detected <- sum(support >= 2L)
  data.frame(tissue=g, replicate_count=length(groups[[g]]), selected=n,
             detected_at_least_twice=detected, fraction=if (n) detected/n else NA_real_)
}))
stopifnot(dir.create(args[4L], recursive=TRUE))
write.table(summary, file.path(args[4L], "S7C_replicate_support.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
