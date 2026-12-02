args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure2de_solution_a.R DOMINANT_RDS TPM_CURRENT SAMPLE_GROUPS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('DOMINANT_RDS', 'TPM_CURRENT', 'SAMPLE_GROUPS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
dominant <- readRDS(args[["DOMINANT_RDS"]])
selected <- dominant[dominant$FC > 2 & dominant$expRatio > 0.5,
                     c('group', 'genes', 'transcript', 'tpm', 'FC', 'expRatio')]
stopifnot(nrow(selected) == 141604L,
          !anyNA(selected),
          !anyDuplicated(selected[c('group', 'genes')]))

tpm <- readRDS(args[["TPM_CURRENT"]])$transcript$L
group_info <- readRDS(args[["SAMPLE_GROUPS"]])
transcript_id <- sub('_.*$', '', tpm$ID)
gene_id <- sub('^[^_]+_', '', tpm$ID)
stopifnot(!anyDuplicated(transcript_id),
          !anyDuplicated(group_info$Sample_id),
          setequal(group_info$Sample_id, setdiff(names(tpm), 'ID')),
          setequal(selected$group, unique(group_info$group)))
index <- match(selected$transcript, transcript_id)
stopifnot(!anyNA(index), identical(gene_id[index], selected$genes))

selected$eligible_solution_a <- NA
selected$dominant_transcript_replicates_tpm_gt_0p1 <- NA
for (tissue in sort(unique(group_info$group))) {
  samples <- group_info$Sample_id[group_info$group == tissue]
  replicate_counts <- rowSums(tpm[, samples, drop = FALSE] > 0.1)
  eligible_genes <- unique(gene_id[replicate_counts >= 2L])
  rows <- selected$group == tissue
  selected$eligible_solution_a[rows] <- selected$genes[rows] %in% eligible_genes
  selected$dominant_transcript_replicates_tpm_gt_0p1[rows] <- replicate_counts[index[rows]]
}
stopifnot(sum(selected$eligible_solution_a) == 139258L,
          sum(!selected$eligible_solution_a) == 2346L)

make_gene_summary <- function(records) {
  tissues <- aggregate(group ~ genes, unique(records[c('genes', 'group')]),
                       function(x) length(unique(x)))
  transcripts <- aggregate(transcript ~ genes, unique(records[c('genes', 'transcript')]),
                           function(x) length(unique(x)))
  result <- merge(tissues, transcripts, by = 'genes', suffixes = c('_count', ''))
  names(result) <- c('genes', 'tissue_group_count', 'dominant_transcript_count')
  stopifnot(!anyDuplicated(result$genes),
            all(result$tissue_group_count >= result$dominant_transcript_count))
  result
}

historical_gene <- make_gene_summary(selected)
corrected_gene <- make_gene_summary(selected[selected$eligible_solution_a, ])
stopifnot(sum(historical_gene$tissue_group_count) == nrow(selected),
          sum(corrected_gene$tissue_group_count) == sum(selected$eligible_solution_a))

make_cells <- function(summary, version) {
  tissue_levels <- seq_len(max(historical_gene$tissue_group_count))
  transcript_levels <- seq_len(max(historical_gene$dominant_transcript_count))
  cells <- table(factor(summary$tissue_group_count, levels = tissue_levels),
                 factor(summary$dominant_transcript_count, levels = transcript_levels))
  result <- as.data.frame(as.table(cells), responseName = 'gene_count')
  names(result)[1:2] <- c('tissue_group_count', 'dominant_transcript_count')
  result$version <- version
  result[c('version', 'tissue_group_count', 'dominant_transcript_count', 'gene_count')]
}
cells <- rbind(make_cells(historical_gene, 'historical'),
               make_cells(corrected_gene, 'conditional_corrected'))


write.table(cells, file.path(out,"Figure2E_cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
counts <- lapply(sort(unique(group_info$group)), function(tissue) {
  samples <- group_info$Sample_id[group_info$group == tissue]
  denominator <- length(unique(gene_id[rowSums(tpm[,samples,drop=FALSE] > .1) >= 2L]))
  n <- sum(selected$group == tissue & selected$eligible_solution_a)
  data.frame(tissue=tissue, denominator_genes=denominator, corrected_dominant_genes=n,
             corrected_percent=n/denominator*100)
})
write.table(do.call(rbind,counts),file.path(out,"Figure2D_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
