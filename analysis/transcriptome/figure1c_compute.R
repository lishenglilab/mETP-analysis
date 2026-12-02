args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure1c_compute.R TPM_CURRENT TPM_HISTORICAL ASSEMBLY_GTF CAGE_TX_INTERSECT CHROMATIN_GENE_INTERSECT OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 6L) stop("See --help")
names(args) <- c('TPM_CURRENT', 'TPM_HISTORICAL', 'ASSEMBLY_GTF', 'CAGE_TX_INTERSECT', 'CHROMATIN_GENE_INTERSECT', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages({
  library(rtracklayer)
  library(data.table)
})
# 1. Read upstream read-only inputs
tpm_new <- readRDS(args[["TPM_CURRENT"]])
tpm_old <- readRDS(args[["TPM_HISTORICAL"]])
gtf <- as.data.frame(import(args[["ASSEMBLY_GTF"]]))
gtf_transcript_cage <- fread(
  args[["CAGE_TX_INTERSECT"]],
  header = FALSE, data.table = FALSE, check.names = FALSE
)
chromatin <- fread(
  args[["CHROMATIN_GENE_INTERSECT"]],
  header = FALSE, data.table = FALSE, check.names = FALSE
)

# 2. Extract full GTF transcript-gene-seqname map WITHOUT ^chr filtering
tx_map <- unique(gtf[!is.na(gtf$gene_id) & !is.na(gtf$transcript_id),
                     c("seqnames", "gene_id", "transcript_id")])
tx_map$seqnames <- as.character(tx_map$seqnames)
stopifnot(anyDuplicated(tx_map$transcript_id) == 0)

# 3. Extract unified TPM.RDS transcript IDs (n = 375,661)
tr_new <- tpm_new[["transcript"]][["L"]]
stopifnot(nrow(tr_new) == 375661L)
tpm_ids <- substr(tr_new$ID, 1L, regexpr("_", tr_new$ID) - 1L)
stopifnot(length(tpm_ids) == 375661L)
stopifnot(all(nzchar(tpm_ids)))
stopifnot(anyDuplicated(tpm_ids) == 0)

# Filter to TPM.RDS cohort (retaining non-^chr transcripts)
transcript_info <- tx_map[tx_map$transcript_id %in% tpm_ids, , drop = FALSE]
rownames(transcript_info) <- NULL
stopifnot(nrow(transcript_info) == 375661L)
stopifnot(setequal(transcript_info$transcript_id, tpm_ids))

# 4. Annotate CAGE (transcript TSS +/- 500 bp) & active chromatin (gene TSS +/- 500 bp)
cage_ids <- unique(gtf_transcript_cage$V4)
chrom_genes <- unique(chromatin$V4)

annotate_cohort <- function(df) {
  df$has_cage <- df$transcript_id %in% cage_ids
  df$has_chromatin <- df$gene_id %in% chrom_genes
  df$transcript_group <- ifelse(grepl("^ENSMU", df$transcript_id), "Annotated", "Unannotated")
  df$evidence_category <- ifelse(
    df$has_cage & df$has_chromatin, "CAGE & active chromatin",
    ifelse(
      !df$has_cage & df$has_chromatin, "Only active chromatin",
      ifelse(df$has_cage & !df$has_chromatin, "Only CAGE", "None")
    )
  )
  df$is_canonical_chr <- grepl("^chr", df$seqnames)
  df
}

transcript_info <- annotate_cohort(transcript_info)

# 5. Strict assertions on unified 375,661 cohort
cat_levels <- c("CAGE & active chromatin", "Only active chromatin", "Only CAGE", "None")
ann <- transcript_info[transcript_info$transcript_group == "Annotated", ]
unann <- transcript_info[transcript_info$transcript_group == "Unannotated", ]

stopifnot(nrow(ann) == 42168L)
stopifnot(nrow(unann) == 333493L)

ann_tab <- table(factor(ann$evidence_category, levels = cat_levels))
unann_tab <- table(factor(unann$evidence_category, levels = cat_levels))

stopifnot(identical(as.integer(ann_tab), c(35559L, 4257L, 1258L, 1094L)))
stopifnot(identical(as.integer(unann_tab), c(165986L, 137132L, 3999L, 26376L)))

ann_any <- sum(ann$has_cage | ann$has_chromatin)
unann_any <- sum(unann$has_cage | unann$has_chromatin)
stopifnot(ann_any == 41074L)
stopifnot(unann_any == 307117L)
stopifnot(sprintf("%.2f", ann_any / nrow(ann) * 100) == "97.41")
stopifnot(sprintf("%.2f", unann_any / nrow(unann) * 100) == "92.09")

non_chr <- transcript_info[!transcript_info$is_canonical_chr, ]
stopifnot(nrow(non_chr) == 108L)
stopifnot(sum(non_chr$transcript_group == "Annotated") == 2L)
stopifnot(sum(non_chr$transcript_group == "Unannotated") == 106L)
stopifnot(all(non_chr$evidence_category == "None"))

# 6. Build FIG1C_SOURCE_SUMMARY.tsv
build_summary_rows <- function(df, group_name) {
  n_tot <- nrow(df)
  any_cnt <- sum(df$has_cage | df$has_chromatin)
  any_pct <- any_cnt / n_tot * 100
  tab <- table(factor(df$evidence_category, levels = cat_levels))
  data.frame(
    group = group_name,
    category = cat_levels,
    count = as.integer(tab),
    group_total = n_tot,
    pct_exact = sprintf("%.6f", as.numeric(tab) / n_tot * 100),
    pct_2dp = sprintf("%.2f", as.numeric(tab) / n_tot * 100),
    any_evidence_count = any_cnt,
    any_evidence_pct_exact = sprintf("%.6f", any_pct),
    any_evidence_pct_2dp = sprintf("%.2f", any_pct),
    stringsAsFactors = FALSE
  )
}

summary_df <- rbind(
  build_summary_rows(ann, "Annotated"),
  build_summary_rows(unann, "Unannotated")
)

# 7. Build FIG1C_COHORT_RECONCILIATION.tsv across 3 cohorts
tr_old <- tpm_old[["transcript"]][["L"]]
old_ids <- substr(tr_old$ID, 1L, regexpr("_", tr_old$ID) - 1L)
df_old_chr <- annotate_cohort(tx_map[tx_map$transcript_id %in% old_ids & grepl("^chr", tx_map$seqnames), , drop = FALSE])
df_r1_chr <- transcript_info[transcript_info$is_canonical_chr, , drop = FALSE]

build_recon_rows <- function(df, cohort_id, cohort_desc) {
  rows <- list()
  for (grp in c("Annotated", "Unannotated")) {
    sub <- df[df$transcript_group == grp, , drop = FALSE]
    n_tot <- nrow(sub)
    tab <- table(factor(sub$evidence_category, levels = cat_levels))
    any_cnt <- sum(sub$has_cage | sub$has_chromatin)
    rows[[grp]] <- data.frame(
      cohort_id = cohort_id,
      cohort_description = cohort_desc,
      total_cohort_transcripts = nrow(df),
      group = grp,
      group_total = n_tot,
      both_count = as.integer(tab["CAGE & active chromatin"]),
      both_pct_2dp = sprintf("%.2f", as.numeric(tab["CAGE & active chromatin"]) / n_tot * 100),
      only_chromatin_count = as.integer(tab["Only active chromatin"]),
      only_chromatin_pct_2dp = sprintf("%.2f", as.numeric(tab["Only active chromatin"]) / n_tot * 100),
      only_cage_count = as.integer(tab["Only CAGE"]),
      only_cage_pct_2dp = sprintf("%.2f", as.numeric(tab["Only CAGE"]) / n_tot * 100),
      none_count = as.integer(tab["None"]),
      none_pct_2dp = sprintf("%.2f", as.numeric(tab["None"]) / n_tot * 100),
      any_evidence_count = any_cnt,
      any_evidence_pct_exact = sprintf("%.4f", any_cnt / n_tot * 100),
      any_evidence_pct_2dp = sprintf("%.2f", any_cnt / n_tot * 100),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

recon_df <- rbind(
  build_recon_rows(df_old_chr, "old_TPM_chr_only_394216", "TPM_old.RDS (no TPM>=0.1 filter) + ^chr filter"),
  build_recon_rows(df_r1_chr,  "r1_TPM_chr_only_375553",  "TPM.RDS (TPM>=0.1 filter) + ^chr filter (info.RDS)"),
  build_recon_rows(transcript_info, "r2_TPM_unified_375661", "TPM.RDS (TPM>=0.1 filter), no ^chr filter (unified)")
)

# 8. Build FIG1C_NON_CHR_108_TRANSCRIPTS.tsv
non_chr_out <- non_chr[, c("seqnames", "gene_id", "transcript_id", "transcript_group", "has_cage", "has_chromatin", "evidence_category")]
names(non_chr_out) <- c("seqnames", "gene_id", "transcript_id", "group", "has_cage", "has_chromatin", "category")
non_chr_out <- non_chr_out[order(non_chr_out$seqnames, non_chr_out$transcript_id), ]

# 9. Write all outputs
saveRDS(transcript_info, file.path(out, "transcript_info_unified_375661.RDS"))
write.table(summary_df, file.path(out, "FIG1C_SOURCE_SUMMARY.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(recon_df, file.path(out, "FIG1C_COHORT_RECONCILIATION.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(non_chr_out, file.path(out, "FIG1C_NON_CHR_108_TRANSCRIPTS.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

cat("SUCCESS: Unified Figure 1C computation complete.\n")
print(summary_df)
cat("\nReconciliation:\n")
print(recon_df)
