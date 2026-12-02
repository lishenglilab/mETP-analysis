args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure1ij_correlations.R ILLUMINA_TPM_CSV ONT_TPM_CSV M29_PLATFORM_REFERENCE OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 4L) stop("See --help")
names(args) <- c('ILLUMINA_TPM_CSV', 'ONT_TPM_CSV', 'M29_PLATFORM_REFERENCE', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages({
  library(data.table)
})

illumina_path <- args[["ILLUMINA_TPM_CSV"]]
drs_path <- args[["ONT_TPM_CSV"]]
gtf_path <- args[["M29_PLATFORM_REFERENCE"]]
output_dir <- out

classify_count <- function(x) {
  out <- rep(NA_character_, length(x))
  out[!is.na(x) & x == 1L] <- "1"
  out[!is.na(x) & x >= 2L & x <= 3L] <- "2-3"
  out[!is.na(x) & x >= 4L & x <= 6L] <- "4-6"
  out[!is.na(x) & x >= 7L & x <= 10L] <- "7-10"
  out[!is.na(x) & x > 10L] <- ">10"
  out
}

extract_attr_vec <- function(x, key) {
  pattern <- paste0('.*', key, ' "([^"]+)".*')
  out <- sub(pattern, "\\1", x, perl = TRUE)
  missing <- !grepl(pattern, x, perl = TRUE)
  out[missing] <- NA_character_
  out
}

safe_cor_test <- function(x, y, method) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 3L) {
    return(list(estimate = NA_real_, p.value = NA_real_, n = length(x)))
  }
  if (stats::sd(x) == 0 || stats::sd(y) == 0) {
    return(list(estimate = NA_real_, p.value = NA_real_, n = length(x)))
  }
  test <- suppressWarnings(stats::cor.test(x, y, method = method, exact = FALSE))
  list(estimate = unname(test$estimate), p.value = test$p.value, n = length(x))
}

message("Reading expression tables")
illumina <- fread(illumina_path)
drs <- fread(drs_path)

if (!"ID" %in% names(illumina) || !"ID" %in% names(drs)) {
  stop("Both expression files must contain an 'ID' column.")
}

shared_samples <- intersect(setdiff(names(illumina), "ID"), setdiff(names(drs), "ID"))
if (length(shared_samples) == 0L) {
  stop("No shared samples were found between the two expression tables.")
}

illumina <- illumina[, c("ID", shared_samples), with = FALSE]
drs <- drs[, c("ID", shared_samples), with = FALSE]

setnames(illumina, "ID", "transcript_id")
setnames(drs, "ID", "transcript_id")
setkey(illumina, transcript_id)
setkey(drs, transcript_id)

message("Merging shared transcripts")
merged <- merge(illumina, drs, by = "transcript_id", suffixes = c(".illumina", ".drs"))
if (nrow(merged) == 0L) {
  stop("No shared transcript IDs were found between the two expression tables.")
}

message("Shared samples: ", length(shared_samples))
message("Shared transcripts: ", nrow(merged))

message("Parsing GTF annotation")
transcript_info_list <- vector("list", 0L)
exon_count_list <- vector("list", 0L)

con <- file(gtf_path, open = "r")
on.exit(close(con), add = TRUE)

chunk_size <- 100000L
repeat {
  lines <- readLines(con, n = chunk_size)
  if (length(lines) == 0L) {
    break
  }

  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) == 0L) {
    next
  }

  parts <- strsplit(lines, "\t", fixed = TRUE)
  valid <- lengths(parts) >= 9L
  if (!any(valid)) {
    next
  }

  parts <- parts[valid]
  feature <- vapply(parts, `[`, character(1), 3L)
  attribute <- vapply(parts, `[`, character(1), 9L)

  transcript_idx <- which(feature == "transcript")
  if (length(transcript_idx) > 0L) {
    transcript_attr <- attribute[transcript_idx]
    transcript_dt <- data.table(
      transcript_id = extract_attr_vec(transcript_attr, "transcript_id"),
      gene_id = extract_attr_vec(transcript_attr, "gene_id")
    )
    transcript_dt <- transcript_dt[!is.na(transcript_id) & !is.na(gene_id)]
    if (nrow(transcript_dt) > 0L) {
      transcript_info_list[[length(transcript_info_list) + 1L]] <- transcript_dt
    }
  }

  exon_idx <- which(feature == "exon")
  if (length(exon_idx) > 0L) {
    exon_attr <- attribute[exon_idx]
    exon_tx <- extract_attr_vec(exon_attr, "transcript_id")
    exon_tx <- exon_tx[!is.na(exon_tx)]
    if (length(exon_tx) > 0L) {
      exon_count_list[[length(exon_count_list) + 1L]] <- data.table(transcript_id = exon_tx)[
        ,
        .(exon_count = .N),
        by = transcript_id
      ]
    }
  }
}

if (length(transcript_info_list) == 0L) {
  stop("No transcript records were parsed from the GTF file.")
}

transcript_info <- unique(rbindlist(transcript_info_list, use.names = TRUE))
if (length(exon_count_list) == 0L) {
  exon_counts <- data.table(transcript_id = character(), exon_count = integer())
} else {
  exon_counts <- rbindlist(exon_count_list, use.names = TRUE)[
    ,
    .(exon_count = sum(exon_count)),
    by = transcript_id
  ]
}

gene_transcript_counts <- transcript_info[
  ,
  .(gene_transcript_count = uniqueN(transcript_id)),
  by = gene_id
]

annotation <- merge(transcript_info, exon_counts, by = "transcript_id", all = TRUE)
annotation <- merge(annotation, gene_transcript_counts, by = "gene_id", all.x = TRUE)
annotation[, exon_number_category := classify_count(as.integer(exon_count))]
annotation[, transcript_number_category := classify_count(as.integer(gene_transcript_count))]

merged <- merge(merged, annotation, by = "transcript_id", all.x = FALSE)

illumina_cols <- paste0(shared_samples, ".illumina")
drs_cols <- paste0(shared_samples, ".drs")
long_dt <- melt(
  merged,
  id.vars = c(
    "transcript_id",
    "gene_id",
    "exon_count",
    "exon_number_category",
    "gene_transcript_count",
    "transcript_number_category"
  ),
  measure.vars = c(illumina_cols, drs_cols),
  variable.name = "sample_method",
  value.name = "expression"
)

long_dt[, c("sample_id", "method") := tstrsplit(sample_method, ".", fixed = TRUE)]
long_dt[, sample_method := NULL]
long_dt[, method := fifelse(method == "illumina", "Illumina", "DRS")]

wide_dt <- dcast(
  long_dt,
  transcript_id + gene_id + exon_count + exon_number_category + gene_transcript_count +
    transcript_number_category + sample_id ~ method,
  value.var = "expression"
)

wide_dt <- wide_dt[is.finite(Illumina) & is.finite(DRS)]

compute_category_cor <- function(dt, category_col, category_type_label) {
  category_values <- unique(dt[[category_col]])
  category_values <- category_values[!is.na(category_values)]

  result_list <- vector("list", length(shared_samples) * length(category_values))
  idx <- 1L

  for (sample_name in shared_samples) {
    sample_dt <- dt[sample_id == sample_name]
    for (category_value in category_values) {
      subset_dt <- sample_dt[get(category_col) == category_value]
      pearson_res <- safe_cor_test(subset_dt$Illumina, subset_dt$DRS, "pearson")
      spearman_res <- safe_cor_test(subset_dt$Illumina, subset_dt$DRS, "spearman")

      result_list[[idx]] <- data.table(
        sample_id = sample_name,
        category_type = category_type_label,
        category = category_value,
        n_shared_transcripts = nrow(subset_dt),
        pearson_cor = pearson_res$estimate,
        pearson_pvalue = pearson_res$p.value,
        spearman_cor = spearman_res$estimate,
        spearman_pvalue = spearman_res$p.value
      )
      idx <- idx + 1L
    }
  }

  result <- rbindlist(result_list, use.names = TRUE, fill = TRUE)
  result[, pearson_fdr := p.adjust(pearson_pvalue, method = "BH")]
  result[, spearman_fdr := p.adjust(spearman_pvalue, method = "BH")]
  result
}

message("Computing per-sample category correlations")
exon_result <- compute_category_cor(wide_dt, "exon_number_category", "exon_number_category")
txnum_result <- compute_category_cor(wide_dt, "transcript_number_category", "transcript_number_category")
combined_result <- rbindlist(list(exon_result, txnum_result), use.names = TRUE)

category_level_order <- c("1", "2-3", "4-6", "7-10", ">10")
combined_result[, category_order := match(category, category_level_order)]
exon_result[, category_order := match(category, category_level_order)]
txnum_result[, category_order := match(category, category_level_order)]

setorder(combined_result, sample_id, category_type, category_order)
setorder(exon_result, sample_id, category_order)
setorder(txnum_result, sample_id, category_order)

summary_result <- combined_result[
  ,
  .(
    sample_category_pairs = .N,
    median_n_shared_transcripts = median(n_shared_transcripts, na.rm = TRUE),
    median_pearson = median(pearson_cor, na.rm = TRUE),
    median_spearman = median(spearman_cor, na.rm = TRUE),
    pearson_fdr_lt_0_05 = sum(!is.na(pearson_fdr) & pearson_fdr < 0.05),
    spearman_fdr_lt_0_05 = sum(!is.na(spearman_fdr) & spearman_fdr < 0.05)
  ),
  by = .(category_type, category)
]
summary_result[, category_order := match(category, category_level_order)]
setorder(summary_result, category_type, category_order)

combined_result[, category_order := NULL]
exon_result[, category_order := NULL]
txnum_result[, category_order := NULL]
summary_result[, category_order := NULL]

combined_path <- file.path(output_dir, "samplewise_transcript_category_correlation_results.csv")
exon_path <- file.path(output_dir, "samplewise_transcript_correlation_by_exon_category.csv")
txnum_path <- file.path(output_dir, "samplewise_transcript_correlation_by_transcript_number_category.csv")
summary_path <- file.path(output_dir, "samplewise_transcript_category_correlation_summary.csv")

fwrite(combined_result, combined_path)
fwrite(exon_result, exon_path)
fwrite(txnum_result, txnum_path)
fwrite(summary_result, summary_path)

message("Wrote: ", combined_path)
message("Wrote: ", exon_path)
message("Wrote: ", txnum_path)
message("Wrote: ", summary_path)
message("Done")
