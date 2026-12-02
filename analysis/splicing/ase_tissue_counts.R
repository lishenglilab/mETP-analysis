# Historical :chr event filter and PSI >0 in >1 replicate. Counts cover 147 tissue-by-type cells, separate from mapped-read bars.
# Source: B01:46-177
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript ase_tissue_counts.R CT-PSI META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
psi_file <- args[1L]
samples_file <- args[2L]
metadata <- openxlsx::read.xlsx(samples_file)

metadata$group <- ifelse(
  metadata$Gender == "Neonatal",
  paste0(metadata$Organ_name, "_", metadata$Gender),
  metadata$Organ_name
)

group_order <- unique(metadata$group)

stopifnot(
  !anyDuplicated(metadata$Sample_id),
  length(group_order) == 21
)

psi <- read.table(
  psi_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  check.names = FALSE,
  comment.char = "",
  stringsAsFactors = FALSE
)

if ("event_id" %in% colnames(psi)) {
  rownames(psi) <- psi$event_id
  psi$event_id <- NULL
}

sample_ids <- metadata$Sample_id

if (!all(sample_ids %in% colnames(psi))) {
  stop("Some sample IDs are absent from project_events.psi")
}

psi <- psi[, sample_ids, drop = FALSE]

if (!all(vapply(psi, is.numeric, logical(1)))) {
  stop("Non-numeric PSI values found; inspect the input format.")
}

psi <- as.matrix(psi)

if (!any(grepl(";.*:chr", rownames(psi)))) {
  stop("PSI event IDs do not match the expected SUPPA2 format.")
}

psi[is.na(psi)] <- 0


ase_types <- c("A3", "A5", "AF", "AL", "MX", "RI", "SE")

count_ase <- function(g) {

  group_samples <- metadata$Sample_id[
    metadata$group == g
  ]

  detected <- rowSums(
    psi[, group_samples, drop = FALSE] > 0
  ) > 1

  ids <- rownames(psi)[detected]

  semi <- regexpr(";", ids, fixed = TRUE)
  chr  <- regexpr(":chr", ids, fixed = TRUE)

  valid <- semi > 0 & chr > semi + 1

  types <- substring(
    ids[valid],
    semi[valid] + 1,
    chr[valid] - 1
  )

  types <- types[nzchar(types)]

  unknown <- setdiff(unique(types), ase_types)

  if (length(unknown)) {
    stop(
      "Unexpected ASE event types in ", g, ": ",
      paste(unknown, collapse = ", ")
    )
  }

  as.integer(
    table(factor(types, levels = ase_types))
  )
}

ase_matrix <- vapply(
  group_order,
  count_ase,
  integer(length(ase_types))
)

rownames(ase_matrix) <- ase_types
colnames(ase_matrix) <- group_order

ase_df <- data.frame(
  group = rep(group_order, each = length(ase_types)),
  event_type = rep(
    ase_types,
    times = length(group_order)
  ),
  n_events = as.integer(ase_matrix)
)

ase_df$total_events <- ave(
  ase_df$n_events,
  ase_df$group,
  FUN = sum
)

if (any(ase_df$total_events == 0)) {
  stop("At least one group has zero detected ASE events.")
}

ase_df$proportion <- (
  ase_df$n_events / ase_df$total_events
)
write.table(ase_df,file.path(out,"Fig2A_ASE_Counts_Proportions.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
