# Historical prefix-defined unannotated cohort with fixed sample-pair strata. Retain the documented bin-label discrepancy.
# Source: A09:26-487
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript historical_tpm_bin_pairs.R S7_ONT_TPM_TSV S7_PAIR_TABLE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
library(data.table)
library(matrixStats)
library(ggplot2)
tpm_file <- args[1L]
pair_file <- args[2L]
outdir <- out
stopifnot(file.exists(tpm_file), file.exists(pair_file))

colors <- c(
  "Intra-group" = "#0072B2",
  "Inter-group" = "#D55E00"
)

bin_levels <- c(
  "0.1-<1 TPM",
  "1-<5 TPM",
  ">=5 TPM"
)


pairs <- fread(pair_file)

pairs <- pairs[
  definition == "prefix_ENSMU" &
    operational_class == "unannotated" &
    metric == "expression" &
    analysis == "union_TPM_ge0.1"
]

find_col <- function(nms, candidates) {
  hit <- intersect(candidates, nms)
  if (!length(hit)) {
    stop(
      "无法识别样本列，请检查表头：\n",
      paste(nms, collapse = ", ")
    )
  }
  hit[1]
}

s1_col <- find_col(names(pairs), c(
  "sample1", "sample_1", "sample_a", "sample_A",
  "sample_i", "sample_x", "sample_id1", "s1"
))

s2_col <- find_col(names(pairs), c(
  "sample2", "sample_2", "sample_b", "sample_B",
  "sample_j", "sample_y", "sample_id2", "s2"
))

pairs <- unique(
  pairs[, .(
    sample1 = as.character(get(s1_col)),
    sample2 = as.character(get(s2_col)),
    pair_type = as.character(pair_type)
  )]
)

pairs[, Group := fifelse(
  pair_type == "within_group",
  "Intra-group",
  "Inter-group"
)]

stopifnot(
  nrow(pairs) == 2415L,
  sum(pairs$Group == "Intra-group") == 91L,
  sum(pairs$Group == "Inter-group") == 2324L
)


tpm <- fread(tpm_file, check.names = FALSE)

id_col <- find_col(names(tpm), c(
  "transcript_id", "transcriptID", "ID",
  "isoform", "transcript", "tx_id"
))

tpm <- tpm[
  !grepl("^ENSMU", as.character(get(id_col)))
]

stopifnot(!anyDuplicated(tpm[[id_col]]))

samples <- unique(c(pairs$sample1, pairs$sample2))

missing_samples <- setdiff(samples, names(tpm))

if (length(missing_samples)) {
  stop(
    "TPM 表中找不到以下样本列：\n",
    paste(missing_samples, collapse = ", ")
  )
}

tx_id <- as.character(tpm[[id_col]])

mat <- as.matrix(tpm[, ..samples])
storage.mode(mat) <- "double"

rownames(mat) <- tx_id
colnames(mat) <- samples

stopifnot(ncol(mat) == 70L)

rm(tpm)
gc()


detected_mat <- mat
detected_mat[
  !is.finite(detected_mat) |
    detected_mat < 0.1
] <- NA_real_

median_detected_tpm <- suppressWarnings(
  matrixStats::rowMedians(
    detected_mat,
    na.rm = TRUE
  )
)

rm(detected_mat)
gc()

abundance_bin <- cut(
  median_detected_tpm,
  breaks = c(0.1, 1, 5, Inf),
  labels = bin_levels,
  right = FALSE,
  include.lowest = TRUE
)

tx_bins <- data.table(
  transcript_id = tx_id,
  median_detected_TPM = median_detected_tpm,
  abundance_bin = abundance_bin
)

fwrite(
  tx_bins,
  file.path(outdir, "transcript_abundance_bins.tsv"),
  sep = "\t"
)

cat("\nTranscript abundance bins:\n")
print(table(abundance_bin, useNA = "ifany"))

bin_indices <- lapply(bin_levels, function(z) {
  which(abundance_bin == z)
})
names(bin_indices) <- bin_levels


results <- vector("list", nrow(pairs) * length(bin_levels))
counter <- 0L

for (i in seq_len(nrow(pairs))) {

  x <- mat[, pairs$sample1[i]]
  y <- mat[, pairs$sample2[i]]

  finite <- is.finite(x) & is.finite(y)

  for (bn in bin_levels) {

    counter <- counter + 1L
    idx <- bin_indices[[bn]]

    union_idx <- idx[
      finite[idx] &
        (x[idx] >= 0.1 | y[idx] >= 0.1)
    ]

    intersection_n <- sum(
      x[union_idx] >= 0.1 &
        y[union_idx] >= 0.1
    )

    n_union <- length(union_idx)

    jaccard <- if (n_union > 0L) {
      intersection_n / n_union
    } else {
      NA_real_
    }

    rho <- NA_real_

    if (n_union >= 100L) {

      xx <- x[union_idx]
      yy <- y[union_idx]

      if (
        length(unique(xx)) > 1L &&
        length(unique(yy)) > 1L
      ) {
        rho <- suppressWarnings(
          cor(xx, yy, method = "spearman")
        )
      }
    }

    results[[counter]] <- data.table(
      sample1 = pairs$sample1[i],
      sample2 = pairs$sample2[i],
      Group = pairs$Group[i],
      abundance_bin = bn,
      n_union = n_union,
      n_intersection = intersection_n,
      expression_spearman = rho,
      detection_jaccard = jaccard
    )
  }

  if (i %% 250L == 0L) {
    message("Processed ", i, " / ", nrow(pairs), " pairs")
  }
}

res <- rbindlist(results)

res[, Group := factor(
  Group,
  levels = c("Intra-group", "Inter-group")
)]

res[, abundance_bin := factor(
  abundance_bin,
  levels = bin_levels
)]

fwrite(
  res,
  file.path(outdir, "stratified_pairwise_results.tsv"),
  sep = "\t"
)


summarize_metric <- function(value_col, metric_name) {

  res[, {
    v <- get(value_col)
    v <- v[is.finite(v)]

    .(
      total_pairs = .N,
      valid_pairs = length(v),
      median = if (length(v)) median(v) else NA_real_,
      Q1 = if (length(v)) unname(quantile(v, 0.25))
      else NA_real_,
      Q3 = if (length(v)) unname(quantile(v, 0.75))
      else NA_real_
    )
  }, by = .(abundance_bin, Group)][
    , metric := metric_name
  ][]
}

summary_table <- rbindlist(list(
  summarize_metric(
    "expression_spearman", "Expression Spearman"
  ),
  summarize_metric(
    "detection_jaccard", "Detection Jaccard"
  )
))

setcolorder(
  summary_table,
  c(
    "metric", "abundance_bin", "Group",
    "total_pairs", "valid_pairs",
    "median", "Q1", "Q3"
  )
)

print(summary_table)

fwrite(
  summary_table,
  file.path(outdir, "stratified_summary.tsv"),
  sep = "\t"
)


plot_metric <- function(value_col, plot_title, ylab, limits) {

  df <- copy(res)

  df[, value := get(value_col)]
  df <- df[is.finite(value)]

  df[, Group := factor(
    Group,
    levels = c("Intra-group", "Inter-group")
  )]

  p <- ggplot(
    df,
    aes(
      x = abundance_bin,
      y = value,
      fill = Group
    )
  ) +

    geom_boxplot(
      position = position_dodge(width = 0.7),
      width = 0.56,
      alpha = 0.8,
      linewidth = 0.48,
      outlier.shape = NA,
      colour = "#303030"
    ) +

    geom_point(
      aes(
        colour = Group,
        alpha = Group,
        size = Group
      ),
      position = position_jitterdodge(
        jitter.width = 0.13,
        jitter.height = 0,
        dodge.width = 0.7,
        seed = 2026
      ),
      show.legend = FALSE
    ) +

    scale_fill_manual(values = colors) +
    scale_colour_manual(values = colors) +

    scale_alpha_manual(values = c(
      "Intra-group" = 0.60,
      "Inter-group" = 0.12
    )) +

    scale_size_manual(values = c(
      "Intra-group" = 1.15,
      "Inter-group" = 0.65
    )) +

    coord_cartesian(ylim = limits) +

    labs(
      title = plot_title,
      subtitle = "Non-ENSMU FLAIR-assembled transcripts",
      x = "Median TPM among detected samples",
      y = ylab,
      fill = NULL
    ) +

    theme_classic(base_size = 12) +

    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 10,
        colour = "#555555"
      ),
      axis.text.x = element_text(size = 10),
      axis.title = element_text(size = 11),
      panel.grid.major.y = element_line(
        colour = "#E6E6E6",
        linewidth = 0.3
      ),
      legend.position = "top",
      plot.margin = margin(12, 15, 12, 10)
    )

  p
}

expr_min <- min(
  -0.5,
  res$expression_spearman[
    is.finite(res$expression_spearman)
  ]
)

p_expression <- plot_metric(
  "expression_spearman",
  "Expression reproducibility",
  "Expression Spearman rho",
  limits = c(max(-1, floor(expr_min * 10) / 10), 1)
) +
  geom_hline(
    yintercept = 0,
    colour = "#888888",
    linewidth = 0.35
  )

p_detection <- plot_metric(
  "detection_jaccard",
  "Detection reproducibility",
  "Detection Jaccard index",
  limits = c(0, 1)
)


save_panel <- function(p, filename) {

  ggsave(
    file.path(outdir, paste0(filename, ".pdf")),
    p,
    width = 7.5,
    height = 4.6,
    device = "pdf",
    useDingbats = FALSE
  )

  ggsave(
    file.path(outdir, paste0(filename, ".png")),
    p,
    width = 7.5,
    height = 4.6,
    dpi = 400,
    bg = "white"
  )
}

save_panel(p_expression, "Expression_TPM_stratified")
save_panel(p_detection, "Detection_TPM_stratified")

print(p_expression)
print(p_detection)
