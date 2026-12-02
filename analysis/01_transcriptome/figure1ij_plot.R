args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure1ij_plot.R CORRELATION_CSV OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('CORRELATION_CSV', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_path <- args[["CORRELATION_CSV"]]
output_dir <- out
dt <- fread(input_path)

category_levels <- c("1", "2-3", "4-6", "7-10", ">10")
dt[, category := factor(category, levels = category_levels)]

compute_axis_limits <- function(values, padding_fraction = 0.06) {
  values <- values[is.finite(values)]
  if (length(values) == 0L) {
    return(c(-1, 1))
  }

  value_range <- range(values)
  span <- diff(value_range)
  if (span == 0) {
    pad <- max(abs(value_range[1]) * padding_fraction, 0.05)
  } else {
    pad <- span * padding_fraction
  }

  c(value_range[1] - pad, value_range[2] + pad)
}

plot_box_with_points <- function(data, category_type_value, corr_col, corr_label, out_prefix, fill_color) {
  plot_dt <- data[category_type == category_type_value & !is.na(get(corr_col))]
  y_limits <- compute_axis_limits(plot_dt[[corr_col]])

  category_label <- if (category_type_value == "exon_number_category") {
    "Exon number category"
  } else {
    "Transcript number category"
  }

  p <- ggplot(plot_dt, aes(x = category, y = get(corr_col))) +
    geom_boxplot(
      width = 0.7,
      fill = fill_color,
      color = "black",
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.18,
      height = 0,
      size = 1.4,
      alpha = 0.65,
      color = "black"
    ) +
    labs(
      x = category_label,
      y = paste0(corr_label, " correlation across transcripts within each sample")
    ) +
    coord_cartesian(ylim = y_limits) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(output_dir, paste0(out_prefix, ".png")), p, width = 8.8, height = 5.6, dpi = 300)
  ggsave(file.path(output_dir, paste0(out_prefix, ".pdf")), p, width = 8.8, height = 5.6)
}

plot_box_with_points(
  dt,
  "exon_number_category",
  "pearson_cor",
  "Pearson",
  "samplewise_pearson_by_exon_category",
  "#d55e00"
)

plot_box_with_points(
  dt,
  "exon_number_category",
  "spearman_cor",
  "Spearman",
  "samplewise_spearman_by_exon_category",
  "#0072b2"
)

plot_box_with_points(
  dt,
  "transcript_number_category",
  "pearson_cor",
  "Pearson",
  "samplewise_pearson_by_transcript_number_category",
  "#d55e00"
)

plot_box_with_points(
  dt,
  "transcript_number_category",
  "spearman_cor",
  "Spearman",
  "samplewise_spearman_by_transcript_number_category",
  "#0072b2"
)

message("Plots written to: ", output_dir)
