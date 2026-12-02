# Historical Figure 2A two read tables and PSI source. Final assembled depth and proportions remain separately bounded.
# Source: B01:1-3, B01:27-502
# Selected analytical source for inspection. Load the named original objects or use the tested downstream route.
psi_file <- "inputs/CT-PSI"
samples_file <- "inputs/META-F2B"
reads_dir <- "inputs/F2A_READ_TABLES"
out_dir <- "outputs/figure2a"
stopifnot(!file.exists(out_dir))
library(ggplot2)
library(patchwork)
library(openxlsx)
required_files <- c(
  psi_file,
  samples_file,
  file.path(reads_dir, "FIG2A_READS_GROUP_SUMMARY.tsv"),
  file.path(reads_dir, "FIG2A_READS_PLOT_READY_LONG.tsv")
)

if (!all(file.exists(required_files))) {
  stop(
    "Missing input files:\n",
    paste(required_files[!file.exists(required_files)],
          collapse = "\n")
  )
}

# ============================================================
# 2. Load original sample information and PSI
# ============================================================

stopifnot(dir.create(out_dir, recursive=TRUE))
metadata <- openxlsx::read.xlsx(samples_file)

metadata$group <- ifelse(
  metadata$Gender == "Neonatal",
  paste0(metadata$Organ_name, "_", metadata$Gender),
  metadata$Organ_name
)

# Preserve the original plotting order.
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

# Support PSI files with an explicit event_id column.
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

# Original historical rule: NA -> 0.
psi[is.na(psi)] <- 0

# ============================================================
# 3. Reproduce ORIGINAL Figure 2A ASE counts
# ============================================================

ase_types <- c("A3", "A5", "AF", "AL", "MX", "RI", "SE")

count_ase <- function(g) {

  group_samples <- metadata$Sample_id[
    metadata$group == g
  ]

  # CRITICAL: original rule
  # PSI > 0 in more than one sample.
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

# Convert to long format.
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

ase_df$x <- match(ase_df$group, group_order)

# ============================================================
# 4. Load validated Phase 1B ONT reads statistics
# ============================================================

reads_group <- read.delim(
  file.path(reads_dir, "FIG2A_READS_GROUP_SUMMARY.tsv"),
  check.names = FALSE
)

reads_sample <- read.delim(
  file.path(reads_dir, "FIG2A_READS_PLOT_READY_LONG.tsv"),
  check.names = FALSE
)

stopifnot(
  nrow(reads_group) == 21,
  nrow(reads_sample) == 70,
  !anyDuplicated(reads_sample$sample_id),
  setequal(reads_group$group, group_order),
  setequal(reads_sample$sample_id, sample_ids),
  sum(reads_group$sum_reads) == 328573659
)

# Match original Figure 2A tissue order.
reads_group <- reads_group[
  match(group_order, reads_group$group),
]

reads_group$x <- seq_along(group_order)

reads_sample$x <- match(
  reads_sample$group,
  group_order
)

# Deterministic horizontal offsets for biological replicates.
spot_offset <- function(n, k) {
  if (n == 2) {
    return(c(-0.15, 0.15)[k])
  }
  if (n == 4) {
    return(c(-0.24, -0.08, 0.08, 0.24)[k])
  }
  stop("Unexpected group replicate number.")
}

reads_sample$x_spot <- reads_sample$x + mapply(
  spot_offset,
  reads_sample$n,
  reads_sample$sample_order_within_group
)

# ============================================================
# 5. Shared group labels and theme
# ============================================================

display_groups <- gsub(
  "_Neonatal",
  " (neonatal)",
  group_order,
  fixed = TRUE
)

group_labels <- paste0(
  display_groups,
  "\n(n=", reads_group$n, ")"
)

x_scale <- scale_x_continuous(
  breaks = seq_along(group_order),
  labels = group_labels,
  limits = c(0.5, length(group_order) + 0.5),
  expand = c(0, 0)
)

base_theme <- theme_classic(base_size = 11) +
  theme(
    panel.grid.major.y = element_line(
      color = "#E5EAED",
      linewidth = 0.25
    ),
    axis.text = element_text(color = "#344755"),
    axis.title = element_text(color = "#253B48"),
    axis.line = element_line(
      color = "#82939C",
      linewidth = 0.3
    ),
    plot.margin = margin(6, 8, 6, 8)
  )

# ============================================================
# 6. Top panel: Mean ± SD + sample spots
# ============================================================

y_max_reads <- max(
  reads_sample$sample_reads_m,
  reads_group$mean_reads_m + reads_group$sd_reads_m
) * 1.08

p_reads <- ggplot() +

  geom_col(
    data = reads_group,
    aes(x = x, y = mean_reads_m),
    width = 0.72,
    fill = "#C5D2D8",
    color = "#94A9B4",
    linewidth = 0.25
  ) +

  geom_errorbar(
    data = reads_group,
    aes(
      x = x,
      ymin = mean_reads_m - sd_reads_m,
      ymax = mean_reads_m + sd_reads_m
    ),
    width = 0.18,
    linewidth = 0.50,
    color = "#304D5C"
  ) +

  geom_point(
    data = reads_sample,
    aes(x = x_spot, y = sample_reads_m),
    shape = 21,
    size = 1.7,
    stroke = 0.55,
    fill = "white",
    color = "#304D5C"
  ) +

  x_scale +

  scale_y_continuous(
    limits = c(0, y_max_reads),
    breaks = pretty(c(0, y_max_reads), n = 5),
    expand = c(0, 0)
  ) +

  labs(
    x = NULL,
    y = paste0(
      "Distinct mapped-primary ONT read IDs\n",
      "per sample (millions)"
    )
  ) +

  base_theme +

  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

# ============================================================
# 7. Bottom panel: normalized ASE composition
# ============================================================

# Fixed event stacking and legend order.
ase_order <- c("SE", "RI", "A3", "A5", "AF", "AL", "MX")

ase_df$event_type <- factor(
  ase_df$event_type,
  levels = ase_order
)

ase_palette <- c(
  SE = "#4477AA",
  RI = "#EE6677",
  A3 = "#228833",
  A5 = "#66CCEE",
  AF = "#CCBB44",
  AL = "#AA3377",
  MX = "#BBBBBB"
)

p_ase <- ggplot(
  ase_df,
  aes(
    x = x,
    y = proportion,
    fill = event_type
  )
) +

  geom_col(
    width = 0.72,
    color = "white",
    linewidth = 0.15
  ) +

  x_scale +

  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = function(z) paste0(round(z * 100), "%"),
    expand = c(0, 0)
  ) +

  scale_fill_manual(
    values = ase_palette,
    breaks = ase_order,
    drop = FALSE
  ) +

  guides(
    fill = guide_legend(nrow = 1)
  ) +

  labs(
    x = NULL,
    y = "Proportion of total ASE events",
    fill = "ASE type"
  ) +

  base_theme +

  theme(
    axis.text.x = element_text(
      angle = 50,
      hjust = 1,
      vjust = 1,
      size = 9
    ),
    legend.position = "bottom",
    legend.key.width = grid::unit(1.1, "cm"),
    legend.title = element_text(size = 10)
  )

# ============================================================
# 8. Combine: revised Figure 2A
# ============================================================

p_final <- p_reads / p_ase +
  plot_layout(heights = c(1.05, 1.35))

# ============================================================
# 9. Export PDF / PNG and source data
# ============================================================

pdf_device <- if (capabilities("cairo")) {
  grDevices::cairo_pdf
} else {
  grDevices::pdf
}

save_figure <- function(p, name, width, height) {

  ggsave(
    filename = file.path(out_dir, paste0(name, ".pdf")),
    plot = p,
    width = width,
    height = height,
    units = "in",
    device = pdf_device,
    limitsize = FALSE
  )

  ggsave(
    filename = file.path(out_dir, paste0(name, ".png")),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
}

save_figure(
  p_reads,
  "Fig2A_Top_Reads_Mean_SD_Spots",
  18.5, 4.6
)

save_figure(
  p_ase,
  "Fig2A_Bottom_ASE_Proportions",
  18.5, 5.3
)

save_figure(
  p_final,
  "Fig2A_Revised_Reads_ASE",
  18.5, 8.2
)

# Export original counts and normalized proportions.
write.table(
  ase_df[, c(
    "group", "event_type", "n_events",
    "total_events", "proportion"
  )],
  file = file.path(
    out_dir,
    "Fig2A_ASE_Counts_Proportions.tsv"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Brief numerical diagnostics.
cat(
  "Groups:", length(group_order),
  "\nSamples:", nrow(reads_sample),
  "\nTotal mapped-primary ONT read IDs:",
  sum(reads_group$sum_reads),
  "\n"
)

if ("Pancreas" %in% colnames(ase_matrix)) {
  cat(
    "Pancreas ASE counts:\n"
  )
  print(ase_matrix[, "Pancreas"])
}

print(p_final)
