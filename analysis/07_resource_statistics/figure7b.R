args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript figure7b.R MAPPED_MOD_OBSERVATION_COUNTS OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('MAPPED_MOD_OBSERVATION_COUNTS', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(circlize))
mod_stat <- readRDS(args[["MAPPED_MOD_OBSERVATION_COUNTS"]])

pdf(file.path(out,"Figure7B.pdf"), height = 12, width = 14)

for (i in names(mod_stat)) {
  df <- mod_stat[[i]]
  df <- df[df$seqnames %in% paste0("chr", c(1:19, "X", "Y")), ]
  df$seqnames <- factor(df$seqnames, levels = paste0("chr", c(1:19, "X", "Y")))

  chr_lengths <- df %>%
    group_by(seqnames) %>%
    summarise(length = max(location_end)) %>%
    ungroup() %>%
    mutate(start = 1, end = length) %>%
    select(seqnames, start, end) %>%
    rename(chr = seqnames)

  create_bins <- function(data, bin_size = 1000000) {
    data %>%
      mutate(bin_start = floor(location_end / bin_size) * bin_size + 1,
             bin_end   = bin_start + bin_size - 1) %>%
      group_by(seqnames, bin_start, bin_end, frac_sec) %>%
      summarise(total_freq = sum(Freq), .groups = "drop") %>%
      rename(chr = seqnames)
  }

  binned_data <- create_bins(df)
  binned_data$total_freq <- log2(binned_data$total_freq + 1)

  data_list <- split(binned_data, binned_data$frac_sec)
  names(data_list) <- c("(0,0.5]", "(0.5,0.8]", "(0.8,1]")

  y_max    <- max(sapply(data_list, function(x) max(x$total_freq)))
  ylim_use <- c(0, y_max * 1.1)
  y_ticks  <- pretty(ylim_use, n = 3)
  y_ticks  <- y_ticks[y_ticks >= 0 & y_ticks <= ylim_use[2]]

  colors <- c("(0,0.5]"   = "#1b9e77",
              "(0.5,0.8]" = "#d95f02",
              "(0.8,1]"   = "#7570b3")

  par(mar = c(1, 1, 1, 1))
  circos.clear()

  circos.genomicInitialize(
    chr_lengths,
    plotType     = c("axis", "labels"),
    sector.names = gsub("chr", "", chr_lengths$chr),
    major.by     = 50000000,
    labels.cex   = 0.6
  )

  chrY_len <- chr_lengths$end[chr_lengths$chr == "chrY"]

  for (j in seq_along(data_list)) {
    current_data <- data_list[[j]]
    plot_data <- current_data %>%
      select(chr, bin_start, bin_end, total_freq) %>%
      rename(value = total_freq)

    circos.genomicTrackPlotRegion(
      plot_data,
      ylim = ylim_use,
      panel.fun = function(region, value, ...) {

        circos.genomicRect(
          region, value,
          ytop.column = 1,
          ybottom     = 0,
          col         = colors[names(data_list)[j]],
          border      = NA
        )

        if (CELL_META$sector.index == "chrY" && j == 1) {
          for (tick_val in y_ticks) {
            circos.lines(
              x        = c(0, chrY_len * 0.18),
              y        = c(tick_val, tick_val),
              col      = "grey40",
              lwd      = 0.8,
              straight = TRUE
            )
            circos.text(
              x          = chrY_len * 0.22,
              y          = tick_val,
              labels     = round(tick_val, 1),
              facing     = "inside",
              niceFacing = TRUE,
              cex        = 0.75,
              adj        = c(0, 0.5),
              col        = "grey20"
            )
          }
        }
      },
      track.height = 0.15
    )
  }

  legend("bottom",
         legend = names(colors),
         fill   = colors,
         title  = NULL,
         horiz  = TRUE,
         cex    = 0.8,
         bty    = "n",
         inset  = 0)

  title(paste0(i, " Genomic Distribution of Freq by Chromosome (1Mb bins)"))
}

dev.off()
mod_totals <- vapply(mod_stat,function(x) sum(x$Freq),numeric(1))
stopifnot(any(mod_totals==338877690))
write.table(data.frame(caller=names(mod_totals),mapped_observations=mod_totals),file.path(out,"Figure7B_mapped_observations.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
