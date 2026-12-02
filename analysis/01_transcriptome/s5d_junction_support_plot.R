# Use the named sample/threshold matched support table. Preserve all-DRS median and interquartile range per threshold.
# Source: A11:82-96, A11:574-581, A11:615-642
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s5d_junction_support_plot.R S5D_SUPPORT_LONG OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
sj_support_long <- fread(args[1L])
out_dir <- out
ur_thresholds <- 1:5
theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      strip.background = element_rect(fill = "grey95", colour = "grey70"),
      strip.text = element_text(face = "bold"),
      legend.position = "right",
      plot.title = element_text(face = "bold", hjust = 0)
    )
}

fmt_pct <- function(x) sprintf("%.1f%%", 100 * x)
summary_long <- sj_support_long[, .(
  mean_support_rate = mean(support_rate, na.rm = TRUE),
  median_support_rate = median(support_rate, na.rm = TRUE),
  q1_support_rate = quantile(support_rate, 0.25, na.rm = TRUE),
  q3_support_rate = quantile(support_rate, 0.75, na.rm = TRUE),
  median_n_drs_expressed = median(n_drs_expressed, na.rm = TRUE),
  n_samples = .N
), by = .(threshold, junction_class)]
plot_dt <- summary_long[junction_class == "all"]
plot_dt[, threshold_label := factor(paste0("UR>=", threshold),
                                    levels = paste0("UR>=", ur_thresholds))]

p_sxF <- ggplot(plot_dt, aes(x = threshold_label, y = median_support_rate)) +
  geom_col(width = 0.62, fill = "grey75", colour = "grey25", linewidth = 0.3) +
  geom_errorbar(aes(ymin = q1_support_rate, ymax = q3_support_rate),
                width = 0.18, linewidth = 0.35) +
  geom_text(aes(label = fmt_pct(median_support_rate)),
            vjust = -0.55, size = 3.2) +
  labs(
    title = "F. Illumina short-read support for DRS splice junctions",
    x = "Minimum Illumina unique junction reads",
    y = "DRS junction support rate, median +/- IQR"
  ) +
  coord_cartesian(ylim = c(0, 1.05), clip = "off") +
  theme_pub() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(colour = "black")
  )

fig_pdf <- file.path(out_dir, "FigSxF_Illumina_support_for_DRS_junctions_recomputed_all_only.pdf")
fig_png <- file.path(out_dir, "FigSxF_Illumina_support_for_DRS_junctions_recomputed_all_only.png")

ggsave(fig_pdf, p_sxF, width = 6.6, height = 4.8, device = "pdf", useDingbats = FALSE)
ggsave(fig_png, p_sxF, width = 6.6, height = 4.8, dpi = 300)
write.table(summary_long,file.path(out,"S5D_support_by_threshold.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
