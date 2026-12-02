# Source used for the later plotted QC summaries with inclusive EMR. Exact frozen panel linkage unresolved; preserve separately from historical >2.
# Source: C04:27-77
# Selected analytical source for inspection. Load the named original objects or use the tested downstream route.
library(data.table)
library(ggplot2)
input_dir <- "inputs/MOD_QC_SAVED_FRAMES"
output_dir <- "outputs/modification_qc"
stopifnot(dir.create(output_dir,recursive=TRUE))
atomic_pdf <- function(path, plot) {
  stopifnot(!file.exists(path))
  ggplot2::ggsave(path,plot,width=6.8,height=4.2,device="pdf")
}

mod_levels <- c("m6A", "m5C", "Psi")

sya <- fread(file.path(input_dir, "06_SyA_retained_fraction_long_for_plot.tsv"))
sya[, mod_type := factor(mod_type, levels = mod_levels)]
sya[, threshold_label := factor(threshold_label, levels = paste0("EMR>=", 1:5))]

p_a <- ggplot(sya, aes(x = threshold_label, y = retained_fraction, color = mod_type)) +
  geom_boxplot(aes(group = interaction(threshold_label, mod_type)),
               position = position_dodge(width = 0.75), outlier.shape = NA, width = 0.55) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75),
             size = 1.25, alpha = 0.78) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.04))) +
  scale_color_manual(values = c("m6A" = "#276FBF", "m5C" = "#C44536", "Psi" = "#2A9D8F")) +
  labs(x = "EMR threshold", y = "Fraction of raw sites retained", color = "Modification") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")
atomic_pdf(file.path(output_dir, "FigSyA_retained_fraction_by_EMR_threshold.pdf"), p_a)

syb <- fread(file.path(input_dir, "08_SyB_coverage_EMR_long_for_plot.tsv"))
syb <- syb[!is.na(sample_level_median_value) & sample_level_median_value > 0]
syb[, mod_type := factor(mod_type, levels = mod_levels)]
syb[, metric := factor(metric, levels = c("coverage", "EMR"))]

p_b <- ggplot(syb, aes(x = mod_type, y = sample_level_median_value, color = metric)) +
  geom_boxplot(position = position_dodge(width = 0.72), outlier.shape = NA, width = 0.55) +
  geom_point(position = position_jitterdodge(jitter.width = 0.11, dodge.width = 0.72),
             size = 1.25, alpha = 0.78) +
  scale_y_log10() +
  scale_color_manual(values = c("coverage" = "#4B5563", "EMR" = "#D97706")) +
  labs(x = "Modification type", y = "Sample-level median value", color = "Metric") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")
atomic_pdf(file.path(output_dir, "FigSyB_coverage_and_EMR_of_retained_sites.pdf"), p_b)

syc <- fread(file.path(input_dir, "09_SyC_modification_level_for_plot.tsv"))
syc[, mod_type := factor(mod_type, levels = mod_levels)]

p_c <- ggplot(syc, aes(x = mod_type, y = median_modification_level, color = mod_type)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.25, alpha = 0.78) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.04))) +
  scale_color_manual(values = c("m6A" = "#276FBF", "m5C" = "#C44536", "Psi" = "#2A9D8F")) +
  labs(x = "Modification type", y = "Median modification level") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "none")
atomic_pdf(file.path(output_dir, "FigSyC_median_modification_level_of_retained_sites.pdf"), p_c)

cat("Wrote SyA/SyB/SyC PDFs to ", output_dir, "\n", sep = "")
