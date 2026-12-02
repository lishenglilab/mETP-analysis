# Use the stored main-plot pair flag and high-confidence PSI results; per-pair upstream reconstruction and assembled plot version remain bounded.
# Source: B16:855-892
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s8_psi_pair_plots.R S8_PSI_PAIRS S8_PSI_BY_TYPE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
library(data.table)
library(ggplot2)
psi_pair_all <- fread(args[1L])
psi_pair_by_type <- fread(args[2L])
output_dir <- out
psi_main <- psi_pair_all[used_for_main_plot == TRUE]
gA <- ggplot(psi_main[pair_type == "within_group"], aes(x = "Within Group",
  y = spearman_psi_highconf)) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, color = "red") +
  labs(x = "", y = "Spearman PSI correlation (high-conf events)",
       title = "Within-group PSI reproducibility") +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "Fig06A_within_group_PSI_spearman.pdf"),
  gA, width = 6, height = 5, device = "pdf")

wt_psi <- suppressWarnings(wilcox.test(
  psi_main[pair_type == "within_group", spearman_psi_highconf],
  psi_main[pair_type == "between_group", spearman_psi_highconf]
)$p.value)
gB <- ggplot(psi_main, aes(x = pair_type, y = spearman_psi_highconf)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "red") +
  geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  labs(x = "", y = "Spearman PSI correlation (high-conf)",
       title = "Within vs Between group PSI",
       subtitle = sprintf("Wilcoxon P = %.2e", wt_psi)) +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "Fig06B_within_vs_between_PSI_spearman.pdf"),
  gB, width = 6, height = 5, device = "pdf")

psi_type_main <- psi_pair_by_type[used_for_main_plot == TRUE]
gC <- ggplot(psi_type_main[pair_type == "within_group"],
  aes(x = event_type, y = spearman_psi)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "red") +
  geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  labs(x = "Event type", y = "Spearman PSI correlation (within-group, high-conf)",
       title = "PSI reproducibility by event type") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(output_dir, "Fig06C_PSI_spearman_by_event_type.pdf"),
  gC, width = 10, height = 6, device = "pdf")
