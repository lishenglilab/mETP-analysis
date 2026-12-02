# Historical within/between-group usage Spearman. Degree of frozen equivalence limited to existing rounded pair-summary anchors.
# Source: B16:517-529
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s8_transcript_usage_pairs.R S8_USAGE_PAIRS OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
library(data.table)
library(ggplot2)
p_main <- fread(args[1L])[used_for_main_plot == TRUE]
output_dir <- out
wt_pval <- suppressWarnings(wilcox.test(
  p_main[pair_type == "within_group", spearman_usage],
  p_main[pair_type == "between_group", spearman_usage]
)$p.value)
gB <- ggplot(p_main, aes(x = pair_type, y = spearman_usage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "red") +
  geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  labs(x = "", y = "Spearman correlation of transcript usage",
       title = "Within vs Between group transcript usage",
       subtitle = sprintf("Wilcoxon P = %.2e", wt_pval)) +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "Fig03B_within_vs_between_transcript_usage_spearman.pdf"),
  gB, width = 6, height = 5, device = "pdf")
