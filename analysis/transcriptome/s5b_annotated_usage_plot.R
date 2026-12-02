# Plot the saved annotated shared quantification and usage Spearman statistics. Original per-platform denominator code is supplied separately.
# Source: B16:1112-1130
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript s5b_annotated_usage_plot.R FS5B_USAGE_ARCHIVE OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==2L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
concordance_by_sample <- fread(args[1L])
output_dir <- out
gB <- ggplot(concordance_by_sample[!is.na(tx_tpm_spearman)],
  aes(x = "ONT vs Illumina", y = tx_tpm_spearman)) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, color = "steelblue") +
  labs(x = "", y = "Transcript TPM Spearman correlation",
       title = "ONT vs Illumina annotated transcript TPM") +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "Fig07B_annotated_transcript_TPM_ONT_vs_Illumina_correlation.pdf"),
  gB, width = 6, height = 5, device = "pdf")

gC <- ggplot(concordance_by_sample[!is.na(tx_usage_spearman)],
  aes(x = "ONT vs Illumina", y = tx_usage_spearman)) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, color = "steelblue") +
  labs(x = "", y = "Transcript usage Spearman correlation",
       title = "ONT vs Illumina annotated transcript usage") +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "Fig07C_annotated_transcript_usage_ONT_vs_Illumina_correlation.pdf"),
  gC, width = 6, height = 5, device = "pdf")
