# Compute from prepared ont_annot and illumina_annot version-resolved frames and the defined safe_cor helper; archive plot route is separate.
# Source: B16:1015-1072
# Selected analytical source for inspection. Load the named original objects or use the tested downstream route.
library(data.table)
min_gene_tpm <- 1
min_transcript_tpm <- 0.1
# Requires sample_ids, safe_cor, logmsg and write_tsv from original setup.
## Gene-level TPM for annotated transcripts
ont_annot_gene <- ont_annot[, .(ont_annotated_gene_tpm = sum(tpm)),
  by = .(gene_id_gencode, sample_id)]
illumina_annot_gene <- illumina_annot[, .(illumina_annotated_gene_tpm = sum(illumina_tpm)),
  by = .(gene_id_gencode, sample_id)]

## Transcript usage per platform
ont_annot[ont_annot_gene, ont_annotated_gene_tpm := i.ont_annotated_gene_tpm,
  on = .(gene_id_gencode, sample_id)]
ont_annot[, ont_usage := tpm / ont_annotated_gene_tpm]
ont_annot[ont_annotated_gene_tpm <= 0, ont_usage := NA_real_]

illumina_annot[illumina_annot_gene, illumina_annotated_gene_tpm := i.illumina_annotated_gene_tpm,
  on = .(gene_id_gencode, sample_id)]
illumina_annot[, illumina_usage := illumina_tpm / illumina_annotated_gene_tpm]
illumina_annot[illumina_annotated_gene_tpm <= 0, illumina_usage := NA_real_]

## Per-sample concordance
logmsg("Computing ONT vs Illumina concordance per sample")
concordance_by_sample <- rbindlist(lapply(sample_ids, function(sid) {
  o <- ont_annot_gene[sample_id == sid]
  i <- illumina_annot_gene[sample_id == sid]
  common_genes <- merge(o, i, by = "gene_id_gencode")
  common_genes <- common_genes[ont_annotated_gene_tpm >= min_gene_tpm &
                               illumina_annotated_gene_tpm >= min_gene_tpm]
  n_genes <- nrow(common_genes)
  if (n_genes < 10) {
    return(data.table(sample_id = sid, n_common_genes = n_genes,
      gene_tpm_spearman = NA_real_, gene_tpm_pearson = NA_real_,
      tx_tpm_spearman = NA_real_, tx_usage_spearman = NA_real_,
      n_common_transcripts = NA_integer_, n_common_usage_features = NA_integer_))
  }
  sc_gene_s <- safe_cor(common_genes$ont_annotated_gene_tpm, common_genes$illumina_annotated_gene_tpm, "spearman")
  sc_gene_p <- safe_cor(common_genes$ont_annotated_gene_tpm, common_genes$illumina_annotated_gene_tpm, "pearson")

  ## Transcript-level
  ot <- ont_annot[sample_id == sid & gene_id_gencode %in% common_genes$gene_id_gencode]
  it <- illumina_annot[sample_id == sid & gene_id_gencode %in% common_genes$gene_id_gencode]
  merged_tx <- merge(ot[, .(transcript_id, gene_id_gencode, ont_tpm = tpm, ont_usage)],
    it[, .(transcript_id, gene_id_gencode, illumina_tpm, illumina_usage)],
    by = c("transcript_id", "gene_id_gencode"))
  merged_tx <- merged_tx[ont_tpm > min_transcript_tpm | illumina_tpm > min_transcript_tpm]
  n_tx <- nrow(merged_tx)
  sc_tx <- safe_cor(merged_tx$ont_tpm, merged_tx$illumina_tpm, "spearman")
  sc_usage <- safe_cor(merged_tx$ont_usage, merged_tx$illumina_usage, "spearman")

  data.table(sample_id = sid, n_common_genes = n_genes,
    gene_tpm_spearman = sc_gene_s$cor, gene_tpm_pearson = sc_gene_p$cor,
    tx_tpm_spearman = sc_tx$cor, tx_usage_spearman = sc_usage$cor,
    n_common_transcripts = n_tx, n_common_usage_features = n_tx)
}), fill = TRUE)
write_tsv(concordance_by_sample, "07_ont_illumina_annotated_usage_concordance_by_sample.tsv")

## ONT-Illumina long table
ont_illumina_long <- merge(ont_annot[, .(transcript_id, gene_id_gencode, sample_id, ont_tpm = tpm, ont_usage)],
  illumina_annot[, .(transcript_id, gene_id_gencode, sample_id, illumina_tpm, illumina_usage)],
  by = c("transcript_id", "gene_id_gencode", "sample_id"), all = TRUE)
write_tsv(ont_illumina_long, "07_ont_illumina_annotated_usage_long.tsv")
