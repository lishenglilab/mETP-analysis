# Original prepared ONT/Illumina junction table logic uses .BY sample ID. Prepare the exact ONT expressed/STAR-junction frames first.
# Source: A11:461-502
# Selected analytical source for inspection. Load the named original objects or use the tested downstream route.
library(data.table)
ur_thresholds <- 1:5
logmsg <- message
# Load the prepared ont_expr_junctions and sj_all objects described in DATA_REQUIREMENTS.
## Compute support rates with corrected sample-specific matching.
logmsg("Computing sample-specific Illumina support rates.")
sj_support <- rbindlist(lapply(ur_thresholds, function(th) {
  sj_filtered <- sj_all[unique_reads >= th]

  by_sample <- ont_expr_junctions[, {
    sid <- .BY$sample_id

    ## This is the critical corrected line:
    ## use .BY$sample_id to avoid the data.table bug sample_id == sample_id.
    sj_sid <- unique(sj_filtered[sample_id == sid, junction_id])

    n_all <- .N
    n_annot <- sum(annotated_junction == TRUE)
    n_novel <- sum(annotated_junction == FALSE)

    is_supported <- junction_id %in% sj_sid

    n_sup_all <- sum(is_supported)
    n_sup_annot <- sum(annotated_junction == TRUE & is_supported)
    n_sup_novel <- sum(annotated_junction == FALSE & is_supported)

    .(
      n_drs_expressed_all = n_all,
      n_illumina_supported_all = n_sup_all,
      support_rate_all = ifelse(n_all > 0, n_sup_all / n_all, NA_real_),

      n_drs_expressed_annot = n_annot,
      n_illumina_supported_annot = n_sup_annot,
      support_rate_annot = ifelse(n_annot > 0, n_sup_annot / n_annot, NA_real_),

      n_drs_expressed_novel = n_novel,
      n_illumina_supported_novel = n_sup_novel,
      support_rate_novel = ifelse(n_novel > 0, n_sup_novel / n_novel, NA_real_),

      n_illumina_sj_junctions_at_threshold = length(sj_sid)
    )
  }, by = sample_id]

  by_sample[, threshold := th]
  by_sample
}), fill = TRUE)
