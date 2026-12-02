# Commands and expected outputs

Run from the repository root. Substitute the exact file identified in [DATA_REQUIREMENTS.tsv](DATA_REQUIREMENTS.tsv) for each example input. Use [ENTRYPOINT_CONTRACTS.tsv](ENTRYPOINT_CONTRACTS.tsv) for exact argument order and the data IDs required by each starting point. For commands with an output argument, choose a fresh directory.

```sh
python analysis/01_transcriptome/figure1de_detection.py inputs/TPM_CURRENT.RDS inputs/HISTORICAL_M29_GTF.gtf outputs/f1de
Rscript analysis/01_transcriptome/figure1ij_correlations.R inputs/ILLUMINA_TPM_CSV.csv inputs/ONT_TPM_CSV.csv inputs/M29_PLATFORM_REFERENCE.gtf outputs/f1ij-data
Rscript analysis/01_transcriptome/figure1ij_plot.R outputs/f1ij-data/samplewise_transcript_category_correlation_results.csv outputs/f1ij
Rscript analysis/01_transcriptome/specificity_plots.R inputs/CT-RT.RDS inputs/TPM_CURRENT.RDS outputs/specificity
Rscript analysis/01_transcriptome/s7c_replicate_support.R inputs/CT-RT.RDS inputs/TPM_CURRENT.RDS inputs/CT-META.RDS outputs/s7c
Rscript analysis/02_alternative_splicing/figure2g_historical.R inputs/CT-DOM.RDS outputs/f2g
Rscript analysis/01_transcriptome/figure1c_compute.R inputs/TPM_CURRENT.RDS inputs/TPM_HISTORICAL.RDS inputs/isoforms.gtf inputs/CAGE_TX_INTERSECT.tsv inputs/CHROMATIN_GENE_INTERSECT.tsv outputs/f1c-data
python analysis/01_transcriptome/figure1c_plot.py outputs/f1c-data/FIG1C_SOURCE_SUMMARY.tsv outputs/f1c
python analysis/01_transcriptome/figure1g.py --plot-source inputs/F1G_COUNTS.tsv --output-dir outputs/f1g
# Alternate Figure 1G starting point, with the per_sample/{ont,illumina} tree in place
python analysis/01_transcriptome/figure1g.py --disttable-run-dir inputs/F1G_DISTTABLE_RUN --output-dir outputs/f1g-counts
Rscript analysis/01_transcriptome/s5c_export.R inputs/S5C_CALLS.tsv inputs/S5C_CHECKPOINT.rds outputs/s5c
Rscript analysis/01_transcriptome/table_s2.R inputs/CT-RT.RDS inputs/TPM_CURRENT.RDS inputs/M29_TABLE_REFERENCE.gtf inputs/METP_TRANSCRIPT_IDS.csv inputs/META-F2B.xlsx outputs/ts2
Rscript analysis/02_alternative_splicing/figure2b_historical.R inputs/CT-IOE.ioe inputs/CT-PSI.tsv inputs/META-F2B.xlsx outputs/f2b
Rscript analysis/02_alternative_splicing/table_s4_historical.R inputs/CT-DOM.RDS inputs/M29_TABLE_REFERENCE.gtf inputs/METP_TRANSCRIPT_IDS.csv outputs/ts4
Rscript analysis/02_alternative_splicing/figure2de_solution_a.R inputs/CT-DOM.RDS inputs/TPM_CURRENT.RDS inputs/CT-META.RDS outputs/f2de-data
Rscript analysis/02_alternative_splicing/figure2d_plot.R outputs/f2de-data/Figure2D_counts.tsv outputs/f2d
Rscript analysis/02_alternative_splicing/figure2e_plot.R outputs/f2de-data/Figure2E_cells.tsv outputs/f2e
```

Figure 2G renders the historical adult/neonatal scatter and exports five-category counts. Frozen stacked percentages have a separate adoption check. Figure 1C writes the eight summary cells plus the model and cohort tables. Figure 1G emits `Figure1G_counts.tsv`, `Figure1G_summary.tsv` and the boxplot PDF/PNG. Its full-count mode applies one `readCount` weight per class. The recovered writer historically took the maximum among repeated weights, dropped classes with a missing group key, ignored missing compatible transcript IDs when counting distinct IDs, and emitted a missing fraction for zero totals. The archived manuscript set has positive denominators. S5C updates the sample/gene/transcript keyed TPM field. F2D renders 21 tissue bins and F2E renders the 84 approved cells and historical marginal plots.

```sh
Rscript analysis/03_epitranscriptome/figure3b.R inputs/F3B_CLASSIFY.RDS outputs/f3b
Rscript analysis/03_epitranscriptome/figure3j.R inputs/F3J_BIN_TESTS.RDS outputs/f3j
Rscript analysis/03_epitranscriptome/figure3h.R inputs/F3H_PATTERN.RDS inputs/H2_TPM.RDS inputs/H2_GROUPS.RDS inputs/F3H_BIOTYPE.RDS inputs/F3H_PC_OVERLAP.txt outputs/f3h
Rscript analysis/03_epitranscriptome/figure3cd.R inputs/F3CD_POOLED_REGION.RDS inputs/F3CD_TISSUE_REGION.RDS outputs/f3cd
Rscript analysis/03_epitranscriptome/figure3a.R inputs/F3_ANY_COUNTS.RDS inputs/F3_ALL_COUNTS.RDS outputs/f3a
Rscript analysis/03_epitranscriptome/figure3g.R inputs/F3G_RATIOS.RDS outputs/f3g
Rscript analysis/03_epitranscriptome/figure3i.R inputs/F3I_TESTS.RDS outputs/f3i
Rscript analysis/04_modification_splicing/figure4b.R inputs/F4B_JULY4_COUNTS.RDS outputs/f4b
Rscript analysis/04_modification_splicing/figure4d.R inputs/F4D_JUNE24_MOD_STAT.RDS outputs/f4d
Rscript analysis/04_modification_splicing/figure4g_liver.R inputs/S18C_SAVED_PSI_MEANS.RDS inputs/F4G_ARCHIVED_LIVER_PATTERNS.RDS inputs/S18C_EVENT_ROLES.RDS outputs/f4g
Rscript analysis/04_modification_splicing/s18b.R inputs/S18B_WIDTH_FREQUENCIES.tsv outputs/s18b
```

Figure 3C/D start at joined saved relative-position observations and use the historical unweighted density. Figure 3A renders the historical any-sample and all-sample pages. Later EMR QC is separate. Figure 4D emits the 700-cell count cube and plot. S18B emits a density PDF and an explicit KDE comparison table.

## H2 complete C scope

```sh
Rscript analysis/04_modification_splicing/h2_c_from_mapping.R inputs/H2_MAPPING.RDS inputs/H2_STRUCTURE.bed inputs/H2_PRIMARY_ELIGIBILITY_PSI.tsv inputs/H2_TPM.RDS inputs/H2_GROUPS.RDS outputs/h2-slices
Rscript analysis/04_modification_splicing/h2_c_aggregate.R outputs/h2-slices outputs/h2-ratios
Rscript analysis/04_modification_splicing/h2_plot_from_ratios.R outputs/h2-ratios/Figure4C_C_plot_data.rds outputs/h2-ratios/Figure4F_C_plot_data.rds outputs/h2-figures
Rscript analysis/04_modification_splicing/h2_table_s5.R outputs/h2-ratios/Figure4F_C_plot_data.rds outputs/ts5
Rscript analysis/04_modification_splicing/h2_heart_membership.R outputs/h2-ratios inputs/S18C_SAVED_PSI_MEANS.RDS inputs/S18C_EVENT_ROLES.RDS outputs/heart-data
Rscript analysis/04_modification_splicing/h2_plot_heart.R outputs/heart-data/S18C_Heart_membership.rds outputs/heart-data/S18C_Heart_tests.tsv outputs/heart
```

The mapping stage starts downstream of the historical caller and uses all 63 eligible tissue–chemistry slices. It uses the primary sample-level PSI for eligibility, per-group base R means, `>0.5`, the structural comparator anti-join and keyed TPM. Ratio generation preserves the historical 0/0 policy. Table S5 is a 147-test two-sided unpaired Wilcoxon family with BH adjustment. The plotting and S5 commands also accept the H2 archived multi-branch RDS objects through their `C` rows. The Heart command uses saved **stage-mean** PSI values. It changes only the Heart component of S18C. The historical liver panel stays on its separate archived input.

## Motif, proteogenomics and resource outputs

```sh
python analysis/02_alternative_splicing/alphagenome/08_observed_vs_pseudo_statistics.py --analysis-dir inputs/AG_SAVED_SCORES_ROOT --outdir outputs/s10-stats
python analysis/02_alternative_splicing/motif_enrichment/m5/compute_s3.py config/m5.local.json outputs/m5
python analysis/02_alternative_splicing/motif_enrichment/m5/plot_s11.py outputs/m5 outputs/s11
python analysis/05_proteogenomics/figure5_resource_overlap.py --sourceclass-fix-out inputs/RESOURCE_SCOPE --nc-raw-source-class inputs/NC_RAW_PRIMARY.tsv --outdir outputs/f5
python analysis/05_proteogenomics/s20_ab.py inputs/TS6_ORIGINAL_XLSX.xlsx outputs/s20ab
python analysis/05_proteogenomics/protein_group_classification/12_plot_final_figures.py --table-dir inputs/S20_FRAME_DIRECTORY --panel S20K --out-dir outputs/s20k
python analysis/05_proteogenomics/s21_c311.py inputs/C311_A.tsv inputs/C311_B.tsv inputs/C38_A_proof.pdf outputs/s21
python analysis/05_proteogenomics/table_s6_workbook.py inputs/R1_TABLE_S6.xlsx inputs/PD_GROUP_AUDIT.xlsx inputs/TS6_BASELINE_KEYS.tsv inputs/TS6_COUNTS.tsv outputs/ts6
Rscript analysis/07_resource_statistics/figure7b.R inputs/F7B_MAPPED_OBSERVATIONS.RDS outputs/f7b
Rscript analysis/07_resource_statistics/figure7c.R inputs/F7C_ORGAN_TPM.tsv outputs/f7c
Rscript analysis/07_resource_statistics/figure7d.R inputs/F7D_PD_TISSUE_QUANT.RDS outputs/f7d
```

Create `config/m5.local.json` from `config/m5.example.json`. The three stage directories and their manifests must match. S20A/B use the group workbook and distinct all-group and within-context denominators. S20C–M use named archived frames listed in the data map. Add one `--panel` argument per desired panel.

M5 assembly writes `results/M5_S3_CORRECTED.tsv` and the five S11 plot sources. Plotting can also start with the sealed M5 summary directory and its six verified source files. The archive is pinned byte-for-byte. The portable replay also verifies pinned contents, allowing differing source paths and equivalent decimal spellings in two audit fields. The S21 rendering preserves the verified standalone Panel A bytes and uses the selected HSP bin table for B. Table S6 retains the first 14 workbook columns and adds two group-level count columns. Figure 7B uses mapped observations and preserves historical genomic binning.

## Additional manuscript analyses

Use the exact argument order and data IDs in [ENTRYPOINT_CONTRACTS.tsv](ENTRYPOINT_CONTRACTS.tsv). Each direct command writes to a fresh output directory. [FIGURE_CODE_MAP.tsv](FIGURE_CODE_MAP.tsv) gives the stage scope and the evidence limits for each result.

- `sqanti_categories.R` emits `Figure1B_counts.tsv` after the historical singleton single-exon exclusion. `figure1h_compute.R` emits `correlation.RDS`, which `figure1h.R` accepts alongside the same sample metadata.
- `specificity_scores.R` emits `rt.RDS`. The historical heatmap/example and S7C entrypoints treat top-vs-second and top-vs-sum as distinct statistics.
- `ase_tissue_counts.R` emits `Fig2A_ASE_Counts_Proportions.tsv`. The top read-depth component is documented in `historical/analyses/figure2a_combined.R`. S8 pair plots accept the historical saved pair frames and apply their stored inclusion flags.
- `figure4e_region_lengths.R` uses ASE-region lengths and roles. `s18a_windows.R` uses 100 bp junction-distance bins. `s18b.R` uses the approved all-distance true exon-width input.
- `orf_origin_counts.R`, `protein_length.R`, `protein_conservation.R`, and `protein_stage_abundance.R` use the named historical protein objects. The MA display and strict stored-FC counts remain separate.
- `heart_candidate_mapping.R` accepts the provided selection as a one-column `protein_id_new` TSV. It maps that selection to original IDs and reports saved heart intensities. The selected source block records the prior protein-to-transcript/ORF join.
- The atlas totals are independently checked through `figure1c_compute.R` for transcript models and `resource_master_counts.py` for master protein groups. The Figure 7C entrypoint renders tissue-level counts.
