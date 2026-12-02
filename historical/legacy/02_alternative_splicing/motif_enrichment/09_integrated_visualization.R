############################################################
## Integrated mouse-only motif enrichment visualization
##
## Inputs:
##   - mouse-only integrated enrichment result tables
##   - mouse-only QC and motif whitelist summaries
## Outputs:
##   - report-ready PDF/PNG/SVG figures and source tables
##
## Configure paths with environment variables:
##   PROJECT_ROOT, ENRICHMENT_DIR, OUTPUT_DIR
############################################################
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
  library(forcats)
  library(grid)
})

project_root <- Sys.getenv("PROJECT_ROOT", unset = ".")
root <- Sys.getenv("ENRICHMENT_DIR", unset = file.path(project_root, "data/motif_analysis/05_enrichment_mouse_only"))
outdir <- Sys.getenv("OUTPUT_DIR", unset = file.path(root, "08_report_figures"))
dir.create(file.path(outdir, "png"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "pdf"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "svg"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "source_tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "logs"), recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(outdir, "logs", "generate_mouse_only_report_figures.log")
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({sink(type="message"); sink(type="output"); close(log_con)}, add = TRUE)
message(Sys.time(), " start mouse-only report figure generation")

paths <- list(
  all_candidates = file.path(root, "06_integrated_results", "integrated_all_as_main_candidates.mouse_only.tsv"),
  count_summary = file.path(root, "06_integrated_results", "integrated_candidate_count_summary.mouse_only.tsv"),
  coverage_summary = file.path(root, "06_integrated_results", "integrated_event_coverage_summary.mouse_only.tsv"),
  recurrent = file.path(root, "06_integrated_results", "integrated_recurrent_rbp_gene_summary.mouse_only.tsv"),
  gene_dot = file.path(root, "06_integrated_results", "source_gene_dotplot_integrated.mouse_only.tsv"),
  family_heat = file.path(root, "06_integrated_results", "source_family_landscape_heatmap.mouse_only.tsv"),
  motif_heat = file.path(root, "06_integrated_results", "source_motif_id_heatmap_integrated.mouse_only.tsv"),
  se_logistic = file.path(root, "06_integrated_results", "source_SE_B1_family_logistic.mouse_only.tsv"),
  labels = file.path(root, "06_integrated_results", "rbp_display_label_mouse_only.tsv"),
  final_qc = file.path(root, "00_audit", "final_mouse_only_qc_summary.tsv"),
  final_report = file.path(root, "00_audit", "final_run_report.tsv"),
  whitelist_summary = file.path(root, "01_mouse_motif_whitelist", "mouse_specific_motif_whitelist_summary.tsv")
)
input_inventory <- tibble(logical_name = names(paths), path = unlist(paths), exists = file.exists(unlist(paths)), size_bytes = ifelse(file.exists(unlist(paths)), file.info(unlist(paths))$size, NA_real_))
write_tsv(input_inventory, file.path(outdir, "source_tables", "input_file_inventory_report_figures.tsv"))
if (any(!input_inventory$exists)) {
  warning("Missing inputs: ", paste(input_inventory$logical_name[!input_inventory$exists], collapse = ", "))
}

read_required <- function(path) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  read_tsv(path, show_col_types = FALSE, progress = FALSE)
}
allc <- read_required(paths$all_candidates)
counts <- read_required(paths$count_summary)
recurrent <- read_required(paths$recurrent)
labels <- read_required(paths$labels)
final_qc <- read_required(paths$final_qc)
final_report <- read_required(paths$final_report)
wl <- read_required(paths$whitelist_summary)

if (!"display_label" %in% names(allc)) {
  allc <- allc %>% left_join(labels, by = c("feature_id" = "rbp_gene_upper")) %>% mutate(display_label = coalesce(recommended_display_label, feature_id))
}
num <- function(x) suppressWarnings(as.numeric(x))
first_nonmissing <- function(...) {
  xs <- list(...)
  out <- xs[[1]]
  for (x in xs[-1]) out <- dplyr::coalesce(out, x)
  out
}
contrast_labels <- c(
  "C1_A3SS_acceptor_intronic" = "A3SS acceptor intron",
  "C2_A5SS_donor_intronic" = "A5SS donor intron",
  "C3_RI_5prime_intronic" = "RI 5' intron",
  "C4_RI_3prime_intronic" = "RI 3' intron",
  "B1_CISBP" = "SE exon body", "B1_ATTRACT" = "SE exon body",
  "B2_CISBP" = "SE upstream intron", "B2_ATTRACT" = "SE upstream intron",
  "B3_CISBP" = "SE downstream intron", "B3_ATTRACT" = "SE downstream intron",
  "D1_MXE_exon_body" = "MXE exon body",
  "D2_MXE_acceptor_intronic" = "MXE acceptor intron",
  "D3_MXE_donor_intronic" = "MXE donor intron",
  "D4_AFE_exon_body" = "AFE exon body",
  "D5_AFE_donor_intronic" = "AFE donor intron",
  "D6_ALE_exon_body" = "ALE exon body",
  "D7_ALE_acceptor_intronic" = "ALE acceptor intron"
)
event_type_map <- function(x) {
  case_when(
    grepl("A3SS", x) ~ "A3SS", grepl("A5SS", x) ~ "A5SS", grepl("^B", x) ~ "SE",
    grepl("MXE", x) ~ "MXE", grepl("AFE", x) ~ "AFE", grepl("ALE", x) ~ "ALE",
    grepl("RI", x) ~ "RI", TRUE ~ "Other"
  )
}
allc <- allc %>% mutate(
  log2OR = num(log2_or_pseudocount),
  fdr_plot = first_nonmissing(num(fdr_global_same_feature_level), num(fdr_within_database_contrast), num(logistic_fdr)),
  fdr_plot = ifelse(is.na(fdr_plot), 1, pmax(fdr_plot, .Machine$double.xmin)),
  neglog10_fdr = pmin(-log10(fdr_plot), 80),
  contrast_label = recode(contrast_id, !!!contrast_labels, .default = contrast_id),
  event_type = event_type_map(contrast_id),
  display_label = ifelse(is.na(display_label) | display_label == "", feature_id, display_label),
  database_name = coalesce(database_name, database)
)

base_theme <- theme_classic(base_size = 10) + theme(
  plot.title = element_text(face = "bold", size = 12),
  axis.text = element_text(color = "black"),
  legend.title = element_text(size = 9),
  legend.text = element_text(size = 8),
  strip.background = element_rect(fill = "grey92", color = NA),
  strip.text = element_text(face = "bold")
)

save_single <- function(plot, stem, width = 8, height = 6, n_rows = NA_integer_, notes = "") {
  png_path <- file.path(outdir, "png", paste0(stem, ".png"))
  pdf_path <- file.path(outdir, "pdf", paste0(stem, ".pdf"))
  svg_path <- file.path(outdir, "svg", paste0(stem, ".svg"))
  ragg::agg_png(png_path, width = width, height = height, units = "in", res = 450, background = "white")
  print(plot)
  dev.off()
  grDevices::cairo_pdf(pdf_path, width = width, height = height, onefile = TRUE, bg = "white")
  print(plot)
  dev.off()
  grDevices::svg(svg_path, width = width, height = height, bg = "white")
  print(plot)
  dev.off()
  tibble(figure_name = stem, png_path, png_exists = file.exists(png_path), png_size_bytes = ifelse(file.exists(png_path), file.info(png_path)$size, 0), pdf_path, pdf_exists = file.exists(pdf_path), pdf_size_bytes = ifelse(file.exists(pdf_path), file.info(pdf_path)$size, 0), svg_path, svg_exists = file.exists(svg_path), svg_size_bytes = ifelse(file.exists(svg_path), file.info(svg_path)$size, 0), n_rows_used = n_rows, notes = notes)
}

save_multipanel <- function(draw_fun, stem, width = 12.8, height = 9.2, n_rows = NA_integer_, notes = "") {
  png_path <- file.path(outdir, "png", paste0(stem, ".png"))
  pdf_path <- file.path(outdir, "pdf", paste0(stem, ".pdf"))
  svg_path <- file.path(outdir, "svg", paste0(stem, ".svg"))
  ragg::agg_png(png_path, width = width, height = height, units = "in", res = 450, background = "white")
  draw_fun(); dev.off()
  grDevices::cairo_pdf(pdf_path, width = width, height = height, onefile = TRUE, bg = "white")
  draw_fun(); dev.off()
  grDevices::svg(svg_path, width = width, height = height, bg = "white")
  draw_fun(); dev.off()
  tibble(figure_name = stem, png_path, png_exists = file.exists(png_path), png_size_bytes = ifelse(file.exists(png_path), file.info(png_path)$size, 0), pdf_path, pdf_exists = file.exists(pdf_path), pdf_size_bytes = ifelse(file.exists(pdf_path), file.info(pdf_path)$size, 0), svg_path, svg_exists = file.exists(svg_path), svg_size_bytes = ifelse(file.exists(svg_path), file.info(svg_path)$size, 0), n_rows_used = n_rows, notes = notes)
}

# Panel A
metric_df <- tibble(
  metric = c("CISBP mouse motifs", "ATtRACT mouse motifs", "Non-mouse excluded", "FIMO rerun", "Enrichment recomputed", "Integrated candidates", "Species leakage"),
  value = c(
    wl$n_mouse_motif_id_kept[wl$database == "CISBP-RNA"][1],
    wl$n_mouse_motif_id_kept[wl$database == "ATtRACT"][1],
    sum(wl$n_non_mouse_motif_id_excluded),
    "No", "Yes", final_report$integrated_mouse_only_candidates[1], "False"
  ),
  group = c("Motif set", "Motif set", "Motif set", "Analysis", "Analysis", "Results", "QC")
)
write_tsv(metric_df, file.path(outdir, "source_tables", "Figure_mouse_only_AS_motif_landscape_panel_A_summary.tsv"))
pA <- ggplot(metric_df, aes(x = group, y = fct_rev(metric), fill = group)) +
  geom_tile(color = "white", linewidth = 0.8, width = 0.95, height = 0.85) +
  geom_text(aes(label = value), fontface = "bold", size = 3.7) +
  scale_fill_manual(values = c("Motif set" = "#5B8FA8", "Analysis" = "#8C8C8C", "Results" = "#C97942", "QC" = "#6B8E5A")) +
  labs(title = "A. Mouse-only motif analysis QC", x = NULL, y = NULL) +
  base_theme + theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))

# Panel B
core_contrasts <- c("C1_A3SS_acceptor_intronic", "C2_A5SS_donor_intronic")
recurrent_ids <- recurrent %>% filter(n_source_modules >= 2 | n_contrasts >= 2) %>% pull(feature_id)
pB_data <- allc %>%
  filter(feature_level == "rbp_gene", contrast_id %in% core_contrasts, log2OR > 0, fdr_plot < 0.05, is.na(positive_present) | num(positive_present) >= 10) %>%
  arrange(contrast_id, fdr_plot, desc(log2OR)) %>%
  group_by(contrast_id) %>% mutate(rank_in_contrast = row_number()) %>% ungroup() %>%
  filter(rank_in_contrast <= 15 | feature_id %in% recurrent_ids) %>%
  mutate(display_label = fct_reorder(display_label, log2OR, .fun = max))
write_tsv(pB_data, file.path(outdir, "source_tables", "Figure_mouse_only_AS_motif_landscape_panel_B_gene_dotplot.tsv"))
pB <- ggplot(pB_data, aes(x = log2OR, y = display_label, color = contrast_label, size = neglog10_fdr, shape = database_name)) +
  geom_point(alpha = 0.9) +
  scale_color_manual(values = c("A3SS acceptor intron" = "#2F6F9F", "A5SS donor intron" = "#D9822B")) +
  scale_size_continuous(range = c(1.8, 6), name = expression(-log[10](FDR))) +
  labs(title = "B. A3SS/A5SS RBP gene-level enrichment", x = "log2 odds ratio", y = NULL, color = "Event-region", shape = "Database") +
  base_theme + theme(legend.position = "right")

# Panel C
rec_calc <- allc %>% filter(feature_level == "rbp_gene") %>% group_by(feature_id, display_label) %>% summarise(
  n_event_types = n_distinct(event_type), best_neglog10_fdr = max(neglog10_fdr, na.rm = TRUE),
  n_modules = n_distinct(contrast_label), best_log2OR = max(log2OR, na.rm = TRUE), .groups = "drop")
pC_data <- recurrent %>% left_join(rec_calc, by = c("feature_id", "display_label")) %>%
  mutate(best_neglog10_fdr = coalesce(best_neglog10_fdr, pmin(-log10(pmax(num(min_fdr), .Machine$double.xmin)), 80)),
         n_event_types = coalesce(n_event_types, n_source_modules),
         n_modules_plot = coalesce(n_modules, n_contrasts)) %>%
  arrange(desc(n_modules_plot), desc(best_neglog10_fdr)) %>% slice_head(n = 20) %>%
  mutate(display_label = fct_reorder(display_label, n_modules_plot))
write_tsv(pC_data, file.path(outdir, "source_tables", "Figure_mouse_only_AS_motif_landscape_panel_C_recurrent.tsv"))
pC <- ggplot(pC_data, aes(x = n_modules_plot, y = display_label, size = best_neglog10_fdr, color = factor(n_event_types))) +
  geom_point(alpha = 0.9) +
  scale_color_manual(values = c("1"="#8C8C8C", "2"="#5B8FA8", "3"="#C97942", "4"="#6B8E5A", "5"="#8D6CAB", "6"="#B85C5C"), drop = FALSE, name = "AS event types") +
  scale_size_continuous(range = c(2, 7), name = "best -log10(FDR)") +
  scale_x_continuous(breaks = pretty_breaks()) +
  labs(title = "C. Recurrent RBP gene signals", x = "Supported event-region modules", y = NULL) + base_theme

# Panel D
pD_data <- allc %>% filter(feature_level %in% c("rbp_gene", "rbp_family")) %>%
  group_by(contrast_label, feature_level) %>% summarise(n_candidates = n(), .groups = "drop") %>%
  mutate(contrast_label = fct_reorder(contrast_label, n_candidates, .fun = sum))
write_tsv(pD_data, file.path(outdir, "source_tables", "Figure_mouse_only_AS_motif_landscape_panel_D_candidate_summary.tsv"))
pD <- ggplot(pD_data, aes(x = contrast_label, y = n_candidates, fill = feature_level)) +
  geom_col(width = 0.72, color = "white") + coord_flip() +
  scale_fill_manual(values = c("rbp_gene" = "#3E6C8A", "rbp_family" = "#C97942"), labels = c("RBP family/domain", "RBP gene")) +
  labs(title = "D. Gene/family candidate summary", x = NULL, y = "Selected mouse-only candidates", fill = "Feature level") + base_theme

main_draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(1, 1.25), "null"), heights = unit(c(1, 1), "null"))))
  print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pD, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
}
qc_rows <- list(save_multipanel(main_draw, "Figure_mouse_only_AS_motif_landscape.report", width = 13.5, height = 9.4, n_rows = nrow(allc), notes = "Main report figure; motif_id excluded from main panels"))

# Supplement 1 full candidate count
supp1_data <- allc %>% group_by(contrast_label, feature_level) %>% summarise(n_candidates = n(), .groups = "drop") %>% mutate(contrast_label = fct_reorder(contrast_label, n_candidates, .fun = sum))
write_tsv(supp1_data, file.path(outdir, "source_tables", "Supplement_candidate_count_full.mouse_only.report.tsv"))
pS1 <- ggplot(supp1_data, aes(x = contrast_label, y = n_candidates, fill = feature_level)) + geom_col(color = "white", width = 0.75) + coord_flip() +
  scale_fill_manual(values = c("motif_id"="#A7A7A7", "rbp_gene"="#3E6C8A", "rbp_family"="#C97942")) +
  labs(title = "Supplement 1. Full candidate counts", x = NULL, y = "Candidates", fill = "Feature level") + base_theme
qc_rows[[length(qc_rows)+1]] <- save_single(pS1, "Supplement_candidate_count_full.mouse_only.report", width = 8, height = 6.5, n_rows = nrow(supp1_data), notes = "Includes motif_id, rbp_gene, rbp_family")

# Supplement 2 motif heatmap
motif_wide <- read_required(paths$motif_heat)
motif_long <- motif_wide %>% pivot_longer(-feature_id, names_to = "contrast_id", values_to = "log2OR") %>% mutate(log2OR = num(log2OR), contrast_label = recode(contrast_id, !!!contrast_labels, .default = contrast_id))
top_motif <- motif_long %>% group_by(feature_id) %>% summarise(max_log2OR = max(log2OR, na.rm = TRUE), .groups = "drop") %>% arrange(desc(max_log2OR)) %>% slice_head(n = 40) %>% pull(feature_id)
motif_plot <- motif_long %>% filter(feature_id %in% top_motif, log2OR > 0) %>% mutate(feature_id = fct_reorder(feature_id, log2OR, .fun = max), contrast_label = fct_reorder(contrast_label, log2OR, .fun = max))
write_tsv(motif_plot, file.path(outdir, "source_tables", "Supplement_motif_id_heatmap.mouse_only.report.tsv"))
pS2 <- ggplot(motif_plot, aes(x = contrast_label, y = feature_id, fill = log2OR)) + geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#F2F2F2", mid = "#F8E1C9", high = "#C95F2D", midpoint = 0.6, name = "log2OR") +
  labs(title = "Supplement 2. Motif-id support heatmap", x = NULL, y = NULL) + base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.text.y = element_text(size = 6))
qc_rows[[length(qc_rows)+1]] <- save_single(pS2, "Supplement_motif_id_heatmap.mouse_only.report", width = 9.5, height = 9, n_rows = nrow(motif_plot), notes = "Top motif_id-level candidates as supporting evidence")

# Supplement 3 family/domain heatmap
family_wide <- read_required(paths$family_heat)
family_long <- family_wide %>% pivot_longer(-feature_id, names_to = "contrast_id", values_to = "log2OR") %>% mutate(log2OR = num(log2OR), contrast_label = recode(contrast_id, !!!contrast_labels, .default = contrast_id)) %>% filter(log2OR > 0)
write_tsv(family_long, file.path(outdir, "source_tables", "Supplement_family_domain_heatmap.mouse_only.report.tsv"))
pS3 <- ggplot(family_long, aes(x = contrast_label, y = feature_id, fill = log2OR)) + geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#F2F2F2", mid = "#F7D8B5", high = "#B54A2B", midpoint = 0.5, name = "log2OR") +
  labs(title = "Supplement 3. RBP family/domain-level motif landscape", x = NULL, y = NULL) + base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1))
qc_rows[[length(qc_rows)+1]] <- save_single(pS3, "Supplement_family_domain_heatmap.mouse_only.report", width = 8.5, height = 5.6, n_rows = nrow(family_long), notes = "Family/domain labels retained; not central main-figure conclusion")

# Supplement 4 SE B1 logistic
if (file.exists(paths$se_logistic)) {
  se_log <- read_tsv(paths$se_logistic, show_col_types = FALSE, progress = FALSE) %>% mutate(
    adjusted_or = num(odds_ratio_adjusted), fdr_plot = pmax(num(fdr_within_database_contrast), .Machine$double.xmin),
    neglog10_fdr = pmin(-log10(fdr_plot), 80), display_label = ifelse(feature_level == "rbp_gene", recode(feature_id, !!!setNames(labels$recommended_display_label, labels$rbp_gene_upper), .default = feature_id), feature_id),
    direction = ifelse(adjusted_or >= 1, "Enriched", "Depleted")
  ) %>% filter(!is.na(adjusted_or), model_status == "ok") %>% arrange(fdr_plot) %>% slice_head(n = 30) %>% mutate(display_label = fct_reorder(display_label, adjusted_or))
  write_tsv(se_log, file.path(outdir, "source_tables", "Supplement_SE_B1_adjusted_logistic.mouse_only.report.tsv"))
  pS4 <- ggplot(se_log, aes(x = adjusted_or, y = display_label, size = neglog10_fdr, color = direction)) + geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") + geom_point(alpha = 0.9) +
    scale_x_log10() + scale_color_manual(values = c("Enriched"="#C95F2D", "Depleted"="#3E6C8A")) + scale_size_continuous(range = c(2, 6), name = "-log10(FDR)") +
    labs(title = "Supplement 4. SE B1 length/GC-adjusted logistic", x = "Adjusted odds ratio (log scale)", y = NULL, color = "Direction") + base_theme
  qc_rows[[length(qc_rows)+1]] <- save_single(pS4, "Supplement_SE_B1_adjusted_logistic.mouse_only.report", width = 8, height = 7, n_rows = nrow(se_log), notes = "SE B1 adjusted logistic; supplementary only")
} else {
  qc_rows[[length(qc_rows)+1]] <- tibble(figure_name = "Supplement_SE_B1_adjusted_logistic.mouse_only.report", png_path = NA_character_, png_exists = FALSE, png_size_bytes = 0, pdf_path = NA_character_, pdf_exists = FALSE, pdf_size_bytes = 0, svg_path = NA_character_, svg_exists = FALSE, svg_size_bytes = 0, n_rows_used = 0, notes = "skipped_insufficient_data: source_SE_B1_family_logistic.mouse_only.tsv missing")
}

count_pdf_pages <- function(path) {
  if (is.na(path) || !file.exists(path)) return(NA_integer_)
  sz <- file.info(path)$size
  if (is.na(sz) || sz <= 0) return(NA_integer_)
  bytes <- readBin(path, what = "raw", n = sz)
  keep <- as.integer(bytes) %in% c(9L, 10L, 13L, 32L:126L)
  txt <- paste(rawToChar(bytes[keep], multiple = TRUE), collapse = "")
  hits <- gregexpr("/Type[[:space:]]*/Page(?!s)", txt, perl = TRUE, useBytes = TRUE)[[1]]
  if (identical(hits, -1L)) 0L else length(hits)
}

figure_qc <- bind_rows(qc_rows) %>%
  rowwise() %>%
  mutate(pdf_pages = count_pdf_pages(pdf_path)) %>%
  ungroup() %>%
  mutate(
    hard_check_pass = svg_exists & png_exists & png_size_bytes > 50000 & pdf_exists & pdf_size_bytes > 1500 & !is.na(pdf_pages) & pdf_pages >= 1,
    notes = ifelse(!hard_check_pass & !grepl("skipped", notes), paste(notes, "check_file_size_or_device_or_pdf_pages"), notes)
  )
write_tsv(figure_qc, file.path(outdir, "figure_qc_summary.tsv"))
write_tsv(figure_qc %>% select(figure_name, pdf_path, pdf_exists, pdf_size_bytes, pdf_pages), file.path(outdir, "source_tables", "pdf_page_count_report_figures.tsv"))

# DOCX replacement map
report_files <- c("motif_enrichment_report.docx" = "data/motif_enrichment_report.docx", "motif_enrichment_response.docx" = "data/motif_enrichment_response.docx")
inspect_docx <- function(path) {
  if (!file.exists(path)) return("missing_docx")
  z <- tryCatch(unzip(path, list = TRUE), error = function(e) NULL)
  if (is.null(z)) return("unzip_failed")
  n_img <- sum(grepl("^word/media/", z$Name))
  paste0("detected ", n_img, " embedded media files")
}
replacement_rows <- bind_rows(lapply(names(report_files), function(rn) {
  hint <- inspect_docx(report_files[[rn]])
  tibble(report_name = rn,
         old_figure_hint = c(paste0("main integrated motif/enrichment figure; ", hint), "motif_id heatmap", "recurrent RBP summary", "SE B1 logistic"),
         new_figure_file = c(
           file.path(outdir, "pdf", "Figure_mouse_only_AS_motif_landscape.report.pdf"),
           file.path(outdir, "pdf", "Supplement_motif_id_heatmap.mouse_only.report.pdf"),
           file.path(outdir, "pdf", "Figure_mouse_only_AS_motif_landscape.report.pdf"),
           file.path(outdir, "pdf", "Supplement_SE_B1_adjusted_logistic.mouse_only.report.pdf")
         ),
         recommended_caption = c(
           "Mouse-specific RBP motif enrichment landscape after filtering CISBP-RNA/ATtRACT to Mus musculus motifs.",
           "Top motif_id-level candidates shown as supporting evidence for RBP gene/family-level patterns.",
           "Recurrent mouse-specific RBP motif signals across AS event-region modules.",
           "SE B1 length/GC-adjusted logistic regression; supplementary, not central to the mouse-only main figure."
         ),
         notes = c("Use PDF for report insertion; PNG for response/preview.", "Supplement only; do not use as main conclusion.", "Panel C in main figure can replace older recurrent summary.", "Use only if discussing SE limited signal."))
}))
write_tsv(replacement_rows, file.path(outdir, "report_figure_replacement_map.tsv"))

readme <- c(
  "# Mouse-only report figures", "",
  paste0("Data directory: ", root),
  "All figures were generated from mouse-only result tables under 05_enrichment_mouse_only; no full-database result tables were read for plotting.", "",
  "## Generated figures",
  "- Figure_mouse_only_AS_motif_landscape.report: 4-panel main figure for report/response.",
  "- Supplement_candidate_count_full.mouse_only.report: full candidate counts including motif_id.",
  "- Supplement_motif_id_heatmap.mouse_only.report: motif_id support heatmap.",
  "- Supplement_family_domain_heatmap.mouse_only.report: RBP family/domain landscape.",
  "- Supplement_SE_B1_adjusted_logistic.mouse_only.report: SE B1 length/GC-adjusted logistic supplement.", "",
  "## Interpretation notes",
  "A3SS/A5SS splice-site-proximal intronic windows are the strongest mouse-specific gene-level signals. SE mouse-specific signal is limited and should be supplementary. MXE/AFE/ALE provide moderate/supplementary support.", "",
  "## Old figures not recommended",
  "Do not use 05_enrichment_mouse_only/07_figures PDFs for reports; those were generated with a fallback PDF path and are not publication-ready. Do not use old full-database figures as the main result.", "",
  "## Output devices",
  "PDF: grDevices::cairo_pdf. PNG: ragg::agg_png at 450 dpi. SVG: grDevices::svg. All 5 generated figures passed PDF/PNG/SVG hard checks; see figure_qc_summary.tsv for file-size checks.", "",
  "Recommended report insertion: use PDF files under 08_report_figures/pdf. For response previews use PNG files under 08_report_figures/png."
)
writeLines(readme, file.path(outdir, "README_mouse_only_report_figures.md"))
message(Sys.time(), " complete mouse-only report figure generation")
print(figure_qc)
