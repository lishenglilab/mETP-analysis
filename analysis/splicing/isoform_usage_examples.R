# Historical ONT expression pies for Slc41a3 and Map3k8. Structures/model and composite assembly are separate.
# Source: B08:1-213, B08:225-234
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript isoform_usage_examples.R TPM_CURRENT META-F2B OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==3L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
out_pdf <- file.path(out,"dominantTranscriptSwitchExamplePie_3categories.pdf")
library(ggplot2)


TPM <- readRDS(args[1L])

meta <- openxlsx::read.xlsx(
  args[2L]
)

meta$group <- ifelse(
  meta$Gender == "Neonatal",
  paste0(meta$Organ_name, "_Neonatal"),
  meta$Organ_name
)

expr <- TPM[["transcript"]][["L"]]

tx_id <- sub("_.*$", "", as.character(expr$ID))
gene_id <- sub("^[^_]+_", "", as.character(expr$ID))

categories <- c(
  "Adult-dominant",
  "Neonatal-dominant",
  "Others"
)

pie_colors <- c(
  "Adult-dominant"    = "#D7191C",
  "Neonatal-dominant" = "#2166AC",
  "Others"            = "#FFFFFF"
)

make_gene_pies <- function(
  gene,
  organ,
  adult_tx,
  neonatal_tx,
  threshold = 0.1
) {

  idx <- which(gene_id == gene)

  if (length(idx) == 0)
    stop("Gene not found: ", gene)

  ids <- tx_id[idx]

  if (!all(c(adult_tx, neonatal_tx) %in% ids))
    stop("One or both target transcripts are missing: ", organ)

  sample_groups <- c(
    Adult = organ,
    Neonatal = paste0(organ, "_Neonatal")
  )

  mean_tpm <- data.frame(
    transcript_id = ids,
    stringsAsFactors = FALSE
  )

  for (stage in names(sample_groups)) {
    samples <- as.character(
      meta$Sample_id[meta$group == sample_groups[[stage]]]
    )

    if (!length(samples) ||
        !all(samples %in% colnames(expr))) {
      stop("Sample mapping error: ", organ, " / ", stage)
    }

    mat <- as.matrix(expr[idx, samples, drop = FALSE])

    mean_tpm[[stage]] <- rowMeans(mat)
  }

  pies <- list()
  summaries <- list()

  for (stage in c("Adult", "Neonatal")) {

    df <- data.frame(
      transcript_id = mean_tpm$transcript_id,
      TPM = mean_tpm[[stage]]
    )

    df <- df[
      is.finite(df$TPM) & df$TPM > threshold,
      ,
      drop = FALSE
    ]

    df$category <- ifelse(
      df$transcript_id == adult_tx,
      "Adult-dominant",
      ifelse(
        df$transcript_id == neonatal_tx,
        "Neonatal-dominant",
        "Others"
      )
    )

    sums <- setNames(rep(0, 3), categories)

    for (cat in categories) {
      sums[cat] <- sum(df$TPM[df$category == cat])
    }

    if (sum(sums) <= 0)
      stop("No expressed transcripts: ", organ, " / ", stage)

    plot_df <- data.frame(
      category = factor(categories, levels = categories),
      fraction = as.numeric(sums / sum(sums))
    )

    legend_labels <- paste0(
      categories,
      " (",
      sprintf("%.2f", 100 * plot_df$fraction),
      "%)"
    )

    p <- ggplot(
      plot_df,
      aes(x = 1, y = fraction, fill = category)
    ) +
      geom_col(
        width = 1,
        color = "grey40",
        linewidth = 0.3
      ) +
      coord_polar(theta = "y") +
      scale_fill_manual(
        values = pie_colors,
        breaks = categories,
        labels = legend_labels,
        drop = FALSE
      ) +
      theme_void() +
      theme(
        plot.title = element_text(
          hjust = 0.5,
          size = 12
        ),
        legend.title = element_blank(),
        legend.text = element_text(size = 9)
      ) +
      ggtitle(paste(organ, stage))

    pies[[stage]] <- p

    plot_df$organ <- organ
    plot_df$stage <- stage
    summaries[[stage]] <- plot_df
  }

  list(
    pies = pies,
    summary = do.call(rbind, summaries)
  )
}

heart <- make_gene_pies(
  gene = "ENSMUSG00000030089.16",
  organ = "Heart",
  adult_tx = "ENSMUST00000032177.10",
  neonatal_tx = "ENSMUST00000044019.16"
)

lung <- make_gene_pies(
  gene = "ENSMUSG00000024235.12",
  organ = "Lung",
  adult_tx = "ENSMUST00000025078.10",
  neonatal_tx = "21e8309b-506a-430e-8ff3-9bf75556c765"
)

draw_pair <- function(p_adult, p_neonatal) {
  grid::grid.newpage()

  grid::pushViewport(
    grid::viewport(
      layout = grid::grid.layout(1, 2)
    )
  )

  print(
    p_adult,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1),
    newpage = FALSE
  )

  print(
    p_neonatal,
    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2),
    newpage = FALSE
  )

  grid::popViewport()
}

pdf(out_pdf, width = 12, height = 5)

draw_pair(heart$pies$Adult, heart$pies$Neonatal)
draw_pair(lung$pies$Adult, lung$pies$Neonatal)

dev.off()

print(heart$summary)
print(lung$summary)
