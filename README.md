# mETP manuscript analysis

This repository contains the analysis and plotting code for the mouse direct RNA sequencing and proteogenomics atlas. The code starts at the named expression matrices, caller summaries, transcript annotations, or other saved objects specified for each calculation.

| Code | Scope |
|---|---|
| `analysis/transcriptome/` | Transcript models, SQANTI3 classes, expression specificity, and ONT–Illumina comparisons |
| `analysis/splicing/` | Alternative-splicing detection, paired PSI summaries, and dominant isoforms |
| `6.modificationAnalysis/` and `7.modificationSplicing/` | Modification counts, positional distributions, and modification–splicing associations |
| `4.AlphaGenome/` and `5.motifEnrichment/m5/` | Saved-score comparisons, motif enrichment tables, and S11 plots |
| `analysis/proteogenomics/` and `3.6.classification_of_tdORF_protein_groups/` | ORF classification summaries, abundance, conservation, and protein-group evidence |
| `8.resourceStatistics/` | Atlas resource figure summaries |
| `historical/analyses/` | Selected manuscript-related source blocks with documented prerequisites and verification limits |

## Example commands

```sh
Rscript analysis/splicing/ase_tissue_counts.R inputs/CT-PSI inputs/META-F2B outputs/ase-counts
Rscript analysis/proteogenomics/protein_conservation.R inputs/PROT_CONSERVATION outputs/conservation
python analysis/transcriptome/figure1g.py --plot-source inputs/F1G_COUNTS.tsv --output-dir outputs/f1g
```

The R scripts use packages named in each source, including ggplot2, data.table, tidyverse, rtracklayer, limma, openxlsx, Biostrings and ComplexHeatmap. Python commands use NumPy, pandas, Matplotlib or openpyxl as specified by the entrypoint. Saved-score statistics also use SciPy and statsmodels. Use a fresh output directory and the input schema listed for the command.

- [Commands and output files](docs/commands.md)
- [Entrypoint arguments](docs/ENTRYPOINT_CONTRACTS.tsv)
- [Technical input requirements](docs/DATA_REQUIREMENTS.tsv)
- [Figure and claim map](docs/FIGURE_CODE_MAP.tsv)
- [Reproduction boundaries](docs/REPRODUCIBILITY.tsv)
- [Selected historical code](docs/historical-recipes.md)

## License

The analysis code in this repository is licensed under the MIT License. See [LICENSE](LICENSE). External tools, libraries, references, and input data remain subject to their applicable terms.
