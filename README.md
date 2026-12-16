# mETP-analysis

This repository contains the analysis and plotting code for the mouse direct RNA sequencing and proteogenomics atlas. The code starts at the named expression matrices, caller summaries, transcript annotations, or other saved objects specified for each calculation.

| Module | Scope |
|---|---|
| [Transcriptome](analysis/01_transcriptome/) | Transcript models, SQANTI3 classes, expression specificity, and ONT–Illumina comparisons |
| [Alternative splicing](analysis/02_alternative_splicing/) | ASE detection, PSI, dominant isoforms, saved-score comparisons, and motif enrichment tables |
| [Epitranscriptome](analysis/03_epitranscriptome/) | Modification counts, positional distributions, and tissue specificity |
| [Modification and splicing](analysis/04_modification_splicing/) | Modification–splicing associations, H2 analysis, and junction-distance summaries |
| [Proteogenomics](analysis/05_proteogenomics/) | ORF classification, abundance, conservation, and protein-group evidence |
| [Functional validation](analysis/06_functional_validation/) | Computational mapping and abundance for selected heart candidates |
| [Resource statistics](analysis/07_resource_statistics/) | Atlas resource figures and master protein group counts |

[Historical analyses](historical/analyses/) retain selected manuscript-related source blocks. [Historical recipes](docs/historical-recipes.md) describe earlier preparation and exploratory workflows and their prerequisites.

## Example commands

Run from the repository root.

```sh
Rscript analysis/02_alternative_splicing/ase_tissue_counts.R inputs/CT-PSI inputs/META-F2B outputs/ase-counts
Rscript analysis/05_proteogenomics/protein_conservation.R inputs/PROT_CONSERVATION outputs/conservation
python analysis/01_transcriptome/figure1g.py --plot-source inputs/F1G_COUNTS.tsv --output-dir outputs/f1g
```

The R scripts use packages named in each source, including ggplot2, data.table, tidyverse, rtracklayer, limma, openxlsx, Biostrings and ComplexHeatmap. Python commands use NumPy, pandas, Matplotlib or openpyxl as specified by the entrypoint. Saved-score statistics also use SciPy and statsmodels. Use a fresh output directory and the input schema listed for the command.

- [Commands and output files](docs/commands.md)
- [Entrypoint arguments](docs/ENTRYPOINT_CONTRACTS.tsv)
- [Technical input requirements](docs/DATA_REQUIREMENTS.tsv)
- [Figure and claim map](docs/FIGURE_CODE_MAP.tsv)
- [Reproduction boundaries](docs/REPRODUCIBILITY.tsv)
- [Selected historical code](docs/historical-recipes.md)

## v1.1.2 documentation update

This update builds on v1.1.1 and corrects two notes in the [figure and claim map](docs/FIGURE_CODE_MAP.tsv). F2D identifies the sum of the group numerators and the denominator for uterus. FS20F distinguishes Search-U master protein groups from distinct UniProt accessions and specifies which accessions enter the plotted percentages.
All analysis and plotting scripts and `LICENSE` are byte-identical to their v1.1.0 versions.

In [REPRODUCIBILITY.tsv](docs/REPRODUCIBILITY.tsv), `scientific_status` (`PASS-V`, `PASS-L`, `LIMITED`, `MANUAL`, `EXEMPT`) summarizes the reconciliation of manuscript claims with data within the recorded scope.
The `start` column in that table and `evidence` in [FIGURE_CODE_MAP.tsv](docs/FIGURE_CODE_MAP.tsv) describe which stages the repository scripts cover. Some `PASS-V` or `PASS-L` results were verified from archived outputs without a standalone script for that stage.
`PARSED_UNEXECUTED` marks curated scripts that were parsed but not rerun on the full archived inputs.

## v1.1.1 documentation update

This documentation-only update aligns [reproduction statuses](docs/REPRODUCIBILITY.tsv) and [figure and claim notes](docs/FIGURE_CODE_MAP.tsv) with the revised manuscript.
For claims C023, C024 and C028, see the `remaining` column for the revised values that supersede the historical labels.
All analysis and plotting scripts are byte-identical to those in v1.1.0.

## License

The analysis code in this repository is licensed under the MIT License. See [LICENSE](LICENSE). External tools, libraries, references, and input data remain subject to their applicable terms.
