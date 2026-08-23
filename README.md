# TGF-beta thermotolerance manuscript: combined modifiers and RNA-seq figure package

## Scope and status

This is the combined, self-contained figure-generation package for the manuscript version that retains the modifier analyses and adds the revised RNA-seq section.

It reproduces:

- Main Figures 1–6; and
- the data-driven pages of Supplementary Figures S1–S13.

Figures 1–5 and Supplementary Figures S1–S12 were copied without analytical changes from the authoritative Aug 4/5 submission package in `with_modifiers/Supplementary_Data/thermotolerance_L4size_analysis/`. See `README_TGFbeta_data_and_scripts.md` for detailed documentation of those figures.

The RNA-seq additions are based on the active manuscript scripts:

- `with_modifiers/FIG6_0821.R`, adapted here as `FIG6.R`; and
- `with_modifiers/SFIG13_0822_nonrender.R`, adapted here as `SFIG13.R`.

The adaptations replace machine-specific absolute paths with package-relative paths, give the outputs stable manuscript filenames, and keep intermediate RNA-seq graphics inside this package. They do not rerun or alter the upstream DESeq2 analysis.

## Directory contents

### Figure scripts

- `FIG1.R` through `FIG6.R`: Main Figures 1–6.
- `SFIG1.R` through `SFIG13.R`: Supplementary Figures S1–S13, subject to the separately prepared Figure S5 genomic-context schematic described in `README_TGFbeta_data_and_scripts.md`.

### Shared code

- `plot_functions_2026Jul15.R`: shared plotting and statistical functions.
- `rnaseq_figure_config.R`: shared RNA-seq significance settings used by
  Figures 6 and S13.
- `get_subset_TGFbeta_data.R`: modifier-analysis data loader.
- `prep_rnaseq_2026Aug22_zeroFDR.R`: loads and prepares the supplied RNA-seq result, PCA, GO, and annotation objects used by Supplementary Figure S13. This dated package-only version retains adjusted P values that underflowed to zero when plotting and counting significant genes; the historical root-level `prep_rnaseq_06Jul.R` remains unchanged.
- `build_page_matrices_modular.R` and `base_heatmap_NES_trimmed2.R`: RNA-seq enrichment-matrix and heatmap helpers.

### Input data

- The top-level CSV files supply the modifier and thermotolerance analyses.
- `RNAseq_data/` contains the analysis-ready RNA-seq inputs required by `FIG6.R` and `SFIG13.R`. See `RNAseq_data/README.md` for their organization and provenance.
- `wgs/` contains the four processed, SnpEff-annotated small-variant VCFs,
  the base-R script used to identify strain-specific variants, and the
  resulting genome-wide and mapped-region tables. See `wgs/README_wgs.md`.
- `worm_size_measurement/` contains the Cellpose-based L4 body-size
  measurement script, its Conda environment, and usage documentation.

### Manuscript-facing supplementary table

- `build_interaction_genes_manuscript_table.R` combines the frozen interaction
  results and project annotations to generate
  `interaction_genes_manuscript_table_annotated.tsv`, the current Table S3
  candidate, together with its reference PDF.
- `rebuild_sfig13_page9_strong_de_summary.R` regenerates the strong-DE
  annotation summary used on Supplementary Figure S13 page 9.

### Historical interaction-table reconstruction

- `reconstruct_interaction_genes_table_SFIG14.R` and the files named
  `interaction_genes_table_*` preserve the historical 32-gene table
  reconstruction at interaction FDR < 0.05 and absolute apeglm interaction LFC
  at least 0.25. The `with_CelEsT` versions are archival only; CelEsT is not
  part of the current manuscript-facing Table S3.

### Reference output

- `figure_outputs/` contains the reference PDFs.
- `figure_outputs/rnaseq_intermediate/` receives four temporary volcano-point PNG files when `SFIG13.R` is run. These files are used to rasterize the dense point layers while retaining vector text and labels in the PDF.

## Running the scripts

Run scripts from this package directory so that relative paths resolve correctly. Use a separate R session for each figure.

```bash
cd with_modifiers_and_RNAseq
Rscript FIG6.R
Rscript SFIG13.R
```

For an interactive, troubleshooting-oriented Supplementary Figure 13 run,
source the script and call its renderer with debug mode enabled:

```r
source("SFIG13.R")
render_SFIG13(debug = TRUE)
```

Debug mode reports the title of each page before drawing it. If an error occurs,
the PDF graphics device is deliberately left open so that the current device and
partially rendered figure can be inspected; close it manually with `dev.off()`
after troubleshooting. A command-line debug run is also available as
`Rscript SFIG13.R --debug`, although an Rscript process exits after an error and
therefore cannot preserve an interactive graphics device.

The ordinary `Rscript SFIG13.R` batch run uses guarded cleanup for its own PDF
device if rendering fails. It does not close unrelated graphics devices.

The RNA-seq scripts write:

```text
figure_outputs/FIG6.pdf
figure_outputs/SFIG13.pdf
```

The existing Figure 1–5 and Supplementary Figure S1–S12 scripts are run in the same way. For example:

```bash
Rscript FIG1.R
Rscript SFIG1.R
```

Rebuild the manuscript-facing interaction-gene table and the Supplementary
Figure S13 page-9 source table with:

```bash
Rscript build_interaction_genes_manuscript_table.R
Rscript rebuild_sfig13_page9_strong_de_summary.R
```

Rebuild the WGS strain-specific and mapped-region variant tables with:

```bash
cd wgs
Rscript collect_modifier_unique_variants.R
```

Instructions for constructing the Python environment and running the L4
body-size measurement script are in `worm_size_measurement/README.md`.

Thermotolerance point jitter is deterministic by default. Within each heat-shock
duration and plotted group, points are spaced evenly and ordered by assay `date`.
This encodes date order, but not the elapsed distance between dates. Pass
`jitter_by = "random"` to `plot_thermo()` only when conventional random jitter is
specifically desired.

## Software requirements

The package requires R with Cairo PDF support. Requirements for Figures 1–5 and Supplementary Figures S1–S12 are documented in `README_TGFbeta_data_and_scripts.md`.

The RNA-seq figures additionally require:

- `SummarizedExperiment`
- `DESeq2`
- `dplyr`
- `AnnotationDbi`
- `org.Ce.eg.db`
- `Matrix`
- `igraph`
- `png`

The WGS table builder uses base R only. The body-size measurement environment
is specified separately in `worm_size_measurement/environment.yml` and uses
Python 3.9 with Cellpose 2.2.2.

## RNA-seq analysis conventions represented in these figures

- The supplied differential-expression tables contain apeglm-shrunken log2 fold changes and DESeq2 adjusted P values.
- DEG summaries use FDR < 0.05 and absolute apeglm-shrunken log2 fold change
  at least 0.5, as defined once in `rnaseq_figure_config.R`.
- Figure 6 reads all five packaged DE tables, validates their required columns
  and unique WBGene IDs, and calculates its ten directional DEG counts at render
  time. The current inputs yield 1,927 positive N2 heat-response genes and 1,949
  positive `sma-9` heat-response genes under this criterion.
- Figure 6 displays the interaction contrast and enrichment summaries; Supplementary Figure S13 contains the design/PCA overview, genotype- and heat-effect volcano plots, GO and WormCat enrichment, and GO-annotation-bias analyses.

Supplementary Figure S13 page 9 now selects strong DE genes from the same five
packaged DESeq2/apeglm result tables used by Figure 6 (`alpha = 0.05`, FDR <
0.05, and absolute shrunken LFC at least 0.5). The page-9 summary is rebuilt by
`rebuild_sfig13_page9_strong_de_summary.R`, which joins those selected genes to
the frozen project-local GO/CelEsT annotation version and unshrunken Wald
statistics in
`RNAseq_data/go_annotation_bias/GO_CelEsT_gene_level_annotation_stat_input.csv`.
The resulting counts therefore match Figure 6 exactly: 1,155/1,699 for
`sma-9` versus N2 in control, 1,468/1,722 at heat, 3,474/1,927 for the N2 heat
response, 3,930/1,949 for the `sma-9` heat response, and 24/6 for the omitted
interaction contrast (down/up).

## Reproducibility boundary

This package is self-contained for reproducing the manuscript figures from the supplied analysis-ready data. It does not include raw sequencing reads, read alignment, count generation, or the complete upstream DESeq2 fitting workflow. Those upstream steps are outside the scope of these figure-generation scripts.
