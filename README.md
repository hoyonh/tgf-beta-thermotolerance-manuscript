# TGF-beta signaling and thermotolerance in *Caenorhabditis elegans*

This repository contains analysis-ready data, code, and reference outputs for
the manuscript “Branch-specific and context-dependent effects of TGF-beta
signaling on acute thermotolerance in *Caenorhabditis elegans*.”

The repository reproduces Main Figures 1–6, Supplementary Figures S1–S13,
Supplementary Tables S2–S3, and the processed whole-genome variant tables.

## Repository layout

- [`data/phenotypes/`](data/phenotypes/): plate-level thermotolerance and individual-animal L4
  body-size data.
- [`data/plotting_metadata/`](data/plotting_metadata/): genotype labels, colors, symbols, and related
  plotting metadata.
- [`data/genome_annotations/`](data/genome_annotations/): a minimal WormBase WS298 annotation subset used
  to reproduce the three gene-model panels on Figure S5 page 4. The subset was
  derived without coordinate or annotation changes from the larger WS298
  annotation cache and contains only the records and fields used by that page.
  See the [Figure S5 annotation-subset documentation](data/genome_annotations/README.md).
- [`data/rnaseq/`](data/rnaseq/): differential-expression, PCA, GO, WormCat,
  annotation, and figure-label inputs. See the [RNA-seq documentation](docs/rnaseq.md).
- [`data/wgs/annotated_vcfs/`](data/wgs/annotated_vcfs/): processed
  SnpEff-annotated small-variant VCFs. See the [WGS documentation](docs/wgs.md).
- [`scripts/figures/`](scripts/figures/): main and supplementary figure builders.
- [`scripts/common/`](scripts/common/): shared R functions and RNA-seq figure preparation code.
- [`scripts/tables/`](scripts/tables/): Supplementary Table S3 builder.
- [`scripts/data_processing/`](scripts/data_processing/): builder for the Figure S13 GO annotation summary.
- [`scripts/wgs/`](scripts/wgs/): processed variant-table builder.
- [`scripts/worm_size/`](scripts/worm_size/): Cellpose-based L4 body-size measurement program.
- [`outputs/figures/`](outputs/figures/): reference main and supplementary figure PDFs.
- [`outputs/supplementary_tables/`](outputs/supplementary_tables/): canonical manuscript-facing supplementary tables.
- [`outputs/wgs/`](outputs/wgs/): genome-wide and mapped-region variant tables.
- [`environments/`](environments/): software environment definitions.
- [`docs/`](docs/): focused RNA-seq, WGS, and
  [body-size workflow](docs/worm_size_measurement.md) documentation.

## Reproducing manuscript outputs

Run all commands from the repository root, using a separate R session for each
figure. For example:

```bash
Rscript scripts/figures/main/FIG1.R
Rscript scripts/figures/main/FIG6.R
Rscript scripts/figures/supplementary/SFIG1.R
Rscript scripts/figures/supplementary/SFIG13.R
```

The complete figure sets are `FIG1.R` through `FIG6.R` and `SFIG1.R` through
`SFIG13.R` in their respective directories.

Key manuscript-facing outputs include [Figure 6](outputs/figures/main/FIG6.pdf),
[Figure S5](outputs/figures/supplementary/SFIG5.pdf),
[Figure S13](outputs/figures/supplementary/SFIG13.pdf), and
[Table S3](outputs/supplementary_tables/Table_S3_interaction_genes.tsv).

[Supplementary Table S2](outputs/supplementary_tables/Supplementary_Table_2.csv)
is a manually curated record of genotyping primers and expected products and
therefore has no generation script.

Rebuild Supplementary Table S3 and the Figure S13 page-9 GO summary with:

```bash
Rscript scripts/tables/build_table_s3_interaction_genes.R
Rscript scripts/data_processing/build_sfig13_go_annotation_summary.R
```

Rebuild the processed WGS tables with:

```bash
Rscript scripts/wgs/collect_modifier_unique_variants.R
```

The ordinary Figure S13 builder closes its PDF device safely if batch rendering
fails. For interactive troubleshooting, debug mode reports the current page and
leaves the graphics device open at the point of failure:

```r
source("scripts/figures/supplementary/SFIG13.R")
render_SFIG13(debug = TRUE)
```

Close a preserved debugging device manually with `dev.off()` when finished.

## Software requirements

The figure scripts require R with Cairo PDF support. Figures 1–5 and S1–S12 use
base R graphics with `dplyr`, `brglm`, `png`, and `jpeg`. The RNA-seq figures
additionally require `SummarizedExperiment`, `DESeq2`, `AnnotationDbi`,
`org.Ce.eg.db`, `Matrix`, and `igraph`.

The WGS table builder uses base R only. The body-size environment and usage are
documented in [`environments/worm_size_cellpose.yml`](environments/worm_size_cellpose.yml)
and the [worm-size measurement documentation](docs/worm_size_measurement.md).

## Analysis conventions

- Each row of `data/phenotypes/thermotolerance.csv` represents one assay plate.
  Records are retained when the recorded total is at least 15 and `note` is not
  exactly `10 total`.
- Thermotolerance survival is calculated as `alive / (alive + dead)`; animals
  recorded as ruptured, missing, or in other censored categories are excluded
  from that denominator.
- Normalized area under the survival curve is calculated by trapezoidal
  integration of mean survival divided by the elapsed time interval. Bootstrap
  confidence intervals use 2,000 resamples and a fixed seed of 1.
- Each row of `data/phenotypes/l4_body_size.csv` represents one reviewed imaged
  animal; `length` and `width` are the final calibrated measurements in
  micrometers.
- Thermotolerance point placement is deterministic. Within each duration and
  plotted group, points are ordered by assay date and spaced evenly.
- RNA-seq figure DEG summaries use FDR `< 0.05` and absolute
  apeglm-shrunken log2 fold change `>= 0.5`.
- The strain-by-heat interaction is the DHL107 `sma-9(wk55)` heat response
  minus the N2 heat response.
- Table S3 uses interaction FDR `< 0.05` and absolute apeglm-shrunken
  interaction log2 fold change `>= 0.25`.
- Figure S13 page 9 selects genes from the same five DE tables and thresholds
  used for the Figure 6 DEG counts.

Additional figure-specific filters are explicit in the figure code. RNA-seq
conventions and input provenance are described in `docs/rnaseq.md`.

## Reproducibility boundary and accessions

The repository starts from analysis-ready phenotype data, processed variant
calls, and processed RNA-seq results. It does not contain raw microscopy images,
raw sequencing reads, read alignment, count generation, or the complete
upstream DESeq2 fitting workflow.

Whole-genome sequencing reads are available under NCBI BioProject
`PRJNA1496814`. Raw RNA-seq data are available from GEO under accession
`GSE338100`.
