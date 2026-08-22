# RNA-seq figure inputs

This directory contains the project inputs required to reproduce Main Figure 6 and Supplementary Figure S13. The figure scripts use only relative paths within the combined package.

## Contents

- `results_de_shrunk_apeglm_ann/`: five annotated DESeq2 contrast tables with apeglm-shrunken log2 fold changes and adjusted P values.
- `pca/`: raw and batch-adjusted PCA score tables plus the saved variance-stabilized expression object `vsd.rds`.
- `gsea_go_bp/`: complete GO Biological Process GSEA result tables for the five displayed contrasts.
- `wormcat/`: WormCat Category 1 enrichment results for up- and down-regulated genes in each contrast.
- `go_representatives/top9rep_5contrasts.csv`: representative GO-term selections used in the supplementary enrichment matrices.
- `go_annotation_bias/`: four summary tables used for Supplementary Figure S13 pages 8–9.
- `labels_interaction_man_curated.csv`: manually curated labels for the Figure 6 interaction volcano plot.
- `PCA_labels_manual_manuscript.csv`: manual sample-label positions for the PCA panels.

## Contrasts

The five supplied differential-expression and enrichment contrasts are:

1. DHL107 `sma-9(wk55)` versus N2 under control conditions;
2. DHL107 `sma-9(wk55)` versus N2 after heat;
3. heat versus control in N2;
4. heat versus control in DHL107 `sma-9(wk55)`; and
5. the strain-by-heat interaction, defined as the `sma-9` heat response minus the N2 heat response.

## Source locations

The packaged files were copied from the existing project-local RNA-seq result directories and, for WormCat and representative GO terms, from the corresponding RNA-seq analysis output directories used by the active Aug 21/22 figure scripts. No values were recalculated while assembling this package.
