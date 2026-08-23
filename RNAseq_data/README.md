# RNA-seq figure inputs

This directory contains the project inputs required to reproduce Main Figure 6 and Supplementary Figure S13. The figure scripts use only relative paths within the combined package.

## Contents

- `results_de_shrunk_apeglm_ann/`: five annotated DESeq2 contrast tables with apeglm-shrunken log2 fold changes and adjusted P values.
- `pca/`: raw and batch-adjusted PCA score tables plus the saved variance-stabilized expression object `vsd.rds`.
- `gsea_go_bp/`: complete GO Biological Process GSEA result tables for the five displayed contrasts.
- `wormcat/`: WormCat Category 1 enrichment results for up- and down-regulated genes in each contrast.
- `go_representatives/top9rep_5contrasts.csv`: representative GO-term selections used in the supplementary enrichment matrices.
- `go_annotation_bias/`: four precomputed summary tables used for Supplementary
  Figure S13 pages 8–9.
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

## Supplementary Figure S13 page-9 denominator provenance

`go_annotation_bias/GO_CelEsT_strong_DE_summary.csv` is rebuilt by
`../rebuild_sfig13_page9_strong_de_summary.R`. Gene selection uses the same five
packaged `alpha = 0.05` DESeq2/apeglm result tables used by Figure 6, with FDR <
0.05 and absolute shrunken LFC at least 0.5. The script then joins the selected
genes to `go_annotation_bias/GO_CelEsT_gene_level_annotation_stat_input.csv`.
That compact input preserves the GO/CelEsT annotation fields and contrast-wise
unshrunken Wald statistics from the project-local
`RNAseq/GO_CelEsT_supplement_data4/GO_CelEsT_gene_level_master.csv` (the copies
of that master elsewhere in the project are byte-identical).

The regenerated page-9 down/up counts match Figure 6 exactly:

| Contrast | Page 9 and Figure 6 down/up (`alpha = 0.05`) |
|---|---:|
| `sma-9` vs N2 in control | 1,155 / 1,699 |
| `sma-9` vs N2 at heat | 1,468 / 1,722 |
| heat vs control in N2 | 3,474 / 1,927 |
| heat vs control in `sma-9` | 3,930 / 1,949 |
| interaction (omitted from page 9) | 24 / 6 |

The GO annotation percentages in the summary are recalculated on these same
gene sets; they are not historical percentages with substituted denominators.
