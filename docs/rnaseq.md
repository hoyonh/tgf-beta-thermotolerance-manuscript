# RNA-seq analysis-ready inputs

The `data/rnaseq/` directory contains the processed inputs required for Main
Figure 6, Supplementary Figure S13, and Supplementary Table S3.

## Differential-expression contrasts

`differential_expression/` contains five annotated DESeq2 result tables with
apeglm-shrunken log2 fold changes and DESeq2 adjusted P values:

1. DHL107 `sma-9(wk55)` versus N2 under control conditions;
2. DHL107 `sma-9(wk55)` versus N2 after heat;
3. heat versus control in N2;
4. heat versus control in DHL107 `sma-9(wk55)`; and
5. the strain-by-heat interaction, defined as the `sma-9` heat response minus
   the N2 heat response.

The result tables were generated with DESeq2 independent filtering at
`alpha = 0.05`. Figure-level DEG summaries use adjusted P value `< 0.05` and
absolute apeglm-shrunken log2 fold change `>= 0.5`.

In these filenames, `107` denotes strain DHL107 carrying `sma-9(wk55)`; it is
not a numerical contrast identifier. The principal result files map to the
biological contrasts as follows:

| Result file | Contrast class | Biological contrast |
|---|---|---|
| [`DE_baseline_107_vs_N2_control_apeglm.csv`](../data/rnaseq/differential_expression/DE_baseline_107_vs_N2_control_apeglm.csv) | Baseline strain | DHL107 `sma-9(wk55)` versus N2 under control conditions |
| [`DE_107_vs_N2_at_heat_apeglm.csv`](../data/rnaseq/differential_expression/DE_107_vs_N2_at_heat_apeglm.csv) | Strain after heat | DHL107 `sma-9(wk55)` versus N2 after heat |
| [`DE_N2_heat_vs_control_apeglm.csv`](../data/rnaseq/differential_expression/DE_N2_heat_vs_control_apeglm.csv) | N2 heat response | Heat versus control in N2 |
| [`DE_107_heat_vs_control_apeglm.csv`](../data/rnaseq/differential_expression/DE_107_heat_vs_control_apeglm.csv) | `sma-9` heat response | Heat versus control in DHL107 `sma-9(wk55)` |
| [`DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv`](../data/rnaseq/differential_expression/DE_interaction_%28107-N2%29_diff_in_heat_effect_apeglm.csv) | Strain-by-heat interaction | DHL107 `sma-9(wk55)` heat response minus the N2 heat response |

## Other RNA-seq inputs

- `pca/`: raw and batch-adjusted PCA scores and the saved variance-stabilized
  expression object `vsd.rds`.
- `go_enrichment/`: complete GO Biological Process GSEA tables for all five
  contrasts.
- `wormcat_enrichment/`: WormCat Category 1 enrichment results for up- and
  down-regulated genes in all five contrasts.
- `go_representatives/`: representative GO terms displayed in Figure S13.
- `plotting_metadata/`: manually curated PCA and interaction-volcano labels.
- `annotations/interaction_gene_annotations.csv`: frozen gene symbols,
  descriptions, GO:BP terms, and WormCat categories used for Table S3.

## GO annotation-bias inputs

`go_annotation_bias/` contains GO-only inputs for Figure S13 pages 8–9:

- `gene_level_go_annotation_and_wald_statistics.csv`: gene-level GO annotation
  indicators/counts and unshrunken Wald statistics for the five contrasts.
- `go_rank_bin_summary.csv`: GO annotation coverage across Wald-statistic bins.
- `go_coverage_models.csv`: expression/stat-adjusted GO coverage models.
- `go_depth_models.csv`: adjusted GO:BP annotation-depth models.
- `strong_de_go_summary.csv`: GO annotation summaries for strong DE genes.

The strong-DE summary is rebuilt by
`scripts/data_processing/build_sfig13_go_annotation_summary.R`. Its down/up
counts are:

| Contrast | Down / up |
|---|---:|
| `sma-9` versus N2, control | 1,155 / 1,699 |
| `sma-9` versus N2, heat | 1,468 / 1,722 |
| heat versus control, N2 | 3,474 / 1,927 |
| heat versus control, `sma-9` | 3,930 / 1,949 |
| strain-by-heat interaction | 24 / 6 |

These counts and the corresponding GO percentages use the same gene universe
as Figure 6.

## Supplementary Table S3

`scripts/tables/build_table_s3_interaction_genes.R` reads the interaction and
strain-specific heat-response DE tables directly, then joins the frozen project
annotations. Table S3 includes genes with interaction adjusted P value `< 0.05`
and absolute apeglm-shrunken interaction log2 fold change `>= 0.25`. The
`GO_BP_coverage` and `CelEsT_coverage` columns use `Y`/`-`, following an earlier version
of this table. GO:BP coverage is taken from the gene universe
used for gseGO, and CelEsT coverage is taken from
`data/rnaseq/celest/celest_target_wbgene_ids.tsv`. The canonical outputs are
`outputs/supplementary_tables/Table_S3_interaction_genes.csv` and the
equivalent tab-delimited `Table_S3_interaction_genes.tsv`.

Raw RNA-seq data are available from GEO under accession `GSE338100`.

## Additional comparisons and Supplementary Table S4

The scripts in `scripts/rnaseq/` and `scripts/tables/build_supp_table4.R` use the result tables above, without refitting,
to summarize selected GO and CelEsT categories, test published SMA-3/SMA-9 and HSF-1-dependent gene sets, compare the
heat responses of N2 and `sma-9`, and check developmental-oscillation effects. These gene sets were chosen after
inspecting the initial results, so the tests are hypothesis-focused rather than a priori. Outputs are in `outputs/rnaseq/`.
