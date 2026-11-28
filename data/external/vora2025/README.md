# Vora et al. 2025 supplementary files (not redistributed here)

Vora M, Dietz J, Wing Z, George K, Liu JK, Rongo C, Savage-Dunn C. Genome-wide analysis of Smad and Schnurri transcription factors in C. elegans demonstrates widespread interaction and a function in collagen secretion. eLife 13:RP99394 (2025). doi:10.7554/eLife.99394

Source: https://cdn.elifesciences.org/articles/99394/elife-99394-supp{2,3,4,5}-v1.xlsx (downloaded 2026-11-19 via the eLife API file list).

- supp2: differential expression, sma-3(wk30) and sma-9(ok1628) vs N2 (RNA-seq, L2 larvae, 20 C).
- supp3: BETA direct targets (SMA-3: 367, all down in sma-3; SMA-9: 332, 155 up / 177 down in sma-9).
- supp4: LOA shared DEGs (882).
- supp5: classes of co-regulated / exclusive direct targets, sheet names follow Fig. 3 panel letters
  (verified by counts and signs): Fig 3b = SMA-3-exclusive activated (238); 3c = co-activated by SMA-3 and SMA-9 (114);
  3d = antagonistic, activated by SMA-3 but repressed by SMA-9 (15); 3e = SMA-9-exclusive activated (129);
  3f = SMA-9-exclusive repressed (150).
Context: L2 stage, sma-9(ok1628), different laboratory conditions from ours (L4 larvae, sma-9(wk55), DHL107 background).

Download `supp2.xlsx` to `supp5.xlsx` into this folder under those names before running `scripts/rnaseq/rnaseq_vora_sets.R` or `scripts/tables/build_supp_table4.R`.
