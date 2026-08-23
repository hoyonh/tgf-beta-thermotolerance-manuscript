#!/usr/bin/env Rscript

## Rebuild the strong-DE summary used on Supplementary Figure S13 page 9.
##
## Gene selection comes from the same five alpha = 0.05 DESeq2/apeglm tables
## used by Figure 6. GO and CelEsT annotation fields, and the unshrunken Wald
## statistics used for descriptive medians, come from the frozen gene-level
## input packaged in RNAseq_data/go_annotation_bias.

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  normalizePath(getwd())
}

de_dir <- file.path(script_dir, "RNAseq_data", "results_de_shrunk_apeglm_ann")
go_dir <- file.path(script_dir, "RNAseq_data", "go_annotation_bias")
annotation_file <- file.path(go_dir, "GO_CelEsT_gene_level_annotation_stat_input.csv")
output_file <- file.path(go_dir, "GO_CelEsT_strong_DE_summary.csv")

contrast_info <- data.frame(
  condition = c(
    "sma9_vs_N2_control", "sma9_vs_N2_heat", "heat_vs_control_N2",
    "heat_vs_control_sma9", "interaction"
  ),
  file = c(
    "DE_baseline_107_vs_N2_control_apeglm.csv",
    "DE_107_vs_N2_at_heat_apeglm.csv",
    "DE_N2_heat_vs_control_apeglm.csv",
    "DE_107_heat_vs_control_apeglm.csv",
    "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"
  ),
  stat_column = c(
    "stat_sma9_vs_N2_control", "stat_sma9_vs_N2_heat",
    "stat_heat_vs_control_N2", "stat_heat_vs_control_sma9",
    "stat_interaction"
  ),
  stringsAsFactors = FALSE
)

required_annotation_columns <- c(
  "WBGene", contrast_info$stat_column,
  "has_GO", "has_GOBP", "n_GO", "n_GOBP",
  "has_nonIEA_GO", "has_nonIEA_GOBP", "n_nonIEA_GOBP",
  "has_experimental_GO", "has_experimental_GOBP", "n_experimental_GOBP",
  "in_CelEsT", "n_CelEsT_TFs", "n_direct_TFs"
)
required_de_columns <- c("WBGene", "baseMean", "log2FoldChange", "padj")

stop_missing <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

annotation <- read.csv(annotation_file, check.names = FALSE, stringsAsFactors = FALSE)
stop_missing(annotation, required_annotation_columns, basename(annotation_file))
if (anyNA(annotation$WBGene) || anyDuplicated(annotation$WBGene)) {
  stop("The packaged annotation/stat input must contain one unique, non-missing WBGene row.")
}

annotation_columns <- c(
  "has_GO", "has_GOBP", "n_GO", "n_GOBP",
  "has_nonIEA_GO", "has_nonIEA_GOBP", "n_nonIEA_GOBP",
  "has_experimental_GO", "has_experimental_GOBP", "n_experimental_GOBP",
  "in_CelEsT", "n_CelEsT_TFs", "n_direct_TFs"
)

read_contrast <- function(i) {
  path <- file.path(de_dir, contrast_info$file[i])
  de <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  stop_missing(de, required_de_columns, basename(path))
  if (anyNA(de$WBGene) || anyDuplicated(de$WBGene)) {
    stop(basename(path), " must contain one unique, non-missing row per WBGene.")
  }

  idx <- match(de$WBGene, annotation$WBGene)
  if (anyNA(idx)) {
    stop(basename(path), " has ", sum(is.na(idx)), " genes absent from the packaged annotation input.")
  }

  de$stat <- annotation[[contrast_info$stat_column[i]]][idx]
  for (nm in annotation_columns) de[[nm]] <- annotation[[nm]][idx]
  de$condition <- contrast_info$condition[i]

  keep <- !is.na(de$padj) & de$padj < 0.05 &
    !is.na(de$log2FoldChange) & abs(de$log2FoldChange) >= 0.5
  de <- de[keep, , drop = FALSE]
  de$direction <- ifelse(de$log2FoldChange < 0, "Down", "Up")
  de
}

strong_de <- do.call(rbind, lapply(seq_len(nrow(contrast_info)), read_contrast))
rownames(strong_de) <- NULL

summarize_one <- function(z) {
  celest_rows <- z$in_CelEsT
  data.frame(
    n_genes = nrow(z),
    median_baseMean = median(z$baseMean, na.rm = TRUE),
    median_stat = median(z$stat, na.rm = TRUE),
    median_abs_stat = median(abs(z$stat), na.rm = TRUE),
    negative_percent = 100 * mean(z$stat < 0, na.rm = TRUE),
    any_GO_percent = 100 * mean(z$has_GO),
    GOBP_percent = 100 * mean(z$has_GOBP),
    nonIEA_GOBP_percent = 100 * mean(z$has_nonIEA_GOBP),
    experimental_GOBP_percent = 100 * mean(z$has_experimental_GOBP),
    median_n_GO = median(z$n_GO),
    median_n_GOBP = median(z$n_GOBP),
    CelEsT_percent = 100 * mean(z$in_CelEsT),
    median_n_CelEsT_TFs = if (any(celest_rows)) median(z$n_CelEsT_TFs[celest_rows]) else NA_real_,
    median_n_direct_TFs = if (any(celest_rows)) median(z$n_direct_TFs[celest_rows]) else NA_real_,
    stringsAsFactors = FALSE
  )
}

summary_rows <- list()
k <- 1L
## Retain the historical summary-table row ordering.
for (condition in sort(contrast_info$condition)) {
  for (direction in c("Down", "Up")) {
    z <- strong_de[strong_de$condition == condition & strong_de$direction == direction, , drop = FALSE]
    summary_rows[[k]] <- cbind(
      data.frame(condition = condition, direction = direction, stringsAsFactors = FALSE),
      summarize_one(z)
    )
    k <- k + 1L
  }
}
strong_de_summary <- do.call(rbind, summary_rows)
rownames(strong_de_summary) <- NULL

expected_counts <- c(
  sma9_vs_N2_control.Down = 1155L, sma9_vs_N2_control.Up = 1699L,
  sma9_vs_N2_heat.Down = 1468L, sma9_vs_N2_heat.Up = 1722L,
  heat_vs_control_N2.Down = 3474L, heat_vs_control_N2.Up = 1927L,
  heat_vs_control_sma9.Down = 3930L, heat_vs_control_sma9.Up = 1949L,
  interaction.Down = 24L, interaction.Up = 6L
)
observed_counts <- setNames(
  strong_de_summary$n_genes,
  paste(strong_de_summary$condition, strong_de_summary$direction, sep = ".")
)
if (!identical(observed_counts[names(expected_counts)], expected_counts)) {
  stop(
    "Strong-DE counts no longer match the current Figure 6 inputs. Observed: ",
    paste(names(observed_counts), observed_counts, sep = "=", collapse = ", ")
  )
}

write.csv(strong_de_summary, output_file, row.names = FALSE)
message("Wrote ", output_file)
message("Counts: ", paste(names(observed_counts), observed_counts, sep = "=", collapse = ", "))
