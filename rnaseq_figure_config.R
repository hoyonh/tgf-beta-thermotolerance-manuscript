# Shared significance settings for Main Figure 6 and Supplementary Figure 13.
# DESeq2 result tables were generated with independent filtering optimized at
# alpha = 0.05. FDR boundaries are excluded consistently, while absolute
# effect-size boundaries are included.
rnaseq_sig <- list(
  fdr = 0.05,
  abs_lfc = 0.5,
  inclusive = FALSE,
  deseq2_alpha = 0.05
)

is_fdr_significant <- function(padj, threshold = rnaseq_sig$fdr) {
  !is.na(padj) & is.finite(padj) & padj < threshold
}

is_de_significant <- function(
  padj,
  log2_fold_change,
  fdr = rnaseq_sig$fdr,
  abs_lfc = rnaseq_sig$abs_lfc
) {
  is_fdr_significant(padj, fdr) &
    !is.na(log2_fold_change) & is.finite(log2_fold_change) &
    abs(log2_fold_change) >= abs_lfc
}
