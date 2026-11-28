# Test literature-defined SMA-3 / SMA-9 gene sets (Vora et al. 2025) on the existing ranked RNA-seq contrasts.
# Hypothesis-focused (sets chosen after inspecting GO/CelEsT results), not strictly a priori. Run from repo root.
suppressPackageStartupMessages({library(data.table); library(readxl); library(clusterProfiler)})
set.seed(1)
vd <- "data/external/vora2025"; out <- "outputs/rnaseq"
rd <- function(f, s) { d <- as.data.table(read_excel(file.path(vd, f), sheet = s)); d[grepl("^WBGene", d[[1]])] }
# ---- gene sets (WBGene IDs) ----
s3  <- as.data.table(read_excel(file.path(vd, "supp3.xlsx"), sheet = "SMA3 Direct Targets")); s3 <- s3[grepl("^WBGene", GeneSymbol)]
s9  <- as.data.table(read_excel(file.path(vd, "supp3.xlsx"), sheet = "SMA9 Direct Targets")); s9 <- s9[grepl("^WBGene", GeneSymbol)]
stopifnot(nrow(s3) == 367, nrow(s9) == 332)
cls <- lapply(c("Figure 3b","Figure 3c","Figure 3d","Figure 3e","Figure 3f"), function(s) rd("supp5.xlsx", s)[[1]])
sets <- list(
  "SMA-3 direct targets (all; activated by SMA-3)"        = s3$GeneSymbol,
  "SMA-9 direct targets activated by SMA-9"               = s9[logFC_S9vN2 < 0]$GeneSymbol,
  "SMA-9 direct targets repressed by SMA-9"               = s9[logFC_S9vN2 > 0]$GeneSymbol,
  "SMA-3-exclusive, activated (Fig 3b)"                   = cls[[1]],
  "Co-activated by SMA-3 and SMA-9 (Fig 3c)"              = cls[[2]],
  "Antagonistic: SMA-3 activates, SMA-9 represses (Fig 3d)" = cls[[3]],
  "SMA-9-exclusive, activated (Fig 3e)"                   = cls[[4]],
  "SMA-9-exclusive, repressed (Fig 3f)"                   = cls[[5]])
stopifnot(all(sapply(sets, function(x) all(grepl("^WBGene", x)))))
# ---- ranked lists: signed z from the Wald p-value (monotone with the Wald statistic used for the existing gseGO) ----
de <- list(baseline = "DE_baseline_107_vs_N2_control_apeglm.csv", at_heat = "DE_107_vs_N2_at_heat_apeglm.csv",
           heat_N2 = "DE_N2_heat_vs_control_apeglm.csv", heat_sma9 = "DE_107_heat_vs_control_apeglm.csv",
           interaction = "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv")
ranked <- lapply(de, function(f) { d <- fread(file.path("data/rnaseq/differential_expression", f)); d <- d[!is.na(pvalue) & !is.na(log2FoldChange)]
  d[, z := sign(log2FoldChange) * qnorm(pmax(pvalue, 1e-300) / 2, lower.tail = FALSE)]; setNames(d$z, d$WBGene) })
t2g <- rbindlist(lapply(names(sets), function(n) data.table(term = n, gene = unique(sets[[n]]))))
res <- rbindlist(lapply(names(ranked), function(cn) {
  gl <- sort(ranked[[cn]], decreasing = TRUE)
  g <- suppressWarnings(GSEA(gl, TERM2GENE = t2g, minGSSize = 5, maxGSSize = 2000, pvalueCutoff = 1, eps = 0, nPermSimple = 10000, verbose = FALSE, seed = TRUE))
  r <- as.data.table(g@result)[, .(ID, setSize, NES, pvalue, leadingEdge = core_enrichment)]
  r[, contrast := cn]
  r[, p_adj_BH := p.adjust(pvalue, "BH")]
  cov <- sapply(sets, function(x) sum(unique(x) %in% names(gl)))
  r[, `:=`(n_in_set = lengths(sets[ID]), n_in_ranked = cov[ID])]
  r[, `:=`(mean_z = sapply(ID, function(i) round(mean(gl[names(gl) %in% sets[[i]]]), 2)),
           frac_up = sapply(ID, function(i) round(mean(gl[names(gl) %in% sets[[i]]] > 0), 2)),
           wilcox_p = sapply(ID, function(i) wilcox.test(gl[names(gl) %in% sets[[i]]], gl[!names(gl) %in% sets[[i]]])$p.value))]
  r[, wilcox_p_BH := p.adjust(wilcox_p, "BH")]
  r
}))
# leading-edge symbols (first 12)
sym <- fread("data/rnaseq/differential_expression/DE_baseline_107_vs_N2_control_apeglm.csv")[, .(WBGene, Symbol)]
res[, leading_edge_top := sapply(leadingEdge, function(x) paste(head(sym$Symbol[match(strsplit(x, "/")[[1]], sym$WBGene)], 12), collapse = ", "))]
res[, leadingEdge := NULL]
setcolorder(res, c("contrast", "ID", "n_in_set", "n_in_ranked", "NES", "pvalue", "p_adj_BH", "mean_z", "frac_up", "wilcox_p", "wilcox_p_BH", "leading_edge_top"))
fwrite(res[order(contrast, pvalue)], file.path(out, "Vora_sets_GSEA_all_contrasts.csv"))
print(res[contrast == "baseline", .(ID, n_in_ranked, NES = round(NES, 2), p_adj_BH = signif(p_adj_BH, 2), frac_up, mean_z)])
# ---- overlap among sets ----
nm <- names(sets); J <- outer(seq_along(nm), seq_along(nm), Vectorize(function(i, j) length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]]))))
dimnames(J) <- list(nm, nm); fwrite(as.data.table(round(J, 2), keep.rownames = "set"), file.path(out, "Vora_sets_overlap_jaccard.csv"))
# ---- global resemblance to Vora sma-3 / sma-9 mutants (L2) ----
v <- lapply(c("SMA3 vs N2", "SMA9 vs N2"), function(s) { d <- as.data.table(read_excel(file.path(vd, "supp2.xlsx"), sheet = s)); setnames(d, c("GeneID","Name","logFC","logCPM","F","PValue","FDR","mlogFDR")); d })
names(v) <- c("sma3", "sma9")
b <- fread("data/rnaseq/differential_expression/DE_baseline_107_vs_N2_control_apeglm.csv")[, .(GeneID = WBGene, ours = log2FoldChange, ours_padj = padj)]
cor_tab <- rbindlist(lapply(names(v), function(n) {
  m <- merge(b, v[[n]][, .(GeneID, vora = logFC, vora_FDR = FDR)], by = "GeneID")
  r <- function(x) data.table(n = nrow(x), spearman = round(cor(x$ours, x$vora, method = "spearman", use = "complete.obs"), 3))
  rbind(cbind(vora_mutant = n, subset = "all genes", r(m)),
        cbind(vora_mutant = n, subset = "Vora FDR<0.05", r(m[vora_FDR < 0.05])),
        cbind(vora_mutant = n, subset = "Vora FDR<0.05 & ours padj<0.05", r(m[vora_FDR < 0.05 & ours_padj < 0.05])))
}))
fwrite(cor_tab, file.path(out, "Vora_logFC_correlation_with_ours_baseline.csv")); print(cor_tab)
