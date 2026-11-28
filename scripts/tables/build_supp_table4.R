# Supplementary Table 4: canonical heat-shock gene comparison, N2 vs DHL107 sma-9 (existing RNA-seq data). Run from repo root.
suppressPackageStartupMessages({library(data.table); library(readxl); library(DESeq2); library(openxlsx)})
de <- "data/rnaseq/differential_expression"; rd <- function(f) fread(file.path(de, f))
B <- rd("DE_baseline_107_vs_N2_control_apeglm.csv"); HN <- rd("DE_N2_heat_vs_control_apeglm.csv"); HS <- rd("DE_107_heat_vs_control_apeglm.csv"); IX <- rd("DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv")
vsd <- readRDS("data/rnaseq/pca/vsd.rds"); vm <- assay(vsd); cd <- as.data.frame(colData(vsd)); grp <- paste(cd$strain, cd$condition, sep = "_")
vmean <- sapply(unique(grp), function(g) rowMeans(vm[, grp == g, drop = FALSE]))
genes <- c("hsp-16.41","hsp-16.2","hsp-16.48","hsp-70","F44E5.5","F44E5.4","hsp-110","hsp-4","dnj-13","hsp-6","hsp-1","hsp-60","hsp-43","sip-1","hsp-12.6","hsp-3")
ids <- B[Symbol %in% genes, WBGene]
A <- Reduce(function(a, b) merge(a, b, by = "WBGene"), list(
  B[WBGene %in% ids, .(WBGene, Gene = Symbol, baseline_log2FC_sma9_vs_N2 = log2FoldChange, baseline_padj = padj)],
  HN[WBGene %in% ids, .(WBGene, heat_log2FC_N2 = log2FoldChange)], HS[WBGene %in% ids, .(WBGene, heat_log2FC_sma9 = log2FoldChange)],
  IX[WBGene %in% ids, .(WBGene, interaction_log2FC_apeglm = log2FoldChange, interaction_padj = padj)]))
A[, heat_log2FC_difference_sma9_minus_N2 := heat_log2FC_sma9 - heat_log2FC_N2]
vv <- data.table(WBGene = ids, VST_N2_control = vmean[ids, "N2_control"], VST_N2_heat = vmean[ids, "N2_heat"], VST_sma9_control = vmean[ids, "107_control"], VST_sma9_heat = vmean[ids, "107_heat"])
A <- merge(A, vv, by = "WBGene"); A[, VST_postheat_difference_sma9_minus_N2 := VST_sma9_heat - VST_N2_heat]
A <- A[order(-heat_log2FC_N2)]; num <- setdiff(names(A), c("WBGene", "Gene")); A[, (num) := lapply(.SD, function(x) signif(x, 3)), .SDcols = num]
# gene-level table for the heat-induced comparison
m <- Reduce(function(a, b) merge(a, b, by = "WBGene"), list(HN[, .(WBGene, Gene = Symbol, heat_log2FC_N2 = log2FoldChange, heat_padj_N2 = padj)], HS[, .(WBGene, heat_log2FC_sma9 = log2FoldChange, heat_padj_sma9 = padj)], IX[, .(WBGene, interaction_padj = padj)]))
m <- m[!is.na(heat_log2FC_N2) & !is.na(heat_log2FC_sma9)]
S <- m[heat_log2FC_N2 > 1 & heat_padj_N2 < 0.01][order(-heat_log2FC_N2)]
f <- lm(heat_log2FC_sma9 ~ heat_log2FC_N2, S); ci <- confint(f)["heat_log2FC_N2", ]
S[, (c("heat_log2FC_N2","heat_log2FC_sma9")) := lapply(.SD, function(x) signif(x, 3)), .SDcols = c("heat_log2FC_N2","heat_log2FC_sma9")]
# Vora concordance
vr <- as.data.table(read_excel("data/external/vora2025/supp2.xlsx", sheet = "SMA9 vs N2")); setnames(vr, c("WBGene","Name","vora_logFC","logCPM","F","PValue","vora_FDR","mlogFDR"))
vm2 <- merge(B[, .(WBGene, ours = log2FoldChange, ours_padj = padj)], vr[, .(WBGene, vora_logFC, vora_FDR)], by = "WBGene")
vb <- vm2[vora_FDR < 0.05 & ours_padj < 0.05 & !is.na(ours)]
C <- data.table(
  comparison = c("Heat-induced genes: N2 heat log2FC > 1 and padj < 0.01 (selected on the N2 response)", "", "", "", "", "",
                 "Baseline sma-9 vs N2 (this study, L4, sma-9(wk55)) vs sma-9(ok1628) vs wild type (Vora et al. 2025, L2)", "", ""),
  statistic = c("n genes", "OLS slope of sma-9 heat log2FC on N2 heat log2FC", "95% CI of slope", "Spearman correlation", "% genes with the same direction of heat change in sma-9", "median (sma-9 / N2) heat log2FC ratio",
                "n genes significant in both datasets (FDR/padj < 0.05)", "Spearman correlation of log2FC", "Spearman correlation, all genes in common"),
  value = c(nrow(S), round(coef(f)[2], 3), sprintf("%.3f to %.3f", ci[1], ci[2]), round(cor(S$heat_log2FC_N2, S$heat_log2FC_sma9, method = "spearman"), 3),
            round(100 * mean(sign(S$heat_log2FC_N2) == sign(S$heat_log2FC_sma9)), 1), round(median(S$heat_log2FC_sma9 / S$heat_log2FC_N2), 3),
            nrow(vb), round(cor(vb$ours, vb$vora_logFC, method = "spearman"), 3), round(cor(vm2$ours, vm2$vora_logFC, method = "spearman", use = "complete.obs"), 3)))
notes <- data.table(note = c(
  "Log2 fold changes are DESeq2 apeglm-shrunken estimates (4 biological replicates per strain and condition; design ~ batch + strain + condition + strain:condition). VST = variance-stabilized expression, mean of 4 replicates.",
  "heat_log2FC_difference_sma9_minus_N2 is the difference between the two within-strain heat estimates; the apeglm interaction estimate is shrunken toward zero and is reported separately.",
  "Genes were selected as heat-induced on the basis of the N2 response; the slope, correlation and direction agreement are therefore descriptive comparisons and not an equivalence test.",
  "hsp-16.1 is not shown (no usable estimate, probably because near-identical paralogs prevent unique read assignment).",
  "The sma-9 comparison with Vora et al. involves a different allele (ok1628 vs wk55), stage (L2 vs L4) and laboratory; it is a reproducibility check and does not indicate that these genes explain thermotolerance.",
  "Variance-stabilized (VST) values were taken from the saved transformed object. Batch structure remains visible in a PCA of these values, so they should be treated as not batch-adjusted. Each date block contained both strains and both conditions, so additive block effects cancel in between-group differences of the means; absolute group means may retain block-related variation.",
  "For the listed genes the apeglm interaction test was not significant (adjusted P approximately 1); the lower fold induction of some hsp-16 genes in sma-9 is therefore a point-estimate difference.",
  "All values come from one sma-9 mutant strain (DHL107), four biological replicates per strain and condition, sampled at one heat time point (2 h at 37 C)."))
wb <- createWorkbook()
for (nm in c("A_heat_shock_genes","B_heat_induced_genes_N2","C_summary","D_notes")) addWorksheet(wb, nm)
writeData(wb, "A_heat_shock_genes", A); writeData(wb, "B_heat_induced_genes_N2", S); writeData(wb, "C_summary", C); writeData(wb, "D_notes", notes)
saveWorkbook(wb, "outputs/supplementary_tables/Supplementary_Table_4.xlsx", overwrite = TRUE)
print(A[, .(Gene, heat_log2FC_N2, heat_log2FC_sma9, heat_log2FC_difference_sma9_minus_N2, baseline_log2FC_sma9_vs_N2, VST_N2_heat, VST_sma9_heat, VST_postheat_difference_sma9_minus_N2)]); print(C)
