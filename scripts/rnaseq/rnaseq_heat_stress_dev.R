# Focused reanalysis: (1) heat response vs baseline, (2) HSF-1 sets, (3) developmental-oscillation check.
# Existing RNA-seq outputs only + published reference tables. Hypothesis-focused. Run from repo root.
suppressPackageStartupMessages({library(data.table); library(readxl); library(DESeq2); library(clusterProfiler)})
set.seed(1); out <- "outputs/rnaseq"; de <- "data/rnaseq/differential_expression"
rdde <- function(f) fread(file.path(de, f))
B <- rdde("DE_baseline_107_vs_N2_control_apeglm.csv"); HN <- rdde("DE_N2_heat_vs_control_apeglm.csv")
HS <- rdde("DE_107_heat_vs_control_apeglm.csv"); IX <- rdde("DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv")
sym <- B[, .(WBGene, Symbol)]
# ---------- (1) canonical heat-shock genes ----------
vsd <- readRDS("data/rnaseq/pca/vsd.rds"); vm <- assay(vsd); cd <- as.data.frame(colData(vsd))
grp <- paste(cd$strain, cd$condition, sep = "_")
vmean <- sapply(unique(grp), function(g) rowMeans(vm[, grp == g, drop = FALSE])); colnames(vmean) <- unique(grp)
hsp <- c("hsp-16.1","hsp-16.2","hsp-16.41","hsp-16.48","hsp-70","F44E5.4","F44E5.5","hsp-12.6","hsp-110","sip-1","hsp-43","hsp-1","hsp-6","hsp-60","hsp-4","hsp-3","dnj-13","daf-21")
ids <- sym[Symbol %in% hsp, WBGene]
tb <- Reduce(function(a, b) merge(a, b, by = "WBGene"), list(
  B[WBGene %in% ids, .(WBGene, Symbol, base_LFC = round(log2FoldChange, 2), base_padj = signif(padj, 2))],
  HN[WBGene %in% ids, .(WBGene, N2_heat_LFC = round(log2FoldChange, 2))],
  HS[WBGene %in% ids, .(WBGene, sma9_heat_LFC = round(log2FoldChange, 2))],
  IX[WBGene %in% ids, .(WBGene, interaction_LFC = round(log2FoldChange, 2), interaction_padj = signif(padj, 2))]))
vv <- as.data.table(round(vmean[ids, , drop = FALSE], 2), keep.rownames = "WBGene"); setnames(vv, c("WBGene", paste0("VST_", gsub("107", "sma9", colnames(vmean))))); tb <- merge(tb, vv, by = "WBGene")
print(names(tb))
fwrite(tb[order(-N2_heat_LFC)], file.path(out, "heat_shock_genes_table.csv")); print(tb[order(-N2_heat_LFC)])
# ---------- (2) global comparison of heat responses ----------
m <- merge(HN[, .(WBGene, hN = log2FoldChange, pN = padj)], HS[, .(WBGene, hS = log2FoldChange, pS = padj)], by = "WBGene")
m <- merge(m, IX[, .(WBGene, ix = log2FoldChange, pix = padj)], by = "WBGene")
ind <- m[hN > 1 & pN < 0.01]
summ <- function(x, lab) { x <- x[!is.na(hN) & !is.na(hS)]; data.table(set = lab, n = nrow(x), slope_sma9_on_N2 = round(coef(lm(hS ~ hN, x))[2], 3), spearman = round(cor(x$hN, x$hS, method = "spearman"), 3),
  median_ratio = round(median(x$hS / x$hN), 3), frac_same_sign = round(mean(sign(x$hN) == sign(x$hS)), 3), n_sig_interaction = sum(x$pix < 0.05, na.rm = TRUE),
  median_interaction_LFC = round(median(x$ix, na.rm = TRUE), 3)) }
rows <- list(summ(ind, "N2 heat-induced (LFC>1, padj<0.01)"), summ(m[hN > 3 & pN < 0.01], "strongly induced (LFC>3)"),
             summ(m[hN < -1 & pN < 0.01], "N2 heat-repressed (LFC<-1)"))
# ---------- (3) HSF-1-dependent heat-induced genes from Brunquell 2016 ----------
bf <- "data/external/other_sets/Brunquell2016_TableS1.xlsx"
wt <- as.data.table(read_excel(bf, sheet = 1)); mu <- as.data.table(read_excel(bf, sheet = 3))
setnames(wt, c("tid","gname","locus","lfc","p","q","sig")); setnames(mu, c("tid","gname","locus","lfc","p","q","sig"))
up_wt <- wt[lfc > 0 & q < 0.05, unique(c(tid, gname))]; up_mu <- mu[lfc > 0 & q < 0.05, unique(c(tid, gname))]
toWB <- function(nm) sym[Symbol %in% nm, unique(WBGene)]
hsf_dep <- toWB(setdiff(up_wt, up_mu)); hsf_ind <- toWB(intersect(up_wt, up_mu))
cat("HSF-1-dependent heat-induced mapped:", length(hsf_dep), " | heat-induced HSF-1-independent mapped:", length(hsf_ind), "\n")
rows[[4]] <- summ(m[WBGene %in% hsf_dep], "HSF-1-dependent heat-induced (Brunquell 2016)")
rows[[5]] <- summ(m[WBGene %in% hsf_ind], "heat-induced, HSF-1-independent (Brunquell 2016)")
heat_summ <- rbindlist(rows); fwrite(heat_summ, file.path(out, "heat_response_comparison_N2_vs_sma9.csv")); print(heat_summ)
# GSEA with HSF sets on all contrasts
zrank <- function(d) { d <- d[!is.na(pvalue) & !is.na(log2FoldChange)]; setNames(d[, sign(log2FoldChange) * qnorm(pmax(pvalue, 1e-300) / 2, lower.tail = FALSE)], d$WBGene) }
rk <- list(baseline = zrank(B), at_heat = zrank(rdde("DE_107_vs_N2_at_heat_apeglm.csv")), heat_N2 = zrank(HN), heat_sma9 = zrank(HS), interaction = zrank(IX))
t2g <- rbind(data.table(term = "HSF-1-dependent heat-induced", gene = hsf_dep), data.table(term = "heat-induced HSF-1-independent", gene = hsf_ind))
gs <- rbindlist(lapply(names(rk), function(cn) { g <- suppressWarnings(GSEA(sort(rk[[cn]], decreasing = TRUE), TERM2GENE = t2g, minGSSize = 5, maxGSSize = 5000, pvalueCutoff = 1, eps = 0, nPermSimple = 10000, verbose = FALSE, seed = TRUE))
  as.data.table(g@result)[, .(contrast = cn, ID, setSize, NES = round(NES, 2), padj = signif(p.adjust, 2))] }))
fwrite(gs, file.path(out, "HSF1_sets_GSEA.csv")); print(gs)
# ---------- (4) developmental-oscillation check (Meeuse 2020) ----------
os <- as.data.table(read_excel("data/external/other_sets/Meeuse2020_DatasetEV1.xlsx", sheet = 1)); osc <- os[Class == "Osc"]
fitoff <- function(lfc_dt, lab) { x <- merge(lfc_dt, osc[, .(WBGene = WB_ID, A = OscAmplitude, th = PeakPhase * pi / 180)], by = "WBGene")
  x[, `:=`(c1 = A * cos(th), s1 = A * sin(th))]; f <- lm(log2FoldChange ~ c1 + s1, x); co <- coef(f)
  mag <- sqrt(co["c1"]^2 + co["s1"]^2); R2 <- summary(f)$r.squared
  perm <- replicate(1000, { th2 <- sample(x$th); g <- lm(x$log2FoldChange ~ I(x$A * cos(th2)) + I(x$A * sin(th2))); sqrt(sum(coef(g)[2:3]^2)) })
  data.table(contrast = lab, n_osc = nrow(x), R2 = round(R2, 4), offset_rad = round(mag, 4), offset_deg_approx = round(mag * 180 / pi, 1), perm_p = (1 + sum(perm >= mag)) / 1001,
             direction_deg = round((atan2(-co["s1"], -co["c1"]) * 180 / pi) %% 360, 0)) }
dev <- rbind(fitoff(B, "baseline (sma-9 vs N2, control)"), fitoff(HN, "heat vs control, N2"), fitoff(HS, "heat vs control, sma-9"), fitoff(IX, "interaction"))
fwrite(dev, file.path(out, "oscillation_phase_offset_check.csv")); print(dev)
# overlap of baseline DE with oscillating genes: restricted to genes TESTED by DESeq2 (non-NA padj) so the denominators match
Bt <- B[!is.na(padj)]; Bt[, `:=`(de = padj < 0.05 & abs(log2FoldChange) > 0.5, osc = WBGene %in% osc$WB_ID)]
tt <- table(osc = Bt$osc, de = Bt$de); ft <- fisher.test(tt)
enr <- data.table(n_tested = nrow(Bt), n_osc_tested = sum(Bt$osc), pct_osc_among_tested = round(100 * mean(Bt$osc), 1),
  n_DE = sum(Bt$de), n_DE_osc = sum(Bt$de & Bt$osc), pct_osc_among_DE = round(100 * mean(Bt[de == TRUE]$osc), 1),
  pct_DE_among_osc = round(100 * mean(Bt[osc == TRUE]$de), 1), pct_DE_among_nonosc = round(100 * mean(Bt[osc == FALSE]$de), 1),
  risk_ratio = round(mean(Bt[osc == TRUE]$de) / mean(Bt[osc == FALSE]$de), 2), odds_ratio = round(unname(ft$estimate), 2), fisher_p = signif(ft$p.value, 2))
fwrite(enr, file.path(out, "oscillating_gene_enrichment_baseline_DE.csv")); print(enr)
