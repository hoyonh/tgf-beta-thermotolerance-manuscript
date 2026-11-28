# Summarize existing GO GSEA and CelEsT results for stress / immune / metabolic / DBL-1-related categories.
# No new statistics beyond what is in data/rnaseq (GSEA by clusterProfiler gseGO, CelEsT ULM). Run from repo root.
suppressPackageStartupMessages(library(data.table))
gdir <- "data/rnaseq/go_enrichment"; out <- "outputs/rnaseq"
files <- c(baseline = "GSEA_gseGO_baseline_GO_BP_full.csv", at_heat = "GSEA_gseGO_at_heat_GO_BP_full.csv",
           heat_N2 = "GSEA_gseGO_heat_N2_GO_BP_full.csv", heat_sma9 = "GSEA_gseGO_heat_107_GO_BP_full.csv",
           interaction = "GSEA_gseGO_interaction_GO_BP_full.csv")
gs <- rbindlist(lapply(names(files), function(n) { d <- fread(file.path(gdir, files[[n]])); d[, contrast := n]; d[, .(contrast, GO_ID, Description, setSize, NES, padj)] }))
cats <- list(
  "heat / temperature response"   = "response to heat|response to temperature|heat acclimation|response to cold",
  "protein folding / chaperone / UPR" = "protein folding|chaperone|unfolded protein|ER stress|endoplasmic reticulum stress|proteasom|ubiquitin-dependent protein catabolic",
  "oxidative / xenobiotic stress" = "oxidative stress|response to oxidative|detoxification|xenobiotic|response to metal ion|cadmium",
  "immune / defense"              = "immune|defense response|response to bacterium|response to fungus",
  "lipid / fatty acid metabolism" = "fatty acid|lipid|lipid metabolic",
  "mitochondrial / respiration"   = "oxidative phosphorylation|respiratory|mitochondri|electron transport|ATP synthesis|aerobic respiration",
  "cell cycle / growth"           = "cell cycle|DNA replication|mitotic|cell division",
  "cuticle / collagen / body size" = "collagen|cuticle|body morphogenesis|molting|extracellular matrix",
  "ageing / longevity"            = "aging|longevity|determination of adult lifespan",
  "TGF-beta / BMP signaling"      = "transforming growth factor|BMP|SMAD"
)
res <- rbindlist(lapply(names(cats), function(k) { x <- gs[grepl(cats[[k]], Description, ignore.case = TRUE)]; x[, category := k]; x }))
fwrite(res[order(category, contrast, padj)], file.path(out, "GO_GSEA_category_terms_all_contrasts.csv"))
summ <- res[, .(n_terms = .N, n_sig_down = sum(padj < 0.05 & NES < 0), n_sig_up = sum(padj < 0.05 & NES > 0),
                median_NES_sig = round(median(NES[padj < 0.05]), 2), top_term = Description[which.min(padj)],
                top_NES = round(NES[which.min(padj)], 2), top_padj = signif(min(padj), 2)), by = .(category, contrast)]
fwrite(summ[order(category, contrast)], file.path(out, "GO_GSEA_category_summary.csv"))
print(summ[contrast == "baseline"][order(category)])
# CelEsT
ce <- fread("data/rnaseq/celest/CelEsT_v1.1_ULM_TF_activity_all_contrasts.tsv")
tfs <- c("hsf-1","daf-16","skn-1","atfs-1","pha-4","hlh-30","nhr-49","nhr-80","sbp-1","pqm-1","elt-2","elt-3","blmp-1","zip-2","atf-7","hif-1","daf-12","mxl-3","pmk-1","xbp-1","sma-9","mab-31","lin-31","mdt-15","nhr-8")
ct <- ce[Symbol %in% tfs, .(Symbol, condition, score = round(score, 2), FDR = signif(FDR, 2))]
ctw <- dcast(ct, Symbol ~ condition, value.var = c("score", "FDR"))
fwrite(ctw, file.path(out, "CelEsT_selected_TFs_all_contrasts.csv"))
# how extreme are baseline scores overall? (global-shift check)
b <- ce[condition == "sma9_vs_N2_control"]
cat("\nCelEsT baseline: n TFs =", nrow(b), "; FDR<0.05 =", sum(b$FDR < 0.05), "; negative among sig =", sum(b$FDR < 0.05 & b$score < 0), "\n")
print(ctw[order(Symbol)])
