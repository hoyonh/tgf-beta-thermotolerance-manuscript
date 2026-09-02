# Shared RNA-seq significance thresholds and predicates. Load them into the
# current evaluation environment when this preparation file is used alone.
if (!exists("rnaseq_sig", inherits = TRUE)) {
  sys.source("scripts/common/rnaseq_figure_config.R", envir = environment())
}

# staggered_axis ----
staggered_axis <- function(side, at, labels = format(at),
                           line_offset = 0.8, ...) {
  odd  <- seq(1, length(at), by = 2)
  even <- seq(2, length(at), by = 2)
  
  if (side == 1 | side == 3) {
    par(mgp=c(3, 0.1, 0))
  } else {
    par(mgp=c(3, 0.3, 0))
  }
  
  # Draw ticks for all positions, no labels
  axis(side, at = at, labels = FALSE, ...)
  
  # Draw all labels — even set offset by line_offset
  # When line_offset = 0, both rows land on the same line (no stagger)
  axis(side, at = at[odd],  labels = labels[odd],  tick = FALSE, ...)
  if (length(even) > 0)
    axis(side, at = at[even], labels = labels[even], tick = FALSE,
         line = line_offset, ...)
}

library(SummarizedExperiment)

# load res ----
rna_data_dir <- file.path("data", "rnaseq")
de_dir <- file.path(rna_data_dir, "differential_expression")

res_baseline <- read.csv(file.path(de_dir, "DE_baseline_107_vs_N2_control_apeglm.csv"))
res_N2 <- read.csv(file.path(de_dir, "DE_N2_heat_vs_control_apeglm.csv"))
res_107 <- read.csv(file.path(de_dir, "DE_107_heat_vs_control_apeglm.csv"))
res_107_at_heat <- read.csv(file.path(de_dir, "DE_107_vs_N2_at_heat_apeglm.csv"))
res_interaction <-
  read.csv(file.path(de_dir, "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"))
# guess_meta_from_coldata_or_names ----
guess_meta_from_coldata_or_names <- function(se) {
  cd <- as.data.frame(colData(se))
  samp <- colnames(assay(se))
  
  if (!("sample_id" %in% names(cd))) cd$sample_id <- samp
  
  if (!("strain" %in% names(cd))) {
    cd$strain <- sub("^([^_]+).*", "\\1", cd$sample_id)
  }
  cd$strain <- factor(cd$strain)
  
  if (!("condition" %in% names(cd))) {
    cond <- rep(NA_character_, length(samp))
    cond[grepl("no_hs", cd$sample_id)] <- "control"
    cond[grepl("2h_37", cd$sample_id)] <- "heat"
    cond[is.na(cond) & grepl("control", cd$sample_id, ignore.case = TRUE)] <- "control"
    cond[is.na(cond) & grepl("heat", cd$sample_id, ignore.case = TRUE)] <- "heat"
    cd$condition <- cond
  }
  cd$condition <- factor(cd$condition, levels = c("control", "heat"))
  
  if (!("batch" %in% names(cd))) {
    b <- sub("^.*_([0-9]+-[0-9]+)$", "\\1", cd$sample_id)
    if (all(b == cd$sample_id)) b <- cd$sample_id
    cd$batch <- b
  }
  cd$batch <- factor(cd$batch)
  
  cd
}
# add_leader_labels ----
add_leader_labels <- function(pc1, pc2, meta, labels_df, panel_name, cols,
                              gap_mult = 0.00,     # increase to shorten lines more; decrease for longer lines
                              draw_bg = FALSE,     # draw a white background box behind labels (helps legibility)
                              bg_pad_mult = 0.20,  # extra padding (fraction of label size) around background box
                              cex.text = cex.text, 
                              alpha.f = alpha.f, ...) {
  sub <- labels_df[labels_df$panel == panel_name & labels_df$draw == 1, , drop = FALSE]
  if (nrow(sub) == 0) return(invisible(NULL))
  
  idx <- match(sub$sample_id, meta$sample_id)
  ok <- !is.na(idx)
  sub <- sub[ok, , drop = FALSE]
  idx <- idx[ok]
  if (length(idx) == 0) return(invisible(NULL))
  
  x0 <- pc1[idx]; y0 <- pc2[idx]
  x1 <- sub$x;    y1 <- sub$y
  labs <- as.character(sub$label)
  
  # Default: draw the segment all the way to the label anchor (x1,y1).
  x_end <- x1
  y_end <- y1
  
  # Per-label manual control (preferred):
  # If x_line/y_line are provided (non-NA), use them as the exact segment endpoint.
  if ("x_line" %in% names(sub) && "y_line" %in% names(sub)) {
    xl <- suppressWarnings(as.numeric(sub$x_line))
    yl <- suppressWarnings(as.numeric(sub$y_line))
    use_xy <- !is.na(xl) & !is.na(yl)
    x_end[use_xy] <- xl[use_xy]
    y_end[use_xy] <- yl[use_xy]
  }
  
  # If line_frac is provided, use it for rows that still have default endpoints
  # (or if x_line/y_line are NA). line_frac=1 draws full line; 0.8 draws a shorter line.
  if ("line_frac" %in% names(sub)) {
    lf <- suppressWarnings(as.numeric(sub$line_frac))
    lf[is.na(lf)] <- 1
    lf <- pmax(0, pmin(1, lf))
    # Apply only where x_line/y_line were not explicitly set
    use_lf <- rep(TRUE, length(lf))
    if ("x_line" %in% names(sub) && "y_line" %in% names(sub)) {
      xl <- suppressWarnings(as.numeric(sub$x_line))
      yl <- suppressWarnings(as.numeric(sub$y_line))
      use_lf <- is.na(xl) | is.na(yl)
    }
    x_end[use_lf] <- x0[use_lf] + lf[use_lf] * (x1[use_lf] - x0[use_lf])
    y_end[use_lf] <- y0[use_lf] + lf[use_lf] * (y1[use_lf] - y0[use_lf])
  }
  
  # Optional automatic "gap" shortening near label (global), only if gap_mult > 0
  if (!is.null(gap_mult) && is.finite(gap_mult) && gap_mult > 0) {
    vx <- x1 - x0
    vy <- y1 - y0
    dist <- sqrt(vx^2 + vy^2)
    dist[dist == 0] <- NA_real_
    
    w <- strwidth(labs, units = "user")
    h <- strheight(labs, units = "user")
    gap <- pmax(w, h) * gap_mult
    
    ux <- vx / dist
    uy <- vy / dist
    
    # Only adjust rows where the current endpoint is the full label anchor
    full_end <- (abs(x_end - x1) < 1e-12) & (abs(y_end - y1) < 1e-12)
    okadj <- full_end & !is.na(dist) & dist > gap
    if (any(okadj)) {
      x_end[okadj] <- x1[okadj] - ux[okadj] * gap[okadj]
      y_end[okadj] <- y1[okadj] - uy[okadj] * gap[okadj]
    }
  }
  
  segments(x0, y0, x_end, y_end, col = grDevices::adjustcolor(cols[idx], alpha.f = 0.2), lwd = 0.7)
  
  # Optional background box for readability (behind text only)
  if (isTRUE(draw_bg)) {
    w <- strwidth(labs, units = "user")
    h <- strheight(labs, units = "user")
    pad_x <- w * bg_pad_mult
    pad_y <- h * bg_pad_mult
    rect(x1 - w/2 - pad_x, y1 - h/2 - pad_y,
         x1 + w/2 + pad_x, y1 + h/2 + pad_y,
         col = "white", border = NA)
  }
  
  text(x1, y1, labels = labs, col = grDevices::adjustcolor(cols[idx], alpha.f = alpha.f), cex = cex.text, adj = c(0.5, 0.5))
}
# plot_pca_panel_from_csv ----
plot_pca_panel_from_csv <- function(pca_obj, meta, main, labels_df = NULL, panel_name = "raw",
                                    xlim = NULL, ylim = NULL, cex.text = 0.9,
                                    show_legend = NULL, legend_inset = c(0,0), 
                                    leg_labels = c("N2 control", "107 control", "N2 heat", "107 heat"),
                                    alpha.f = 0.3, convert_to_sma9 = FALSE, ...) {
  pc1 <- pca_obj[, "PC1"]
  pc2 <- pca_obj[, "PC2"]
  
  cols <- col_map[as.character(meta$strain_condition)]
  cols[is.na(cols)] <- "gray50"
  
  pchs <- pch_map[as.character(meta$strain_condition)]
  pchs[is.na(pchs)] <- 15
  
  xlab <- sprintf("PC1 (%.1f%%)", pca_obj[1, "PC1_var_pct"])
  ylab <- sprintf("PC2 (%.1f%%)", pca_obj[1, "PC2_var_pct"])
  
  par(las = 1)
  plot(pc1, pc2, type = "n", xlab = "", ylab = "", main = "", xlim = xlim, ylim = ylim, axes = FALSE)
  title(main = main, font = 2)
  title(xlab = xlab, line = 1.0)
  title(ylab = ylab, line = 1.5)
  
  axis(2, at = axTicks(2), labels = axTicks(2), par(mgp=c(3, 0.3, 0)))
  ticks <- axTicks(1)
  if (length(ticks) > 0) {
    staggered_axis(1, at = ticks, line_offset = 0)
  }
  
  box()
  
  points(pc1, pc2, pch = pchs, col = cols, cex = cex.text)
  
  if (!is.null(labels_df)) {
    add_leader_labels(pc1, pc2, meta, labels_df, panel_name = panel_name, cols = cols,
                      cex.text = cex.text, alpha.f = alpha.f)
  }

  if (!is.null(show_legend) && isTRUE(show_legend)) {
    # Legend should reflect the 4 strain×condition groups, not the first 4 samples.
    # Prefer a stable order if present; otherwise fall back to the order in the data.
    keys_pref <- c("N2_control", "107_control", "N2_heat", "107_heat")
    keys <- keys_pref[keys_pref %in% names(col_map) & keys_pref %in% names(pch_map)]
    if (length(keys) == 0) keys <- unique(as.character(meta$strain_condition))

    cols_leg <- unname(col_map[keys]); cols_leg[is.na(cols_leg)] <- "gray50"
    pchs_leg <- unname(pch_map[keys]); pchs_leg[is.na(pchs_leg)] <- 15

    # If user-provided labels are the canonical 4, use them; otherwise label by keys.
    leg <- if (length(keys) == 4 && length(leg_labels) == 4) leg_labels else keys
    if (convert_to_sma9) {
      leg <- gsub("107", "sma-9", leg)
    }

    legend("bottomright", inset = legend_inset,
           legend = .format_legend(leg),
           pch = pchs_leg,
           col = cols_leg,
           pt.cex = cex.text,
           bty = "n", ncol = 2, xpd = NA, cex = cex.text)
  }

}

# load more files ----
cache_dir <- file.path(rna_data_dir, "pca")
work_dir  <- file.path(rna_data_dir, "pca")

p_raw <- read.csv(file.path(work_dir, "PCA_scores_raw.csv"))
p_bc <- read.csv(file.path(work_dir, "PCA_scores_batchAdjusted.csv"))

vsd_path <- file.path(cache_dir, "vsd.rds")
vsd <- readRDS(vsd_path)

# pad_range ----

pad_range <- function(r, frac = 0.05) {  # used for Volcano plot only at this time
  d <- diff(r)
  c(r[1] - frac * d, r[2] + frac * d)
}
# Convert adjusted P values to a finite plotting scale. DESeq2 can report
# extremely small adjusted P values as exactly zero; those rows remain valid
# significant genes and are plotted at the largest finite -log10(FDR) value.
neglog10_finite <- function(p) {
  positive <- p[is.finite(p) & p > 0]
  floor_p <- if (length(positive)) min(positive) else .Machine$double.xmin
  -log10(pmax(p, floor_p))
}

# write_volcano_points_png ----
write_volcano_points_png <- function(res, pngfile,
                                     xlim, ylim,
                                     lfc_thr = rnaseq_sig$abs_lfc,
                                     fdr = rnaseq_sig$fdr,
                                     width_in, height_in,
                                     res_dpi = 300,
                                     col_ns = "gray70",
                                     col_dn = "#4575b4",
                                     col_up = "#d73027",
                                     pt_cex = 0.45) {
  
  xcol <- detect_col(res, c("log2FoldChange_apeglm", "log2FoldChange", "log2FC", "lfc"))
  pcol <- detect_col(res, c("padj", "FDR", "qvalue"))
  if (is.na(xcol) || is.na(pcol)) {
    stop("Could not find LFC/padj columns in res. Have: ", paste(names(res), collapse = ", "))
  }
  
  x <- res[[xcol]]
  p <- res[[pcol]]
  ok <- is.finite(x) & is.finite(p) & p >= 0
  x <- x[ok]
  y <- neglog10_finite(p[ok])
  
  sig <- (p[ok] < fdr) & (abs(x) >= lfc_thr)
  up  <- sig & (x > 0)
  dn  <- sig & (x < 0)
  
  grDevices::png(pngfile, width = width_in, height = height_in, units = "in",
                 res = res_dpi, bg = "transparent", type = "cairo-png")
  on.exit(grDevices::dev.off(), add = TRUE)
  
  par(mar = c(0,0,0,0), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = xlim, ylim = ylim)
  
  points(x[!sig], y[!sig], pch = 16, col = col_ns, cex = pt_cex)
  points(x[dn],  y[dn],  pch = 16, col = col_dn, cex = pt_cex)
  points(x[up],  y[up],  pch = 16, col = col_up, cex = pt_cex)
  
  invisible(list(n_up = sum(up), n_dn = sum(dn)))
}

## -----------------------------------------------------------------------
## Volcano gene label overlay
## Drop this block into prep_rnaseq_27Jun.R, just before (or replacing)
## draw_volcano_panel_points_png.
## -----------------------------------------------------------------------

# ----- helper: select genes to label ----
# Returns a data.frame with columns: gene, x (lfc), y (-log10 padj), col
#
# Selection logic (independently in each direction: up / down):
#   1. top_n_lfc  genes by |lfc|  among significant rows
#   2. top_n_fdr  genes by padj   among significant rows
#   Union of those two sets, deduplicated.
#
# Significance = padj < fdr & |lfc| >= lfc_thr  (same thresholds as plot)
# select_volcano_labels ----
select_volcano_labels <- function(res,
                                  lfc_col, padj_col, gene_col,
                                  lfc_thr  = rnaseq_sig$abs_lfc,
                                  fdr      = rnaseq_sig$fdr,
                                  top_n_lfc = 10,
                                  top_n_fdr =  5,
                                  col_up = "#d73027",
                                  col_dn = "#4575b4") {
  x <- res[[lfc_col]]
  p <- res[[padj_col]]
  g <- res[[gene_col]]
  # DESeq2 can report extremely small adjusted P values as exactly zero.
  # Keep those genes eligible for labels, just as they are for plotted points.
  ok <- is.finite(x) & is.finite(p) & p >= 0 & !is.na(g) & g != ""
  x <- x[ok]; p <- p[ok]; g <- g[ok]
  y <- neglog10_finite(p)
  
  sig_up <- p < fdr & x >=  lfc_thr
  sig_dn <- p < fdr & x <= -lfc_thr
  
  pick <- function(mask) {
    if (!any(mask)) return(integer(0))
    idx <- which(mask)
    # top by |lfc|
    by_lfc <- idx[ order(abs(x[idx]), decreasing = TRUE)[seq_len(min(top_n_lfc, length(idx)))] ]
    # Top by FDR (smallest padj). Resolve underflowed-zero ties
    # deterministically by |LFC|, then gene name.
    by_fdr <- idx[order(p[idx], -abs(x[idx]), g[idx])[
      seq_len(min(top_n_fdr, length(idx)))
    ]]
    union(by_lfc, by_fdr)
  }
  
  idx_up <- pick(sig_up)
  idx_dn <- pick(sig_dn)
  
  if (length(idx_up) == 0 && length(idx_dn) == 0) return(NULL)
  
  rows <- c(idx_up, idx_dn)
  cols <- c(rep(col_up, length(idx_up)), rep(col_dn, length(idx_dn)))
  
  data.frame(
    gene = g[rows],
    x    = x[rows],
    y    = y[rows],
    col  = cols,
    stringsAsFactors = FALSE
  )
}


# ----- helper: draw labels with leader lines ----
# Call AFTER the rasterImage() and axis calls, while the correct plot
# device and coordinate system are still active.
#
# label_df  : output of select_volcano_labels()
# cex.label : text size for gene names
# seg_col   : colour of leader lines (NULL -> per-dot colour at seg_alpha)
# seg_lwd   : line width of leader lines
# dy_up     : base line length for "top"/"bottom", in -log10(FDR) units
# dx_side   : base line length for "left"/"right", in log2FC units
#             (separate parameter because the two axes span different ranges)
#
# offsets   : optional data.frame for per-gene fine-tuning. Columns:
#   gene    : Symbol string (required)
#   side    : "top" | "right" | "left" | "bottom"  (optional; default "top")
#             controls line direction and text justification
#   dx      : additive nudge in log2FC units applied on top of side base
#             for "top"/"bottom" this shifts the label anchor left/right
#             while the line endpoint follows — useful to dodge overlaps
#             (optional; default 0)
#   dy      : additive nudge in -log10(FDR) units applied on top of side base
#             (optional; default 0)
#
# Example:
#   data.frame(
#     gene = c("col-120", "dpy-13", "sma-3"),
#     side = c("top",     "left",   "top"),
#     dx   = c(-0.8,       0,        0.5),  # shift col-120 left, sma-3 right
#     dy   = c( 0,         0,        0.3)
#   )
# add_volcano_labels ----
add_volcano_labels <- function(label_df,
                               cex.label = 0.65,
                               seg_col   = NULL,   # NULL -> per-dot colour at seg_alpha
                               seg_alpha = 0.55,
                               seg_lwd   = 0.6,
                               dy_up     = 1.5,    # -log10(FDR) units; top/bottom base length
                               dx_side   = 0.1,    # log2FC units;      left/right base length
                               offsets   = NULL) { # data.frame -- see header above
  
  if (is.null(label_df) || nrow(label_df) == 0) return(invisible(NULL))
  
  for (i in seq_len(nrow(label_df))) {
    gn  <- label_df$gene[i]
    xp  <- label_df$x[i]
    yp  <- label_df$y[i]
    col <- label_df$col[i]
    
    side     <- "top"
    dx_extra <- 0
    dy_extra <- 0
    
    if (!is.null(offsets) && gn %in% offsets$gene) {
      row <- offsets[offsets$gene == gn, , drop = FALSE]
      if ("side" %in% names(row) && !is.na(row$side[1]) && nzchar(row$side[1]))
        side <- row$side[1]
      if ("dx" %in% names(row) && !is.na(row$dx[1])) dx_extra <- row$dx[1]
      if ("dy" %in% names(row) && !is.na(row$dy[1])) dy_extra <- row$dy[1]
    }
    
    # Base anchor in the appropriate axis units, then additive fine-tune on top
    base <- switch(side,
                   top    = c( 0,       dy_up),
                   bottom = c( 0,      -dy_up),
                   right  = c( dx_side, 0),
                   left   = c(-dx_side, 0),
                   c(0, dy_up)   # fallback
    )
    xt <- xp + base[1] + dx_extra
    yt <- yp + base[2] + dy_extra
    
    adj <- switch(side,
                  top    = c(0.5, 0),
                  bottom = c(0.5, 1),
                  right  = c(0,   0.5),
                  left   = c(1,   0.5),
                  c(0.5, 0)
    )
    
    seg_c <- if (!is.null(seg_col)) seg_col else
      grDevices::adjustcolor(col, alpha.f = seg_alpha)
    segments(xp, yp, xt, yt, col = seg_c, lwd = seg_lwd, xpd = FALSE)
    text_ital(xt, yt, txt = gn, cex = cex.label, col = col, patterns = c("-", "\\."),
         adj = adj, xpd = FALSE)
  }
  invisible(NULL)
}

# -----------------------------------------------------------------------
# Updated draw_volcano_panel_points_png
# New parameters added after existing ones (fully backward-compatible):
#   label_genes  : TRUE/FALSE -- whether to overlay gene labels
#   top_n_lfc    : top N by |lfc| in each direction (default 10)
#   top_n_fdr    : top N by FDR  in each direction (default 5)
#   cex.label    : text size for labels (default 0.65)
#   dy_up        : line length for top/bottom in -log10(FDR) units (default 1.5)
#   dx_side      : line length for left/right in log2FC units      (default 1.0)
#   label_offsets: optional data.frame(gene, side, dx, dy) for per-gene nudges
#                  see add_volcano_labels header for full column docs
# -----------------------------------------------------------------------
# draw_volcano_panel_points_png ----
draw_volcano_panel_points_png <- function(res, pngfile,
                                          title = "",
                                          xlim = NULL, ylim = NULL,
                                          lfc_thr = rnaseq_sig$abs_lfc,
                                          fdr = rnaseq_sig$fdr,
                                          xticks = NULL, yticks = NULL,
                                          show_xlab = FALSE, show_ylab = FALSE,
                                          xlab = "", ylab = "",
                                          show_counts = TRUE,
                                          legend_inset1 = c(0.02, 0.02),
                                          legend_inset2 = c(0.02, 0.02),
                                          legend.col = 1,
                                          cex.text = 0.9,
                                          res_dpi = 300,
                                          col_dn = "#4575b4",
                                          col_up = "#d73027",
                                          col_ns = "gray70",
                                          col_thr = "gray60",
                                          lty_thr = 2,
                                          lwd_thr = 1,
                                          pt_cex = 0.45,
                                          ## --- gene label parameters ---
                                          label_genes   = FALSE,
                                          top_n_lfc     = 10,
                                          top_n_fdr     =  5,
                                          cex.label     = 0.65,
                                          dy_up         = 1.5,   # -log10(FDR) units; top/bottom line length
                                          dx_side       = 0.1,   # log2FC units;      left/right line length
                                          label_offsets = NULL   # data.frame(gene, side, dx, dy) or NULL
) {
  
  if (!requireNamespace("png", quietly = TRUE)) {
    stop("Package 'png' is required. Install with install.packages('png').")
  }
  
  xcol <- detect_col(res, c("log2FoldChange_apeglm", "log2FoldChange", "log2FC", "lfc"))
  pcol <- detect_col(res, c("padj", "FDR", "qvalue"))
  gcol <- detect_col(res, c("Symbol"))
  
  if (is.null(xlim)) xlim <- pad_range(range(res[[xcol]], na.rm = TRUE))
  if (is.null(ylim)) {
    ylim <- pad_range(range(neglog10_finite(res[[pcol]]), na.rm = TRUE, finite = TRUE))
  }
  
  # Activate the layout panel and read its physical size
  plot(NA, xlim = xlim, ylim = ylim, xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", main = "", xaxs = "i", yaxs = "i")
  
  pin <- par("pin")
  
  counts <- write_volcano_points_png(
    res, pngfile,
    xlim = xlim, ylim = ylim,
    lfc_thr = lfc_thr, fdr = fdr,
    width_in = pin[1], height_in = pin[2],
    res_dpi = res_dpi,
    col_ns = col_ns, col_dn = col_dn, col_up = col_up, pt_cex = pt_cex
  )
  
  img <- png::readPNG(pngfile)
  rasterImage(img, xlim[1], ylim[1], xlim[2], ylim[2], interpolate = FALSE)
  
  # --- gene labels (vector, drawn on PDF canvas) ---
  if (isTRUE(label_genes) && !is.na(gcol)) {
    ldf <- select_volcano_labels(
      res,
      lfc_col  = xcol, padj_col = pcol, gene_col = gcol,
      lfc_thr  = lfc_thr, fdr = fdr,
      top_n_lfc = top_n_lfc, top_n_fdr = top_n_fdr,
      col_up = col_up, col_dn = col_dn
    )
    add_volcano_labels(ldf,
                       cex.label = cex.label,
                       dy_up     = dy_up,
                       dx_side   = dx_side,
                       offsets   = label_offsets)
  }
  
  # Axes
  if (is.null(xticks)) {
    if (xlim[2] - xlim[1] > 5) {
      xticks <- seq(-ceiling(xlim[2] / 5) * 5, ceiling(xlim[2] / 5) * 5, by = 5)
    } else {
      xticks <- seq(-ceiling(xlim[2] / 2) * 2, ceiling(xlim[2] / 2) * 2, by = 2)
    }
  }
  if (is.null(yticks)) yticks <- pretty(ylim)
  
  staggered_axis(1, at = xticks, line_offset = 0)
  axis(2, at = yticks, labels = yticks, las = 1, par(mgp = c(3, 0.3, 0)))
  
  if (nzchar(title)) title(main = title, line = 0.2, font.main = 1)
  if (nzchar(xlab))  title(xlab = xlab, line = 1.7)
  if (nzchar(ylab))  title(ylab = ylab, line = 2.2)
  
  abline(v = c(-lfc_thr, lfc_thr), lty = lty_thr, col = col_thr, lwd = lwd_thr)
  abline(h = -log10(fdr),          lty = lty_thr, col = col_thr, lwd = lwd_thr)
  
  if (show_xlab) title(xlab = "apeglm log2FC", line = 1.2, xpd = NA, adj = 0.5)
  if (show_ylab) title(ylab = expression(-log[10](FDR)), line = 1.4, adj = 1.0)
  
  if (isTRUE(show_counts)) {
    leg <- c(sprintf("down: %d", as.integer(counts$n_dn)),
             sprintf("up: %d",   as.integer(counts$n_up)))
    
    legend("topleft",  legend = leg[1], bty = "n",
           text.col = col_dn, cex = cex.text,
           inset = legend_inset1, ncol = legend.col, xpd = NA)
    
    legend("topright", legend = leg[2], bty = "n",
           text.col = col_up, cex = cex.text,
           inset = legend_inset2, ncol = legend.col, xpd = NA)
  }
  
  invisible(counts)
}

#####

library(dplyr)

# Existing reps table (NO recomputing clusters) ----
rep_csv <- file.path(rna_data_dir, "go_representatives", "top9rep_5contrasts.csv")

# Existing full gseGO outputs (NO recomputing gseGO either) ----
gse_dir <- file.path(rna_data_dir, "go_enrichment")
gse_full_files <- c(
  baseline    = file.path(gse_dir, "GSEA_gseGO_baseline_GO_BP_full.csv"),
  at_heat     = file.path(gse_dir, "GSEA_gseGO_at_heat_GO_BP_full.csv"),
  heat_N2     = file.path(gse_dir, "GSEA_gseGO_heat_N2_GO_BP_full.csv"),
  heat_107    = file.path(gse_dir, "GSEA_gseGO_heat_107_GO_BP_full.csv"),
  interaction = file.path(gse_dir, "GSEA_gseGO_interaction_GO_BP_full.csv")
)

# Plot controls
wrap_width <- 55
padj_tiers <- c(rnaseq_sig$fdr, 1e-10, 1e-30)

# ----------------------------
# Helpers
# ----------------------------
stop_if_missing <- function(paths) {
  miss <- paths[!file.exists(paths)]
  if (length(miss)) stop("Missing file(s):\n  ", paste(miss, collapse = "\n  "))
}

detect_col <- function(df, candidates) {
  cn  <- names(df)
  low <- tolower(cn)
  for (cand in candidates) {
    hit <- which(low == tolower(cand))
    if (length(hit)) return(cn[hit[1]])
  }
  NA_character_
}
# read_gse_full ----
read_gse_full <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  id_col   <- detect_col(df, c("GO_ID", "ID", "pathway"))
  desc_col <- detect_col(df, c("Description", "term", "name"))
  nes_col  <- detect_col(df, c("NES"))
  padj_col <- detect_col(df, c("padj", "p.adjust", "qvalue", "FDR"))
  if (any(is.na(c(id_col, desc_col, nes_col, padj_col)))) {
    stop("Could not detect required columns in: ", path, "\nColumns: ", paste(names(df), collapse=", "))
  }
  out <- df %>%
    transmute(
      GO_ID = as.character(.data[[id_col]]),
      Description = as.character(.data[[desc_col]]),
      NES = as.numeric(.data[[nes_col]]),
      padj = as.numeric(.data[[padj_col]])
    )
  # de-dup GO_ID (keep first)
  out <- out[!duplicated(out$GO_ID), ]
  out
}

union_keep_order <- function(x, y) c(x, y[!(y %in% x)])
# pull_reps ----
pull_reps <- function(rep_tbl, contrast_name) {
  # normalize possible column naming
  go_col   <- detect_col(rep_tbl, c("rep_GO_ID", "GO_ID", "ID"))
  term_col <- detect_col(rep_tbl, c("rep_term", "rep_Description", "Description"))
  cl_col   <- detect_col(rep_tbl, c("cluster_id"))
  if (any(is.na(c(go_col, term_col, cl_col)))) {
    stop("rep_csv missing required columns. Columns: ", paste(names(rep_tbl), collapse=", "))
  }
  rep_tbl %>%
    filter(.data[["contrast"]] == contrast_name) %>%
    transmute(
      cluster_id = .data[[cl_col]],
      GO_ID = as.character(.data[[go_col]]),
      rep_term = as.character(.data[[term_col]])
    ) %>%
    arrange(cluster_id)
}

# ----------------------------
# Inputs
# ----------------------------
# The old base_heatmap_NES_figlabel.R helper is no longer used.

rep_tbl <- read.csv(rep_csv, stringsAsFactors = FALSE, check.names = FALSE)
if (!("contrast" %in% names(rep_tbl))) stop("rep_csv must contain a 'contrast' column.")

# Full gseGO tables -> named list (for matrix filling)
full_tbls <- lapply(gse_full_files, read_gse_full)

# ----------------------------
# Build the 3-part row set using GO_IDs (robust) but display rep_term
# ----------------------------
r_base <- pull_reps(rep_tbl, "baseline")
r_ah   <- pull_reps(rep_tbl, "at_heat")
r_n2   <- pull_reps(rep_tbl, "heat_N2")
r_107  <- pull_reps(rep_tbl, "heat_107")
r_int  <- pull_reps(rep_tbl, "interaction")

part1_ids <- union_keep_order(r_base$GO_ID, r_ah$GO_ID)
part2_ids <- union_keep_order(r_n2$GO_ID,   r_107$GO_ID)
part3_ids <- r_int$GO_ID

row_ids <- c(part1_ids, part2_ids, part3_ids)
gap_after <- c(length(part1_ids), length(part1_ids) + length(part2_ids))

# Build display labels from rep_term (prefer the first occurrence encountered)
id_to_label <- c(setNames(r_base$rep_term, r_base$GO_ID),
                 setNames(r_ah$rep_term,   r_ah$GO_ID),
                 setNames(r_n2$rep_term,   r_n2$GO_ID),
                 setNames(r_107$rep_term,  r_107$GO_ID),
                 setNames(r_int$rep_term,  r_int$GO_ID))

display_labels <- unname(id_to_label[row_ids])

# Fallback: if any labels missing, fill from one of the gseGO full tables
missing_lab <- which(is.na(display_labels) | display_labels == "")
if (length(missing_lab)) {
  lookup_desc <- function(go_id) {
    for (nm in names(full_tbls)) {
      df <- full_tbls[[nm]]
      hit <- match(go_id, df$GO_ID)
      if (!is.na(hit)) return(df$Description[hit])
    }
    go_id
  }
  display_labels[missing_lab] <- vapply(row_ids[missing_lab], lookup_desc, character(1))
}

# ----------------------------
# Build NES and padj matrices for ALL 5 contrasts (columns)
# ----------------------------
contrast_order <- names(gse_full_files)

NES_mat  <- matrix(NA_real_, nrow = length(row_ids), ncol = length(contrast_order),
                   dimnames = list(row_ids, contrast_order))
padj_mat <- NES_mat

for (j in seq_along(contrast_order)) {
  nm <- contrast_order[j]
  df <- full_tbls[[nm]]
  idx <- match(row_ids, df$GO_ID)
  NES_mat[, j]  <- df$NES[idx]
  padj_mat[, j] <- df$padj[idx]
}

#####

library(AnnotationDbi)
library(org.Ce.eg.db)


contrast_files <- c(
  baseline    = file.path(de_dir, "DE_baseline_107_vs_N2_control_apeglm.csv"),
  at_heat     = file.path(de_dir, "DE_107_vs_N2_at_heat_apeglm.csv"),
  heat_N2     = file.path(de_dir, "DE_N2_heat_vs_control_apeglm.csv"),
  heat_107    = file.path(de_dir, "DE_107_heat_vs_control_apeglm.csv"),
  interaction = file.path(de_dir, "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv")
)

padj_cutoff  <- rnaseq_sig$fdr
baseMean_min <- NULL  # e.g. 5 or 10; set NULL to disable

# ----------------------------
# Build GO-annotated gene sets (Any GO + BP) from org.Ce.eg.db
# ----------------------------
kt <- AnnotationDbi::keytypes(org.Ce.eg.db)
if (!("WORMBASE" %in% kt)) {
  stop("org.Ce.eg.db does not support keytype 'WORMBASE'. Available keytypes:\n  ",
       paste(kt, collapse = ", "))
}

cols <- AnnotationDbi::columns(org.Ce.eg.db)
use_GOALL <- all(c("GOALL", "ONTOLOGYALL") %in% cols)

wb_keys <- AnnotationDbi::keys(org.Ce.eg.db, keytype = "WORMBASE")

if (use_GOALL) {
  go_map <- AnnotationDbi::select(
    org.Ce.eg.db,
    keys    = wb_keys,
    keytype = "WORMBASE",
    columns = c("GOALL", "ONTOLOGYALL")
  )
  go_map <- go_map[!is.na(go_map$GOALL) & go_map$GOALL != "", , drop = FALSE]
  
  go_any_genes <- unique(go_map$WORMBASE)
  go_bp_genes  <- unique(go_map$WORMBASE[go_map$ONTOLOGYALL == "BP"])
} else {
  need_cols <- intersect(c("GO", "ONTOLOGY"), cols)
  if (!("GO" %in% need_cols)) {
    stop("Neither GOALL/ONTOLOGYALL nor GO is available in org.Ce.eg.db columns.")
  }
  
  go_map <- AnnotationDbi::select(
    org.Ce.eg.db,
    keys    = wb_keys,
    keytype = "WORMBASE",
    columns = need_cols
  )
  go_map <- go_map[!is.na(go_map$GO) & go_map$GO != "", , drop = FALSE]
  
  go_any_genes <- unique(go_map$WORMBASE)
  if ("ONTOLOGY" %in% names(go_map)) {
    go_bp_genes <- unique(go_map$WORMBASE[go_map$ONTOLOGY == "BP"])
  } else {
    go_bp_genes <- character(0)
  }
}

# ----------------------------
# Helpers
# ----------------------------
coverage_stats <- function(genes, annotated_set) {
  genes <- unique(genes[!is.na(genes) & genes != ""])
  annotated <- intersect(genes, annotated_set)
  n_total <- length(genes)
  n_annot <- length(annotated)
  pct <- if (n_total == 0) NA_real_ else (n_annot / n_total)
  list(n_total = n_total, n_annot = n_annot, pct_annot = pct)
}

summarize_one_contrast <- function(label, path, padj_cutoff, baseMean_min,
                                   go_any_genes, go_bp_genes) {
  
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  
  req <- c("gene", "pvalue", "padj", "log2FoldChange")
  missing <- setdiff(req, names(df))
  if (length(missing) > 0) {
    stop("File missing required columns: ", paste(missing, collapse = ", "),
         "\nFile: ", path)
  }
  
  # Optional expression filter
  if (!is.null(baseMean_min)) {
    if (!("baseMean" %in% names(df))) {
      warning("baseMean_min is set but 'baseMean' column not found; skipping filter for: ", label)
    } else {
      df <- df[!is.na(df$baseMean) & df$baseMean >= baseMean_min, , drop = FALSE]
    }
  }
  
  universe <- df$gene[!is.na(df$pvalue)]
  sig <- is_de_significant(df$padj, df$log2FoldChange,
                           fdr = padj_cutoff, abs_lfc = rnaseq_sig$abs_lfc)
  de_all   <- df$gene[sig]
  de_up    <- df$gene[sig & df$log2FoldChange > 0]
  de_down  <- df$gene[sig & df$log2FoldChange < 0]
  
  gene_lists <- list(Universe = universe, DE_all = de_all, DE_up = de_up, DE_down = de_down)
  
  out <- list()
  k <- 1
  for (list_name in names(gene_lists)) {
    genes <- gene_lists[[list_name]]
    
    s1 <- coverage_stats(genes, go_any_genes)
    out[[k]] <- data.frame(
      contrast = label, list = list_name, anno_set = "Any_GO",
      n_total = s1$n_total, n_annot = s1$n_annot, pct_annot = s1$pct_annot,
      stringsAsFactors = FALSE
    )
    k <- k + 1
    
    s2 <- coverage_stats(genes, go_bp_genes)
    out[[k]] <- data.frame(
      contrast = label, list = list_name, anno_set = "GO_BP",
      n_total = s2$n_total, n_annot = s2$n_annot, pct_annot = s2$pct_annot,
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
  
  do.call(rbind, out)
}

# ----------------------------
# Build coverage table
# ----------------------------
cov_list <- mapply(
  FUN = summarize_one_contrast,
  label = names(contrast_files),
  path  = unname(contrast_files),
  MoreArgs = list(
    padj_cutoff  = padj_cutoff,
    baseMean_min = baseMean_min,
    go_any_genes = go_any_genes,
    go_bp_genes  = go_bp_genes
  ),
  SIMPLIFY = FALSE
)
cov_tbl <- do.call(rbind, cov_list)

# Ensure ordering
cov_tbl$contrast <- factor(cov_tbl$contrast, levels = names(contrast_files))
cov_tbl$list     <- factor(cov_tbl$list, levels = c("Universe", "DE_all", "DE_up", "DE_down"))
cov_tbl$anno_set <- factor(cov_tbl$anno_set, levels = c("Any_GO", "GO_BP"))

# ----------------------------
# OPTION B: Delta-from-universe table
# ----------------------------
univ_ref <- cov_tbl[cov_tbl$list == "Universe", c("contrast", "anno_set", "pct_annot")]
names(univ_ref)[names(univ_ref) == "pct_annot"] <- "pct_univ"

delta_tbl <- merge(cov_tbl, univ_ref, by = c("contrast", "anno_set"), all.x = TRUE)
delta_tbl$delta_pct <- (delta_tbl$pct_annot - delta_tbl$pct_univ) * 100

delta_tbl2 <- delta_tbl[delta_tbl$list != "Universe", ]
delta_tbl2$list <- factor(delta_tbl2$list, levels = c("DE_all", "DE_up", "DE_down"))

# ----------------------------
# Export tables (base R)
# ----------------------------
#write.csv(cov_tbl,   "diag_GO_coverage_table.csv", row.names = FALSE)
#write.csv(delta_tbl2, "diag_GO_coverage_delta_table.csv", row.names = FALSE)

# ----------------------------
# Base R plots to PDF (no ggplot2)
# ----------------------------

plot_optionB_one <- function(delta_tbl2, anno_set = c("both", "Any_GO", "GO_BP"), 
                             main = NULL,
                             cex.text = 0.9,
                             legend.inset = c(-0.05, -1.32),
                             par.mar = c(1.8, 4, 1.5, 0.1),
                             x_label_orientation = c("staggered", "vertical", "none",
                                                     "one vertical", "normal"),
                             show_legend = TRUE,
                             show_footnote = FALSE,
                             fig_label_str = NULL,
                             ylab = TRUE,
                             xlab = TRUE) {
  x_label_orientation <- match.arg(x_label_orientation)
  
  par(mar = par.mar)
  
  df_sub    <- delta_tbl2[delta_tbl2$anno_set == anno_set, ]
  contrasts <- levels(df_sub$contrast)
  lists     <- levels(df_sub$list)
  
  mat <- matrix(NA_real_, nrow = length(lists), ncol = length(contrasts),
                dimnames = list(lists, contrasts))
  for (li in lists) for (co in contrasts) {
    v <- df_sub$delta_pct[df_sub$list == li & df_sub$contrast == co]
    mat[li, co] <- if (length(v) == 0) NA_real_ else v[1]
  }
  
  cols  <- seq_len(nrow(mat))
  y_max <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 1
  ylim  <- c(-y_max, y_max) * 1.15
  
  bp   <- barplot(mat, beside = TRUE, plot = FALSE)
  xlim <- range(bp) + c(-0.6, 0.6)
  
  plot.new()
  plot.window(xlim = xlim, ylim = ylim)
  
  yt <- pretty(ylim, n = 7)
  abline(h = yt, col = "grey90", lwd = 0.7)
  
  centers <- if (is.matrix(bp)) colMeans(bp) else bp
  abline(v = centers, col = "grey95", lwd = 0.7)
  abline(h = 0,       col = "grey70", lwd = 0.9)
  
  barplot(mat, beside = TRUE, col = cols, axes = FALSE, axisnames = FALSE, add = TRUE)
  
  axis(2, las = 2, at = axTicks(2), labels = axTicks(2), par(mgp=c(3, 0.3, 0)))
  box()
  if (ylab) {
    title(ylab = "Δ% annotated", line = 1.5, xpd = NA)
  }
  
  main_use <- if (!is.null(main)) main else anno_set
  title(main = main_use, adj = 0.5, line = 0.2, xpd = NA)
  
  if (xlab) {
    contrast_labels <- sub("_", " ", contrasts)
    if (x_label_orientation == "staggered") {
      staggered_axis(1, at = centers, labels = contrast_labels, line_offset = -0.6)
    } else if (x_label_orientation == "vertical") {
      axis(1, at = centers, labels = contrast_labels, las = 2, par(mgp=c(3, 0.1, 0)))
    } else {
      axis(1, at = centers, labels = contrast_labels, las = 1, par(mgp=c(3, 0.1, 0)))
    }
  }
  
  if (show_legend) {
    legend("bottomleft", legend = sub("_", " ", rownames(mat)), fill = cols, bty = "n",
           horiz = TRUE, inset = legend.inset, cex = cex.text, xpd = NA)
  }
  if (show_footnote) {
    mtext(text = expression("Δ% = (DE set − universe)"),
          cex = cex.text, xpd = NA, adj = 1, side = 1, line = 5.0)
  }
  if (!is.null(fig_label_str)) {
    fig_label(fig_label_str, cex = 1.5, font = 2)
  }
  
  invisible(mat)
}
