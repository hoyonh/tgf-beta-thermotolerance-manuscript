## ============================================================================
## base_heatmap_NES / base_heatmap_NES_legend
##
## Trimmed from the original. Checked against every real call site before
## removing anything (S13 pages 4-6 via hm_common, v3_FIG5_23Apr.R's old
## Fig 5 panel D, and the new Fig 5 Panel D):
##   REMOVED (confirmed dead in all three): embed/outfile/width/height
##     (the !embed branch was never triggered -- embed=TRUE always, in
##     every caller, with no exception), lowerlabel, range95.
##   KEPT (actively used by v3_FIG5_23Apr.R, even though S13/Panel D don't
##     use them): main, gap_after/gap_n/gap_line*, top_label, gap_labels,
##     inside_label_rows/inside_label_detect/inside_label_x/inside_label_col/
##     inside_label_bg, and the add_gap_rows_with_labels() machinery.
##   SPLIT OUT: the colorbar legend is now its own function,
##     base_heatmap_NES_legend(), called separately rather than drawn via
##     base_heatmap_NES()'s old "second image() call auto-advances to the
##     next layout slot" trick -- that trick existed to serve embed's
##     dual-mode design, which is gone now.
##
## MIGRATION for existing callers: drop `embed = TRUE` (and `width=`/
## `height=`/`outfile=` if present) from your call -- these arguments no
## longer exist and passing them will raise "unused argument". Then add a
## second call, base_heatmap_NES_legend(...), immediately after, in the
## next layout slot, passing zlim/palette/mar_legend/cex.text as needed
## (base_heatmap_NES now returns these invisibly for convenience).
## ============================================================================

base_heatmap_NES <- function(
    NES_mat, padj_mat = NULL,
    main = NULL,
    zlim = NULL,
    palette = colorRampPalette(
      c("#313695","#2C5DAA","#3F82C4","#68A9D8","#B7DDF0",
        "white",
        "#FEE090","#FDAE61","#F46D43","#D73027","#A50026")
    )(101),
    
    cex.text = 0.9,
    left_mar = 17.5,
    mar_heatmap = NULL,   # override heatmap body mar; default depends on label_side
    heatmap_title = NULL, # replaces hardcoded "gseGO GO:BP..." mtext when non-NULL
    
    # override displayed row labels (can have duplicates)
    row_labels = NULL,
    
    # block titles (drawn in the gap rows / top row)
    top_label = NULL,
    gap_labels = NULL,
    inside_label_rows = NULL,        # optional integer indices AFTER gap insertion
    inside_label_detect = TRUE,      # auto-detect all-NA rows (excluding __gap__)
    inside_label_x = "center",       # "center" or numeric x
    inside_label_col = "grey20",
    inside_label_bg = NA,            # e.g. grDevices::adjustcolor("white", 0.85)
    
    # label wrapping
    wrap_width = 55,
    y_las = 1,
    x_las = 1,
    label_side = 1,   # 1 = bottom (S13 pages 4-6), 3 = top (Panel D)
    col_label_line = NULL,    # contrast-label offset; NULL = auto (0.2 top / -0.25 bottom)
    row_label_line = -0.25,   # GO-term label offset
    line_h_mult = 1.2,        # multi-line spacing for wrapped labels (both axes)
    
    ## Two-tier contrast headers (opt-in; NULL = legacy single-line behavior).
    ## col_groups: named list mapping group label -> column indices, e.g.
    ##   list("genotype effect" = 1:2, "heat effect" = 3:4, "interaction" = 5)
    ## sub_labels: per-column text drawn at the column tier, e.g.
    ##   c("ctrl","heat","N2","sma-9","")   (length == ncol(NES_mat))
    ## When set, these REPLACE the hardcoded sub() relabeling. Reading order
    ## for label_side=3: title (outermost) / group / sub-label / heatmap.
    col_groups = NULL,
    sub_labels = NULL,
    col_group_line = NULL,    # group-tier offset; NULL = auto
    col_group_sep = TRUE,     # thin separator lines between groups
    
    use_axis_ital = FALSE,
    
    # 3-part split via gap row insertion
    gap_after = NULL,
    gap_n = 1,
    gap_line = FALSE,
    gap_line_col = "grey85",
    gap_line_lwd = 1,
    
    # padj dot tiers
    padj_tiers = c(rnaseq_sig$fdr, 1e-10, 1e-30),
    tier_pch = c(1, 16, 16),
    tier_cex = c(0.5, 0.5, 1.0),
    tier_col = c("black", "black", "black"),
    show_padj_legend = TRUE,
    padj_legend_pos = "topright",
    padj_legend_inset = 0.01,
    
    fig_label_label = NULL
) {
  
  wrap_labels <- function(x, width) {
    if (is.null(width) || !is.finite(width)) return(x)
    vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
  }
  
  add_gap_rows_with_labels <- function(mat, labels, after, gap_n = 1, fill = NA_real_, gap_labels = NULL) {
    if (is.null(after) || !length(after)) {
      return(list(mat = mat, labels = labels, is_gap = rep(FALSE, nrow(mat))))
    }
    after <- sort(unique(after))
    after <- after[after >= 1 & after < nrow(mat)]
    if (!length(after)) {
      return(list(mat = mat, labels = labels, is_gap = rep(FALSE, nrow(mat))))
    }
    
    if (!is.null(gap_labels) && length(gap_labels) != length(after)) {
      stop("gap_labels must have length equal to length(gap_after).")
    }
    
    out <- mat[0, , drop = FALSE]
    out_labels <- character(0)
    is_gap <- logical(0)
    
    gap_counter <- 0L
    split_counter <- 0L
    
    for (i in seq_len(nrow(mat))) {
      out <- rbind(out, mat[i, , drop = FALSE])
      out_labels <- c(out_labels, labels[i])
      is_gap <- c(is_gap, FALSE)
      
      if (i %in% after) {
        split_counter <- split_counter + 1L
        for (k in seq_len(gap_n)) {
          gap_counter <- gap_counter + 1L
          gap_row <- matrix(fill, nrow = 1, ncol = ncol(mat))
          colnames(gap_row) <- colnames(mat)
          rownames(gap_row) <- paste0("__gap__", gap_counter)
          out <- rbind(out, gap_row)
          is_gap <- c(is_gap, TRUE)
          
          lab <- ""
          if (!is.null(gap_labels) && k == 1L) lab <- gap_labels[split_counter]
          out_labels <- c(out_labels, lab)
        }
      }
    }
    
    list(mat = out, labels = out_labels, is_gap = is_gap)
  }
  
  # ---------- Prepare display labels ----------
  Z <- NES_mat
  
  if (is.null(row_labels)) {
    row_labels0 <- rownames(Z)
  } else {
    if (length(row_labels) != nrow(Z)) stop("row_labels must have length == nrow(NES_mat)")
    row_labels0 <- row_labels
  }
  
  # ---------- Optional top label row ----------
  after_shift <- gap_after
  if (!is.null(top_label) && nzchar(top_label)) {
    top_row <- matrix(NA_real_, nrow = 1, ncol = ncol(Z))
    colnames(top_row) <- colnames(Z)
    rownames(top_row) <- "__toplabel__"
    Z <- rbind(top_row, Z)
    row_labels0 <- c(top_label, row_labels0)
    if (!is.null(after_shift)) after_shift <- after_shift + 1L
    
    if (!is.null(padj_mat)) {
      stopifnot(all(dim(padj_mat) == dim(NES_mat)))
      P0 <- padj_mat
      topP <- matrix(NA_real_, nrow = 1, ncol = ncol(P0))
      colnames(topP) <- colnames(P0)
      rownames(topP) <- "__toplabel__"
      P0 <- rbind(topP, P0)
    } else {
      P0 <- NULL
    }
  } else {
    P0 <- padj_mat
  }
  
  # ---------- Insert gap rows (NES + padj + labels together) ----------
  gap_info <- add_gap_rows_with_labels(Z, row_labels0, after_shift, gap_n = gap_n,
                                       fill = NA_real_, gap_labels = gap_labels)
  Z <- gap_info$mat
  y_labels <- gap_info$labels
  is_gap_row <- gap_info$is_gap
  
  if (!is.null(P0)) {
    padj_info <- add_gap_rows_with_labels(P0, row_labels0, after_shift, gap_n = gap_n,
                                          fill = NA_real_, gap_labels = NULL)
    P <- padj_info$mat
  } else {
    P <- NULL
  }
  
  rn <- rownames(Z)
  y_labels_raw <- y_labels
  
  # Identify "inside-label rows"
  is_allNA_Z <- apply(Z, 1, function(r) all(is.na(r)))
  is_allNA_P <- if (!is.null(P)) apply(P, 1, function(r) all(is.na(r))) else rep(TRUE, nrow(Z))
  is_gapname <- grepl("^__gap__", rn)
  
  if (!is.null(inside_label_rows)) {
    inside_label_rows <- inside_label_rows[inside_label_rows >= 1 & inside_label_rows <= nrow(Z)]
    is_inside_label_row <- rep(FALSE, nrow(Z))
    is_inside_label_row[inside_label_rows] <- TRUE
  } else if (isTRUE(inside_label_detect)) {
    # Auto-detect: rows that are entirely NA (NES and padj), not a "__gap__" rowname,
    # and with a non-empty display label. Labeled gap rows (gap_labels) are allowed
    # to be drawn inside the plot.
    is_inside_label_row <- is_allNA_Z & is_allNA_P & !is.na(y_labels_raw) & nzchar(y_labels_raw)
  } else {
    is_inside_label_row <- rep(FALSE, nrow(Z))
  }
  
  # Axis labels: hide gap rows AND inside-label rows
  y_labels_axis <- y_labels_raw
  y_labels_axis[is_gap_row] <- ""
  y_labels_axis[is_inside_label_row] <- ""
  y_labels_axis <- wrap_labels(y_labels_axis, wrap_width)
  
  # Inside labels (wrapped)
  inside_labels <- wrap_labels(y_labels_raw[is_inside_label_row], wrap_width)
  inside_rows   <- which(is_inside_label_row)
  
  # ---------- zlim ----------
  if (is.null(zlim)) {
    v <- as.numeric(Z); v <- v[is.finite(v)]
    m <- if (length(v)) max(2, max(abs(v), na.rm = TRUE)) else 2
    zlim <- c(-m, m)
  }
  
  brks <- seq(zlim[1], zlim[2], length.out = length(palette) + 1)
  
  old1 <- par(c("mar","xaxs","yaxs","las","cex","cex.main","mgp","tck","xpd"))
  on.exit(par(old1), add = TRUE)
  
  mar_hm <- if (!is.null(mar_heatmap)) mar_heatmap else
    if (label_side == 3) c(1.0, left_mar, 4.8, 0) else c(5.4, left_mar, 1.5, 0)
  par(mar = mar_hm, xaxs = "i", yaxs = "i")
  
  x <- seq_len(ncol(Z)); y <- seq_len(nrow(Z))
  image(x, y, t(Z[nrow(Z):1, , drop = FALSE]),
        col = palette, breaks = brks, axes = FALSE, xlab = "", ylab = "")
  box()
  
  odd  <- x[x %% 2 == 1]
  even <- x[x %% 2 == 0]
  
  if (!is.null(col_groups)) {
    ## ---- Two-tier header: per-column sub-labels + spanning group labels ----
    if (is.null(sub_labels)) sub_labels <- rep("", ncol(Z))
    if (length(sub_labels) != ncol(Z))
      stop("sub_labels must have length ncol(NES_mat) (", ncol(Z), ")")
    
    sub_line <- if (!is.null(col_label_line)) col_label_line else
      if (label_side == 3) 0.2 else -0.25
    grp_line <- if (!is.null(col_group_line)) col_group_line else
      sub_line + if (label_side == 3) 0.4 else 1.3
    
    ## sub-label tier (split odd/even to defeat overlap-drop, same as rows)
    if (use_axis_ital) {
      axis_ital(label_side, at = odd,  labels = sub_labels[odd],  las = x_las,
                tick = FALSE, mgp = mgp.x, line_h_mult = line_h_mult, line = sub_line)
      axis_ital(label_side, at = even, labels = sub_labels[even], las = x_las,
                tick = FALSE, mgp = mgp.x, line_h_mult = line_h_mult, line = sub_line)
    } else {
      axis(label_side, at = odd,  labels = sub_labels[odd],  las = x_las, tick = FALSE, line = sub_line)
      axis(label_side, at = even, labels = sub_labels[even], las = x_las, tick = FALSE, line = sub_line)
    }
    
    ## group tier: one centered label per group, one line further out
    for (g in names(col_groups)) {
      cols_g <- col_groups[[g]]
      mtext(g, side = label_side, at = mean(cols_g), line = grp_line,
            cex = par("cex.axis"), font = 2, xpd = NA)
    }
    
    ## optional thin separators between adjacent groups (at the shared boundary)
    if (isTRUE(col_group_sep)) {
      maxes <- sort(vapply(col_groups, max, numeric(1)))
      bounds <- head(maxes, -1) + 0.5
      if (length(bounds)) abline(v = bounds, col = "grey85", lwd = 0.8)
    }
    
  } else {
    ## ---- Legacy single-tier path (hardcoded sub() relabeling) ----
    labs <- colnames(Z)
    labs <- sub("_", " ", labs)
    labs <- sub("heat N2",   "heat effect\nN2",    labs)
    labs <- sub("heat 107",  "heat effect\nsma-9", labs)
    labs <- sub("baseline",  "sma-9 vs N2\nctrl", labs)
    labs <- sub("at heat",   "sma-9 vs N2\nheat", labs)
    
    if (use_axis_ital) {
      axis_ital(label_side, at = odd,  labels = labs[odd],  las = x_las,
                tick = FALSE, mgp = mgp.x, line_h_mult = line_h_mult)
      axis_ital(label_side, at = even, labels = labs[even], las = x_las,
                tick = FALSE, mgp = mgp.x, line_h_mult = line_h_mult)
    } else {
      label_line <- if (!is.null(col_label_line)) col_label_line else
        if (label_side == 3) 0.2 else -0.25
      axis(label_side, at = odd,  labels = labs[odd],  las = x_las, tick = FALSE, line = label_line)
      axis(label_side, at = even, labels = labs[even], las = x_las, tick = FALSE, line = label_line)
    }
  }
  
  rev_labels <- rev(y_labels_axis)
  ## Split rows into odd/even and draw as two axis_ital calls at the SAME
  ## line position. This is visually identical to a single call, but each
  ## call sees only half the labels, which defeats R's built-in overlap
  ## guard that would otherwise silently drop crowded labels. No offset --
  ## this is an anti-drop measure, not a visible stagger.
  ro <- seq_along(y)[seq_along(y) %% 2 == 1]
  re <- seq_along(y)[seq_along(y) %% 2 == 0]
  axis_ital(2, at = y[ro], labels = rev_labels[ro], las = y_las, tick = FALSE,
            line = row_label_line, xpd = NA, mgp = par("mgp"),
            italicize = "none", line_h_mult = line_h_mult)
  axis_ital(2, at = y[re], labels = rev_labels[re], las = y_las, tick = FALSE,
            line = row_label_line, xpd = NA, mgp = par("mgp"),
            italicize = "none", line_h_mult = line_h_mult)
  
  title_line <- if (label_side == 3) {
    if (!is.null(col_groups)) 1.7 else 1.5
  } else 0.3
  if (!is.null(heatmap_title)) {
    mtext(heatmap_title, side = 3, xpd = NA, adj = 1, line = title_line,
          cex = par("cex.main"), font = 2)
  } else {
    mtext("gseGO GO:BP module representatives", side = 3, xpd = NA, adj = 1, line = title_line,
          cex = par("cex.main"), font = 2)
    mtext("across five contrasts", side = 3, xpd = NA, adj = 2.91, line = title_line - 0.8,
          cex = par("cex.main"), font = 2)
  }
  
  # Draw inside labels centered in the heatmap body
  if (length(inside_rows)) {
    x_mid <- if (is.character(inside_label_x) && inside_label_x == "center") mean(x) else as.numeric(inside_label_x)
    
    for (k in seq_along(inside_rows)) {
      i <- inside_rows[k]
      yy <- nrow(Z) - i + 1 - 0.075
      
      if (!is.na(inside_label_bg)) {
        rect(min(x) - 0.5, yy - 0.5, max(x) + 0.5, yy + 0.5, col = inside_label_bg, border = NA)
      }
      
      text(x_mid, yy, labels = inside_labels[k], cex = cex.text, xpd = NA)
    }
  }
  
  if (isTRUE(gap_line) && any(is_gap_row)) {
    gap_idx <- which(is_gap_row)
    for (gi in gap_idx) {
      yy <- nrow(Z) - gi + 1
      abline(h = yy, col = gap_line_col, lwd = gap_line_lwd)
    }
  }
  
  if (!is.null(main)) {
    mtext(main, side = 3, line = 0.1, cex = cex.text, font = 2, adj = 1, xpd = NA)
  }
  
  if (!is.null(P)) {
    t1 <- padj_tiers[1]; t2 <- padj_tiers[2]; t3 <- padj_tiers[3]
    m1 <- (P <= t1) & !is.na(P)
    m2 <- (P <= t2) & !is.na(P)
    m3 <- (P <= t3) & !is.na(P)
    
    plot_mask <- function(mask, pch, cex, col) {
      idx <- which(mask, arr.ind = TRUE)
      if (!nrow(idx)) return()
      for (k in seq_len(nrow(idx))) {
        i <- idx[k, 1]; j <- idx[k, 2]
        points(j, nrow(Z) - i + 1, pch = pch, cex = cex, col = col)
      }
    }
    
    plot_mask(m1, pch = tier_pch[1], cex = tier_cex[1], col = tier_col[1])
    plot_mask(m2, pch = tier_pch[2], cex = tier_cex[2], col = tier_col[2])
    plot_mask(m3, pch = tier_pch[3], cex = tier_cex[3], col = tier_col[3])
    
    if (isTRUE(show_padj_legend)) {
      legend(padj_legend_pos, inset = padj_legend_inset,
             legend = c(sprintf("FDR <= %g", t1),
                        sprintf("FDR <= %g", t2),
                        sprintf("FDR <= %g", t3)),
             pch = tier_pch, pt.cex = tier_cex, col = tier_col,
             bty = "n", cex = cex.text, xpd = NA)
    }
  }
  
  if (!is.null(fig_label_label)) {
    fig_label(fig_label_label, cex = 1.5, font = 2)
  }
  
  invisible(list(zlim = zlim, palette = palette, cex.text = cex.text))
}

## ----------------------------------------------------------------------
## Colorbar legend, split out from base_heatmap_NES. Call this right after
## base_heatmap_NES() in the next layout slot -- pass the object
## base_heatmap_NES() returns invisibly so zlim/palette/cex.text stay in
## sync automatically rather than needing to be repeated by hand.
## ----------------------------------------------------------------------
base_heatmap_NES_legend <- function(scale, mar_legend = NULL, axis_line = -0.25) {
  old2 <- par(c("mar","xaxs","yaxs","las","cex","cex.main","xpd"))
  on.exit(par(old2), add = TRUE)
  
  mar_leg <- if (!is.null(mar_legend)) mar_legend else c(5.4, 0.4, 4.5, 0.7)
  par(mar = mar_leg)
  cb_vals <- seq(scale$zlim[1], scale$zlim[2], length.out = length(scale$palette))
  z_cb    <- matrix(rep(cb_vals, each = 2), nrow = 2)
  image(x = c(0, 1), y = cb_vals, z = z_cb,
        col = scale$palette, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  axis(4, at = pretty(cb_vals), labels = pretty(cb_vals), las = 2,
       tick = FALSE, line = axis_line)
  mtext("NES", side = 1, line = 0, cex = scale$cex.text, adj = 0.5)
  box()
}
