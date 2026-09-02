render_FIG6 <- function(
  output_file = file.path("outputs", "figures", "main", "FIG6.pdf"),
  de_directory = file.path("data", "rnaseq", "differential_expression")
) {
  stopifnot(is.character(output_file), length(output_file) == 1L,
            !is.na(output_file), nzchar(output_file))
  stopifnot(is.character(de_directory), length(de_directory) == 1L,
            !is.na(de_directory), nzchar(de_directory))

  render_env <- environment()
  for (helper_script in c(
    "scripts/common/rnaseq_figure_config.R",
    "scripts/common/plot_functions.R",
    "scripts/common/draw_go_heatmaps.R"
  )) {
    sys.source(helper_script, envir = render_env)
  }

  out_dir <- dirname(output_file)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

base_par <- function() {
  par(las = 1, font = 1, cex = 1,
      cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
      lwd = 0.8, tcl = -0.1)
}

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65
mgp.x <- c(3, 0.1, 0)
mgp.y <- c(3, 0.3, 0)

col_pos <- "#993C1D"
col_neg <- "#0C447C"

cairo_pdf(output_file, width = 7.3, height = 8.2)
pdf_device <- dev.cur()
on.exit({
  open_devices <- dev.list()
  if (!is.null(open_devices) && pdf_device %in% open_devices) {
    dev.off(pdf_device)
  }
}, add = TRUE)

layout(matrix(c(1,2,2, 7,7,7, 3,5,6, 4,5,6), ncol = 3, byrow = TRUE),
       widths = c(1, 0.9, 0.1), heights = c(1.7, 3.2, 3.7, 0.7))
base_par()

draw_fig6_panelA_design <- function(cex_panel_label = 1.2) {
  par(mar = c(0,0,0,0))
  plot(NA, NA, xlim = c(0, 10), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  
  ## -- 2x2 design grid ------------------------------------------------
  gx0 <- 1.4; gx1 <- 3.6
  gy0 <- 2.0; gy1 <- 6.5
  
  cell_w <- (gx1 - gx0) / 2
  cell_h <- (gy1 - gy0) / 2
  col_lines <- "grey40"
  
  rect(gx0, gy0, gx1, gy1, border = col_lines, lwd = 1)
  segments(gx0 + cell_w, gy0, gx0 + cell_w, gy1, col = col_lines, lwd = 0.8)
  segments(gx0, gy0 + cell_h, gx1, gy0 + cell_h, col = col_lines, lwd = 0.8)
  
  text(gx0 + cell_w * 0.5, gy1 + 2, "control", font = 2, cex = cex.text, adj = c(0.5, 0))
  text(gx0 + cell_w * 1.5, gy1 + 2, "heat", font = 2, cex = cex.text, adj = c(0.5, 0))
  text(gx0 + cell_w * 1.5, gy1 + 1.8, "(37\u00B0C,\n2 h)", cex = cex.legend, adj = c(0.5, 1))
  
  text(gx0 - 0.2, gy0 + cell_h * 1.5, "N2", font = 2, cex = cex.text, adj = c(1, 0.5))
  text(gx0 - 0.2, gy0 + cell_h * 0.5, "sma-9", font = 4, cex = cex.text, adj = c(1, 0.5))
  
  for (r in 0:1) {
    for (c in 0:1) {
      cx <- gx0 + cell_w * (c + 0.5)
      cy <- gy0 + cell_h * (r + 0.5)
      text(cx, cy + 0.30, "n = 4", cex = cex.text)
      dot_x <- cx + seq(-0.42, 0.42, length.out = 4)
      points(dot_x, rep(cy - 0.35, 4), pch = 16, cex = 0.55, col = "grey35")
    }
  }
  text(5, 0.5, "4 independent date-blocks; 16 libraries total",
       cex = cex.text, adj = 0.5, col = "gray20")
  
  ## -- contrast list ----------------------------------------------------
  contrasts <- c(
    "genotype (ctrl): sma-9 vs N2, control",
    "genotype (heat): sma-9 vs N2, heat",
    "heat (N2): heat vs control, N2",
    "heat (sma-9): heat vs control, sma-9",
    "interaction: \u0394heat (sma-9) \u2212 \u0394heat (N2)"
  )
  text(3.7, 8.0, "Reported contrasts", font = 2, adj = c(0, 1), cex = cex.text)
  y_list <- seq(6.7, by = -1.05, length.out = length(contrasts))
  text(rep(3.7, length(contrasts)), y_list, .format_legend(contrasts), adj = c(0, 1), cex = cex.legend)
  
}

de_files <- c(
  baseline = "DE_baseline_107_vs_N2_control_apeglm.csv",
  at_heat = "DE_107_vs_N2_at_heat_apeglm.csv",
  heat_N2 = "DE_N2_heat_vs_control_apeglm.csv",
  heat_107 = "DE_107_heat_vs_control_apeglm.csv",
  interaction = "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"
)
de_dir <- de_directory

read_de_counts <- function(files, directory = de_dir) {
  required <- c("WBGene", "log2FoldChange", "padj")
  counts <- vapply(names(files), function(contrast) {
    path <- file.path(directory, files[[contrast]])
    if (!file.exists(path)) stop("Missing DE table: ", path)
    d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    missing <- setdiff(required, names(d))
    if (length(missing)) {
      stop("DE table missing required column(s) ", paste(missing, collapse = ", "),
           ": ", path)
    }
    if (anyDuplicated(d$WBGene)) stop("Duplicate WBGene IDs in DE table: ", path)
    if (!is.numeric(d$log2FoldChange) || !is.numeric(d$padj)) {
      stop("DE table log2FoldChange and padj columns must be numeric: ", path)
    }
    sig <- is_de_significant(d$padj, d$log2FoldChange)
    c(
      down = sum(sig & d$log2FoldChange < 0),
      up = sum(sig & d$log2FoldChange > 0)
    )
  }, numeric(2))
  counts
}

deg_counts <- read_de_counts(de_files)

draw_fig6_panelB_degcounts <- function(counts = deg_counts,
                                       cex_panel_label = 1.2,
                                       sqrt_scale = FALSE) {
  contrasts <- c("genotype\n(ctrl)", "genotype\n(heat)", "heat\n(N2)",
                 "heat\n(sma-9)", "interaction")
  if (!identical(colnames(counts), names(de_files)) ||
      !identical(rownames(counts), c("down", "up"))) {
    stop("Unexpected DEG count matrix structure.")
  }
  down <- unname(counts["down", ])
  up   <- unname(counts["up", ])
  
  tform  <- if (sqrt_scale) sqrt else identity
  up_h   <- tform(up)
  down_h <- tform(down)
  ylim_max <- max(up_h, down_h) * 1.22
  
  par(mar = c(1.4, 3.4, 0.5, 0.2))
  plot(NA, NA, xlim = c(0.4, length(contrasts) + 0.6), ylim = c(-ylim_max, ylim_max),
       axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  abline(h = 0, col = "grey30", lwd = 0.8)
  
  bw <- 0.36
  for (i in seq_along(contrasts)) {
    rect(i - bw, 0, i + bw, up_h[i],       col = col_pos, border = NA)
    rect(i - bw, -down_h[i], i + bw, 0,    col = col_neg, border = NA)
    text(i, up_h[i] + ylim_max * 0.09,     up[i],   cex = cex.legend, col = col_pos, font = 2)
    text(i, -down_h[i] - ylim_max * 0.09,  down[i], cex = cex.legend, col = col_neg, font = 2)
  }
  
  axis_ital(1, at = seq_along(contrasts), labels = contrasts, tick = TRUE,
       mgp = c(3, 0.8, 0), cex.axis = cex.legend, lwd = 0.8, line_h_mult = 0.7)
  
  yb <- pretty(c(-ylim_max, ylim_max))
  yb <- yb[abs(yb) <= ylim_max]
  axis(2, at = yb, labels = abs(yb), mgp = mgp.y, cex.axis = cex.legend, lwd = 0.8)
  
  y_lab <- if (sqrt_scale) expression(sqrt("gene count")) else "DE gene count"
  mtext(y_lab, side = 2, line = 1.7, cex = cex.text, las = 3)
  text(0.55, ylim_max * 0.75,  "up",   cex = cex.legend, col = col_pos, font = 2, adj = c(0,0.5), xpd = NA)
  text(0.55, -ylim_max * 0.60, "down", cex = cex.legend, col = col_neg, font = 2, adj = c(0,0.5), xpd = NA)
}

draw_fig6_panelA_design()
fig_label("A", font = 2, cex = 1.5)
draw_fig6_panelB_degcounts()
fig_label("B", font = 2, cex = 1.5)

# panel D ----

wormcat_dir <- file.path("data", "rnaseq", "wormcat_enrichment")

wormcat_files <- list(
  "control" = list(up   = "WormCat_baseline_107_vs_N2_control_up_Cat1.csv",
                   down = "WormCat_baseline_107_vs_N2_control_down_Cat1.csv"),
  "heat"    = list(up   = "WormCat_107_vs_N2_at_heat_up_Cat1.csv",
                   down = "WormCat_107_vs_N2_at_heat_down_Cat1.csv"),
  "N2"       = list(up   = "WormCat_heat_in_N2_up_Cat1.csv",
                    down = "WormCat_heat_in_N2_down_Cat1.csv"),
  "sma-9"    = list(up   = "WormCat_heat_in_107_up_Cat1.csv",
                    down = "WormCat_heat_in_107_down_Cat1.csv"),
  "interaction"      = list(up   = "WormCat_interaction_up_Cat1.csv",
                            down = "WormCat_interaction_down_Cat1.csv")
)
real_contrasts <- setdiff(names(wormcat_files), "interaction")

load_wormcat <- function(files, dir = wormcat_dir) {
  lapply(files, function(f) {
    list(up   = read.csv(file.path(dir, f$up),   stringsAsFactors = FALSE),
         down = read.csv(file.path(dir, f$down), stringsAsFactors = FALSE))
  })
}

best_stat_one_contrast <- function(up, down, stat_col = "pval") {
  all_cats <- union(up$category, down$category)
  setNames(vapply(all_cats, function(cat) {
    vu <- up[[stat_col]][match(cat, up$category)]
    vd <- down[[stat_col]][match(cat, down$category)]
    min(c(vu, vd), na.rm = TRUE)
  }, numeric(1)), all_cats)
}

select_wormcat_rows <- function(wc_data, contrasts, top_n = 6,
                                manual_add = character(0), stat_col = "pval") {
  top_lists <- lapply(wc_data[contrasts], function(d) {
    bs <- best_stat_one_contrast(d$up, d$down, stat_col)
    names(sort(bs))[seq_len(min(top_n, length(bs)))]
  })
  categories <- unique(c(unlist(top_lists), manual_add))
  list(categories = categories, top_lists = top_lists)
}

order_wormcat_rows <- function(categories, wc_data, real_contrasts,
                               fdr_cut = rnaseq_sig$fdr) {
  breadth <- numeric(length(categories)); best <- numeric(length(categories))
  names(breadth) <- categories; names(best) <- categories
  for (cat in categories) {
    ps <- vapply(wc_data[real_contrasts], function(d) {
      bp <- best_stat_one_contrast(d$up, d$down, stat_col = "padj")
      if (cat %in% names(bp)) bp[[cat]] else NA_real_
    }, numeric(1))
    breadth[cat] <- sum(is_fdr_significant(ps, fdr_cut))
    best[cat]    <- suppressWarnings(min(ps, na.rm = TRUE))
  }
  categories[order(-breadth, best)]
}

build_wormcat_matrices <- function(categories, wc_data, contrasts,
                                   fdr_cut = rnaseq_sig$fdr) {
  n_row <- length(categories); n_cp <- length(contrasts)
  score   <- matrix(NA_real_, n_row, n_cp, dimnames = list(categories, contrasts))
  sig     <- matrix(FALSE,    n_row, n_cp, dimnames = list(categories, contrasts))
  overlap <- matrix(0,        n_row, n_cp, dimnames = list(categories, contrasts))
  for (cn in contrasts) {
    up <- wc_data[[cn]]$up; down <- wc_data[[cn]]$down
    for (cat in categories) {
      pu <- up$padj[match(cat, up$category)];   pd <- down$padj[match(cat, down$category)]
      ou <- up$overlap[match(cat, up$category)]; od <- down$overlap[match(cat, down$category)]
      if (is.na(pu)) pu <- 1; if (is.na(pd)) pd <- 1
      if (is.na(ou)) ou <- 0; if (is.na(od)) od <- 0
      if (pu <= pd) { p <- pu; d <- 1; ov <- ou } else { p <- pd; d <- -1; ov <- od }
      score[cat, cn]   <- d * -log10(p)
      sig[cat, cn]     <- is_fdr_significant(p, fdr_cut)
      overlap[cat, cn] <- ov
    }
  }
  list(score = score, sig = sig, overlap = overlap)
}

draw_contrast_header <- function(contrasts, y_lab, y_group, col_groups = NULL, sub_labels = NULL) {
  n_cp <- length(contrasts)
  if (is.null(sub_labels)) sub_labels <- contrasts
  for (j in seq_len(n_cp))
    text_ital(j, y_lab, sub_labels[j], adj = c(0.5, 0), cex = cex.text, xpd = NA)
  if (!is.null(col_groups)) {
    for (g in names(col_groups)) {
      idx <- col_groups[[g]]
      
      text(mean(idx), y_group, g, adj = c(0.5, 1), cex = cex.text, font = 2, xpd = NA)
    }
    last_idx <- sort(vapply(col_groups, max, numeric(1)))
    last_idx <- last_idx[-length(last_idx)]
    # if (length(last_idx)) abline(v = last_idx + 0.5, col = "grey55", lwd = 1)
  }
}

draw_wormcat_matrix_panel <- function(categories, score, sig, overlap, contrasts,
                                      panel_label = NULL, cex_panel_label = 1.2,
                                      col_groups = NULL, sub_labels = NULL,
                                      heatmap_title = NULL) {
  n_row <- length(categories); n_cp <- length(contrasts)
  row_y <- function(i) n_row - i + 1
  header_h <- if (!is.null(col_groups)) 2.6 else 1.6
  if (!is.null(heatmap_title)) header_h <- header_h + 0.9
  
  par(mar = c(0.6, 1, 0.8, 0.5))
  plot(NA, NA, xlim = c(-3.1, n_cp + 0.3), ylim = c(0.5, n_row + header_h),
       xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  
  segments(x0 = -3.5, y0 = seq(1.5, n_row - 0.5, by = 1),
           x1 = n_cp + 0.5, col = "grey92", lwd = 0.4, xpd = NA)
  segments(x0 = seq(1.5, n_cp - 0.5, by = 1), y0 = 0.5,
           y1 = n_row + 0.5, col = "grey88", lwd = 0.5)
  
  for (i in seq_len(n_row))
    text(-3.5, row_y(i), categories[i], adj = c(0, 0.5), cex = cex.text, xpd = NA)
  
  max_overlap <- max(overlap, na.rm = TRUE)
  cex_of <- function(ov) 0.5 + 2.1 * sqrt(ov / max_overlap)
  for (i in seq_len(n_row)) {
    for (j in seq_len(n_cp)) {
      ov <- overlap[categories[i], contrasts[j]]
      if (is.na(ov) || ov == 0) {
        points(j, row_y(i), pch = 4, col = "grey70", cex = 0.6, lwd = 0.7)
        next
      }
      s      <- score[categories[i], contrasts[j]]
      is_sig <- sig[categories[i], contrasts[j]]
      col_i  <- if (s > 0) col_pos else col_neg
      points(j, row_y(i), pch = if (is_sig) 21 else 1,
             cex = cex_of(ov), bg = if (is_sig) col_i else "white",
             col = if (is_sig) "grey30" else col_i, lwd = 0.7)
    }
  }
  
  y_lab   <- n_row + 0.65
  y_group <- n_row + 2.85
  draw_contrast_header(contrasts, y_lab, y_group, col_groups, sub_labels)
  
  if (!is.null(heatmap_title))
    text(mean(seq_len(n_cp)), n_row + header_h + 0.05, heatmap_title,
         adj = c(0.5, 1), cex = par("cex.main"), font = 2, xpd = NA)
  
  if (!is.null(panel_label))
    mtext(panel_label, side = 3, line = 0.4, at = -3.4, font = 2,
          cex = cex_panel_label, xpd = NA)
  
  invisible(list(cex_of = cex_of, max_overlap = max_overlap))
}

wormcat_bubble_legend_panel <- function(scale) {
  par(mar = c(0, 0.1, 0, 0.1))
  plot(NA, NA, xlim = c(0, 100), ylim = c(-3.5, 9), axes = FALSE, xlab = "", ylab = "",
       xaxs =
         "i", yaxs = "i")
  text(2, 8.6, "Inferred category enrichment", adj = c(0, 0.5), cex = cex.text, font = 1, xpd = NA)
  points(c(8, 8, 8, 8), c(5.6, 3.1, 0.6, -1.9), pch = c(21, 21, 1, 4),
         bg = c(col_neg, col_pos, "white", NA), col = c("grey30", "grey30", "grey55", "grey70"),
         cex = c(1.4, 1.4, 1.4, 0.9), lwd = c(0.7, 0.7, 0.7, 0.9))
  text(c(12, 12, 12, 12), c(5.6, 3.1, 0.6, -1.9),
       c("down, FDR < 0.05", "up, FDR < 0.05", "present, not significant",
         "zero overlapping genes"),
       adj = c(0, 0.5), cex = cex.legend)
  
  text(79, 7.5, "Overlapping genes\n(area \u221d count)", adj = c(0.5, 0.5),
       cex = cex.text, font = 1, xpd = NA)
  ref <- c(1, 50, 200, 500, 1000)
  ref <- ref[ref <= scale$max_overlap]
  sx  <- 60 + seq(0, by = 9, length.out = length(ref))
  points(sx, rep(3, length(ref)), pch = 21, bg = "grey55", col = "grey30",
         cex = scale$cex_of(ref), lwd = 0.7)
  text(sx, rep(-1.2, length(ref)), ref, cex = cex.legend)
}

wc_data <- load_wormcat(wormcat_files)
sel <- select_wormcat_rows(wc_data, names(wormcat_files), top_n = 6,
                           manual_add = "Chaperone")
final_rows <- order_wormcat_rows(sel$categories, wc_data, real_contrasts)
mats <- build_wormcat_matrices(final_rows, wc_data, names(wormcat_files))

col_groups <- list("genotype\neffect" = 1:2, "heat\neffect" = 3:4, "inter-\naction" = 5)
sub_labels <- c("ctrl", "heat", "N2", "sma-9", "")

scale <- draw_wormcat_matrix_panel(final_rows, mats$score, mats$sig, mats$overlap,
                                   names(wormcat_files),
                                   col_groups = col_groups, sub_labels = sub_labels,
                                   heatmap_title = NULL)
text(x = -1.55, y = 14.5, labels = "WormCat enrichment", cex = par("cex.main"), font = 2, xpd = NA)
fig_label("D", font = 2, cex = 1.5)
wormcat_bubble_legend_panel(scale)

# panel E ---- 

go_files <- list(
  "baseline"    = "GSEA_gseGO_baseline_GO_BP_full.csv",
  "at_heat"     = "GSEA_gseGO_at_heat_GO_BP_full.csv",
  "heat_N2"     = "GSEA_gseGO_heat_N2_GO_BP_full.csv",
  "heat_107"    = "GSEA_gseGO_heat_107_GO_BP_full.csv",
  "interaction" = "GSEA_gseGO_interaction_GO_BP_full.csv"
)
go_dir <- file.path("data", "rnaseq", "go_enrichment")

load_gsego <- function(files, dir = go_dir) {
  lapply(files, function(f) read.csv(file.path(dir, f), stringsAsFactors = FALSE))
}

select_go_rows_interaction <- function(gs_data, top_n = 13,
                                       interaction_name = "interaction") {
  d <- gs_data[[interaction_name]]
  d[order(d$padj), ][seq_len(min(top_n, nrow(d))), "Description"]
}

build_go_matrices <- function(terms, gs_data, contrasts) {
  n_row <- length(terms); n_cp <- length(contrasts)
  nes  <- matrix(NA_real_, n_row, n_cp, dimnames = list(terms, contrasts))
  padj <- matrix(NA_real_, n_row, n_cp, dimnames = list(terms, contrasts))
  for (cn in contrasts) {
    d <- gs_data[[cn]]
    idx <- match(terms, d$Description)
    nes[, cn]  <- d$NES[idx]
    padj[, cn] <- d$padj[idx]
  }
  list(nes = nes, padj = padj)
}

gs_data <- load_gsego(go_files)
go_terms <- select_go_rows_interaction(gs_data, top_n = 10)
go_mats  <- build_go_matrices(go_terms, gs_data, names(go_files))

col_groups <- list("genotype\neffect"=1:2, "heat\neffect"=3:4, "inter-\naction"=5)
sub_labels <- c("ctrl","heat","N2","sma-9","")

scaleD <- base_heatmap_NES(
  NES_mat       = go_mats$nes,
  padj_mat      = go_mats$padj,
  heatmap_title = "",
  label_side    = 3,
  mar_heatmap   = c(2.2, 7, 2.6, 0),
  use_axis_ital = TRUE,
  row_label_line = -0.9,
  col_label_line = 0.3,
  col_groups = col_groups,
  sub_labels = sub_labels,
  cex.text      = cex.legend,
  wrap_width    = 20, line_h_mult = 0.6,
  padj_legend_pos = "bottomright",
  padj_legend_inset = c(0.05, -0.185),
  fig_label_label = "E"
)
text(x = -1.25, y = 11.2, labels = "GO:BP enrichment:", 
          cex = par("cex.main"), xpd = NA, font = 2) 
text(x = -1.25, y = 10.7, labels = "interaction", 
          cex = par("cex.main"), xpd = NA, font = 2) 

base_heatmap_NES_legend(scaleD, mar_legend = c(2.2, 0.4, 3.5, 0.7), axis_line = -0.9)

# panel E ----

plot_volcano_pos <- function(res, label_csv = NULL,
                             lfc_cut = rnaseq_sig$abs_lfc,
                             padj_cut = rnaseq_sig$fdr,
                             symbol_col = "Symbol",
                             main = "Volcano",
                             ylabline = 1.5, mainline = 1.3,
                             xlim_mode = c("symmetric_quantile","data"),
                             xlim_quantile = 1,
                             col_up   = "#d73027",
                             col_down = "#4575b4",
                             col_nsig = "gray70",
                             alpha_pt = 0.6,
                             show_counts = TRUE,
                             counts_pos = "topright",
                             show_lfc_guides = TRUE) {
  
  xlim_mode <- match.arg(xlim_mode)
  df <- as.data.frame(res)
  stopifnot(all(c(symbol_col,"log2FoldChange","padj") %in% names(df)))
  names(df)[names(df) == symbol_col] <- "Symbol"
  df$padj[is.na(df$padj)] <- 1
  df$log10p <- -log10(pmax(df$padj, .Machine$double.xmin))
  
  if (xlim_mode == "symmetric_quantile") {
    xmax <- quantile(abs(df$log2FoldChange[is.finite(df$log2FoldChange)]),
                     probs = xlim_quantile, na.rm = TRUE)
    xlim <- c(-xmax, xmax)
  } else {
    rng <- range(df$log2FoldChange, na.rm = TRUE, finite = TRUE)
    xlim <- rng + c(-1, 1) * 0.04 * diff(rng)
  }
  
  sig  <- is_de_significant(df$padj, df$log2FoldChange,
                            fdr = padj_cut, abs_lfc = lfc_cut)
  cols <- ifelse(sig & df$log2FoldChange >  0, adjustcolor(col_up,   alpha.f = alpha_pt),
                 ifelse(sig & df$log2FoldChange <  0, adjustcolor(col_down, alpha.f = alpha_pt),
                        adjustcolor(col_nsig, alpha.f = alpha_pt)))
  
  plot(df$log2FoldChange, df$log10p, type = "n", xlab = "", ylab = "", main = "",
       xlim = xlim, mgp = mgp.y, xaxt = "n")
  axis(1, mgp = mgp.x)
  abline(v = axTicks(1), col = "gray95")
  abline(h = axTicks(2), col = "gray95")
  points(df$log2FoldChange, df$log10p, pch = 16, cex = 1, col = cols)
  title(main = main, line = mainline, xpd = NA)
  title(xlab = "Interaction log2 fold change (apeglm-shrunken)", line = 1.0, xpd = NA)
  title(ylab = expression(paste(-log[10], "(FDR) (Wald test; BH-adjusted)")),
        line = ylabline)
  abline(v = 0,             lty = 2, lwd = 0.7)
  abline(h = -log10(padj_cut), lty = 2, lwd = 0.7)
  if (show_lfc_guides && lfc_cut > 0)
    abline(v = c(-lfc_cut, lfc_cut), lty = 3, lwd = 0.7, col = "gray55")
  
  if (isTRUE(show_counts)) {
    n_up   <- sum(sig & df$log2FoldChange > 0, na.rm = TRUE)
    n_down <- sum(sig & df$log2FoldChange < 0, na.rm = TRUE)
    legend(counts_pos,
           legend = c(sprintf("positive interaction: %d",   n_up),
                      sprintf("negative interaction: %d", n_down)),
           pch = 16, pt.cex = 1, col = c(col_up, col_down), bty = "n", cex = cex.text)
  }
  
  use_labels <- !(is.null(label_csv) || is.na(label_csv) || !nzchar(label_csv))
  if (use_labels) {
    f <- path.expand(label_csv)
    if (!file.exists(f)) { warning("Label CSV not found: ", f); return(invisible(NULL)) }
    labs <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    labs <- labs[abs(labs$log2FoldChange) >= lfc_cut, ]
    req  <- c("Symbol","anc_x","anc_y","label")
    if (length(setdiff(req, names(labs)))) {
      warning("Label CSV missing required columns"); return(invisible(NULL))
    }
    for (cc in intersect(c("anc_x","anc_y","adjx","adjy","pos","offset","cex","llwd"), names(labs)))
      labs[[cc]] <- suppressWarnings(as.numeric(labs[[cc]]))
    m <- match(labs$Symbol, df$Symbol); keep <- !is.na(m)
    labs <- labs[keep, , drop = FALSE]; m <- m[keep]
    if (nrow(labs)) {
      if (!"lcol" %in% names(labs)) labs$lcol <- "gray40"
      if (!"llwd" %in% names(labs)) labs$llwd <- 0.6
      segments(df$log2FoldChange[m], df$log10p[m], labs$anc_x, labs$anc_y,
               col = labs$lcol, lwd = labs$llwd, xpd = TRUE)
      use_adj <- !is.na(labs$adjx) & !is.na(labs$adjy)
      if (any(use_adj))
        mapply(function(x,y,lab,ax,ay,ce,co)
          text(x, y, labels = lab, adj = c(ax,ay),
               cex = ifelse(is.na(ce),1,ce), col = ifelse(is.na(co),"black",co), xpd = NA),
          labs$anc_x[use_adj], labs$anc_y[use_adj], labs$label[use_adj],
          labs$adjx[use_adj],  labs$adjy[use_adj],  labs$cex[use_adj], labs$col[use_adj])
      rem <- !is.na(labs$pos)
      if (any(rem))
        mapply(function(x,y,lab,p,o,ce,co)
          text_ital(x, y, txt = lab, patterns = c("-", "\\."), pos = as.integer(p),
                    offset = ifelse(is.na(o),0.5,o),
                    cex = ifelse(is.na(ce),1,ce), col = ifelse(is.na(co),"black",co), xpd = NA),
          labs$anc_x[rem], labs$anc_y[rem], labs$label[rem],
          labs$pos[rem],   labs$offset[rem], labs$cex[rem], labs$col[rem])
    }
  }
  invisible(NULL)
}

res_interaction <- read.csv(
  file.path("data", "rnaseq", "differential_expression",
            "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"))

par(mar = c(1.9, 3, 1, 0.5))
plot_volcano_pos(
  res_interaction,
  label_csv  = file.path("data", "rnaseq", "plotting_metadata", "interaction_volcano_labels.csv"),
  lfc_cut    = rnaseq_sig$abs_lfc, padj_cut = rnaseq_sig$fdr,
  main       = "", mainline = 0.2, ylabline = 1.0,
  symbol_col = "Symbol"
)
mtext_ital("Differential heat responses in sma-9 and N2 (DHL107 vs N2 \u00d7 heat)",
           side = 3, font = 2, line = 0.3, cex = par("cex.main"))

fig_label("C", font = 2, cex = 1.5)
dev.off(pdf_device)
on.exit(NULL, add = FALSE)
message("Finished FIG6: ", output_file)
invisible(output_file)
}

# Run from the with_modifiers_and_RNAseq project root.
# RStudio Source and Rscript both render outputs/figures/main/FIG6.pdf.
render_FIG6()
