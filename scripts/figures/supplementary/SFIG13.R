render_SFIG13 <- function(
  debug = interactive(),
  output_file = file.path("outputs", "figures", "supplementary", "SFIG13.pdf")
) {
  stopifnot(length(debug) == 1L, !is.na(debug))
  debug <- isTRUE(debug)
  stopifnot(is.character(output_file), length(output_file) == 1L,
            !is.na(output_file), nzchar(output_file))

  render_env <- environment()
  for (helper_script in c(
    "scripts/common/rnaseq_figure_config.R",
    "scripts/common/prepare_rnaseq_figure_data.R",
    "scripts/common/plot_functions.R",
    "scripts/common/build_go_page_matrices.R",
    "scripts/common/draw_go_heatmaps.R"
  )) {
    sys.source(helper_script, envir = render_env)
  }

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  intermediate_dir <- file.path(dirname(output_file), "rnaseq_intermediate")
  dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)

  announce_page <- function(page) {
    if (debug) {
      message(sprintf(
        "Rendering SFIG13 page %d of %d: %s",
        page, length(pagetitles), paste(deparse(pagetitles[[page]]), collapse = "")
      ))
    }
  }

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

  cairo_pdf(output_file, width = 7.2, height = 8.4, onefile = TRUE)
  pdf_device <- dev.cur()
  if (!debug) {
    on.exit({
      open_devices <- dev.list()
      if (!is.null(open_devices) && pdf_device %in% open_devices) {
        dev.off(pdf_device)
      }
    }, add = TRUE)
  }
  
  maintitle <- expression(bold("Supplementary Fig. 13. RNA-seq, GO/WormCat, CelEsT, and bias analyses"))
  pagetitles <- c(expression(bold("(Page 1) Design and principal component analysis")),
                  expression(bold("(Page 2) Volcano plots: genotype effect")),
                  expression(bold("(Page 3) Volcano plots: heat effect")),
                  expression(bold("(Page 4) GO enrichment: genotype effect")),
                  expression(bold("(Page 5) GO enrichment: heat effect")),
                  expression(bold("(Page 6) GO enrichment: interaction")),
                  expression(bold("(Page 7) WormCat enrichment: category summary across contrasts")),
                  expression(bold("(Page 8) GO annotation coverage and depth bias across the transcriptome")),
                  expression(bold("(Page 9) GO annotation asymmetry in strongly differentially expressed genes")),
                  expression(bold("(Page 10) CelEsT: TF activity across contrasts")),
                  expression(bold("(Page 11) CelEsT: cross-method robustness")),
                  expression(bold("(Page 12) CelEsT: interaction-contrast TF targets")),
                  expression(bold("(Page 13) CelEsT network coverage and depth bias across the transcriptome"))
  )
  
  page_number <- 1
  
  # page 1 ---- 
  announce_page(1)
  layout(matrix(c(1,1, 2,2, 3,4), ncol = 2, byrow = TRUE), heights = c(0.4, 4, 4))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  draw_rnaseq_design <- function(
    strains       = c("N2", expression(italic("sma-9"))),
    conditions    = c("control", "heat\n(37\u00B0C, 2 h)"),
    batch_labels  = c("6-18", "6-19", "6-21", "6-24"),
    pairing_label = "date block",
    title         = "Design (strain \u00D7 condition; 4 replicates of N2 WT & DHL107 sma-9)",
    model_text    = "~batch + strain + condition + strain:condition",
    contrasts     = c(
      "sma-9 vs N2 (control)",
      "sma-9 vs N2 (heat)",
      "heat vs control (N2)",
      "heat vs control (sma-9)",
      "interaction: Δheat (sma-9) \u2212 Δheat (N2)"
    ),
    # Layout controls (0.1 normalized coords)
    grid_left   = 0.12,
    grid_right  = 0.48,
    grid_bottom = 0.20,
    grid_top    = 0.80,
    panel_left  = 0.52,
    
    # NEW: reserve a narrow band within each strain-row for the pairing indicator
    pair_band_frac = 0.0,   # fraction of cell_h reserved at TOP of each strain row
    pairing_arrow  = FALSE,
    
    # Text sizes
    cex.text   = cex.legend,
    
    # Appearance
    box_lwd     = 1.5,
    arrow_lwd   = 1.6
  ) {
    stopifnot(length(strains) == 2, length(conditions) == 2, length(batch_labels) == 4)
    
    par(mar = c(0, 1, 1.1, 0))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    title(main = expression(
      bold('Design: L4 larvae N2 WT vs DHL107 ' * bolditalic('sma-9(wk55) '))), adj = 0.5, line = -0.1)
    #    bold('Design: L4 larvae N2 WT vs DHL107 ' * bolditalic('sma-9(wk55) ') * '"107"')), adj = 0.5, line = -0.1)
    
    # Derived geometry
    n_rows <- 2
    n_cols <- 2
    cell_w <- (grid_right - grid_left) / n_cols
    cell_h <- (grid_top - grid_bottom) / n_rows
    
    # Reserve a band at the TOP of each strain row
    pair_band_h <- pair_band_frac * cell_h
    content_h   <- cell_h - pair_band_h
    if (content_h <= 0) stop("pair_band_frac too large; content_h <= 0")
    
    # Column headers
    for (c in 1:n_cols) {
      x <- grid_left + (c - 0.5) * cell_w
      text(x, grid_top + 0.06, conditions[c], cex = cex.text)
    }
    
    # Row headers
    for (r in 1:n_rows) {
      y <- grid_top - (r - 0.5) * cell_h
      text(grid_left - 0.01, y, strains[r], adj = c(1, 0.5), cex = cex.text, xpd = NA)
    }
    
    # Axis-like labels
    text((grid_left + grid_right) / 2, grid_top + 0.16, "Condition", cex = cex.text, xpd = NA)
    text(grid_left - 0.09, (grid_bottom + grid_top) / 2, "Strain", srt = 90, cex = cex.text, xpd = NA)
    
    # Draw 2×2 grid and place replicate labels in each cell (in the CONTENT area, below the pairing band)
    for (r in 1:n_rows) {
      for (c in 1:n_cols) {
        x0 <- grid_left + (c - 1) * cell_w
        y0 <- grid_top - r * cell_h  # bottom of the cell
        rect(x0, y0, x0 + cell_w, y0 + cell_h, lwd = box_lwd, col = "gray95", border = "gray75")
        
        # optional separator line between pairing band and content
        #sep_y <- y0 + content_h
        #segments(x0, sep_y, x0 + cell_w, sep_y, lwd = 1, lty = 3)
        
        # positions for B1..B4 within each cell CONTENT (2×2 mini-layout)
        bx <- c(x0 + 0.28 * cell_w, x0 + 0.72 * cell_w, x0 + 0.28 * cell_w, x0 + 0.72 * cell_w)
        by <- c(y0 + 0.70 * content_h, y0 + 0.70 * content_h, y0 + 0.30 * content_h, y0 + 0.30 * content_h)
        
        for (k in 1:4) {
          text(bx[k], by[k], batch_labels[k], cex = cex.text, col = "gray50")
        }
      }
    }
    
    # Pairing indicator band (one per strain row), spanning the two condition columns
    if (pairing_arrow) {
      for (r in 1:n_rows) {
        # top of row r is: grid_top - (r-1)*cell_h
        row_top <- grid_top - (r - 1) * cell_h
        y_mid   <- row_top - 0.5 * pair_band_h
        
        x1 <- grid_left + 0.5 * cell_w
        x2 <- grid_left + 1.5 * cell_w
        
        arrows(x1 + 0.12 * cell_w, y_mid - 0.05, x2 - 0.12 * cell_w, y_mid - 0.05,
               code = 3, length = 0.08, lwd = arrow_lwd)
        
        text((x1 + x2) / 2, y_mid + 0.00 * pair_band_h, pairing_label, cex = cex.text)
      }
    }
    
    # Note below grid
    text(grid_left - 0.10, grid_bottom - 0.06, adj = c(0, 1), cex = cex.text, xpd = NA,
         labels = "Four independent replicates collected on four different dates")
    text(grid_left - 0.10, grid_bottom - 0.14, adj = c(0, 1), cex = cex.text, xpd = NA,
         labels = "Each date: both strains and both conditions - 16 total RNA-seq libraries")
    
    # Right-side panel: model + contrasts
    text(panel_left + 0.02, grid_top + 0.14, "DESeq2 model", adj = c(0, 1), font = 2, cex = cex.text, xpd = NA)
    text(panel_left + 0.02, grid_top + 0.06, model_text, adj = c(0, 1), cex = cex.text, xpd = NA)
    
    text(panel_left + 0.025, grid_top - 0.06, "Reported contrasts", adj = c(0, 1), font = 2, cex = cex.text)
    y0 <- grid_top - 0.15
    dy <- 0.078
    line_gap <- 0.9 * dy
    
    for (i in seq_along(contrasts)) {
      y <- y0 - (i - 1) * dy
      s <- contrasts[i]
      if (grepl("\n", s, fixed = TRUE)) {
        parts <- strsplit(s, "\n", fixed = TRUE)[[1]]
        text_ital(panel_left + 0.025, y, parts[1], adj = c(0, 1), cex = cex.text)
        text_ital(panel_left + 0.025, y - line_gap, parts[2], adj = c(0, 1), cex = cex.text)
      } else {
        text_ital(panel_left + 0.025, y, s, adj = c(0, 1), cex = cex.text)
      }
    }
    
    invisible(TRUE)
  }
  draw_rnaseq_design(cex.text   = cex.text)
  #fig_label("A", cex = 1.5, font = 2)
  
  
  p_raw <- read.csv(file.path("data", "rnaseq", "pca", "PCA_scores_raw.csv"))
  p_bc <- read.csv(file.path("data", "rnaseq", "pca", "PCA_scores_batchAdjusted.csv"))
  vsd <- readRDS(file.path("data", "rnaseq", "pca", "vsd.rds"))
  
  meta <- guess_meta_from_coldata_or_names(vsd)
  meta$strain_condition <- paste(meta$strain, meta$condition, sep = "_")
  col_map <- c("N2_control" = "turquoise3", "107_control" = "turquoise3", 
               "N2_heat" = "tomato1", "107_heat" = "tomato1")
  pch_map <- c("N2_control" = 21, "107_control" = 24,
               "N2_heat" = 16, "107_heat" = 17)
  label_csv <- file.path("data", "rnaseq", "plotting_metadata", "pca_labels.csv")
  labels_df <- read.csv(label_csv, stringsAsFactors = FALSE)
  
  par(mar = c(3.8, 3.0, 1.0, 0.1))  # bottom, left, top, right
  
  plot_pca_panel_from_csv(
    p_raw, meta = meta,
    main = "PCA (VST; no correction)",
    labels_df = labels_df,
    panel_name = "raw",
    xlim = c(-57, 54),
    ylim = c(-41, 36),
    cex.text = cex.text,
    show_legend = TRUE,
    legend_inset = c(-0.45, -0.28),
    alpha.f = 0.5, convert_to_sma9 = TRUE
  )
  
  plot_pca_panel_from_csv(
    p_bc, meta = meta,
    main = "batch-adjusted VST (DESeq2)",
    labels_df = labels_df,
    panel_name = "batch",
    xlim = c(-33, 35),
    ylim = c(-27, 27),
    cex.text = cex.text,
    show_legend = FALSE,
    legend_inset = c(0, -0.78),
    alpha.f = 0.5, convert_to_sma9 = TRUE
  )
  
  # page 2 ---- 
  announce_page(2)
  
  layout(matrix(c(1,2,3), ncol = 1, byrow = TRUE), heights = c(0.4, 4, 4))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  
  par(mar = c(2, 3, 1.0, 0.8))  #  c(bottom,left,top,right)
  
  my_nudges <- data.frame(
    gene = c("clec-47", "R07C12.1", "dod-21", "ugt-38", "str-229"),
    side = c("right", "top", "top", "top", "top"),
    dx   = c(0,   0, -0.2, 0.2, -0.1),
    dy   = c(0,   7,  7,   2,  7)
  )
  
  draw_volcano_panel_points_png(res_baseline,
                                pngfile = file.path(intermediate_dir, "volcano_baseline_points.png"),
                                title = "", pt_cex = 0.40, cex.text = cex.text,
                                legend_inset1 = c(-0.01, -0.01), legend_inset2 = c(-0.01, -0.01), 
                                label_genes = TRUE, top_n_lfc = 7, top_n_fdr = 5, 
                                cex.label = cex.label.small, label_offsets = my_nudges
  )
  title(ylab = expression(-log[10](FDR)), line = 1.4, adj = 0.5)
  title(main = expression(italic("sma-9")~"vs N2 (control)"), line = 0.3)
  
  
  my_nudges <- data.frame(
    gene = c("str-229", "M151.10", "pud-4", "Y26D4A.21"),
    side = c("top", "top", "top", "top"),
    dx   = c(0,   0,  -0.1, 0.2),
    dy   = c(7,   7,    7,   2)
  )
  draw_volcano_panel_points_png(res_107_at_heat,
                                pngfile = file.path(intermediate_dir, "volcano_atheat_points.png"),
                                title = "", pt_cex = 0.40, cex.text = cex.text,
                                legend_inset1 = c(-0.01, -0.01), legend_inset2 = c(-0.01, -0.01), 
                                label_genes = TRUE, top_n_lfc = 7, top_n_fdr = 7,
                                cex.label   = cex.label.small, label_offsets = my_nudges
  )
  title(xlab = "apeglm log2FC", line = 1.0, xpd = NA, adj = 0.5)
  title(main = expression(italic("sma-9")~"vs N2 (heat)"), line = 0.3)
  
  # page 3 ---- 
  announce_page(3)
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  par(mar = c(2, 3, 1.0, 0.8))  #  c(bottom,left,top,right)
  
  my_nudges <- data.frame(
    gene = c("srx-56", "Y40B10A.5", "sri-2", "T08G5.15", "ins-22", "ZC21.10", "hsp-16.11", "hsp-16.2",
             "unc-23", "R107.5", "scp-1"),
    side = c("left", "top", "top", "top", "top", "bottom", "right", "right",
             "top", "top", "top"),
    dx   = c(-1, -1, -0.5,  0,   0.3, 0, 0.1, 0.1,
             -0.6, 0, 0.4),
    dy   = c(0,   7,  17,   22,   7,  -7, 0, 0,
             0, 0, 0)
  )
  
  draw_volcano_panel_points_png(res_N2,
                                pngfile = file.path(intermediate_dir, "volcano_heatN2_points.png"),
                                title = "", pt_cex = 0.40, cex.text = cex.text,
                                legend_inset1 = c(-0.01, -0.01), legend_inset2 = c(-0.01, -0.01), 
                                label_genes = TRUE, top_n_lfc = 7, top_n_fdr = 5, 
                                cex.label = cex.label.small, label_offsets = my_nudges
  )
  title(ylab = expression(-log[10](FDR)), line = 1.4, adj = 0.5)
  title(main = expression("heat vs control (N2)"), line = 0.3)
  
  
  my_nudges <- data.frame(
    gene = c("F54F7.14", "str-130", "srsx-18", "T19D7.5", "srj-18", "srd-27", "hsp-16.41", "F58F9.8", "srx-102",
             "unc-23", "R107.5", "scp-1"),
    side = c("left",     "left",     "right",   "left",    "top", "left", "right", "right", "left",
             "top", "top", "top"),
    dx   = c(-0.3, -0.2,  0.1,                 -0.2,   0.3,  -0.1, 0, 0.2, -0.2,
             -0.6, 0, 0.4),
    dy   = c( 15,  -10,   -10,                 25,      20,   30, 0, -13, -13,
             0, 0, 0)
  )
  draw_volcano_panel_points_png(res_107,
                                pngfile = file.path(intermediate_dir, "volcano_heat107_points.png"),
                                title = "", pt_cex = 0.40, cex.text = cex.text,
                                legend_inset1 = c(-0.01, -0.01), legend_inset2 = c(-0.01, -0.01), 
                                label_genes = TRUE, top_n_lfc = 7, top_n_fdr = 5,
                                cex.label   = cex.label.small, label_offsets = my_nudges
  )
  title(xlab = "apeglm log2FC", line = 1.0, xpd = NA, adj = 0.5)
  title(main = expression("heat vs control"~italic("sma-9")), line = 0.3)
  
  ################################################################
  
  ## =======================================================================
  ## SECTION 1: Contrast display labels
  ## One named vector — internal name -> display string.
  ## Controls heatmap column labels, page titles, and breadth chart x-axis.
  ## Edit values here only; nothing else needs changing.
  ## =======================================================================
  contrast_display <- c(
    baseline    = "sma-9 vs N2 ctrl",
    at_heat     = "sma-9 vs N2 heat",
    heat_N2     = "heat effect N2",
    heat_107    = "heat effect sma-9",
    interaction = "interaction"
  )
  
  ## =======================================================================
  ## SECTION 2: GO term display label overrides
  ## Key   = GO_ID (stable identifier)
  ## Value = shortened/corrected display string
  ##
  ## Leave empty on first run. After rendering, the console prints a
  ## ready-to-fill template block for each page. Copy GO_IDs you want
  ## to rename, paste below, and edit the values. GO_IDs not listed
  ## here keep their full Description string from the source CSV.
  ## =======================================================================
  go_term_rename <- c(
    ## Page 1 (genotype effect) — fill after first render
    "GO:0042558" = "pteridine-containing compound metabolism",
    
    ## Page 2 (heat effect) — fill after first render
    "GO:0010558" = "regulation of macromolecule biosynthetic process",
    "GO:0009792" = "embryo development ending in egg hatching",
    "GO:0070647" = "protein modification by small protein removal",
    
    ## Page 3 (interaction) — fill after first render
    "GO:0045944" = "regulation of transcription by RNA polymerase II"
  )
  
  ## =======================================================================
  ## SECTION 3: Row selection parameters
  ## =======================================================================
  fdr_cut     <- rnaseq_sig$fdr
  page_top_n  <- c(25, 25, 25)   # rows per heatmap per page; tune after first render
  row_method  <- "modular"        # "modular" = Jaccard module founders (recommended)
  # "abs_nes"  = top N by mean |NES| across focal contrasts
  jaccard_thr <- 0.3              # used only when row_method == "modular"
  min_overlap <- 3                # minimum shared leading-edge genes for a Jaccard edge
  
  ## =======================================================================
  ## SECTION 4: Page definitions
  ## focal_labels and title1 are derived from contrast_display automatically.
  ## Edit contrast_display in Section 1 to change them everywhere at once.
  ## =======================================================================
  all_contrast_names <- names(contrast_display)
  
  page_defs <- list(
    list(
      focal        = c("baseline", "at_heat"),
      title_group  = "top terms by module: genotype effect",
      title_group2 = "significant terms: genotype effect",
      fig_label_hm = "A",
      fig_label_bc = "B",
      breadth_args = list(legend_inset = c(0, 0), legend_position = "topright")
    ),
    list(
      focal        = c("heat_N2", "heat_107"),
      title_group  = "top terms by module: heat effect",
      title_group2 = "significant terms: heat effect",
      fig_label_hm = "A",
      fig_label_bc = "B",
      breadth_args = list(legend_inset = c(0, 0), legend_position = "topleft")
    ),
    list(
      focal        = "interaction",
      title_group  = "top terms by module: interaction",
      title_group2 = "significant terms: interaction",
      fig_label_hm = "A",
      fig_label_bc = "B"
    )
  )
  
  ## =======================================================================
  ## SECTION 5: Helper — apply go_term_rename and emit console template
  ## =======================================================================
  apply_go_renames <- function(row_ids, display_labels, go_term_rename,
                               page_label = "", show_rename_suggestion = TRUE) {
    renamed <- display_labels
    if (length(go_term_rename)) {
      hits <- row_ids %in% names(go_term_rename)
      renamed[hits] <- go_term_rename[row_ids[hits]]
    }
    if (show_rename_suggestion) {
      cat(sprintf("\n## -- GO TERM LABEL TEMPLATE: %s --\n", page_label))
      cat("## Paste into go_term_rename in SECTION 2, edit values to rename:\n")
      for (i in seq_along(row_ids)) {
        already <- length(go_term_rename) && row_ids[i] %in% names(go_term_rename)
        tag <- if (already) "  # (renamed)" else ""
        cat(sprintf('  "%s" = "%s",%s\n', row_ids[i], display_labels[i], tag))
      }
    }
    renamed
  }
  
  ## =======================================================================
  ## SECTION 6: Row matrix builders
  ## =======================================================================
  build_page_matrices <- function(full_tbls, focal, top_n, fdr_cut,
                                  all_contrasts) {
    sig_ids <- character(0)
    for (fc in focal) {
      df  <- full_tbls[[fc]]
      ok  <- is.finite(df$NES) & is_fdr_significant(df$padj, fdr_cut)
      sig_ids <- union(sig_ids, df$GO_ID[ok])
    }
    if (!length(sig_ids))
      stop("No significant GO terms found for focal contrasts: ",
           paste(focal, collapse = ", "))
    
    nes_focal <- matrix(NA_real_, nrow = length(sig_ids), ncol = length(focal),
                        dimnames = list(sig_ids, focal))
    for (fc in focal) {
      df  <- full_tbls[[fc]]
      idx <- match(sig_ids, df$GO_ID)
      nes_focal[, fc] <- df$NES[idx]
    }
    mean_abs_nes <- rowMeans(abs(nes_focal), na.rm = TRUE)
    
    keep_n  <- min(top_n, length(sig_ids))
    top_ord <- order(mean_abs_nes, decreasing = TRUE)[seq_len(keep_n)]
    row_ids <- sig_ids[top_ord]
    row_ids <- row_ids[order(mean_abs_nes[top_ord], decreasing = TRUE)]
    
    NES_mat  <- matrix(NA_real_, nrow = length(row_ids),
                       ncol = length(all_contrasts),
                       dimnames = list(row_ids, all_contrasts))
    padj_mat <- NES_mat
    for (co in all_contrasts) {
      df  <- full_tbls[[co]]
      idx <- match(row_ids, df$GO_ID)
      NES_mat[,  co] <- df$NES[idx]
      padj_mat[, co] <- df$padj[idx]
    }
    
    desc_map <- setNames(rep(NA_character_, length(row_ids)), row_ids)
    for (co in c(focal, all_contrasts)) {
      if (!any(is.na(desc_map))) break
      df  <- full_tbls[[co]]
      idx <- match(row_ids, df$GO_ID)
      hit <- !is.na(idx) & is.na(desc_map)
      desc_map[row_ids[hit]] <- df$Description[idx[hit]]
    }
    
    list(NES_mat        = NES_mat,
         padj_mat       = padj_mat,
         row_ids        = row_ids,
         display_labels = ifelse(is.na(desc_map), row_ids, unname(desc_map)))
  }
  
  get_page_matrices <- function(pd, pg) {
    if (row_method == "modular") {
      build_page_matrices_modular(
        gse_full_files = gse_full_files,
        full_tbls      = full_tbls,
        focal          = pd$focal,
        top_n          = page_top_n[pg],
        fdr_cut        = fdr_cut,
        jaccard_thr    = jaccard_thr,
        min_overlap    = min_overlap,
        all_contrasts  = all_contrast_names
      )
    } else {
      build_page_matrices(
        full_tbls     = full_tbls,
        focal         = pd$focal,
        top_n         = page_top_n[pg],
        fdr_cut       = fdr_cut,
        all_contrasts = all_contrast_names
      )
    }
  }
  
  ## =======================================================================
  ## SECTION 7: Shared heatmap arguments
  ## =======================================================================
  
  col_groups <- list("genotype effect"=1:2, "heat effect"=3:4, "interaction"=5)
  sub_labels <- c("ctrl","heat","N2","sma-9","")
  
  hm_common <- list(
    wrap_width           = wrap_width,
    use_axis_ital        = TRUE, 
    cex.text             = cex.text,
    padj_tiers           = padj_tiers,
    tier_pch             = c(1, 16, 16),
    tier_cex             = c(0.5, 0.5, 1.0),
    tier_col             = c("black", "black", "black"),
    show_padj_legend     = TRUE,
    padj_legend_pos      = "topleft",
    padj_legend_inset    = c(-0.55, -0.10),
    left_mar             = 15.6,
    mar_heatmap          = c(1.0, 16.0, 2.5, 0),
    col_groups           = col_groups,
    sub_labels           = sub_labels,
    col_label_line       = 0.3,
    label_side           = 3
  )
  
  # page 4 to 6 ---- 
  page_number <- 4
  
  for (pg in seq_along(page_defs)) {
    announce_page(page_number)
    
    pd <- page_defs[[pg]]
    
    ## Derived from contrast_display
    focal_labels <- unname(contrast_display[pd$focal])
    title1       <- paste0("GO:BP enrichment \u2013 ", pd$title_group)
    title2       <- paste0("GO:BP enrichment \u2013 ", pd$title_group2)
    
    ## Build matrices
    mats <- get_page_matrices(pd, pg)
    
    ## Apply GO term renames + emit console template
    mats$display_labels <- apply_go_renames(
      row_ids        = mats$row_ids,
      display_labels = mats$display_labels,
      go_term_rename = go_term_rename,
      page_label     = paste0("Page ", pg, " \u2013 ", pd$title_group),
      show_rename_suggestion = FALSE
    )
    
    ## Page layout
    layout(
      matrix(c(1,1, 2,3, 4,4), ncol = 2, byrow = TRUE),
      heights = c(0.4, 6.5, 1.5), widths = c(6.9, 0.4)
    )
    base_par()
    
    par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
    plot.new()
    text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
         labels = maintitle)
    text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
         labels = pagetitles[page_number])
    page_number <- page_number + 1
    
    ## Heatmap (regions 1 + 2)
    scale <- do.call(base_heatmap_NES,
            c(list(
              NES_mat         = mats$NES_mat,
              padj_mat        = mats$padj_mat,
              row_labels      = mats$display_labels,
              heatmap_title   = title1,
              fig_label_label = pd$fig_label_hm
            ),
            hm_common
            )
    )
    base_heatmap_NES_legend(scale, mar_legend = c(1.05, 0.2, 3.0, 1))
    
    ## Breadth chart (region 3)
    par(las = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
        lwd = 0.8, mgp = c(3, 0.5, 0), tck = -0.02, xpd = FALSE)
    
    do.call(plot_go_breadth,
            c(list(
              full_tbls       = full_tbls,
              contrast_names  = pd$focal,
              contrast_labels = focal_labels,
              group_at        = NULL,
              group_labels    = NULL,
              fdr_cut         = fdr_cut,
              main            = title2,
              par.mar         = c(1.0, 3.5, 1.0, 0.5),
              cex.text        = cex.text,
              cex.label       = cex.legend,
              fig_label_str   = pd$fig_label_bc
            ),
            pd$breadth_args   # per-page overrides; wins because it comes last
            )
    )
  }
  
  # prep page 7 ----
  ###############################################################
  
  .read_wormcat_direction <- function(files, direction) {
    stopifnot(!is.null(names(files)), all(nchar(names(files)) > 0))
    rows <- lapply(names(files), function(nm) {
      d <- read.csv(files[[nm]], stringsAsFactors = FALSE)
      data.frame(
        category   = d$category,
        comparison = nm,
        direction  = direction,
        overlap    = as.numeric(d$overlap),
        padj       = as.numeric(d$padj),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, rows)
  }
  
  read_wormcat_updown <- function(files_up, files_down) {
    stopifnot(setequal(names(files_up), names(files_down)))
    rbind(.read_wormcat_direction(files_up,   "up"),
          .read_wormcat_direction(files_down, "down"))
  }
  
  prep_wormcat_matrix <- function(long,
                                  comparisons     = unique(long$comparison),
                                  padj_cutoff     = rnaseq_sig$fdr,
                                  parent_filter   = NULL,
                                  max_categories  = NULL,
                                  group_by_parent = FALSE,
                                  order_by        = NULL) {
    
    parent_of <- function(x) sub(": .*$", "", x)
    
    if (!is.null(parent_filter)) {
      long <- long[parent_of(long$category) %in% parent_filter, , drop = FALSE]
      if (nrow(long) == 0) stop("parent_filter matched no categories -- check spelling against the 'category' column.")
    }
    
    sig_cats <- unique(long$category[is_fdr_significant(long$padj, padj_cutoff)])
    if (length(sig_cats) == 0) stop("No categories pass padj_cutoff = ", padj_cutoff, ".")
    
    ## direction-collapsed padj per category x comparison (min of up, down) --
    ## used only for ranking / capping, never for what gets drawn
    rank_mat <- matrix(1, nrow = length(sig_cats), ncol = length(comparisons),
                       dimnames = list(sig_cats, comparisons))
    for (cp in comparisons) {
      sub <- long[long$comparison == cp, ]
      agg <- tapply(sub$padj, sub$category, min)
      m   <- match(sig_cats, names(agg))
      rank_mat[, cp] <- ifelse(is.na(m), 1, agg[m])
    }
    best_overall <- apply(rank_mat, 1, min)
    
    if (!is.null(max_categories) && length(sig_cats) > max_categories) {
      sig_cats  <- names(sort(best_overall))[seq_len(max_categories)]
      rank_mat  <- rank_mat[sig_cats, , drop = FALSE]
      best_overall <- best_overall[sig_cats]
    }
    
    if (is.null(order_by)) {
      key_list <- list(best_overall)
    } else {
      stopifnot("order_by names must all be in `comparisons`" = all(order_by %in% comparisons))
      key_list <- lapply(order_by, function(cp) rank_mat[, cp])
    }
    
    if (group_by_parent) {
      parents <- parent_of(sig_cats)
      ## parent blocks are ranked by the same key sequence, applied to each
      ## parent's best (min) child value, so blocks and the rows inside them
      ## are ordered consistently by the same order_by priority
      parent_key_list <- lapply(key_list, function(k) {
        pk <- tapply(k, parents, min)
        pk[parents]
      })
      ord <- do.call(order, c(parent_key_list, key_list))
    } else {
      parents <- NULL
      ord <- do.call(order, key_list)
    }
    sig_cats <- sig_cats[ord]
    if (group_by_parent) parents <- parent_of(sig_cats)
    
    mk_mat <- function(direction, field, fill) {
      m <- matrix(fill, nrow = length(sig_cats), ncol = length(comparisons),
                  dimnames = list(sig_cats, comparisons))
      for (cp in comparisons) {
        sub <- long[long$comparison == cp & long$direction == direction, ]
        idx <- match(sig_cats, sub$category)
        m[, cp] <- ifelse(is.na(idx), fill, sub[[field]][idx])
      }
      m
    }
    
    list(categories   = sig_cats,
         parents      = parents,
         comparisons  = comparisons,
         overlap_up   = mk_mat("up",   "overlap", 0),
         padj_up      = mk_mat("up",   "padj",    1),
         overlap_down = mk_mat("down", "overlap", 0),
         padj_down    = mk_mat("down", "padj",    1))
  }
  
  plot_wormcat_matrix <- function(prepped,
                                  col_labels    = { cl <- prepped$comparisons; cl[5] <- ""; cl },
                                  col_groups    = NULL,
                                  color_breaks  = c(1e-20, 1e-10, 1e-5, rnaseq_sig$fdr),
                                  up_palette    = c("#4A1B0C", "#993C1D", "#D85A30", "#F0997B", "#F1EFE8"),
                                  down_palette  = c("#042C53", "#0C447C", "#378ADD", "#85B7EB", "#F1EFE8"),
                                  cex_range     = c(0.3, 2.6),
                                  cex_row       = 0.72,
                                  cex_col       = 0.78,
                                  cex_dir       = 0.62,
                                  parent_colors = NULL,
                                  main          = NULL) {
    
    stopifnot(length(up_palette) == length(color_breaks) + 1,
              length(down_palette) == length(color_breaks) + 1)
    
    cats  <- prepped$categories
    comps <- prepped$comparisons
    n_row <- length(cats)
    n_cp  <- length(comps)
    n_col <- 2 * n_cp                      # two sub-columns (up, down) per comparison
    
    up_x   <- 2 * seq_len(n_cp) - 1
    down_x <- 2 * seq_len(n_cp)
    pair_mid <- (up_x + down_x) / 2
    
    y_at <- rev(seq_len(n_row))
    
    max_overlap <- max(prepped$overlap_up, prepped$overlap_down)
    cex_of  <- function(ov) cex_range[1] + diff(cex_range) * sqrt(ov / max_overlap)
    bin_of  <- function(p, palette) {
      palette[pmin(findInterval(p, color_breaks) + 1,
                   length(palette))]
    }
    
    left_in    <- max(strwidth(cats, units = "inches", cex = cex_row))
    left_lines <- left_in / par("cin")[1] - 1.5
    top_lines  <- 3.2 + (!is.null(col_groups)) * 1.3 + (!is.null(main)) * 1.5
    
    par(mar = c(1.2, left_lines, top_lines, 1), lwd = 0.8)
    
    plot(NA, NA, xlim = c(0.5, n_col + 0.5), ylim = c(0.5, n_row + 0.5),
         xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
    
    abline(h = seq(1.5, n_row - 0.5, by = 1), col = "grey90", lwd = 0.5)
    
    ## bubbles: up sub-column, then down sub-column, per comparison.
    ## Zero-overlap cells get an explicit gray x (not a dot) -- same
    ## "absent" convention also used in current Figure 6 panel C, rather than
    ## a minimum-size, palest-tier dot
    ## that reads as "tested, not significant" when there was really nothing
    ## to test.
    for (j in seq_len(n_cp)) {
      cp <- comps[j]
      ov_up   <- prepped$overlap_up[, cp];   ov_down <- prepped$overlap_down[, cp]
      zero_up <- ov_up == 0;                 zero_down <- ov_down == 0
      
      if (any(!zero_up))
        points(rep(up_x[j], sum(!zero_up)), y_at[!zero_up], pch = 21,
               cex = cex_of(ov_up[!zero_up]),
               bg = bin_of(prepped$padj_up[!zero_up, cp], up_palette),
               col = "grey30", lwd = 0.3, xpd = NA)
      if (any(!zero_down))
        points(rep(down_x[j], sum(!zero_down)), y_at[!zero_down], pch = 21,
               cex = cex_of(ov_down[!zero_down]),
               bg = bin_of(prepped$padj_down[!zero_down, cp], down_palette),
               col = "grey30", lwd = 0.3, xpd = NA)
      
      if (any(zero_up))
        points(rep(up_x[j], sum(zero_up)), y_at[zero_up],
               pch = 4, col = "grey70", cex = 0.6, lwd = 0.7, xpd = NA)
      if (any(zero_down))
        points(rep(down_x[j], sum(zero_down)), y_at[zero_down],
               pch = 4, col = "grey70", cex = 0.6, lwd = 0.7, xpd = NA)
    }
    
    ## up/down tags (innermost), comparison name (middle), group label (outermost)
    mtext(rep("\u25B2", n_cp), side = 3, at = up_x,   line = 0.2, cex = cex_dir, col = "#993C1D")
    mtext(rep("\u25BC", n_cp), side = 3, at = down_x, line = 0.2, cex = cex_dir, col = "#0C447C")
    mtext(.format_legend(col_labels), side = 3, at = pair_mid, line = 1.3, cex = cex_col, font = 2)
    
    if (!is.null(col_groups)) {
      for (g in names(col_groups)) {
        idx <- col_groups[[g]]
        mtext(g, side = 3, at = mean(pair_mid[idx]), line = 2.8, cex = cex_col, font = 2)
      }
    }
    ## divider between every pair of contrasts, so all five read as distinct
    ## blocks; the boundary between named col_groups (if any) is drawn a
    ## little heavier than the others to show the higher-level split too
    pair_bounds <- down_x[seq_len(n_cp - 1)] + 0.5
    group_bounds <- numeric(0)
    if (!is.null(col_groups)) {
      last_pairs   <- sort(vapply(col_groups, max, numeric(1)))
      last_pairs   <- last_pairs[-length(last_pairs)]
      group_bounds <- down_x[last_pairs] + 0.5
    }
    light_bounds <- setdiff(pair_bounds, group_bounds)
    if (length(light_bounds) > 0) abline(v = light_bounds, lty = 1, col = "black", lwd = 0.6)
    if (length(group_bounds) > 0) abline(v = group_bounds, lty = 1, col = "grey55", lwd = 1)
    ## faint divider between the up/down sub-columns of every pair
    abline(v = up_x + 0.5, col = "grey93", lwd = 0.4)
    
    if (is.null(prepped$parents)) {
      axis(2, at = y_at, labels = cats, las = 1, tick = FALSE,
           cex.axis = cex_row, mgp = c(3, 0.3, 0))
    } else {
      uniq_p <- unique(prepped$parents)
      if (is.null(parent_colors)) {
        pal9 <- c("#534AB7", "#0F6E56", "#993C1D", "#993556", "#5F5E5A",
                  "#185FA5", "#3B6D11", "#854F0B", "#A32D2D")
        parent_colors <- setNames(rep(pal9, length.out = length(uniq_p)), uniq_p)
      }
      for (i in seq_len(n_row)) {
        mtext(cats[i], side = 2, at = y_at[i], line = 0.3, las = 1,
              cex = cex_row, col = parent_colors[prepped$parents[i]])
      }
      block_end <- which(diff(as.integer(factor(prepped$parents, levels = unique(prepped$parents)))) != 0)
      if (length(block_end) > 0) abline(h = n_row - block_end + 0.5, col = "grey80", lwd = 0.5)
    }
    
    if (!is.null(main)) mtext(main, side = 3, line = top_lines - 1.3, cex = 0.9, font = 2, at = 0.5 * (n_col + 1))
    
    invisible(list(cex_of = cex_of, bin_of = bin_of, max_overlap = max_overlap,
                   color_breaks = color_breaks, up_palette = up_palette,
                   down_palette = down_palette, cex_range = cex_range))
  }
  
  ## Formats FDR-bin labels like "< 1e-20" as a real exponent ("< 10^-20")
  ## for plotting with text()/mtext(); labels that aren't in scientific
  ## notation (e.g. "< 0.05", "NS") pass through unchanged. Returns an
  ## expression() vector, since that's what plotmath needs to draw the
  ## superscript.
  .format_fdr_labels <- function(labels) {
    as.expression(lapply(labels, function(s) {
      m <- regmatches(s, regexec("1e-([0-9]+)", s))[[1]]
      if (length(m) == 2) {
        e <- as.numeric(m[2])
        bquote("" < 10^.(-e))
      } else {
        bquote(.(s))
      }
    }))
  }
  
  wormcat_legend_panel <- function(scale,
                                   overlap_values = c(10, 100, 500, 1500),
                                   color_labels = c("< 1e-20", "< 1e-10", "< 1e-5", "< 0.05", "NS"),
                                   cex_label = 0.7) {
    
    stopifnot(length(color_labels) == length(scale$up_palette))
    fdr_labels <- .format_fdr_labels(color_labels)
    
    par(mar = c(0.5, 1, 0.5, 1), lwd = 0.8)
    plot(NA, NA, xlim = c(0, 100), ylim = c(-4, 13), axes = FALSE, xlab = "", ylab = "",
         xaxs = "i", yaxs = "i")
    
    ## -- size legend (left) --
    text(10, 11.3, "Overlapping genes", adj = c(0, 0.5), cex = cex_label, font = 2)
    text(0, 3.6, "genes", adj = c(0, 0.5), cex = cex_label * 0.85, col = "grey45")
    sx <- 10 + seq(0, by = 9, length.out = length(overlap_values))
    points(sx, rep(7.3, length(sx)), pch = 21, cex = scale$cex_of(overlap_values),
           bg = "white", col = "grey30", lwd = 0.35)
    text(sx, rep(3.6, length(sx)), overlap_values, cex = cex_label * 0.9)
    
    ## -- color legends (right): up ramp above down ramp --
    cx0 <- 56
    text(cx0, 11.3, "\u25B2 up-regulated genes", adj = c(0, 0.5), cex = cex_label, font = 2, col = "#993C1D")
    text(cx0 - 8, 5.4, "FDR", adj = c(0, 0.5), cex = cex_label * 0.85, col = "grey45")
    cx <- cx0 + seq(0, by = 10, length.out = length(scale$up_palette))
    points(cx, rep(8.4, length(cx)), pch = 21, cex = 1.5,
           bg = scale$up_palette, col = "grey30", lwd = 0.35)
    text(cx, rep(5.4, length(cx)), fdr_labels, cex = cex_label * 0.85)
    
    text(cx0, 1.6, "\u25BC down-regulated genes", adj = c(0, 0.5), cex = cex_label, font = 2, col = "#0C447C")
    text(cx0 - 8, -3.3, "FDR", adj = c(0, 0.5), cex = cex_label * 0.85, col = "grey45")
    points(cx, rep(-1.3, length(cx)), pch = 21, cex = 1.5,
           bg = scale$down_palette, col = "grey30", lwd = 0.35)
    text(cx, rep(-3.3, length(cx)), fdr_labels, cex = cex_label * 0.85)
    
    ## -- zero-overlap marker (bottom left, under the size legend) --
    points(10, -2.4, pch = 4, col = "grey70", cex = 0.9, lwd = 0.9)
    text(14, -2.4, "zero overlapping genes", adj = c(0, 0.5), cex = cex_label * 0.9, col = "grey45")
  }
  
  ##
  
  comparisons <- c("control", "heat", "N2", "sma-9", "interaction")
  
  files_up <- c(
    "control"     = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_baseline_107_vs_N2_control_up_Cat1.csv"),
    "heat"        = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_107_vs_N2_at_heat_up_Cat1.csv"),
    "N2"          = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_heat_in_N2_up_Cat1.csv"),
    "sma-9"       = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_heat_in_107_up_Cat1.csv"),
    "interaction" = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_interaction_up_Cat1.csv")
  )
  files_down <- c(
    "control"     = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_baseline_107_vs_N2_control_down_Cat1.csv"),
    "heat"        = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_107_vs_N2_at_heat_down_Cat1.csv"),
    "N2"          = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_heat_in_N2_down_Cat1.csv"),
    "sma-9"       = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_heat_in_107_down_Cat1.csv"),
    "interaction" = file.path("data", "rnaseq", "wormcat_enrichment", "WormCat_interaction_down_Cat1.csv")
  )
  
  
  # page 7 ----
  announce_page(7)
  
  layout(matrix(c(1, 2, 3), ncol = 1), heights = c(0.4, 6.5, 1.5))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  long    <- read_wormcat_updown(files_up, files_down)
  prepped <- prep_wormcat_matrix(long, comparisons = comparisons,
                                 order_by = c("interaction", "control"))
  scale <- plot_wormcat_matrix(prepped,
                               col_groups = list("Genotype effect" = 1:2, "Heat effect" = 3:4, "Interaction" = 5),
                               main = "WormCat Category 1 enrichment (up/down separated)")
  wormcat_legend_panel(scale)
 
  # page 8 ----
  
  data_dir <- file.path("data", "rnaseq", "go_annotation_bias")
  
  # ── Load data ─────────────────────────────────────────────────────────────────
  
  rank_bin  <- read.csv(file.path(data_dir, "go_rank_bin_summary.csv"), stringsAsFactors = FALSE)
  cov_mod   <- read.csv(file.path(data_dir, "go_coverage_models.csv"), stringsAsFactors = FALSE)
  depth_mod <- read.csv(file.path(data_dir, "go_depth_models.csv"), stringsAsFactors = FALSE)
  strong_de <- read.csv(file.path(data_dir, "strong_de_go_summary.csv"), stringsAsFactors = FALSE)
  
  # ── Panel A: rank-bin coverage line plot ──────────────────────────────────────
  
  draw_rankbin <- function(col_y, ylab, ylim) {
    par(mar = c(2.5, 3.2, 1.2, 0.5), mgp = mgp.y)
    plot(NA, xlim = c(1, 20), ylim = ylim,
         xlab = "", ylab = "", xaxt = "n")
    axis(1, at = c(1, 5, 10, 11, 15, 20), mgp = mgp.x)
    abline(v = 10.5, lty = 2, col = "grey60", lwd = 0.7)
    mtext(ylab, side = 2, line = 1.5, cex = cex.text, las = 3)
    mtext("Wald-stat rank bin  (1 = most negative, 20 = most positive)",
          side = 1, line = 1.0, cex = cex.text, adj = 0.4)
    mtext(expression(phantom(0) %<-% "negative" ~~ "positive" %->% phantom(0)),
          side = 1, line = 1.0, cex = cex.text, col = "grey40", adj = 1)
    for (cc in cond_levels) {
      sub <- rank_bin[rank_bin$condition == cc, ]
      sub <- sub[order(sub$stat_bin20), ]
      lines(sub$stat_bin20, sub[[col_y]], col = col5[cc], lwd = 1.2)
      points(sub$stat_bin20, sub[[col_y]], col = col5[cc], pch = 16, cex = 0.45)
    }
    legend("top", legend = .format_legend(cond_labels), col = col5, lwd = 1.2,
           bty = "n", cex = cex.legend, ncol = 3, inset = 0.01, pt.cex = 0.6)
  }
  
  # ── Panel B: adjusted coverage OR forest plot ─────────────────────────────────
  
  draw_coverage_or <- function(outcomes, labels, xlim = c(0.7, 2.0), legendpos = "topright") {
    par(mar = c(2.5, 4.5, 1.2, 0.6), mgp = mgp.y)
    n_out  <- length(outcomes)
    n_cond <- length(cond_levels)
    grp_h  <- n_cond + 1.5
    y_pos  <- rev(seq_len(n_out)) * grp_h
    max_ylim <- ifelse (length(outcomes) == 5, max(y_pos), max(y_pos)+0.5)
    min_ylim <- ifelse (length(outcomes) == 5,              3,          2)
    
    plot(NA, xlim = xlim, ylim = c(min_ylim, max_ylim),   # ylim = c(0, max(y_pos) + n_cond)
         xlab = "", ylab = "", yaxt = "n", mgp = mgp.x)
    mtext("Odds ratio (negative vs positive) [no bias = 1.0]", side = 1, line = 1.0, cex = cex.text)
    abline(v = 1, lty = 2, col = "grey50", lwd = 0.7)
    
    for (i in seq_along(outcomes)) {
      ybase <- y_pos[i]
      for (j in seq_along(cond_levels)) {
        cc  <- cond_levels[j]
        row <- cov_mod[cov_mod$condition == cc & cov_mod$outcome == outcomes[i], ]
        if (nrow(row) == 0) next
        y <- ybase - j + 1
        segments(row$lower_95, y, row$upper_95, y, col = col5[cc], lwd = 1.0)
        points(row$odds_ratio, y, col = col5[cc], pch = 16, cex = 0.6)
        
      }
      axis(2, at = ybase - (n_cond - 1) / 2, labels = labels[i],
           tick = FALSE, cex.axis = cex.legend, las = 2)
    }
    legend(legendpos, legend = .format_legend(cond_labels), col = col5, pch = 16,
           bty = "n", cex = cex.legend, pt.cex = 0.7)
  }
  
  # ── Panel C: depth ratio forest plot ─────────────────────────────────────────
  
  draw_depth_bars <- function(outcome, xlab_txt, xlim = NULL) {
    par(mar = c(2.5, 6.5, 1.2, 1.2), mgp = mgp.y)
    sub <- depth_mod[depth_mod$outcome == outcome, ]
    sub$ci <- match(sub$condition, cond_levels)
    sub <- sub[!is.na(sub$ci), ]
    sub <- sub[order(sub$ci), ]
    
    n  <- nrow(sub)
    ys <- seq_len(n)   # y positions: 1 = bottom condition, n = top
    if (is.null(xlim)) {
      xrange <- range(c(sub$lower_95, sub$upper_95, 1), na.rm = TRUE)
      pad    <- diff(xrange) * 0.12
      xlim   <- xrange + c(-pad, pad)
    }
    
    plot(NA, xlim = xlim, ylim = c(0.5, n + 0.5),
         xlab = "", ylab = "", yaxt = "n", mgp = mgp.x)
    mtext(xlab_txt, side = 1, line = 1.0, cex = cex.text)
    abline(v = 1, lty = 2, col = "grey50", lwd = 0.7)
    abline(h = ys, col = "grey95", lwd = 0.5)
    
    # y-axis labels (reversed: top = first condition)
    axis(2, at = rev(ys), labels = .format_legend(cond_labels[sub$ci]),
         tick = FALSE, cex.axis = cex.legend, las = 2, mgp = mgp.y)
    
    for (i in seq_len(n)) {
      y   <- n - i + 1   # reverse so first condition is at top
      col <- col5[sub$condition[i]]
      segments(sub$lower_95[i], y, sub$upper_95[i], y, col = col, lwd = 1.2)
      points(sub$count_plus_one_ratio[i], y, col = col, pch = 16, cex = 0.7)
    }
  }
  
  # ── Panel D (GO): strong-DE tail grouped bars ─────────────────────────────────
  
  draw_go_tail <- function(conds_show, title_txt = "", show_legend = TRUE,
                           bottom_mar = 3.9) {
    # Groups (x-axis positions) = condition x direction  (n_cond * 2)
    # Bars within each group    = 3 metrics
    # barplot(mat, beside=TRUE): rows = bars within group, cols = groups
    metrics     <- c("GOBP_percent","nonIEA_GOBP_percent","experimental_GOBP_percent")
    metric_labs <- c("GO:BP","non-IEA GO:BP","experimental GO:BP")
    metric_cols <- c("grey30","grey58","grey82")
    dirs        <- c("Down","Up")
    
    n_cond <- length(conds_show)
    n_grp  <- n_cond * 2
    n_met  <- length(metrics)
    
    # mat: rows = metrics, cols = groups
    mat        <- matrix(NA, nrow = n_met, ncol = n_grp)
    grp_labels <- character(n_grp)
    grp_border <- character(n_grp)
    
    g <- 1
    for (i in seq_along(conds_show)) {
      cc <- conds_show[i]
      for (dir in dirs) {
        sub <- strong_de[strong_de$condition == cc & strong_de$direction == dir, ]
        for (m in seq_along(metrics))
          mat[m, g] <- if (nrow(sub) > 0) sub[[metrics[m]]][1] else NA
        n_genes <- if (nrow(sub) > 0) sub$n_genes[1] else 0
        grp_labels[g] <- paste0(dir, " (n=", n_genes, ")")
        grp_border[g] <- col5[cc]
        g <- g + 1
      }
    }
    
    par(mar = c(bottom_mar, 3.5, 2.0, 0.5), mgp = mgp.y)
    ylim <- c(0, max(mat, na.rm = TRUE) * 1.30)
    
    bp <- barplot(mat, beside = TRUE,
                  col       = metric_cols,
                  border    = NA,
                  ylim      = ylim,
                  ylab      = "",
                  names.arg = grp_labels,
                  cex.names = cex.legend,
                  las       = 1,
                  space     = c(0.1, 0.8))
    abline(h = axTicks(2), col = "gray80")
    mtext("% of strong-DE genes annotated", side = 2, line = 1.5, cex = cex.text, las = 3)
    
    # Coloured bracket + label above each condition pair
    bracket_y <- ylim[2] * 0.965
    tick_y    <- ylim[2] * 0.930
    for (i in seq_along(conds_show)) {
      g1    <- (i - 1) * 2 + 1
      g2    <- g1 + 1
      x1    <- min(bp[, g1]) - 0.4
      x2    <- max(bp[, g2]) + 0.4
      x_mid <- (x1 + x2) / 2
      col_i <- col5[conds_show[i]]
      segments(x1, bracket_y, x2, bracket_y, col = col_i, lwd = 1.5, xpd = NA)
      segments(x1, bracket_y, x1, tick_y,    col = col_i, lwd = 1.0, xpd = NA)
      segments(x2, bracket_y, x2, tick_y,    col = col_i, lwd = 1.0, xpd = NA)
      mtext_ital(gsub("\n", " ", cond_labels[match(conds_show[i], cond_levels)]),
                 side = 3, at = x_mid, line = 0.3, cex = cex.legend,
                 col = col_i, font = 2)
    }
    
    # Condition labels above paired groups
    for (i in seq_along(conds_show)) {
      g1 <- (i - 1) * 2 + 1
      g2 <- g1 + 1
      x_mid <- (min(bp[, g1]) + max(bp[, g2])) / 2
      mtext_ital(gsub("\n", " ", cond_labels[match(conds_show[i], cond_levels)]),
                 side = 3, at = x_mid, line = 0.3, cex = cex.legend,
                 col = col5[conds_show[i]], font = 2)
    }
    
    if (show_legend) {
      legend("topright", legend = metric_labs, fill = metric_cols, border = NA, inset = c(0, 0.08),
             bty = "n", cex = cex.legend, title = "Annotation type", title.font = 2, xpd = NA)
    }
    
    if (nchar(title_txt) > 0)
      mtext(title_txt, side = 3, line = 1.8, cex = cex.text, adj = 0, font = 2)
  }
  
  # ── Shared constants ──────────────────────────────────────────────────────────
  
  cond_levels <- c("sma9_vs_N2_control","sma9_vs_N2_heat",
                   "heat_vs_control_N2","heat_vs_control_sma9","interaction")
  cond_labels <- c("sma-9 vs N2 (ctrl)","sma-9 vs N2 (heat)",
                   "heat vs ctrl (N2)","heat vs ctrl (sma-9)","interaction")
  
  col5 <- c("#3266ad","#6baed6","#e6550d","#fd8d3c","#74c476")
  names(col5) <- cond_levels
  
  col_neg <- "#3266ad"
  col_pos <- "#e6550d"
  
  sig_star <- function(fdr) {
    ifelse(fdr < 0.001, "***", ifelse(fdr < 0.01, "**",
           ifelse(is_fdr_significant(fdr), "*", "")))
  }
  
  announce_page(8)
  layout(matrix(1:4, nrow = 4), heights = c(0.4, 2.7, 2.8, 2.5))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  draw_rankbin("GOBP_percent", "GO:BP annotation (%)", ylim = c(25, 75))
  mtext("GO:BP coverage across ranked transcriptome", side = 3, font = 2, cex = cex.text)
  fig_label("A", cex = 1.5, font = 2)
  
  draw_coverage_or(
    outcomes = c("has_GO","has_GOBP","has_nonIEA_GOBP","has_experimental_GOBP"),
    labels   = c("any GO","GO:BP","non-IEA\nGO:BP","experimental\nGO:BP"),
    xlim     = c(0.7, 1.65), legendpos = "right")
  mtext("Directional coverage bias (odds ratio adjusted for expression level and stat, negative vs positive)", 
        side = 3, font = 2, cex = cex.text, adj = 1)
  fig_label("B", cex = 1.5, font = 2)
  
  draw_depth_bars("n_GOBP",
                  "Adjusted relative GO:BP annotation depth [no bias = 1.0]",
                  xlim = c(0.8, 1.25))
  mtext("Annotation depth bias: GO:BP terms among annotated genes", side = 3, font = 2, cex = cex.text)
  fig_label("C", cex = 1.5, font = 2)
  
  # --- Page 9: strong-DE annotation asymmetry ---
  announce_page(9)
  layout(matrix(c(1:3), nrow = 3), heights = c(0.4, 4, 4))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
       labels = pagetitles[page_number])
  page_number <- page_number + 1
  
  draw_go_tail(conds_show = c("sma9_vs_N2_control","sma9_vs_N2_heat"), title_txt = "")
  mtext("Strong-DE tail: genotype contrasts (|LFC| >= 0.5, FDR < 0.05)", side = 3, font = 2, cex = cex.text, line = 1.0)
  
  draw_go_tail(conds_show = c("heat_vs_control_N2","heat_vs_control_sma9"), title_txt = "",
               show_legend = FALSE, bottom_mar = 5.1)
  mtext("Strong-DE tail: heat-response contrasts (|LFC| >= 0.5, FDR < 0.05)", side = 3, font = 2, cex = cex.text, line = 1.0)
  
  mtext("Interaction contrast omitted (24 negative- and 6 positive-interaction genes met the |LFC| >= 0.5 threshold)",
        side = 1, line = 2.8, cex = cex.legend, font = 2, xpd = NA, adj = 0.5)

  # page 10: CelEsT activity across contrasts (significant TFs) ----
  announce_page(10)

  celest_dir <- file.path("data", "rnaseq", "celest")
  mlm_file   <- file.path(celest_dir, "CelEsT_MLM_TF_activity_all_contrasts.tsv")
  mlm        <- read.delim(mlm_file, check.names = FALSE, stringsAsFactors = FALSE)

  ## This table's condition strings differ from the internal keys used
  ## throughout v4_SFIG13_0703.R (contrast_display) -- translate them so the
  ## panel titles/order match the rest of the document.

  celest_condition_map <- c(
    sma9_vs_N2_control  = "baseline",
    sma9_vs_N2_heat      = "at_heat",
    heat_vs_control_N2   = "heat_N2",
    heat_vs_control_sma9 = "heat_107",
    interaction            = "interaction"
  )
  mlm$condition <- unname(celest_condition_map[mlm$condition])

  contrast_display <- c(
    baseline    = "sma-9 vs N2 ctrl",
    at_heat     = "sma-9 vs N2 heat",
    heat_N2     = "heat effect N2",
    heat_107    = "heat effect sma-9",
    interaction = "interaction"
  )
  contrast_order <- names(contrast_display)

  mlm$Symbol_disp <- toupper(mlm$Symbol)

  n_top   <- 6      # top N up / top N down, by score
  fdr_thr <- 0.05
  col_up  <- "#d73027"   # matches the DE-gene volcano up color (pages 2-3)
  col_dn  <- "#4575b4"   # matches the DE-gene volcano down color
  col_bg  <- "grey70"

  alpha_col <- function(col, alpha) grDevices::adjustcolor(col, alpha.f = alpha)

  cond_levels <- c("sma9_vs_N2_control","sma9_vs_N2_heat",
                   "heat_vs_control_N2","heat_vs_control_sma9","interaction")
  cond_labels <- c("sma-9 vs N2 (ctrl)","sma-9 vs N2 (heat)",
                   "heat vs ctrl (N2)","heat vs ctrl (sma-9)","interaction")


  label_positions <- function(x, labels, xlim, cex = 0.5, n_lanes = 4, priority = NULL) {
    width  <- strwidth(labels, units = "user", cex = cex)
    x_text <- pmin(pmax(x, xlim[1] + width / 2), xlim[2] - width / 2)
    gap <- 0.02 * diff(xlim)

    ## Processing order determines who gets first claim on lane 0 in a
    ## crowded region. priority ascending (best/lowest first) if given,
    ## otherwise fall back to the original left-to-right sweep.
    ord <- if (!is.null(priority)) order(priority) else order(x_text)

    lane <- integer(length(x_text))
    lane_intervals <- vector("list", n_lanes)   # each element: list of c(left, right)

    overlaps <- function(l1, r1, l2, r2) !(r1 + gap <= l2 || r2 + gap <= l1)

    for (ii in ord) {
      l <- x_text[ii] - width[ii] / 2
      r <- x_text[ii] + width[ii] / 2
      placed <- FALSE

      for (ln in seq_len(n_lanes)) {
        clash <- FALSE
        for (iv in lane_intervals[[ln]]) {
          if (overlaps(l, r, iv[1], iv[2])) { clash <- TRUE; break }
        }
        if (!clash) {
          lane[ii] <- ln
          lane_intervals[[ln]][[length(lane_intervals[[ln]]) + 1]] <- c(l, r)
          placed <- TRUE
          break
        }
      }

      if (!placed) {
        ## every lane clashes at this x -- fall back to the least-crowded
        ## lane and nudge x rightward just far enough to clear it
        counts <- vapply(lane_intervals, length, integer(1))
        ln <- which.min(counts)
        right_edge <- if (length(lane_intervals[[ln]]))
          max(vapply(lane_intervals[[ln]], `[`, numeric(1), 2)) else -Inf
        if (l <= right_edge + gap) {
          x_text[ii] <- right_edge + gap + width[ii] / 2
          l <- x_text[ii] - width[ii] / 2
          r <- x_text[ii] + width[ii] / 2
        }
        lane[ii] <- ln
        lane_intervals[[ln]][[length(lane_intervals[[ln]]) + 1]] <- c(l, r)
      }
    }
    data.frame(x_text = x_text, lane = lane)
  }

  celest_label_offsets <- data.frame(
    contrast = c(rep("baseline", 5),
                 rep("at_heat", 4),
                 rep("heat_N2", 3),
                 rep("heat_107", 4),
                 rep("interaction", 4)),
    gene     = c("LET-607", "HLH-30", "SMA-4", "T20F7.1", "LSY-27",
                 "LET-607", "HLH-30", "ELT-3", "NHR-48",
                 "HSF-1", "NHR-7", "PAG-3",
                 "HSF-1", "NHR-7", "UNC-86", "CEH-12",
                 "BLMP-1", "NHR-85", "HLH-17", "NHR-90"),
    dx       = c(0,   0,  0, 0.5, -4.5,
                 0,  0,  0,  -4.5,
                 0, -8, -4.5,
                 0, 0, -9.5, -4.5,
                 0, 0.8, -2.1, -3.5),
    dy       = c(-3, -3, -1.4, -2, -2.5,
                 -3.5, -3.5, -3, -2,
                 -3.6, -1.5, -3,
                 -3.3, -1.3, -2.5, -1.5,
                 -2.0, 0, -1, -0.4),
    stringsAsFactors = FALSE
  )

  draw_celest_activity_panel <- function(dat, title, cex.text = 0.85, offsets = NULL) {
    score <- dat$score
    fdr   <- dat$FDR
    y     <- -log10(fdr)

    xlim <- extendrange(range(score, finite = TRUE), f = 0.10)
    ylim <- c(0, max(y, na.rm = TRUE) * 1.30)

    ord_up <- order(score, decreasing = TRUE)[seq_len(n_top)]
    ord_dn <- order(score, decreasing = FALSE)[seq_len(n_top)]
    hi_idx <- c(ord_up, ord_dn)
    is_up  <- seq_along(hi_idx) <= n_top

    ## FDR < 0.05 counts by direction, over ALL TFs in this contrast (not
    ## just the top-6/top-6 highlighted here).
    up_sig   <- sum(score > 0 & fdr < fdr_thr, na.rm = TRUE)
    down_sig <- sum(score < 0 & fdr < fdr_thr, na.rm = TRUE)

    plot(NA, xlim = xlim, ylim = ylim, xlab = "", ylab = "",
         main = "", bty = "l", las = 1, mgp = mgp.y)
    title(xlab = "MLM activity score", cex = cex.text, line = 1.2)
    title(ylab = expression(-log[10](FDR)), cex = cex.text, line = 1.2)
    mtext_ital(title, side = 3, line = 0.5)

    abline(h = -log10(fdr_thr), lty = 2, col = "grey75", lwd = 0.6)
    abline(v = 0, col = "grey88", lwd = 0.6)

    points(score[-hi_idx], y[-hi_idx], pch = 16, cex = 0.32, col = alpha_col(col_bg, 0.45))

    hi_col <- ifelse(is_up, col_up, col_dn)
    hi_sig <- fdr[hi_idx] < fdr_thr
    points(score[hi_idx], y[hi_idx], pch = 21, cex = 0.85, col = hi_col,
           bg = ifelse(hi_sig, alpha_col(hi_col, 0.9), "white"), lwd = 0.9)

    ## FDR < 0.05 counts, top corners -- same convention as the DE-gene
    ## volcano panels (draw_volcano_panel_points_png / show_counts).
    legend("topleft",  legend = sprintf("down: %d", down_sig), bty = "n",
           text.col = col_dn, cex = cex.text * 0.8, inset = c(0.01, 0.01))
    legend("topright", legend = sprintf("up: %d",   up_sig),   bty = "n",
           text.col = col_up, cex = cex.text * 0.8, inset = c(0.01, 0.01))

    n_lanes_used <- 4
    pos <- label_positions(score[hi_idx], dat$Symbol_disp[hi_idx], xlim,
                           cex = cex.text * 0.52, n_lanes = n_lanes_used, priority = fdr[hi_idx])
    lane_dy <- 0.075 * diff(ylim)
    lab_x <- pos$x_text
    ## Invert lane -> offset: label_positions() still hands the best-FDR
    ## labels lane 1 first (that's what makes them win the lane in a
    ## collision), but here lane 1 maps to the LARGEST offset, so the
    ## best-FDR label in any stacked group ends up on top, not closest to
    ## its point.
    lab_y <- y[hi_idx] + 0.06 * diff(ylim) + (n_lanes_used + 1 - pos$lane) * lane_dy

    ## Apply manual nudges, if any are given for this panel's TFs.
    if (!is.null(offsets) && nrow(offsets)) {
      m <- match(dat$Symbol_disp[hi_idx], offsets$gene)
      has_off <- !is.na(m)
      lab_x[has_off] <- lab_x[has_off] + offsets$dx[m[has_off]]
      lab_y[has_off] <- lab_y[has_off] + offsets$dy[m[has_off]]
    }

    segments(score[hi_idx], y[hi_idx] + 0.01 * diff(ylim),
             lab_x, lab_y - 0.02 * diff(ylim),
             col = "grey40", lwd = 0.35)
    text(lab_x, lab_y, dat$Symbol_disp[hi_idx], cex = cex.text * 0.52, xpd = NA)

    invisible(NULL)
  }

  layout(matrix(c(1,1, 2,3, 4,5, 6,7), ncol = 2, byrow = TRUE),
         heights = c(0.4, 2.66, 2.66, 2.67))
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85,
      cex.main = 0.90, lwd = 0.8, tcl = -0.1)

  par(mar = c(0,0,0,0))
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = pagetitles[page_number])
  page_number <- page_number + 1

  for (co in contrast_order) {
    par(mar = c(2.2, 3, 1.3, 0.5))
    draw_celest_activity_panel(mlm[mlm$condition == co, ], contrast_display[co],
                               offsets = celest_label_offsets[celest_label_offsets$contrast == co, ])
  }

  # legend panel (6th grid cell)
  par(mar = c(1, 1, 1.8, 1))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  legend(0, 1, bty = "n", cex = 0.78, y.intersp = 1.7, xjust = 0, yjust = 1,
         legend = c("top 6 up",  "top 6 down", "FDR < 0.05", expression(FDR >= 0.05), "all TFs"),
         pch    = c(21,          21,           21,           21,                       16),
         pt.bg  = c(col_up,      col_dn,       "grey30",     "white",                  NA),
         col    = c(col_up,      col_dn,       "black",      "black",                  alpha_col(col_bg, 0.7)),
         pt.cex = c(1.1,         1.1,          1.0,          1.0,                      0.6))

  # page 11: cross-method robustness ----
  announce_page(11)

  data_dir <- celest_dir

  ulm_file  <- file.path(data_dir, "CelEsT_v1.1_ULM_TF_activity_all_contrasts.tsv")
  mlm_file  <- file.path(data_dir, "CelEsT_MLM_TF_activity_all_contrasts.tsv")
  orth_file <- file.path(data_dir, "orthCelEsT_MLM_TF_activity_all_contrasts.tsv")

  ulm  <- read.delim(ulm_file,  stringsAsFactors = FALSE)
  mlm  <- read.delim(mlm_file,  stringsAsFactors = FALSE)
  orth <- read.delim(orth_file, stringsAsFactors = FALSE)

  get_robust_tfs <- function(cond, fdr = 0.05) {
    dats <- list(ULM = ulm, MLM = mlm, orthMLM = orth)
    # collect all TF rows for this condition
    all_rows <- lapply(names(dats), function(m) {
      r <- dats[[m]][dats[[m]]$condition == cond, ]
      r$method <- m
      r
    })
    combined <- do.call(rbind, all_rows)
    by_tf <- split(combined, combined$Symbol)

    do.call(rbind, lapply(names(by_tf), function(tf) {
      z    <- by_tf[[tf]]
      sigs <- z$FDR < fdr
      if (sum(sigs) < 2) return(NULL)
      scores <- z$score[sigs]
      if (all(scores < 0)) dir <- "neg"
      else if (all(scores > 0)) dir <- "pos"
      else return(NULL)
      rep_score <- if ("MLM" %in% z$method) z$score[z$method == "MLM"][1] else scores[1]
      data.frame(Symbol = tf, direction = dir, rep_score = rep_score,
                 stringsAsFactors = FALSE)
    }))
  }

  col_pos <- col_up   # "#d73027"
  col_neg <- col_dn   # "#4575b4"

  draw_tf_dots <- function(cond, top_n = 6, fdr = 0.05) {
    sub_mlm <- mlm[mlm$condition == cond & !is.na(mlm$score), ]
    if (nrow(sub_mlm) == 0) { plot.new(); return(invisible()) }
    sub_mlm <- sub_mlm[order(sub_mlm$score), ]

    neg_tfs <- head(sub_mlm$Symbol, top_n)          # most negative MLM score first
    pos_tfs <- rev(tail(sub_mlm$Symbol, top_n))     # most positive MLM score first
    show_tfs <- c(neg_tfs, pos_tfs)
    n_tf  <- length(show_tfs)
    meths <- c("ULM","MLM","orthMLM")
    dats  <- list(ulm, mlm, orth)   # indexed by position, not name

    # Build score/FDR using integer indices throughout — avoids name-based matrix bugs
    score_mat <- matrix(NA_real_, nrow = n_tf, ncol = 3)
    fdr_mat   <- matrix(NA_real_, nrow = n_tf, ncol = 3)
    for (j in seq_along(meths)) {
      sub <- dats[[j]][dats[[j]]$condition == cond, ]
      for (i in seq_len(n_tf)) {
        r <- sub[sub$Symbol == show_tfs[i], ]
        if (nrow(r) > 0) {
          score_mat[i, j] <- as.numeric(r$score[1])
          fdr_mat[i, j]   <- as.numeric(r$FDR[1])
        }
      }
    }

    par(mar = c(1.5, 3.3, 0.5, 0.6))
    plot(NA, xlim = c(0.5, 3.5), ylim = c(0.5, n_tf + 0.5),
         xaxt = "n", yaxt = "n", xlab = "", ylab = "", frame.plot = FALSE)

    if (length(neg_tfs) > 0 && length(pos_tfs) > 0)
      abline(h = length(neg_tfs) + 0.5, lty = 3, col = "grey70", lwd = 0.6)

    axis(1, at = 1:3, labels = meths, tick = FALSE, cex.axis = cex.legend, mgp = mgp.x)
    # y-axis: row 1 = bottom = strongest neg; reverse so strongest neg is at top
    axis_ital(2, at = seq_len(n_tf), labels = rev(show_tfs), tick = FALSE,
              cex.axis = cex.legend, las = 2, mgp = mgp.y, patterns = c("-", "."))
    abline(v = c(0.5, 3.5), col = "grey85", lwd = 0.4)

    for (i in seq_len(n_tf)) {
      row_i <- n_tf - i + 1   # invert: i=1 plots at top (strongest neg)
      for (j in seq_along(meths)) {
        sc      <- score_mat[row_i, j]
        fdr_val <- fdr_mat[row_i, j]
        if (is.na(sc)) {
          points(j, i, pch = 4, cex = 0.5, col = "grey80", lwd = 0.5)
          next
        }
        col_dot <- if (sc < 0) col_neg else col_pos
        pch_dot <- if (!is.na(fdr_val) && fdr_val < fdr) 16 else 1
        points(j, i, pch = pch_dot, cex = 0.85, col = col_dot)
      }
    }
    mtext_ital(cond_labels[match(cond, cond_levels)], side = 3, line = -0.1,
               cex = cex.text, font = 2, adj = 0.5)
  }

  layout(matrix(c(1,1,1, 2:7), nrow = 3, byrow = TRUE), heights = c(0.4, 3.5, 3.5))
  base_par()

  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = pagetitles[page_number])
  page_number <- page_number + 1

  for (cc in cond_levels) {
    draw_tf_dots(cc, top_n = 8)
    # if (cc == "sma9_vs_N2_control") fig_label("I", cex = 1.5, font = 2)
  }
  # shared legend in last cell
  par(mar = c(1, 1, 1, 1))
  plot.new()
  legend("center",
         legend = c("negative, FDR < 0.05", "positive, FDR < 0.05",
                    "present, not significant", "absent from method"),
         pch    = c(16, 16, 1, 4),
         col    = c(col_neg, col_pos, "grey50", "grey80"),
         bty    = "n", cex = cex.legend, pt.cex = c(1.0, 1.0, 1.0, 0.7),
         title  = "Inferred TF score", title.font = 2)

  mtext("Transcription factor-specific\nrobustness across methods\n(top 8 negative + top 8 positive\nper contrast by MLM score)",
        side = 3, adj = 0.5, font = 2, cex = cex.text, line = -4)

  # page 12: CelEsT interaction raincloud (top TF targets) ----
  announce_page(12)

  celest_dir <- file.path("data", "rnaseq", "celest")

  celest_influence_file <- file.path(celest_dir, "eight_TF_exact_case_influence.tsv")
  celest_activity_file  <- file.path(celest_dir, "eight_TF_full_activity_scores.tsv")

  celest_influence <- read.delim(celest_influence_file, check.names = FALSE,
                                 stringsAsFactors = FALSE)
  celest_activity  <- read.delim(celest_activity_file, check.names = FALSE,
                                 stringsAsFactors = FALSE)

  tf_order  <- c("blmp-1", "elt-3", "tra-1", "nhr-85", "hlh-30", "mstr-1", "mxl-2", "hinf-1")
  tf_labels <- c("BLMP-1", "ELT-3", "TRA-1", "NHR-85", "HLH-30", "MSTR-1", "MXL-2", "HINF-1")
  names(tf_labels) <- tf_order

  tf_colors <- c(
    "blmp-1" = "#4C78A8",  # blue
    "elt-3"  = "#F28E2B",  # orange
    "tra-1" = "#59A14F",  # green
    "nhr-85" = "#B07AA1",  # purple
    "hlh-30" = "#E15759",  # red
    "mstr-1" = "#76B7B2",   # teal
    "mxl-2" = "#FF9DA7",  # pink
    "hinf-1" = "#9C755F"   # brown
  )

  ## Example:
  ##   celest_raincloud_label_offsets <- data.frame(
  ##     TF           = c("blmp-1", "blmp-1"),
  ##     target_label = c("dmd-7", "zmp-4"),
  ##     dx           = c(0.4, -0.2),
  ##     dy           = c(0.15, 0.0)
  ##   )
  celest_raincloud_label_offsets <- data.frame(
    TF           = c("elt-3", "tra-1", "nhr-85", "mstr-1", "hinf-1"),
    target_label = c("Y59H11AR.4", "zip-10", "zip-10", "F18G5.6", "har-1"),
    dx           = c(0.9, 0, 0, 0, 0),
    dy           = c(0,-0,-0,-0,-0),
    stringsAsFactors = FALSE
  )

  n_label <- 6

  cloud_height <- 0.30 # 0.28
  point_alpha  <- 0.35 # 0.13
  point_cex    <- 0.43
  #label_lanes  <- c(0.42, 0.55, 0.68)
  label_lanes <- c(0.45, 0.67, 0.89)

  in_standard <- !is.na(celest_influence$in_CelEsT) & as.logical(celest_influence$in_CelEsT)
  plot_dat <- celest_influence[
    celest_influence$condition == "interaction" &
      celest_influence$TF %in% tf_order &
      in_standard &
      is.finite(celest_influence$stat) &
      is.finite(celest_influence$MLM_score_influence),
    c("TF", "target", "target_label", "stat", "CelEsT_weight",
      "MLM_score_influence", "MLM_rank_abs_influence")
  ]

  plot_dat <- plot_dat[!duplicated(plot_dat[, c("TF", "target")]), ]
  plot_dat$target_label[is.na(plot_dat$target_label) |
                          plot_dat$target_label == ""] <-
    plot_dat$target[is.na(plot_dat$target_label) |
                      plot_dat$target_label == ""]

  ## Fixed jitter so the point cloud is stable across re-renders.
  set.seed(1729)
  plot_dat$point_offset <- runif(nrow(plot_dat), min = 0.08, max = 0.29)

  activity_dat <- celest_activity[
    celest_activity$condition == "interaction" &
      celest_activity$TF %in% tf_order &
      celest_activity$method %in% c("MLM", "orthMLM", "ULM"),
    c("TF", "method", "score", "FDR")
  ]

  summary_dat <- do.call(rbind, lapply(tf_order, function(tf) {
    z <- plot_dat[plot_dat$TF == tf, ]
    data.frame(
      TF        = tf,
      TF_label  = tf_labels[tf],
      n_targets = nrow(z),
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary_dat) <- NULL

  ## Record the labeled target set for reproducibility, so the figure label
  ## choice stays traceable if targets are added to the networks later.
  celest_top_labels <- do.call(rbind, lapply(tf_order, function(tf) {
    z <- plot_dat[plot_dat$TF == tf, ]
    z <- z[order(abs(z$MLM_score_influence), decreasing = TRUE), ]
    z <- head(z, n_label)
    data.frame(
      TF                  = tf,
      rank_abs_influence  = seq_len(nrow(z)),
      target              = z$target,
      target_label        = z$target_label,
      interaction_stat    = z$stat,
      MLM_score_influence = z$MLM_score_influence,
      stringsAsFactors = FALSE
    )
  }))

  ## Plot helpers (local to this page; named to avoid clashing with any
  ## similarly-purposed helpers sourced elsewhere).
  celest_alpha_col <- function(col, alpha)
    grDevices::adjustcolor(col, alpha.f = alpha)

  celest_format_score <- function(score) {
    if (!is.finite(score)) return("NA")
    sprintf("%+.2f", score)
  }

  ## Assign horizontal labels to several vertical lanes, keeping labels close
  ## to their data points while simple lane staggering reduces overlap.
  celest_label_positions <- function(x, labels, xlim, cex = 0.54, n_lanes = 3) {
    width <- strwidth(labels, units = "user", cex = cex)
    x_text <- pmin(pmax(x, xlim[1] + width / 2), xlim[2] - width / 2)

    ord <- order(x_text)
    lane <- integer(length(x_text))
    right_edge <- rep(-Inf, n_lanes)
    gap <- 0.015 * diff(xlim)

    for (ii in ord) {
      left <- x_text[ii] - width[ii] / 2
      available <- which(left > right_edge + gap)
      this_lane <- if (length(available)) available[1] else which.min(right_edge)

      if (left <= right_edge[this_lane] + gap) {
        x_text[ii] <- right_edge[this_lane] + gap + width[ii] / 2
      }
      if (x_text[ii] + width[ii] / 2 > xlim[2]) {
        x_text[ii] <- xlim[2] - width[ii] / 2
      }

      lane[ii] <- this_lane
      right_edge[this_lane] <- x_text[ii] + width[ii] / 2
    }

    data.frame(x_text = x_text, lane = lane)
  }

  layout(matrix(c(1, 2, 3), ncol = 1), heights = c(0.4, 6.1, 1.9))
  base_par()

  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = pagetitles[page_number])
  page_number <- page_number + 1

  ## -- Raincloud panel ---------------------------------------------------

  all_stats <- plot_dat$stat
  xlim <- extendrange(range(all_stats, finite = TRUE), f = 0.045)

  ## Extra vertical spacing leaves room for points and 3 label lanes below each TF.
  #y_pos <- setNames(c(5.55, 4.15, 2.75, 1.35), tf_order)
  #ylim  <- c(0.48, 5.98)

  ## ---- replaces the hardcoded-length-4 y_pos/ylim ----
  n_tf        <- length(tf_order)
  row_spacing <- 1.4
  y_top       <- 5.55
  y_pos <- setNames(y_top - (seq_len(n_tf) - 1) * row_spacing, tf_order)
  ylim  <- c(min(y_pos) - 0.87, max(y_pos) + 0.43)

  par(mar = c(4.4, 5.8, 1.6, 0.7))
  par(mar = c(2.2, 5.8, 1.2, 0.7))
  plot(NA,
       xlim = xlim, ylim = ylim, xlab = "", ylab = "",
       axes = FALSE, bty = "l")
  axis(1, las = 1, mgp = mgp.x)
  title(main = "Interaction Wald statistics across CelEsT target programs",
        cex.main = 0.85, line = 0.4)
  title(xlab = "Interaction Wald statistic", line = 1.0, cex = cex.text)

  n_by_tf <- summary_dat$n_targets[match(tf_order, summary_dat$TF)]
  y_axis_labels <- paste0(tf_labels[tf_order], "\n(n = ", n_by_tf, ")")
  axis(2, at = y_pos[tf_order], labels = y_axis_labels,
       las = 1, tick = FALSE, line = 0.2, cex.axis = 0.84)

  abline(v = 0, col = "grey45", lwd = 0.9)

  for (tf in tf_order) {
    z   <- plot_dat[plot_dat$TF == tf, ]
    yy  <- y_pos[tf]
    col <- tf_colors[tf]

    # Half-density cloud from all targets.
    den <- density(z$stat, from = xlim[1], to = xlim[2], n = 512,
                   na.rm = TRUE)
    den_height <- den$y / max(den$y) * cloud_height
    polygon(c(den$x, rev(den$x)),
            c(rep(yy, length(den$x)), rev(yy + den_height)),
            col = celest_alpha_col(col, 0.28),
            border = celest_alpha_col(col, 0.85), lwd = 0.8)

    # Every observed target statistic is plotted.
    point_y <- yy - z$point_offset
    points(z$stat, point_y, pch = 16, cex = point_cex,
           col = celest_alpha_col(col, point_alpha))

    # Compact horizontal boxplot.
    bs <- boxplot.stats(z$stat)$stats
    rect(bs[2], yy - 0.035, bs[4], yy + 0.035,
         col = "white", border = "black", lwd = 0.9)
    segments(bs[1], yy, bs[2], yy, lwd = 0.8)
    segments(bs[4], yy, bs[5], yy, lwd = 0.8)
    segments(bs[1], yy - 0.025, bs[1], yy + 0.025, lwd = 0.8)
    segments(bs[5], yy - 0.025, bs[5], yy + 0.025, lwd = 0.8)
    segments(bs[3], yy - 0.05, bs[3], yy + 0.05, lwd = 1.4)

    # Top targets by absolute standard-network MLM score influence.
    top <- z[order(abs(z$MLM_score_influence), decreasing = TRUE), ]
    top <- head(top, n_label)
    top_y <- yy - top$point_offset

    pos <- celest_label_positions(top$stat, top$target_label, xlim,
                                  cex = cex.label.small,
                                  n_lanes = length(label_lanes))
    label_y <- yy - label_lanes[pos$lane]

    ## Apply manual nudges, if any are given for this TF's labels.
    lab_x <- pos$x_text
    lab_y <- label_y
    off_tf <- celest_raincloud_label_offsets[celest_raincloud_label_offsets$TF == tf, ]
    if (nrow(off_tf)) {
      m <- match(top$target_label, off_tf$target_label)
      has_off <- !is.na(m)
      lab_x[has_off] <- lab_x[has_off] + off_tf$dx[m[has_off]]
      lab_y[has_off] <- lab_y[has_off] + off_tf$dy[m[has_off]]
    }

    # Highlight the corresponding real data points, then add leader lines.
    points(top$stat, top_y, pch = 21, cex = 0.78,
           col = "black", bg = celest_alpha_col(col, 0.92), lwd = 0.8)
    segments(top$stat, top_y - 0.015,
             lab_x, lab_y + 0.025,
             col = "grey35", lwd = 0.55)
    text(lab_x, lab_y, labels = .format_legend(top$target_label, patterns = c("-", "\\.")),
         cex = cex.label.small, xpd = NA) # cex = label_cex, xpd = NA)
  }

  mtext("Standard CelEsT target set", side = 2, line = 4.8, cex = 0.82, las = 3)

  ## -- Compact activity-score table ---------------------------------------

  table_y  <- rev(seq_len(n_tf))          # was: rev(seq_along(tf_order)) -- equivalent,
  # just makes the n_tf dependency explicit
  header_y <- n_tf + 0.55                  # was: hardcoded 4.55 (only correct when n_tf==4)
  table_ylim <- c(0.25, header_y + 0.25)   # was: hardcoded c(0.25, 4.8)
  table_cex   <- cex.text # 0.73 * size_scale         # was: hardcoded 0.73 / 0.72
  caption_cex <- cex.text # 0.58 * size_scale         # was: hardcoded 0.58

  par(mar = c(1.0, 5.8, 0.1, 0.7))
  plot.new()
  # plot.window(xlim = c(0.2, 4.65), ylim = table_ylim)
  plot.window(xlim = c(0.1, 4.65), ylim = table_ylim)

  method_order <- c("MLM", "orthMLM", "ULM")
  method_x <- c(2.35, 3.25, 4.08)

  text(0.25, header_y+0.3, "TF", adj = 0, font = 2, cex = cex.text)
  text(method_x, header_y+0.3, method_order, font = 2, cex = cex.text)

  for (i in seq_along(tf_order)) {
    tf <- tf_order[i]
    yy <- table_y[i]
    text(0.25, yy, tf_labels[tf], adj = 0, cex = cex.text)

    for (j in seq_along(method_order)) {
      method <- method_order[j]
      a <- activity_dat[activity_dat$TF == tf & activity_dat$method == method, ]
      if (nrow(a) == 0) {
        label <- "NA"; sig_font <- 1
      } else {
        label <- celest_format_score(a$score[1])
        sig_font <- if (is.finite(a$FDR[1]) && a$FDR[1] < 0.05) 2 else 1
      }
      text(method_x[j], yy, label, font = sig_font, cex = cex.text)
    }
  }

  text(4.55, 0.05, "Bold: FDR < 0.05", adj = 1, cex = cex.text, xpd = NA)
  text(0.25, 0.05,
       paste0("Labels: top ", n_label, " targets per TF by |MLM score influence|"),
       adj = 0, cex = cex.text, xpd = NA)


  # page 13: CelEsT network coverage and depth bias ----
  celest_bias_dir <- celest_dir
  rank_bin <- read.csv(
    file.path(celest_bias_dir, "GO_CelEsT_rank_bin_summary.csv"),
    stringsAsFactors = FALSE
  )
  cov_mod <- read.csv(
    file.path(celest_bias_dir, "GO_CelEsT_adjusted_coverage_models.csv"),
    stringsAsFactors = FALSE
  )
  depth_mod <- read.csv(
    file.path(celest_bias_dir, "GO_CelEsT_adjusted_depth_models.csv"),
    stringsAsFactors = FALSE
  )

  dev.off(pdf_device)

  page13_file <- tempfile(
    pattern = "SFIG13_page13_",
    tmpdir = dirname(output_file),
    fileext = ".pdf"
  )
  cairo_pdf(page13_file, width = 7.2, height = 7.4, onefile = TRUE)
  page13_device <- dev.cur()
  announce_page(13)

  layout(matrix(1:4, nrow = 4), heights = c(0.4, 2.4, 2.4, 2.2))
  base_par()

  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = maintitle)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
       labels = pagetitles[page_number])

  draw_rankbin("CelEsT_percent", "CelEsT membership (%)", ylim = c(35, 100))
  mtext("Response-strength bias: CelEsT coverage across ranked transcriptome",
        side = 3, font = 2, cex = cex.text)
  fig_label("A", cex = 1.5, font = 2)

  draw_coverage_or(outcomes = "in_CelEsT", labels = "in CelEsT", xlim = c(0.8, 2.3))
  mtext("Directional coverage bias (odds ratio adjusted for expression level and stat, negative vs positive)",
        side = 3, font = 2, cex = cex.text, adj = 1)
  fig_label("B", cex = 1.5, font = 2)

  draw_depth_bars(
    "n_CelEsT_TFs",
    "Adjusted relative TF connectivity [no bias = 1.0]",
    xlim = c(0.8, 1.25)
  )
  mtext("Directional depth bias: TF connectivity among CelEsT members",
        side = 3, font = 2, cex = cex.text)
  fig_label("C", cex = 1.5, font = 2)

  dev.off(page13_device)

  pdftk <- Sys.which("pdftk")
  if (!nzchar(pdftk)) {
    unlink(page13_file)
    stop("pdftk is required to combine the two source-rendered SFIG13 page sizes")
  }
  merged_output <- tempfile(
    pattern = "SFIG13_merged_",
    tmpdir = dirname(output_file),
    fileext = ".pdf"
  )
  merge_status <- system2(
    pdftk,
    c(
      paste0("A=", normalizePath(output_file)),
      paste0("B=", normalizePath(page13_file)),
      "cat", "A1-end", "B1", "output", merged_output
    )
  )
  unlink(page13_file)
  if (!identical(merge_status, 0L) || !file.exists(merged_output)) {
    stop("Failed to combine the source-rendered SFIG13 pages")
  }
  if (!file.rename(merged_output, output_file)) {
    unlink(merged_output)
    stop("Failed to replace SFIG13 with the merged 13-page PDF")
  }

  if (!debug) on.exit(NULL, add = FALSE)
  message("Finished SFIG13: ", output_file)
  invisible(output_file)
}

# Run from the with_modifiers_and_RNAseq project root.
# RStudio Source and Rscript both render outputs/figures/supplementary/SFIG13.pdf.
render_SFIG13(debug = interactive() || "--debug" %in% commandArgs(trailingOnly = TRUE))
