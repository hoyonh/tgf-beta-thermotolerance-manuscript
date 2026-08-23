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
  
  maintitle <- expression(bold("Supplementary Figure 13. RNA-seq expression, GO/WormCat enrichment, and GO annotation bias"))
  pagetitles <- c(expression(bold("(Page 1) Design and principal component analysis")),
                  expression(bold("(Page 2) Volcano plots: genotype effect")),
                  expression(bold("(Page 3) Volcano plots: heat effect")),
                  expression(bold("(Page 4) GO enrichment: genotype effect")),
                  expression(bold("(Page 5) GO enrichment: heat effect")),
                  expression(bold("(Page 6) GO enrichment: interaction")),
                  expression(bold("(Page 7) WormCat enrichment: category summary across contrasts")),
                  expression(bold("(Page 8) GO annotation coverage and depth bias across the transcriptome")),
                  expression(bold("(Page 9) GO annotation asymmetry in strongly differentially expressed genes"))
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
    gene = c("srx-56", "Y40B10A.5", "sri-2", "T08G5.15", "ins-22", "ZC21.10", "hsp-16.11", "hsp-16.2"),
    side = c("left", "top", "top", "top", "top", "bottom", "right", "right"),
    dx   = c(-1, -1, -0.5,  0,   0.3, 0, 0.1, 0.1),
    dy   = c(0,   7,  17,   22,   7,  -7, 0, 0)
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
    gene = c("F54F7.14", "str-130", "srsx-18", "T19D7.5", "srj-18", "srd-27", "hsp-16.41", "F58F9.8", "srx-102"),
    side = c("left",     "left",     "right",   "left",    "top", "left", "right", "right", "left"),
    dx   = c(-0.3, -0.2,  0.1,                 -0.2,   0.3,  -0.1, 0, 0.2, -0.2),
    dy   = c( 15,  -10,   -10,                 25,      20,   30, 0, -13, -13)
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
  
  draw_go_tail(conds_show = c("sma9_vs_N2_control","sma9_vs_N2_heat"), title_txt = "")
  mtext("Strong-DE tail: genotype contrasts (|LFC| >= 0.5, FDR < 0.05)", side = 3, font = 2, cex = cex.text, line = 1.0)
  
  draw_go_tail(conds_show = c("heat_vs_control_N2","heat_vs_control_sma9"), title_txt = "",
               show_legend = FALSE, bottom_mar = 5.1)
  mtext("Strong-DE tail: heat-response contrasts (|LFC| >= 0.5, FDR < 0.05)", side = 3, font = 2, cex = cex.text, line = 1.0)
  
  mtext("Interaction contrast omitted (24 negative- and 6 positive-interaction genes met the |LFC| >= 0.5 threshold)",
        side = 1, line = 2.8, cex = cex.legend, font = 2, xpd = NA, adj = 0.5)
  mtext("Page 9 and Figure 6 use the same DESeq2 result universe (independent filtering at alpha = 0.05).",
        side = 1, line = 3.8, cex = 0.55, xpd = NA, adj = 0.5)
  
  dev.off(pdf_device)
  if (!debug) on.exit(NULL, add = FALSE)
  message("Finished SFIG13: ", output_file)
  invisible(output_file)
}

if (sys.nframe() == 0L) {
  debug_arg <- "--debug" %in% commandArgs(trailingOnly = TRUE)
  render_SFIG13(debug = debug_arg)
}
