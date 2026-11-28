`%||%` <- function(x, y) if (!is.null(x)) x else y

.get_global <- function(name) if (exists(name, inherits = TRUE)) get(name, inherits = TRUE) else NULL

# Pull only args that a function actually supports (prevents "unused argument" errors)
.filter_dots_for <- function(fun, dots) {
  if (!is.function(fun)) return(list())
  keep <- intersect(names(dots), names(formals(fun)))
  dots[keep]
}

# genotype -> label mapping; returns NULL if lookup is FALSE or mapping absent/doesn't hit
.legend_lookup_genotype <- function(genotypes, lookup = FALSE, datg = NULL,
                                    key_col = "genotype", label_col = "label") {
  if (!isTRUE(lookup)) return(NULL)
  datg <- datg %||% .get_global("datg")
  if (!is.data.frame(datg) || !all(c(key_col, label_col) %in% names(datg))) return(NULL)
  
  map <- setNames(as.character(datg[[label_col]]), as.character(datg[[key_col]]))
  g   <- as.character(genotypes)
  out <- unname(map[g])
  
  bad <- is.na(out) | out == ""
  out[bad] <- g[bad]
  
  # activate only if at least one label changed
  if (!any(out != g)) return(NULL)
  out
}

.legend_labels_thermo <- function(uniq_labels, dt, control, lookup = FALSE, datg = NULL, label_col = "label") {
  idx <- match(uniq_labels, as.character(dt$orderlabel))
  if (any(is.na(idx))) return(NULL)
  
  geno <- as.character(dt$genotype[idx])
  lab  <- .legend_lookup_genotype(geno, lookup = lookup, datg = datg, label_col = label_col)
  if (is.null(lab)) return(NULL)
  
  if (identical(control, "genotype"))        return(lab)
  if (identical(control, "genotype-strain")) return(paste(lab, as.character(dt$strain[idx])))
  if (identical(control, "culture"))         return(paste(lab, as.character(dt$culture[idx])))
  NULL
}

.legend_labels_simple <- function(groups, lookup = FALSE, datg = NULL, label_col = "label") {
  .legend_lookup_genotype(groups, lookup = lookup, datg = datg, label_col = label_col)
}

.format_legend <- function(labels, italicize = "word", patterns = c("-", "iw", "ldh"), ...) {
  if (!exists("build_ital_label", mode = "function") || identical(italicize, "none")) {
    return(labels)
  }
  dots <- .filter_dots_for(build_ital_label, list(...))
  as.expression(lapply(labels, function(x) {
    if (is.language(x)) return(x)                   # <-- pass through pre-built expressions
    do.call(build_ital_label, c(list(txt = x, italicize = italicize, patterns = patterns), dots))
  }))
}

.aes_from_sources <- function(kind = c("color","pch"), uniq_labels, control, dt) {
  kind <- match.arg(kind)
  
  # generic “match uniq_labels -> dt row -> key -> table value” helper
  .match_from_table <- function(key_col, tab, tab_key_col = key_col, value_col) {
    if (is.null(tab) || !is.data.frame(tab)) return(NULL)
    if (!all(c(tab_key_col, value_col) %in% names(tab))) return(NULL)
    if (!key_col %in% names(dt)) return(NULL)
    
    idx <- match(uniq_labels, as.character(dt$orderlabel))
    if (any(is.na(idx))) return(NULL)
    
    key_vals <- as.character(dt[[key_col]][idx])
    out <- tab[[value_col]][match(key_vals, as.character(tab[[tab_key_col]]))]
    out
  }
  
  # which column should we read from dati for pch?
  .dati_pch_col <- function(tab) {
    if (is.null(tab)) return(NULL)
    if ("pch" %in% names(tab)) return("pch")
    if ("pchset" %in% names(tab)) return("pchset")
    NULL
  }
  
  # 1) strain/genotype/culture from dati
  if (control %in% c("strain", "genotype", "culture")) {
    df <- .get_global("dati")
    if (is.null(df)) return(NULL)
    
    key_col <- control
    val_col <- if (kind == "color") "color" else .dati_pch_col(df)
    if (is.null(val_col)) return(NULL)
    
    return(.match_from_table(key_col, df, value_col = val_col))
  }
  
  # 2) genotype-strain special handling
  if (identical(control, "genotype-strain")) {
    u_strain <- unique(as.character(dt$strain))
    u_config <- if ("config" %in% names(dt)) unique(as.character(dt$config)) else character(0)
    
    # Case 1: N2 + DHL107, single config -> use dati2 (changed to dati3)
    if (length(u_strain) == 2L && length(u_config) == 1L &&
        all(c("N2", "DHL107") %in% u_strain)) {
      
      df2 <- .get_global("dati3")
      if (!is.null(df2) && "config" %in% names(df2)) {
        if (kind == "color" && all(c("colN2","colSma9") %in% names(df2))) {
          ii <- match(u_config, df2$config); if (!is.na(ii)) {
            col_N2 <- as.character(df2$colN2[ii]); col_S <- as.character(df2$colSma9[ii])
            idx <- match(uniq_labels, as.character(dt$orderlabel))
            s   <- as.character(dt$strain[idx])
            return(ifelse(s == "N2", col_N2, col_S))
          }
        }
        if (kind == "pch" && all(c("pchN2","pchSma9") %in% names(df2))) {
          ii <- match(u_config, df2$config); if (!is.na(ii)) {
            p_N2 <- as.numeric(df2$pchN2[ii]); p_S <- as.numeric(df2$pchSma9[ii])
            idx <- match(uniq_labels, as.character(dt$orderlabel))
            s   <- as.character(dt$strain[idx])
            return(ifelse(s == "N2", p_N2, p_S))
          }
        }
      }
    }
    
    # Case 2: fallback to dati by strain
    df <- .get_global("dati")
    if (!is.null(df)) {
      val_col <- if (kind == "color") "color" else .dati_pch_col(df)
      if (!is.null(val_col)) return(.match_from_table("strain", df, value_col = val_col))
    }
    return(NULL)
  }
  
  # 3) config via get_colpch_set (if you have 1 strain and 2 configs)
  if (identical(control, "config")) {
    df2 <- .get_global("dati2")
    if (is.null(df2) || !exists("get_colpch_set", mode = "function")) return(NULL)
    
    u_strain <- unique(as.character(dt$strain))
    u_config <- uniq_labels
    
    if (length(u_strain) == 1L && length(u_config) == 2L) {
      sty <- get_colpch_set(strainlist = u_strain, configlist = u_config, dati2 = df2, set_type = "both")
      if (kind == "color") {
        return(unname(sty$color[match(uniq_labels, names(sty$color))]))
      } else {
        return(unname(sty$pch[match(uniq_labels, names(sty$pch))]))
      }
    }
  }
  
  NULL
}

# Filter idx by df[[col]] %in% values *only if* values provided.
# If column is missing, keep idx and warn.
.maybe_in <- function(idx, df, col, values, warn = TRUE) {
  if (is.null(values) || length(values) == 0) return(idx)
  if (!col %in% names(df)) {
    if (isTRUE(warn)) warning(col, " argument specified but df has no '", col, "' column. Ignoring ", col, " filter.")
    return(idx)
  }
  idx & (df[[col]] %in% values)
}

# Named mapping with fallback
.map_with_fallback <- function(keys, map_named, fallback = keys) {
  out <- unname(map_named[as.character(keys)])
  bad <- is.na(out) | out == ""
  out[bad] <- as.character(fallback)[bad]
  out
}

# Deterministic alternative to base::jitter(). Within each x position, spread
# points evenly across the requested width and order them by an experimental
# key (normally assay date). Equal keys retain their original row order.
.ordered_jitter <- function(x, key, factor = 0.8) {
  stopifnot(length(x) == length(key), length(factor) == 1L,
            is.finite(factor), factor >= 0)
  half <- factor / 20
  out <- x
  for (v in unique(x)) {
    idx <- which(x == v)
    n <- length(idx)
    if (n > 1L) {
      ord <- order(key[idx], idx, na.last = TRUE)
      out[idx[ord]] <- v + seq(-half, half, length.out = n)
    }
  }
  out
}

# build_ital_label ----
build_ital_label <- function(txt,
                             italicize   = "all",
                             patterns    = c("-", "iw", "ldh"),
                             pattern     = NULL,   # <- NEW ALIAS
                             trim        = FALSE,
                             ignore_case = FALSE,
                             fixed       = FALSE,
                             whole_word  = FALSE) {
  if (!is.null(pattern)) patterns <- pattern
  
  # Optional cleanup like "tax-2(gk117...)" -> "tax-2"
  if (isTRUE(trim)) {
    txt <- gsub("\\([^)]*\\)", "", txt)
    txt <- trimws(txt)
  }
  if (is.null(txt) || is.na(txt) || !nzchar(txt)) return(NULL)
  
  # helper for plain (non-italicized) plotmath expression
  .plain <- function(s) as.expression(s)[[1]]
  
  parts <- strsplit(txt, "\\s+")[[1]]
  valid_opts <- c("none", "all", "last", "all_but_last", "first", "all_but_first", "word", "word pattern")
  if (!italicize %in% valid_opts) italicize <- "all"
  
  # Special-case passthrough for "wild type"
  if (tolower(txt) == "wild type" || grepl("wild type", tolower(txt))) {
    return(.plain(txt))
  }
  
  # NEW: explicit no-italicization option
  if (italicize == "none") {
    return(.plain(txt))
  }
  
  # Small helper to chain plotmath pieces with ~
  .chain <- function(expr_list) {
    if (length(expr_list) == 1L) return(expr_list[[1]])
    Reduce(function(a, b) bquote(.(a) ~ .(b)), expr_list)
  }
  
  # Simple modes first
  if (italicize == "all") {
    return(bquote(italic(.(txt))))
  }
  
  if (length(parts) > 1) {
    if (italicize == "last") {
      pre  <- paste(parts[-length(parts)], collapse = " ")
      last <- parts[length(parts)]
      return(if (nzchar(pre))
        bquote(.(pre) ~ italic(.(last)))
        else
          bquote(italic(.(last))))
    }
    
    if (italicize == "all_but_last") {
      pre  <- paste(parts[-length(parts)], collapse = " ")
      last <- parts[length(parts)]
      return(if (nzchar(pre))
        bquote(italic(.(pre)) ~ .(last))
        else
          bquote(.(last)))
    }
    
    if (italicize == "first") {
      first <- parts[1]
      rest  <- paste(parts[-1], collapse = " ")
      return(if (nzchar(rest))
        bquote(italic(.(first)) ~ .(rest))
        else
          bquote(italic(.(first))))
    }
    
    if (italicize == "all_but_first") {
      first <- parts[1]
      rest  <- paste(parts[-1], collapse = " ")
      return(if (nzchar(rest))
        bquote(.(first) ~ italic(.(rest)))
        else
          bquote(.(first)))
    }
  }
  
  # Pattern-based modes ("word" / "word pattern") with multiple patterns
  if (italicize %in% c("word", "word pattern")) {
    if (is.null(patterns) || length(patterns) == 0) {
      # No patterns provided -> return plain text (not italicized)
      return(.plain(txt))
    }
    
    # Build matcher
    if (isTRUE(fixed)) {
      esc <- function(p) gsub("([][{}()+*^$.|?\\-\\\\])", "\\\\\\1", p)
      pats <- esc(patterns)
    } else {
      pats <- patterns
    }
    
    if (isTRUE(whole_word) && !isTRUE(fixed)) {
      pats <- paste0("\\b(?:", pats, ")\\b")
    }
    
    if (!isTRUE(fixed)) {
      combo <- paste(pats, collapse = "|")
    } else {
      combo <- NULL
    }
    
    gi <- isTRUE(ignore_case)
    
    tokens <- strsplit(txt, "\\s+")[[1]]
    formatted <- lapply(tokens, function(w) {
      hit <- if (isTRUE(fixed)) {
        any(vapply(pats, function(p) grepl(p, w, ignore.case = gi, fixed = TRUE), logical(1)))
      } else {
        grepl(combo, w, ignore.case = gi, perl = TRUE)
      }
      if (hit) bquote(italic(.(w))) else .plain(w)
    })
    
    return(.chain(formatted))
  }
  
  # Fallback: italicize entire string
  bquote(italic(.(txt)))
}

# axis_ital ----
axis_ital <- function(side,
                      at,
                      labels,
                      las         = 0,  # keep 0 as default so that mtext_ital and axis_ital parallel mtext and axis
                      mgp         = par("mgp"),
                      cex.axis    = par("cex.axis"),
                      col.axis    = par("col.axis"),
                      hadj        = NA,
                      tick        = TRUE,
                      xpd         = NA,
                      italicize   = "word",
                      patterns    = c("-", "iw", "ldh"),
                      trim        = FALSE,
                      ignore_case = FALSE,
                      fixed       = FALSE,
                      whole_word  = FALSE,
                      line        = 0,        # additional outward shift in char-height units
                      line_h_mult = 1.2,
                      ...) {
  
  if (tick) axis(side, at = at, labels = FALSE, ...)
  
  usr <- par("usr")
  pin <- par("pin")
  csi <- par("csi")   # character height in inches
  
  ## -- srt: convert las + side to rotation angle for text() -----------
  ## las meanings:
  ##   0 = always parallel to axis
  ##   1 = always horizontal
  ##   2 = always perpendicular to axis
  ##   3 = always vertical
  ## For our purposes: side 1/3 (x-axis): parallel=0°, perp=90°
  ##                   side 2/4 (y-axis): parallel=90°, perp=0°
  srt <- switch(as.character(las),
                "0" = if (side %in% c(1, 3)) 0   else 90,
                "1" = 0,
                "2" = if (side %in% c(1, 3)) 90  else 0,
                "3" = 90,
                0   # fallback
  )
  
  ## -- axis positions --------------------------------------------------
  if (side %in% c(1, 3)) {
    upl      <- csi * diff(usr[3:4]) / pin[2]   # 1 char height in user-y units
    x_coords <- at
    y_base   <- if (side == 1) usr[3] - (mgp[2] + line) * upl
    else            usr[4] + (mgp[2] + line) * upl
    y_coords <- rep(y_base, length(at))
  } else {
    upl      <- csi * diff(usr[1:2]) / pin[1]   # 1 char height in user-x units
    x_base   <- if (side == 2) usr[1] - (mgp[2] + line) * upl
    else            usr[2] + (mgp[2] + line) * upl
    x_coords <- rep(x_base, length(at))
    y_coords <- at
  }
  
  ## -- hadj default ----------------------------------------------------
  ## For horizontal text (srt=0): left-align on side 2, right-align on 4,
  ## centre on 1/3.  For vertical text (srt=90): centre vertically, so
  ## hadj controls the vertical anchor; 0=bottom, 1=top, 0.5=centre.
  if (is.na(hadj)) {
    if (srt == 0) {
      hadj <- switch(as.character(side), "1" = 0.5, "2" = 1, "3" = 0.5, "4" = 0)
    } else {
      ## srt=90: hadj anchors the *rotated* text's baseline relative to
      ## the label position.  For side-1 vertical labels reading bottom-
      ## to-top, hadj=1 right-justifies (top of rotated = towards axis).
      hadj <- switch(as.character(side), "1" = 1, "2" = 0.5, "3" = 0, "4" = 0.5)
    }
  }
  
  ## -- line-break offset direction ------------------------------------
  ## For vertical text (srt=90) on side 1/3: multiple lines stack
  ## horizontally (offset in x, one char-width apart).
  ## For horizontal text (srt=0) on side 2/4: stack vertically (offset y).
  ## General rule: stacking is always *perpendicular to the text baseline*,
  ## which for srt=90 means along x; for srt=0 means along y.
  stack_in_x <- (srt == 90) && (side %in% c(1, 3))
  stack_in_y <- !stack_in_x
  
  ## char-size in the stacking direction (user coords)
  lh_x <- csi * line_h_mult * diff(usr[1:2]) / pin[1]
  lh_y <- csi * line_h_mult * diff(usr[3:4]) / pin[2]
  
  ## -- draw labels -----------------------------------------------------
  for (i in seq_along(at)) {
    txt   <- as.character(labels[i])
    lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
    ## keep empty strings so blank lines create space, but skip all-NA
    if (length(lines) == 0L || all(!nzchar(lines))) next
    
    exprs <- lapply(lines, function(l) {
      if (!nzchar(l)) return(as.expression(""))   # blank line -> empty expr
      build_ital_label(l, italicize = italicize, patterns = patterns,
                       trim = trim, ignore_case = ignore_case,
                       fixed = fixed, whole_word = whole_word)
    })
    exprs <- Filter(Negate(is.null), exprs)
    if (length(exprs) == 0L) next
    
    n <- length(exprs)
    ## offsets: first line outermost (furthest from axis), last line closest
    ## For side 1 vertical: lines stack left (+x) to right (-x) away from axis
    ## For side 2 horizontal: lines stack down (-y) to up (+y) away from axis
    if (stack_in_x) {
      ## side 1: text reads bottom-to-top; first \n line should be leftmost
      offsets_x <- seq(-(n - 1) / 2 * lh_x, (n - 1) / 2 * lh_x, length.out = n)
      offsets_y <- rep(0, n)
    } else {
      offsets_x <- rep(0, n)
      ## side 2: first line topmost (positive y offset), last line closest to 0
      offsets_y <- seq((n - 1) / 2 * lh_y, -(n - 1) / 2 * lh_y, length.out = n)
    }
    
    for (j in seq_along(exprs)) {
      text(x_coords[i] + offsets_x[j],
           y_coords[i] + offsets_y[j],
           labels = as.expression(exprs[[j]]),
           srt    = srt,
           cex    = cex.axis,
           col    = col.axis,
           adj    = hadj,
           xpd    = xpd)
    }
  }
  invisible(NULL)
}
# mtext_ital ----
mtext_ital <- function(text, side, line = 0, at = NA,
                       cex = par("cex"), col = par("col"),
                       adj = NA, line_h_mult = 100, ...) {
  if (is.na(at)) {
    usr <- par("usr")
    at  <- if (side %in% c(1, 3)) mean(usr[1:2]) else mean(usr[3:4])
  }
  hadj <- if (is.na(adj)) switch(side, `1`=0.5, `2`=1, `3`=0.5, `4`=0) else adj
  axis_ital(side, at = at, labels = text, tick = FALSE,
            mgp = c(3, line, 0), cex.axis = cex, col.axis = col,
            hadj = hadj, line_h_mult = line_h_mult, ...)
}
# text_ital ----
text_ital <- function(x, y, txt, cex = 1, col = "black", adj = 0.5, xpd = NA, 
                      italicize = "word", patterns = c("-", "iw", "ldh"),
                      trim  = FALSE, ignore_case = FALSE, fixed = FALSE, whole_word = FALSE, line_h_mult  = 1.2, ...) {
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) return(invisible(NULL))
  
  exprs <- lapply(lines, function(l)
    build_ital_label(l, italicize = italicize, patterns = patterns,
                     trim = trim, ignore_case = ignore_case,
                     fixed = fixed, whole_word = whole_word))
  exprs <- Filter(Negate(is.null), exprs)
  if (length(exprs) == 0L) return(invisible(NULL))
  
  n  <- length(exprs)
  lh <- strheight("A", cex = cex) * line_h_mult
  offsets <- seq((n - 1) / 2 * lh, -(n - 1) / 2 * lh, length.out = n)
  
  for (j in seq_along(exprs)) {
    text(x, y + offsets[j],
         labels = as.expression(exprs[[j]]),
         cex = cex, col = col, adj = adj, xpd = xpd, ...)
  }
  invisible(NULL)
}

# select_set_unified ----
select_set_unified <- function(
    datv,
    genotype = NULL,
    strain = NULL,
    bacteria = "OP50",
    config = "standard",
    culture = c("20°C", "15°C"),
    exclude_genotype = NULL,
    exclude_strain = NULL,
    match_genotype = c("exact", "regex", "fixed"),
    combine = c("union", "intersection")
) {
  stopifnot(is.data.frame(datv))
  match_genotype <- match.arg(match_genotype)
  combine <- match.arg(combine)
  
  n <- nrow(datv)
  masks <- list()
  
  if (!is.null(strain) && length(strain)) {
    masks$strain <- datv$strain %in% strain
  }
  
  if (!is.null(genotype) && length(genotype)) {
    masks$genotype <- switch(
      match_genotype,
      exact = datv$genotype %in% genotype,
      fixed = Reduce(`|`, lapply(genotype, function(g) grepl(g, datv$genotype, fixed = TRUE)), init = rep(FALSE, n)),
      regex = {
        pat <- paste(genotype, collapse = "|")
        grepl(pat, datv$genotype, perl = TRUE)
      }
    )
  }
  
  idx <- if (length(masks)) {
    Reduce(if (combine == "union") `|` else `&`, masks)
  } else {
    rep(TRUE, n)
  }
  
  idx <- .maybe_in(idx, datv, "config",   config)
  idx <- .maybe_in(idx, datv, "culture",  culture)
  idx <- .maybe_in(idx, datv, "bacteria", bacteria)
  
  out <- datv[idx, , drop = FALSE]
  
  if (!is.null(exclude_strain) && length(exclude_strain)) {
    out <- out[!(out$strain %in% exclude_strain), , drop = FALSE]
  }
  
  if (!is.null(exclude_genotype) && length(exclude_genotype)) {
    ex <- Reduce(`|`, lapply(exclude_genotype, function(p) grepl(p, out$genotype)), init = rep(FALSE, nrow(out)))
    out <- out[!ex, , drop = FALSE]
  }
  
  # out <- out[!duplicated(out), , drop = FALSE] <- removes duplicates. potentially useful guard, but not wanted.
  rownames(out) <- NULL
  out
}

# get_colpch_set ----
get_colpch_set <- function(
    strainlist,        # "N2" or mutant strain (DHL107 sma-9(wk55) in current dati2)
    configlist,        # one config or two configs
    dati2 = dati3,             # data.frame with: config, colN2, colSma9, pchN2, pchSma9
    set_type = c("color", "pch", "both"),
    default_color = "grey70",
    default_pch = 1
) {
  set_type  <- match.arg(set_type)
  strains   <- as.character(unlist(strainlist))
  configs   <- as.character(unlist(configlist))
  
  stopifnot(is.data.frame(dati2))
  need <- c("config","colN2","colSma9","pchN2","pchSma9")
  if (!all(need %in% names(dati2))) {
    stop("dati2 must contain columns: ", paste(need, collapse=", "))
  }
  
  idx <- match(configs, dati2$config)
  if (anyNA(idx)) {
    warning("Config(s) not found: ", paste(configs[is.na(idx)], collapse=", "))
  }
  
  if (length(strains) > 1 && length(configs) == 1) {
    colv <- as.character(dati2[idx, c("colN2","colSma9")])
    pchv <- as.numeric(as.character(dati2[idx, c("pchN2","pchSma9")]))
    names(colv) <- names(pchv) <- c("N2","Sma9")
  } else if (length(strains) == 1 && length(configs) > 1) {
    colcol <- if (strains == "N2") "colN2" else "colSma9"
    pchcol <- if (strains == "N2") "pchN2" else "pchSma9"
    colv <- as.character(dati2[idx, colcol, drop = TRUE])
    pchv <- as.numeric(as.character(dati2[idx, pchcol, drop = TRUE]))
    names(colv) <- names(pchv) <- configs
  } else {
    stop("Expected either: (>1 strains & 1 config) or (1 strain & >1 configs).")
  }
  
  # fallbacks for blanks/NA in table
  colv[is.na(colv) | colv == ""] <- default_color
  pchv[is.na(pchv)]              <- default_pch
  
  if (set_type == "both") return(list(color = colv, pch = pchv))
  if (set_type == "color") return(colv)
  return(pchv)  # set_type == "pch"
}

# Resolve colorset + pchset from dati3 (config × {N2,Sma9} colour table).
# For each uniq_label the function recovers the config key from dt$config,
# then determines N2 vs Sma9 side by inspecting dt$strain for those rows.
.resolve_dati3_aes <- function(uniq_labels, dt, dati3) {
  need <- c("config", "colN2", "colSma9", "pchN2", "pchSma9")
  if (!all(need %in% names(dati3)))
    stop("dati3 is missing required columns: ",
         paste(setdiff(need, names(dati3)), collapse = ", "))
  if (!"config" %in% names(dt))
    stop("dt must have a 'config' column when aes_source = 'dati3'")
  
  n        <- length(uniq_labels)
  colorset <- character(n)
  pchset   <- integer(n)
  
  for (i in seq_len(n)) {
    lbl  <- uniq_labels[i]
    rows <- dt[as.character(dt$orderlabel) == lbl, , drop = FALSE]
    
    # Recover config key (orderlabel may equal config key directly, or be
    # a genotype string whose rows all share one config value)
    cfg_vals <- unique(as.character(rows$config))
    if (length(cfg_vals) > 1L)
      warning("orderlabel '", lbl, "' spans multiple config values; using first: ", cfg_vals[1])
    cfg_key <- cfg_vals[1]
    
    j <- match(cfg_key, dati3$config)
    if (is.na(j)) {
      warning("config '", cfg_key, "' not found in dati3; using fallback aesthetics")
      colorset[i] <- "gray50"; pchset[i] <- 16L; next
    }
    
    # Determine side: any N2 strain in these rows -> N2 column, else Sma9 column
    strains <- if ("strain" %in% names(rows)) unique(as.character(rows$strain)) else character(0)
    use_N2  <- "N2" %in% strains
    if (use_N2 && length(strains) > 1L)
      warning("orderlabel '", lbl, "' contains both N2 and non-N2 strains; treating as N2 side")
    
    colorset[i] <- as.character(if (use_N2) dati3$colN2[j]  else dati3$colSma9[j])
    pchset[i]   <- as.integer( if (use_N2) dati3$pchN2[j]   else dati3$pchSma9[j])
  }
  
  # Fallbacks for any NA that slipped through
  colorset[is.na(colorset) | !nzchar(colorset)] <- "gray50"
  pchset[is.na(pchset)]                          <- 16L
  
  list(colorset = colorset, pchset = pchset)
}

# p_binom_test ----
# Likelihood-ratio-type test of a nested pair of binomial-count models (cbind(alive, dead) ~ ...).
#  "quasi_floor": quasibinomial F test. Extra-binomial (plate-to-plate) variation is estimated from the
#                 residual scatter among plates (dispersion phi) and standard errors are scaled by sqrt(phi).
#                 phi is floored at 1, so estimated under-dispersion (often an artifact of few plates) is
#                 never used to make a comparison more significant than the binomial model would.
#  "firth":       Firth bias-reduced logistic regression, binomial chi-square (animals treated as independent).
#  "glm":          ordinary binomial GLM chi-square.
p_binom_test <- function(form_full, form_null, data, method = c("quasi_floor", "firth", "glm"), firth = TRUE) {
  method <- match.arg(method)
  if (method == "quasi_floor") {
    fit_full <- stats::glm(form_full, family = stats::quasibinomial, data = data)
    fit_null <- stats::glm(form_null, family = stats::quasibinomial, data = data)
    df  <- fit_null$df.residual - fit_full$df.residual
    dev <- fit_null$deviance    - fit_full$deviance
    if (!(is.finite(df) && df > 0 && is.finite(dev))) return(NA_real_)
    if (fit_full$df.residual > 0) {
      phi <- max(1, summary(fit_full)$dispersion)
      return(stats::pf(dev / df / phi, df, fit_full$df.residual, lower.tail = FALSE))
    }
    return(stats::pchisq(dev, df, lower.tail = FALSE))   # no residual df to estimate dispersion
  }
  if (method == "firth" && isTRUE(firth) && requireNamespace("brglm", quietly = TRUE)) {
    fit_full <- brglm::brglm(form_full, family = binomial, data = data)
    fit_null <- brglm::brglm(form_null, family = binomial, data = data)
  } else {
    fit_full <- stats::glm(form_full, family = binomial, data = data)
    fit_null <- stats::glm(form_null, family = binomial, data = data)
  }
  df  <- fit_null$df.residual - fit_full$df.residual
  chi <- fit_null$deviance    - fit_full$deviance
  if (is.finite(df) && df > 0 && is.finite(chi)) stats::pchisq(chi, df, lower.tail = FALSE) else NA_real_
}

# plot_thermo ----
plot_thermo <- function(
    dt,
    control = "strain",
    inset = c(0, 0),
    colorset = NULL,
    pchset = NULL,
    jitterset = NULL,
    blank = FALSE,
    jitter = FALSE,
    orderlabel = NULL,
    hours = NULL,
    culture = NULL,
    legend_pos = "topright",
    firth = TRUE,          # used only when p_method = "firth"
    p_method = "quasi_floor",  # "quasi_floor" (default), "firth" (previous behavior), or "glm"
    override = FALSE,      # deprecated and unused, but left alone because some older plots were made with this
    italicize = "word",
    legendlabel = NULL,
    lookup = FALSE,
    datg = NULL,
    label_col = "label",
    pattern = c("-", "iw", "ldh"),
    # NEW: knobs for spacing
    offset_means = FALSE,
    offset_range = 0.15,   # half-width for group offsets
    jitter_factor = 0.8,   # passed to jitter(); ~spread in user units
    jitter_by = "date",    # column used for deterministic spread; use "random" for base::jitter()
    xpad = NULL,           # NULL = auto from offsets & jitter
    ypad = 6,              # extra headroom for p-value stars
    #cex = 1,               # used to shrink legend labels if necessary
    ylab = TRUE,
    xlab = TRUE,
    limy = NULL,
    p_y = NULL,        # NEW: fixed y-position for p markers; NULL = current behavior
    p_show_ns = TRUE,  # NEW: show/hide "NS"
    legend_only = FALSE,
    legend_ncol = 1,
    show_legend = TRUE,
    legend_lty = NULL,
    cex.legend = 0.85, 
    cex_p_sig = 1.0,     # NEW: size for *, **, ***
    cex_p_ns  = 0.6,    # NEW: size for NS
    col_p_sig = "black", # NEW: color for *, **, ***
    col_p_ns  = "grey35",# NEW: color for NS
    p_pair = NULL,                 # NULL = omnibus; else c(ref, test) or indices
    p_pair_mode = c("per_hour","global"),
    legend.y.intersp = 1,
    legend.x.intersp = 1,
    legend.text.width = NULL, 
    analysis = "survival",
    aes_source      = c("auto", "dati3"),
    dati3_label_col = NULL,
    ...
) {
  stopifnot(is.data.frame(dt))
  
  # Optional filters
  if (!is.null(hours))   dt <- dt[dt$hours %in% hours, , drop = FALSE]
  if (!is.null(culture)) dt <- dt[dt$culture %in% culture, , drop = FALSE]
  
  # Construct orderlabel
  dt$orderlabel <- switch(
    control,
    "culture"         = paste(dt$genotype, dt$culture, sep = " "),
    "genotype-strain" = paste(dt$genotype, dt$strain,  sep = " "),
    "strain"          = dt$strain,
    "genotype"        = dt$genotype,
    "bacteria"        = dt$bacteria,
    "config"          = if ("config" %in% names(dt)) dt$config else {
      warning("'config' col missing; using 'strain' instead for orderlabel")
      dt$strain
    }
  )
  
  # --- Normalize ordering for composite controls ----------------------------
  # If user supplies orderlabel while using a composite control like "genotype-strain",
  # allow orderlabel to be plain strain names (e.g., c("N2","DHL185")).
  if (!is.null(orderlabel)) {
    if (identical(control, "genotype-strain")) {
      # Heuristic: if orderlabel has no spaces, assume it's a list of strains
      # and derive the composite level order by the strain order the user gave.
      if (!any(grepl("\\s", orderlabel))) {
        # lock strain order
        dt$strain <- factor(dt$strain, levels = orderlabel)
        # build composite levels in that strain order (stable by row order)
        dt_sorted <- dt[order(dt$strain), ]
        levs <- unique(as.character(dt_sorted$orderlabel))
        dt$orderlabel <- factor(dt$orderlabel, levels = levs)
      } else {
        # user supplied explicit composite labels
        dt$orderlabel <- factor(dt$orderlabel, levels = orderlabel)
      }
    } else {
      # non-composite controls: use levels as-is
      dt$orderlabel <- factor(dt$orderlabel, levels = orderlabel)
    }
  } else {
    dt$orderlabel <- factor(dt$orderlabel)
  }
  
  if (analysis == "Rup" | analysis == "rupture") {
    dt$dead <- dt$alive + dt$dead
    dt$alive <- dt$Rup
  }
  
  dt$survival <- dt$alive / (dt$alive + dt$dead)
  
  # Summaries (NA-robust) 
  cdata <- dt |>
    dplyr::group_by(hours, orderlabel) |>
    dplyr::summarise(
      N = sum(!is.na(alive)),
      mean = mean(survival, na.rm = TRUE) * 100,
      sd = stats::sd(survival * 100, na.rm = TRUE),
      se = sd / sqrt(pmax(N, 1L)),
      topvalue = mean + se,
      .groups = "drop"
    )
  
  uniq_labels <- levels(cdata$orderlabel)
  k <- length(uniq_labels)
  
  aes_source <- match.arg(aes_source)
  
  # --- dati3 path: resolve aesthetics from config × {N2,Sma9} table --------
  dati3_aes     <- NULL
  dati3_display <- NULL   # translated legend labels (populated below if needed)
  
  if (aes_source == "dati3") {
    dati3_tbl <- .get_global("dati3")
    if (is.null(dati3_tbl)) {
      warning("aes_source = 'dati3' but no 'dati3' found in environment; falling back to 'auto'")
      aes_source <- "auto"
    } else {
      if (is.null(colorset) || is.null(pchset))
        dati3_aes <- .resolve_dati3_aes(uniq_labels, dt, dati3_tbl)
      
      # Optionally translate config keys -> display label for legend
      if (!is.null(dati3_label_col) && dati3_label_col %in% names(dati3_tbl)) {
        cfg_keys <- vapply(uniq_labels, function(lbl) {
          rows <- dt[as.character(dt$orderlabel) == lbl, , drop = FALSE]
          if (!"config" %in% names(rows) || nrow(rows) == 0L) return(lbl)
          vals <- unique(as.character(rows$config))
          if (length(vals) == 0L) lbl else vals[1]
        }, character(1))
        translated <- dati3_tbl[[dati3_label_col]][match(cfg_keys, dati3_tbl$config)]
        good <- !is.na(translated) & nzchar(translated)
        translated[!good] <- uniq_labels[!good]
        dati3_display <- translated
      }
    }
  }
  
  # Colors
  if (is.null(colorset)) {
    if (!is.null(dati3_aes)) {
      colorset <- dati3_aes$colorset
    } else {
      col_from_tables <- .aes_from_sources("color", uniq_labels, control, dt)
      if (!is.null(col_from_tables) && any(!is.na(col_from_tables))) {
        colorset <- col_from_tables
      } else if (k <= 7) {
        colorset <- c("black","salmon","royalblue1","mediumorchid1","chartreuse3","mediumturquoise","goldenrod2")[1:k]
      } else {
        colorset <- hcl.colors(n = k, palette = "viridis")
      }
    }
  } else {
    colorset <- rep(colorset, length.out = k)
  }
  
  # PCH
  if (is.null(pchset)) {
    basepchs <- c(21, 24, 22, 23, 3, 25)
    if (!is.null(dati3_aes)) {
      pchset <- dati3_aes$pchset
    } else {
      pch_from_tables <- .aes_from_sources("pch", uniq_labels, control, dt)
      if (!is.null(pch_from_tables) && any(!is.na(pch_from_tables))) {
        pchset <- pch_from_tables
        if (any(is.na(pchset))) {
          fallback <- rep(basepchs, length.out = k)
          pchset[is.na(pchset)] <- fallback[is.na(pchset)]
        }
      } else {
        pchset <- rep(basepchs, length.out = k)
      }
    }
  } else {
    pchset <- rep(pchset, length.out = k)
  }
  
  if (is.null(jitterset)) {
    jitterset <- pchset
  } else {
    jitterset <- rep(jitterset, length.out = k)
  }
  
  # Compute offsets and axis padding
  offsets <- if (k > 1) seq(-offset_range, offset_range, length.out = k) else 0
  x_base <- cdata$hours
  
  if (isTRUE(jitter) || isTRUE(offset_means)) {
    eff_min <- min(x_base) - max(abs(offsets)) - jitter_factor / 20
    eff_max <- max(x_base) + max(abs(offsets)) + jitter_factor / 20
  } else {
    eff_min <- min(x_base)
    eff_max <- max(x_base)
  }
  xpad_use <- if (is.null(xpad)) 0.02 * diff(range(x_base)) else xpad
  limx <- c(eff_min - xpad_use, eff_max + xpad_use)
  
  # Y-limit: ensure headroom for stars
  if (is.null(limy)) {
    ymax <- max(100, max(cdata$topvalue, na.rm = TRUE) + ypad)
    limy <- c(0, ymax)
  }
  
  # Draw
  if (legend_only != TRUE) {
    if (!isTRUE(blank)) {
      plot(x = cdata$hours, y = cdata$mean, col = "white", ylab = "", xlab = "",
           ylim = limy, xlim = limx, xaxt = "n", yaxt = "n")
      abline(v = c(2, 2.5, 3, 3.5, 4, 4.5), col = "gray88"); abline(h = axTicks(2), col = "gray88")
      axis(1, at=c(2, 2.5, 3, 3.5, 4, 4.5), labels=c(2, 2.5, 3, 3.5, 4, 4.5), par(mgp=c(3, 0.1, 0)))
      axis(2, at=c(0,20,40,60,80,100), labels = c(0,20,40,60,80,100), par(mgp=c(3, 0.3, 0)))
      if (xlab == TRUE) {
        title(xlab = "hours at 37 °C", line = 1.0, xpd = NA, cex.lab = cex.legend)
      }
      if (ylab == TRUE) {
        if (analysis == "Rup" | analysis == "rupture") {
          title(ylab = "% rupture", line = 1.5, xpd = NA)
        } else title(ylab = "% alive", line = 1.5, xpd = NA)
      }
      
      # per-group
      for (i in seq_len(k)) {
        lab <- uniq_labels[i]
        
        if (isTRUE(jitter)) {
          subset_raw <- dt[dt$orderlabel == lab, , drop = FALSE]
          x_ <- subset_raw$hours + offsets[i]
          if (identical(jitter_by, "random")) {
            x_plot <- jitter(x_, factor = jitter_factor)
          } else if (is.character(jitter_by) && length(jitter_by) == 1L &&
                     jitter_by %in% names(subset_raw)) {
            x_plot <- .ordered_jitter(
              x_, subset_raw[[jitter_by]], factor = jitter_factor
            )
          } else {
            stop(
              "jitter_by must be 'random' or the name of a column in dt; got: ",
              paste(jitter_by, collapse = ", ")
            )
          }
          points(x_plot,
                 subset_raw$survival * 100,
                 xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n",
                 col = colorset[i], pch = jitterset[i], cex = 0.2)
        }
        
        subset_mean <- cdata[cdata$orderlabel == lab, , drop = FALSE]
        xmean <- subset_mean$hours + if (isTRUE(offset_means)) offsets[i] else 0
        
        lines(xmean, subset_mean$mean, col = colorset[i], lwd = 1)
        points(xmean, subset_mean$mean,
               col = colorset[i], bg = colorset[i], pch = pchset[i], cex = 1)
        arrows(y0 = subset_mean$mean - subset_mean$se, x0 = xmean,
               y1 = subset_mean$mean + subset_mean$se, x1 = xmean,
               col = colorset[i], code = 3, angle = 90, length = 0.06, lwd = 1)
      }
      
      # OMNIBUS: Global significance at each hour (>=2 groups)
      # At each hour, run a binomial regression likelihood-ratio test:
      #   - with 2 groups: tests whether the two groups differ in survival
      #   - with 3+ groups: omnibus test for any difference among groups
      has_alive_dead <- all(c("alive","dead") %in% names(dt))
      if (has_alive_dead) {
        hrs <- sort(unique(cdata$hours))
        
        if (!is.null(p_pair)) {
          p_pair_mode <- match.arg(p_pair_mode)
          
          p_pair2 <- p_pair
          # allow indices (1..k) or labels
          if (is.numeric(p_pair2)) p_pair2 <- uniq_labels[p_pair2]
          p_pair2 <- as.character(p_pair2)
          
          if (length(p_pair2) != 2L || !all(p_pair2 %in% uniq_labels)) {
            warning("p_pair not found among plotted groups: ", paste(p_pair2, collapse = " vs "))
          } else {
            
            marker_from_p <- function(p) {
              if (is.na(p)) "ND"
              else if (p < 0.001) "***"
              else if (p < 0.01)  "**"
              else if (p < 0.05)  "*"
              else "NS"
            }
            
            if (identical(p_pair_mode, "global")) {
              
              ydat <- dt[dt$hours %in% hrs & dt$orderlabel %in% p_pair2, , drop = FALSE]
              ydat <- ydat[!is.na(ydat$alive) & !is.na(ydat$dead), , drop = FALSE]
              ydat <- ydat[(ydat$alive + ydat$dead) > 0, , drop = FALSE]
              
              if (nrow(ydat) > 0) {
                ydat$g <- factor(as.character(ydat$orderlabel), levels = p_pair2)
                ydat$h <- factor(ydat$hours, levels = hrs)
                
                pval <- tryCatch({
                  form_full <- stats::as.formula("cbind(alive, dead) ~ h + g")
                  form_null <- stats::as.formula("cbind(alive, dead) ~ h")
                  p_binom_test(form_full, form_null, ydat, method = p_method, firth = firth)
                }, error = function(e) NA_real_)
                
                p.marker <- marker_from_p(pval)
                is_ns <- identical(p.marker, "NS")
                if (!(is_ns && !isTRUE(p_show_ns))) {
                  xloc <- mean(range(hrs))
                  yloc <- if (!is.null(p_y)) {
                    p_y
                  } else {
                    min(limy[2], max(cdata$topvalue, na.rm = TRUE) + if (is_ns) 6 else 4)
                  }
                  text(x = xloc, y = yloc, labels = p.marker, xpd = NA,
                       cex = if (is_ns) cex_p_ns else cex_p_sig,
                       col = if (is_ns) col_p_ns else col_p_sig)
                }
              }
              
            } else {  # per_hour
              
              for (h in hrs) {
                ydat <- dt[dt$hours == h & dt$orderlabel %in% p_pair2, , drop = FALSE]
                ydat <- ydat[!is.na(ydat$alive) & !is.na(ydat$dead), , drop = FALSE]
                ydat <- ydat[(ydat$alive + ydat$dead) > 0, , drop = FALSE]
                if (nrow(ydat) == 0) next
                
                ydat$g <- factor(as.character(ydat$orderlabel), levels = p_pair2)
                
                pval <- tryCatch({
                  form_full <- stats::as.formula("cbind(alive, dead) ~ g")
                  form_null <- stats::as.formula("cbind(alive, dead) ~ 1")
                  p_binom_test(form_full, form_null, ydat, method = p_method, firth = firth)
                }, error = function(e) NA_real_)
                
                p.marker <- marker_from_p(pval)
                is_ns <- identical(p.marker, "NS")
                if (is_ns && !isTRUE(p_show_ns)) next
                
                this_rows_pair <- cdata[cdata$hours == h & cdata$orderlabel %in% p_pair2, , drop = FALSE]
                yloc <- if (!is.null(p_y)) {
                  p_y
                } else {
                  min(limy[2], max(this_rows_pair$topvalue, na.rm = TRUE) + if (is_ns) 6 else 4)
                }
                
                text(x = h, y = yloc, labels = p.marker, xpd = NA,
                     cex = if (is_ns) cex_p_ns else cex_p_sig,
                     col = if (is_ns) col_p_ns else col_p_sig)
              }
            }
          }
          
        } else {
          for (h in hrs) {
            this_rows <- cdata[cdata$hours == h, , drop = FALSE]
            if (nrow(this_rows) >= 2L) {
              ydat <- dt[dt$hours == h, , drop = FALSE]
              # drop rows with zero total or missing counts
              if (all(c("alive","dead") %in% names(ydat))) {
                ydat <- ydat[!is.na(ydat$alive) & !is.na(ydat$dead), , drop = FALSE]
                ydat <- ydat[(ydat$alive + ydat$dead) > 0, , drop = FALSE]
              }
              if (nrow(ydat) > 0) {
                form_full <- stats::as.formula("cbind(alive, dead) ~ orderlabel")
                form_null <- stats::as.formula("cbind(alive, dead) ~ 1")
                
                # test chosen by p_method (default: quasibinomial with dispersion floored at 1)
                omni_p <- tryCatch({
                  p_binom_test(form_full, form_null, ydat, method = p_method, firth = firth)
                }, error = function(e) NA_real_)
                
                p.marker <-
                  if (is.na(omni_p)) {
                    "ND"
                  } else if (omni_p < 0.001) {
                    "***"
                  } else if (omni_p < 0.01) {
                    "**"
                  } else if (omni_p < 0.05) {
                    "*"
                  } else {
                    "NS"
                  }
                
                is_ns <- identical(p.marker, "NS")
                if (is_ns && !isTRUE(p_show_ns)) next
                
                ytop <- if (!is.null(p_y)) {
                  p_y
                } else {
                  # keep your existing headroom logic, but now it actually works
                  min(limy[2], max(this_rows$topvalue, na.rm = TRUE) + if (is_ns) 6 else 4)
                }
                
                cex_use <- if (is_ns) cex_p_ns else cex_p_sig
                col_use <- if (is_ns) col_p_ns  else col_p_sig
                
                text(x = h, y = ytop, labels = p.marker,
                     adj = 0.5, cex = cex_use, col = col_use, xpd = NA)
              }
            }
          }
          
        }
      }
    } else {
      plot(x = cdata$hours, y = cdata$mean, col = "white", ylab = "", xlab = "",
           ylim = limy, xlim = limx, bty = "n", yaxt = "n", xaxt = "n")
    }
  } else {
    plot.new()
  }
  
  # Legend labels (DRY)
  if (show_legend) {
    dots <- list(...)  # capture once; used only for plot args, NOT for italics
    
    if (is.null(legendlabel)) {
      legendlabel <- uniq_labels
      mapped <- .legend_labels_thermo(uniq_labels, dt, control, lookup = lookup, datg = datg, label_col = label_col)
      if (!is.null(mapped))       legendlabel <- mapped
      if (!is.null(dati3_display)) legendlabel <- dati3_display   # dati3 label1 wins when present
    }
    
    legendlabel2 <- .format_legend(legendlabel, italicize = italicize, patterns = pattern, ...)
    
    if (!identical(legend_pos, "none")) {
      legend(legend_pos, legend = legendlabel2, inset = inset,
             pch = pchset[1:k], pt.bg = colorset[1:k], col = colorset[1:k],
             bty = "n", cex = cex.legend, xpd = NA, ncol = legend_ncol, lty = legend_lty,
             y.intersp = legend.y.intersp, x.intersp = legend.x.intersp, text.width = legend.text.width)
    }
  }
  
  return(cdata)
}

# plotdim_combined ----
plotdim_combined <- function(
    groups = NULL,             # vector of category values to plot (e.g., strains, dates, genotypes)
    strain = NULL,             # deprecated alias; used if groups is NULL
    category = "strain",       # ANY column name in datz (e.g., "strain", "date", "genotype", ...)
    plot_points = TRUE,
    cex_ind = 0.4,             # size of individual points
    datz = datz,               # must have: length, width, and the chosen `category` column
    cxdata100 = NULL,          # deprecated/ignored (means computed internally)
    dati = dati,               # optional aesthetics/labels; should contain a column named `category`
    limx = NULL,
    limy = NULL,
    add_legend = TRUE,
    legend_pos = "topleft",
    legendlabel = NULL,
    dati_label = "label",     # label column in `dati` (optional)
    lookup = FALSE,
    datg = NULL,
    label_col = "label",
    trim = FALSE,
    italicize = "word",
    pattern = c("-", "iw", "ldh"),
    strain_name = FALSE,       # if TRUE, append raw group value to legend
    inset = c(0, 0),
    ylab = TRUE,
    xlab = TRUE,
    pchset = NULL,
    colset = NULL,
    pch_ind = 16,            # NEW: pch used for individual points
    alpha_ind = 0.35,        # NEW: point transparency for individuals (0-1)
    cex_mean = 1.3,          # NEW: size for mean points
    label_means = NULL,      # NEW: optional labels drawn only at means
    cex_label = 1.0,   # NEW
    legend_n = FALSE,        # NEW: append (n=) to legend
    legend_ncol = 1,
    ...
) {
  
  # -------- Backward compatibility & inputs --------
  if (is.null(groups) && !is.null(strain)) groups <- strain
  
  if (!is.data.frame(datz)) stop("`datz` must be a data frame.")
  req_cols <- c("length", "width", category)
  miss <- setdiff(req_cols, names(datz))
  if (length(miss)) stop("`datz` is missing required columns: ", paste(miss, collapse = ", "))
  
  # Coerce grouping key to character for stable matching
  key_all <- as.character(datz[[category]])
  
  # Default groups = all observed (in appearance order)
  if (is.null(groups)) groups <- unique(key_all)
  groups <- as.character(groups)
  
  # Warn on missing groups
  present_vals <- unique(key_all)
  missing_groups <- setdiff(groups, present_vals)
  if (length(missing_groups)) {
    warning("Some requested ", category, " values are not present in datz: ",
            paste(missing_groups, collapse = ", "))
  }
  
  # -------- Axis limits --------
  if (is.null(limx)) limx <- range(datz$length, na.rm = TRUE)
  if (is.null(limy)) limy <- range(datz$width,  na.rm = TRUE)
  
  # -------- Compute per-category means (internally) --------
  mean_df <- stats::aggregate(
    cbind(length, width) ~ grp,
    data = transform(datz, grp = key_all),
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  names(mean_df)[1] <- category
  # Keep only requested groups, in requested order
  mean_df <- mean_df[match(groups, mean_df[[category]]), , drop = FALSE]
  
  # -------- Aesthetics from `dati` when available; else auto-generate --------
  has_dati_map <- (is.data.frame(dati) &&
                     ("color" %in% names(dati)) &&
                     ("number" %in% names(dati)) &&
                     (category %in% names(dati)))
  
  if (has_dati_map) {
    key_dati <- as.character(dati[[category]])
    colset <- dati$color[match(groups, key_dati)]
    pchset <- dati$number[match(groups, key_dati)]
  } else if (length(pchset) > 0) {
    pchset <- pchset
    if (length(colset) > 0) {
      colset <- colset
    } else {
      n <- length(groups)
      colset <- grDevices::hcl.colors(max(n, 1), palette = "Dark 3")[seq_len(n)]
    }
  } else {
    n <- length(groups)
    colset <- grDevices::hcl.colors(max(n, 1), palette = "Dark 3")[seq_len(n)]
    pchs <- c(16, 17, 15, 3, 4, 18, 8, 0, 1, 2)
    pchset <- pchs[(seq_len(n) - 1) %% length(pchs) + 1]
  }
  
  # -------- Initialize canvas --------
  
  plot(x = NA, y = NA, xlim = limx, ylim = limy, xlab = "", ylab = "", axes = FALSE, ...)
  axis(1, at=axTicks(1), labels=axTicks(1), par(mgp=c(3, 0.1, 0)), xpd = NA)
  axis(2, at=axTicks(2), labels=axTicks(2), par(mgp=c(3, 0.3, 0)), xpd = NA)
  abline(v = axTicks(1), col = "gray95"); abline(h = axTicks(2), col = "gray95")
  if (xlab){
    title(xlab = "L4 length [µm]", line = 1.0, xpd = NA)
  }
  if (ylab) {
    title(ylab = "L4 width  [µm]", line = 1.5, xpd = NA)
  }
  
  # -------- Optionally plot individual points --------
  if (plot_points) {
    for (i in seq_along(groups)) {
      di <- datz[key_all == groups[i], , drop = FALSE]
      if (nrow(di)) {
        points(
          di$length, di$width,
          #pch = pch_ind,
          pch = pchset[i],
          col = grDevices::adjustcolor(colset[i], alpha.f = alpha_ind),
          cex = cex_ind
        )
      }
    }
  }
  
  # -------- Plot means (always) --------
  if (nrow(mean_df) > 0) {
    points(mean_df$length, mean_df$width, pch = pchset, col = colset, cex = cex_mean)
    if (!is.null(label_means)) {
      text(mean_df$length, mean_df$width, labels = label_means, col = colset,
           cex = cex_label, font = 2)
    }
  }
  
  # -------- Legend --------
  if (add_legend) {
    
    # base legend source: dati label column if present; else raw groups
    if (has_dati_map && (dati_label %in% names(dati))) {
      key_dati  <- as.character(dati[[category]])
      legendset <- as.character(dati[[dati_label]][match(groups, key_dati)])
    } else if (!is.null(legendlabel)) {
      legendset <- legendlabel
    } else {
      legendset <- groups
    }
    
    # optional datg lookup (only activates if at least one match)
    mapped <- .legend_labels_simple(groups, lookup = lookup, datg = datg, label_col = label_col)
    if (!is.null(mapped)) legendset <- mapped
    
    if (strain_name) legendset <- paste0(legendset, " ", groups)
    
    if (legend_n) {
      counts <- table(key_all)
      nn <- as.integer(counts[match(groups, names(counts))])
      legendset <- paste0(legendset, " [n=", nn, "]")
    }
    
    legendset <- .format_legend(
      legendset,
      italicize = italicize,
      patterns  = pattern,
      trim      = trim
    )
    
    legend(legend_pos, legend = legendset, inset = inset,
           col = colset, pch = pchset, cex = cex.legend, pt.cex = 1.1, bty = "n", xpd = NA, ncol = legend_ncol)
  }
  box()
  
  invisible(mean_df)
}

# plot_thermo_compare ---- 
# new addition 2026 April 09
plot_thermo_compare <- function(
    dt,
    hour,                              # single numeric time point to extract
    ref,                               # reference genotype key (e.g., "N2")
    test,                              # test genotype key    (e.g., "daf-8")
    condition_col  = "config",         # column(s) defining conditions; length > 1 pastes composite
    conditions     = NULL,             # subset/order of condition values; NULL = all observed
    condition_labels = NULL,           # display labels parallel to `conditions`; NULL = conditions
    title_txt      = "",
    aes_source       = c("dati", "dati3"),   # <-- NEW
    xlim           = c(0, 100),
    xticks         = c(0, 20, 40, 60, 80, 100),
    error_bar_heights = c(0.10, 0.14), # SE cap half-height for ref, then test
    draw_arrows = FALSE,
    arrow_y_adjust = 0,
    xlab           = TRUE,
    cex.mtext.legend = 0.9,
    plain_labels   = "wild type",
    key_col        = "genotype"        # column used to match ref/test in dt and dati
) {
  # --- filter to single hour ---
  sub <- dt[dt$hours == hour, , drop = FALSE]
  if (nrow(sub) == 0L) stop("No data found for hour = ", hour)
  
  # --- build condition key (single col or composite) ---
  if (length(condition_col) == 1L) {
    sub$cond_key <- as.character(sub[[condition_col]])
  } else {
    sub$cond_key <- do.call(paste,
                            c(lapply(condition_col, function(col) as.character(sub[[col]])), list(sep = " ")))
  }
  
  if (is.null(conditions))      conditions       <- unique(sub$cond_key)
  if (is.null(condition_labels)) condition_labels <- conditions
  stopifnot(length(condition_labels) == length(conditions))
  
  # --- survival proportion (plate-level) ---
  sub$p <- if ("survival" %in% names(sub)) {
    sub$survival
  } else {
    sub$alive / (sub$alive + sub$dead)
  }
  
  # --- mean ± SE for one genotype × condition cell ---
  .cell <- function(geno, cond) {
    v <- sub$p[sub[[key_col]] == geno & sub$cond_key == cond]
    v <- v[is.finite(v)]
    n <- length(v)
    m  <- if (n > 0L) mean(v) * 100  else NA_real_
    se <- if (n > 1L) sd(v)  * 100 / sqrt(n) else 0
    c(hat = m, lo = m - se, hi = m + se)
  }
  
  # --- build results table ---
  res <- data.frame(
    condition = conditions,
    label     = condition_labels,
    ref_hat = NA_real_, ref_lo = NA_real_, ref_hi = NA_real_,
    tst_hat = NA_real_, tst_lo = NA_real_, tst_hi = NA_real_,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(nrow(res))) {
    rr <- .cell(ref,  res$condition[i])
    tt <- .cell(test, res$condition[i])
    res[i, c("ref_hat", "ref_lo", "ref_hi")] <- rr
    res[i, c("tst_hat", "tst_lo", "tst_hi")] <- tt
  }
  
  # --- aesthetics: branch on aes_source ---
  aes_source <- match.arg(aes_source)
  
  if (aes_source == "dati") {
    dati_tbl <- .get_global("dati")
    if (is.null(dati_tbl)) stop("aes_source = 'dati' but no 'dati' found in environment")
    aes_r   <- aes_from_dati(ref,  dati_tbl, key_col = key_col)
    aes_t   <- aes_from_dati(test, dati_tbl, key_col = key_col)
    col_ref <- rep(aes_r$col, nrow(res))
    pch_ref <- rep(aes_r$pch, nrow(res))
    col_tst <- rep(aes_t$col, nrow(res))
    pch_tst <- rep(aes_t$pch, nrow(res))
    
  } else {  # dati3
    dati3 <- .get_global("dati3")
    if (is.null(dati3)) stop("aes_source = 'dati3' but no 'dati3' object found in the environment")
    need <- c("config", "colN2", "colSma9", "pchN2", "pchSma9")
    if (!all(need %in% names(dati3))) stop("dati3 is missing required columns: ", paste(setdiff(need, names(dati3)), collapse = ", "))
    
    idx     <- match(res$condition, dati3$config)
    col_ref <- as.character(dati3$colN2[idx])
    pch_ref <- as.numeric(dati3$pchN2[idx])
    col_tst <- as.character(dati3$colSma9[idx])
    pch_tst <- as.numeric(dati3$pchSma9[idx])
    
    # fallbacks for any unmatched conditions
    col_ref[is.na(col_ref)] <- "black"
    pch_ref[is.na(pch_ref)] <- 16L
    col_tst[is.na(col_tst)] <- "gray50"
    pch_tst[is.na(pch_tst)] <- 16L
  }
  
  # --- draw ---
  y <- seq_len(nrow(res))
  
  plot(NA, xlim = xlim, ylim = c(nrow(res) + 0.5, 0.5),
       yaxt = "n", xaxt = "n", xlab = "", ylab = "")
  axis(1, at = xticks, labels = xticks, par(mgp = c(3, 0.1, 0)))
  axis(2, at = y,
       labels = condition_labels,
       las = 1, par(mgp = c(3, 0.3, 0)))
  abline(v = seq(0, 100, by = 20), col = "gray92")
  mtext(title_txt, adj = 0.5, line = 0, cex = cex.mtext.legend)
  if (xlab) title(xlab = paste0("% alive (", hour, " h at 37 \u00b0C)"), line = 1.0, xpd = NA)
  
  # arrow: ref -> test
  if (draw_arrows) {
    arrows(res$ref_hat, y + arrow_y_adjust, res$tst_hat, y + arrow_y_adjust,
           code = 2, angle = 25, length = 0.06, col = "dodgerblue1", lwd = 1)
    arrows(res$tst_hat, y + arrow_y_adjust, res$ref_hat, y + arrow_y_adjust,
           code = 2, angle = 25, length = 0.06, col = "dodgerblue1", lwd = 1)
  }
  
  # SE bars
  errbar_h(res$ref_lo, res$ref_hi, y,
           cap = error_bar_heights[1], col = col_ref, lwd = 1, lend = "butt")
  errbar_h(res$tst_lo, res$tst_hi, y,
           cap = error_bar_heights[2], col = col_tst, lwd = 2, lend = "butt")
  
  # points
  points(res$ref_hat, y, pch = pch_ref, col = col_ref, bg = col_ref, cex = 1.0)
  points(res$tst_hat, y, pch = pch_tst, col = col_tst, bg = col_tst, cex = 1.0)
  
  invisible(res)
}

# plot_raster ---- 
plot_raster <- function(path, add = FALSE) {
  ext <- tolower(tools::file_ext(path))
  
  img <- switch(
    ext,
    jpg  = { if (!requireNamespace("jpeg", quietly = TRUE)) stop("Need package 'jpeg'");
      jpeg::readJPEG(path, native = TRUE) },
    jpeg = { if (!requireNamespace("jpeg", quietly = TRUE)) stop("Need package 'jpeg'");
      jpeg::readJPEG(path, native = TRUE) },
    png  = { if (!requireNamespace("png",  quietly = TRUE)) stop("Need package 'png'");
      png::readPNG(path,  native = TRUE) },
    stop("Unsupported image extension: ", ext)
  )
  
  res <- dim(img)[2:1]
  if (!add) {
    plot(1, 1, xlim = c(1, res[1]), ylim = c(1, res[2]),
         asp = 1, type = "n", xaxs = "i", yaxs = "i",
         xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n")
  }
  rasterImage(img, 1, 1, res[1], res[2])
}

# Optional backwards-compatible wrappers:
plot_jpeg <- function(path, add = FALSE) plot_raster(path, add = add)
plot_png  <- function(path, add = FALSE) plot_raster(path, add = add)

# draw_empty_canvas ----
draw_empty_canvas <- function(title = "", parmar = c(0, 0, 0, 0), line = -0.8) {

  plot(0:1, 0:1, type = "n", xlab = "", ylab = "",
       axes = FALSE, xaxs = "i", yaxs = "i")
  
  if (nzchar(title)) {
    title(main = title, line = line, xpd = NA)
  }
}

# draw_cell_and_nucleus ----
draw_cell_and_nucleus <- function(cex_text = 1) {
  # receiving cell (minimal outline)
  rect(0.02, 0.21, 0.98, 0.73, border = "black", lwd = 1, col = "gray96", xpd = NA)
  text(0.06, 0.69, "receiving\ncell", adj = c(0, 1), cex = cex_text, xpd = NA)
  
  # nucleus (inner box)
  rect(0.08, 0.23, 0.92, 0.53, border = "black", lwd = 1, col = "gray90", xpd = NA)
  text(0.12, 0.49, "nucleus", adj = c(0, 1), cex = cex_text, xpd = NA)
}

# draw_nodes ----
draw_nodes <- function(nodes,
                       box_w        = 0.45,
                       box_h        = 0.08,
                       col_normal   = "steelblue3",
                       col_special  = "cyan1",
                       special      = character(0),
                       special1     = character(0),
                       special2     = character(0),
                       col_special1  = "cyan1",
                       col_special2  = "cyan1",
                       txt_special  = "black",
                       cex_text     = 0.9,
                       text_vert_frac = 0.7,
                       text_shift     = 0,
                       text_col_default = "white",
                       text_col_nobox   = "black",
                       italicize        = "word",
                       patterns         = c("iw", "ldh", "-"),
                       adj = 0.5, ...) {
  
  if (!"type" %in% names(nodes)) nodes$type <- "protein"
  
  for (i in seq_len(nrow(nodes))) {
    x    <- nodes$x[i]
    y    <- nodes$y[i]
    lab  <- nodes$label[i]
    name <- nodes$name[i]
    type <- nodes$type[i]
    
    # defaults
    fill_col   <- col_normal
    border_col <- "black"
    text_col   <- text_col_default
    
    if (name %in% special) fill_col <- col_special
    if (type %in% special) fill_col <- col_special
    if (name %in% special) text_col <- txt_special
    if (type %in% special) text_col <- txt_special
    
    if (type %in% special1) fill_col <- col_special1
    if (type %in% special2) fill_col <- col_special2
    if (type %in% c(special1, special2)) text_col <- txt_special
    
    if (type == "output") {
      fill_col   <- "white"
      border_col <- "black"
      text_col   <- "black"
    }
    
    # compute box coords (even if we don’t draw them)
    x1 <- x - box_w/2; x2 <- x + box_w/2
    y1 <- y - box_h/2; y2 <- y + box_h/2
    
    # --- draw rectangle unless type says "nothing" ---
    if (type != "nothing") {
      rect(x1, y1, x2, y2,
           col = fill_col, border = border_col,
           lwd = 1.5, xpd = NA)
    } else {
      # choose a visible text color when there is no box
      text_col <- text_col_nobox
    }
    
    # ---- multiline label (always drawn) ----
    lines <- strsplit(lab, "\n")[[1]]
    nline <- length(lines)
    
    if (nline == 1) {
      line_y <- y
    } else {
      inner_h <- box_h * text_vert_frac
      top_y   <- y + inner_h/2
      bot_y   <- y - inner_h/2 + text_shift
      line_y  <- seq(top_y, bot_y, length.out = nline)
    }
    
    for (j in seq_along(lines)) {
      text_ital(x, line_y[j], txt = lines[j], italicize = italicize, patterns = patterns,
                cex = cex_text, col = text_col, xpd = NA, adj = adj)
    }
  }
}

# box_edge_point ----
box_edge_point <- function(xc, yc, xt, yt, box_w, box_h, gap = 0.02) {
  dx <- xt - xc
  dy <- yt - yc
  if (dx == 0 && dy == 0) return(c(xc, yc))
  s  <- max(abs(dx) / (box_w/2), abs(dy) / (box_h/2))
  x  <- xc + dx / s
  y  <- yc + dy / s
  u  <- sqrt(dx^2 + dy^2)
  ux <- dx / u; uy <- dy / u
  c(x + ux * gap, y + uy * gap)
}


# node_xy ----
node_xy <- function(nodes, name) {
  i <- match(name, nodes$name)
  c(nodes$x[i], nodes$y[i])
}

# draw_arrows ----
draw_arrows <- function(nodes,
                        arrows,
                        box_w        = 0.45,  
                        box_h        = 0.08,
                        gap          = 0.03,
                        direction    = c("vertical", "horizontal"),  # NEW
                        cex_label    = 0.9,
                        label_h_offset = 0, label_v_offset = 0, label_adjust = 0, arrow_color = "black",
                        lwd          = 1.5,
                        arrow_length = 0.06,
                        tbar_half    = 0.02, ...)
{
  direction <- match.arg(direction)
  col <- arrow_color
  
  # --- resolve optional columns once, before the loop ---
  n          <- nrow(arrows)
  labs       <- if ("label"          %in% names(arrows)) as.character(arrows$label)                      else rep("",             n)
  types      <- if ("type"           %in% names(arrows)) as.character(arrows$type)                       else rep("arrow",        n)
  directions <- if ("direction"      %in% names(arrows)) as.character(arrows$direction)                  else rep(direction,      n)
  col_vec    <- if ("arrow_color"    %in% names(arrows)) as.character(arrows$arrow_color)                else rep(arrow_color,    n)
  h_offsets  <- if ("label_h_offset" %in% names(arrows)) as.numeric(as.character(arrows$label_h_offset)) else rep(label_h_offset, n)
  v_offsets  <- if ("label_v_offset" %in% names(arrows)) as.numeric(as.character(arrows$label_v_offset)) else rep(label_v_offset, n)
  l_adjusts  <- if ("label_adjust"   %in% names(arrows)) as.numeric(as.character(arrows$label_adjust))   else rep(label_adjust,   n)
  
  for (i in seq_len(nrow(arrows))) {
    from <- arrows$from[i]
    to   <- arrows$to[i]
    
    lab       <- labs[i]
    type      <- types[i]
    col       <- if (nzchar(col_vec[i])) col_vec[i] else arrow_color
    h_offset  <- h_offsets[i]
    v_offset  <- v_offsets[i]
    l_adjust  <- l_adjusts[i]
    direction <- if (directions[i] %in% c("vertical","horizontal")) directions[i] else direction
    
    x1 <- nodes$x[nodes$name == from]
    y1 <- nodes$y[nodes$name == from]
    x2 <- nodes$x[nodes$name == to]
    y2 <- nodes$y[nodes$name == to]
    
    if (length(x1) != 1L || length(x2) != 1L) next
    
    dx <- x2 - x1
    dy <- y2 - y1
    
    is_h <- switch(
      direction,
      horizontal = TRUE,
      vertical   = FALSE
    )
    
    # direction signs (avoid 0 -> 0, which would collapse offsets)
    sdx <- if (dx >= 0)  1 else -1
    sdy <- if (dy >= 0)  1 else -1
    
    # Compute start/end points that stop at the box edges.
    # For mostly-horizontal edges: trim by box_w; for mostly-vertical: trim by box_h.
    if (is_h) {
      x_start <- x1 + sdx * (box_w/2 - gap)
      x_end   <- x2 - sdx * (box_w/2 - gap)
      y_start <- y1
      y_end   <- y2
    } else {
      x_start <- x1
      x_end   <- x2
      y_start <- y1 + sdy * (box_h/2 - gap)
      y_end   <- y2 - sdy * (box_h/2 - gap)
    }
    
    # Draw arrow vs inhibitory T-bar
    if (type == "inhib" || type == "inhibit") {
      segments(x_start, y_start, x_end, y_end, lwd = lwd, xpd = NA, col = col)
      if (is_h) {
        # T-bar vertical at target end
        segments(x_end, y_end - tbar_half, x_end, y_end + tbar_half, lwd = lwd, xpd = NA, col = col)
      } else {
        # T-bar horizontal at target end
        segments(x_end - tbar_half, y_end, x_end + tbar_half, y_end, lwd = lwd, xpd = NA, col = col)
      }
    } else if (type == "dotarrow") {
      len <- sqrt((x_end - x_start)^2 + (y_end - y_start)^2)
      if (len < 1e-10) next
      # draw dotted body
      segments(x_start, y_start, x_end, y_end,
               lty = 3, lwd = lwd, xpd = NA, col = col)
      # draw solid arrowhead only — step back one arrow-length along the direction vector
      len  <- sqrt((x_end - x_start)^2 + (y_end - y_start)^2)
      ux   <- (x_end - x_start) / len
      uy   <- (y_end - y_start) / len
      arrows(x_end - ux * arrow_length, y_end - uy * arrow_length,
             x_end, y_end,
             length = arrow_length, lwd = lwd, lty = 1, xpd = NA, col = col)
    } else {
      arrows(x_start, y_start, x_end, y_end,
             length = arrow_length, lwd = lwd, xpd = NA, col = col)
    }
    
    # Label placement
    if (nzchar(lab)) {
      xm <- ((x_start + x_end) / 2) + h_offset
      ym <- ((y_start + y_end) / 2) + v_offset
      text_ital(xm, ym, txt = lab, italicize = "word",
                cex = cex_label, adj = l_adjust, xpd = NA, col = col)
    }
  }
}

# draw_one_arrow ----
draw_one_arrow <- function(nodes, from, to,
                           box_w = 0.45, box_h = 0.08, gap = 0.02,
                           offset = 0, lwd = 1.5, arrow_length = 0.06,
                           col = "black", lty = 1) {
  a <- node_xy(nodes, from)
  b <- node_xy(nodes, to)
  
  s <- box_edge_point(a[1], a[2], b[1], b[2], box_w, box_h, gap)
  e <- box_edge_point(b[1], b[2], a[1], a[2], box_w, box_h, gap)
  
  # normal for lateral offset
  dx <- e[1] - s[1]; dy <- e[2] - s[2]
  u  <- sqrt(dx^2 + dy^2)
  nx <- -dy / u; ny <- dx / u
  
  s2 <- s + offset * c(nx, ny)
  e2 <- e + offset * c(nx, ny)
  
  arrows(s2[1], s2[2], e2[1], e2[2], lwd = lwd, length = arrow_length, col = col, lty = lty, xpd = NA)
}
# fig_label ----
fig_label <- function(text, region="figure", pos="topleft", cex=NULL, ...) {  # does not work with log-scale plots
  
  region <- match.arg(region, c("figure", "plot", "device"))
  pos <- match.arg(pos, c("topleft", "top", "topright", 
                          "left", "center", "right", 
                          "bottomleft", "bottom", "bottomright"))
  
  if(region %in% c("figure", "device")) {
    ds <- dev.size("in")
    # xy coordinates of device corners in user coordinates
    x <- grconvertX(c(0, ds[1]), from="in", to="user") # tried to="npc" without much success
    y <- grconvertY(c(0, ds[2]), from="in", to="user")
    
    # fragment of the device we use to plot
    if(region == "figure") {
      # account for the fragment of the device that 
      # the figure is using
      fig <- par("fig")
      dx <- (x[2] - x[1])
      dy <- (y[2] - y[1])
      x <- x[1] + dx * fig[1:2]
      y <- y[1] + dy * fig[3:4]
    } 
  }
  
  # much simpler if in plotting region
  if(region == "plot") {
    u <- par("usr")
    x <- u[1:2]
    y <- u[3:4]
  }
  
  sw <- strwidth(text, cex=cex) * 60/100
  sh <- strheight(text, cex=cex) * 60/100
  
  x1 <- switch(pos,
               topleft     =x[1] + sw, 
               left        =x[1] + sw,
               bottomleft  =x[1] + sw,
               top         =(x[1] + x[2])/2,
               center      =(x[1] + x[2])/2,
               bottom      =(x[1] + x[2])/2,
               topright    =x[2] - sw,
               right       =x[2] - sw,
               bottomright =x[2] - sw)
  
  y1 <- switch(pos,
               topleft     =y[2] - sh,
               top         =y[2] - sh,
               topright    =y[2] - sh,
               left        =(y[1] + y[2])/2,
               center      =(y[1] + y[2])/2,
               right       =(y[1] + y[2])/2,
               bottomleft  =y[1] + sh,
               bottom      =y[1] + sh,
               bottomright =y[1] + sh)
  
  old.par <- par(xpd=NA)
  on.exit(par(old.par))
  
  text(x1, y1, text, cex=cex, ...)
  return(invisible(c(x,y)))
}
# auc_trapz ----
auc_trapz <- function(t, y) {
  sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
}
# auc_norm_from_means ----
auc_norm_from_means <- function(dt, genotype, hours_keep, category_col = "genotype") {
  sub <- dt[dt[[category_col]] == genotype & dt$hours %in% hours_keep, , drop = FALSE]
  if (nrow(sub) == 0L) return(NA_real_)
  p <- if ("survival" %in% names(sub)) sub$survival else sub$alive / (sub$alive + sub$dead)
  m <- tapply(p, sub$hours, mean, na.rm = TRUE)
  
  t <- as.numeric(names(m))
  o <- order(t)
  t <- t[o]
  y <- as.numeric(m)[o] * 100
  
  auc_trapz(t, y) / (max(t) - min(t))  # normalized AUC = average % alive
}
# auc_norm_boot ----
auc_norm_boot <- function(dt, genotype, hours_keep, B = 2000, seed = 1, category_col = "genotype") {
  set.seed(seed)
  sub <- dt[dt[[category_col]] == genotype & dt$hours %in% hours_keep, , drop = FALSE]
  sub$p <- if ("survival" %in% names(sub)) sub$survival else sub$alive / (sub$alive + sub$dead)
  
  hrs <- sort(unique(sub$hours))
  hrs <- hrs[hrs %in% hours_keep]
  out <- numeric(B)
  
  for (b in seq_len(B)) {
    m <- numeric(length(hrs))
    for (i in seq_along(hrs)) {
      v <- sub$p[sub$hours == hrs[i]]
      v <- v[is.finite(v)]
      m[i] <- mean(sample(v, replace = TRUE), na.rm = TRUE)
    }
    out[b] <- auc_trapz(hrs, m * 100) / (max(hrs) - min(hrs))
  }
  out
}

# AUC helpers assumed present: auc_norm_from_means(), auc_norm_boot() (and auc_trapz)
# auc_one ----
auc_one <- function(dt, geno, hours_keep, B = 2000, seed = 1, category_col = "genotype") {
  hat  <- auc_norm_from_means(dt, geno, hours_keep, category_col = category_col)
  boot <- auc_norm_boot(dt, geno, hours_keep, B = B, seed = seed, category_col = category_col)
  ci   <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)
  c(hat = hat, lo = ci[1], hi = ci[2])
}

# aes_from_dati ----
aes_from_dati <- function(groups, dati, key_col = "genotype") {
  key <- as.character(dati[[key_col]])
  col <- dati$color[ match(groups, key) ]
  pch <- dati$pchset[match(groups, key) ]  # <- your correct pch column
  if (anyNA(col)) col[is.na(col)] <- "black"
  if (anyNA(pch)) pch[is.na(pch)] <- 16
  list(col = col, pch = pch, groups = groups)
}
# errbar_h ----
errbar_h <- function(x0, x1, y, cap = 0.12, ...) {
  segments(x0, y, x1, y, ...)
  segments(x0, y - cap, x0, y + cap, ...)
  segments(x1, y - cap, x1, y + cap, ...)
}
# plot_auc_pairs ----
plot_auc_pairs <- function(dt_all, pairs, partners,
                           hours_keep,
                           category_col = "genotype",
                           aes_source   = c("dati", "dati3"),
                           colorset_ref = NULL,
                           colorset_dbl = NULL,
                           pchset_ref   = NULL,
                           pchset_dbl   = NULL,
                           xlim = c(0, 100), xticks = c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100),
                           ci = c("none", "double", "both"),
                           B = 2000, seed_base = 100,
                           arrow_y_adjust = 0,
                           pair_offset  = 0,       # ref shifts by -pair_offset, dbl by +pair_offset along y
                           aes_key_col  = NULL,    # defaults to category_col; set to "genotype" when category_col = "bacteria" etc.
                           title_txt = "",
                           xlab = TRUE, xlab_pos = 1, ylab = TRUE, cex.mtext.legend = 0.9,
                           error_bar_heights = c(0.10, 0.14),
                           bg_ref = NULL,   # bg fill for ref points; NULL = same as col_ref
                           bg_dbl = NULL) { # bg fill for dbl points; NULL = same as col_dbl
  ci <- match.arg(ci)
  stopifnot(nrow(pairs) == length(partners))
  
  partners_raw <- partners
  if (is.expression(partners_raw) || is.list(partners_raw)) {
    partners <- as.character(seq_along(partners))
  }
  res <- data.frame(partner = partners,
                    ref = pairs$ref,
                    dbl = pairs$dbl,
                    ref_hat = NA_real_, ref_lo = NA_real_, ref_hi = NA_real_,
                    dbl_hat = NA_real_, dbl_lo = NA_real_, dbl_hi = NA_real_,
                    stringsAsFactors = FALSE)
  
  for (i in seq_len(nrow(res))) {
    rr <- auc_one(dt_all, res$ref[i], hours_keep, B = B, seed = seed_base + i,
                  category_col = category_col)
    dd <- auc_one(dt_all, res$dbl[i], hours_keep, B = B, seed = seed_base + 100 + i,
                  category_col = category_col)
    res[i, c("ref_hat","ref_lo","ref_hi")] <- rr
    res[i, c("dbl_hat","dbl_lo","dbl_hi")] <- dd
  }
  
  # --- aesthetics ---
  aes_source <- match.arg(aes_source)
  
  if (is.null(aes_key_col)) aes_key_col <- category_col
  
  .derive_aes_val <- function(g) {
    if (aes_key_col == category_col) return(g)
    rows <- dt_all[dt_all[[category_col]] == g, , drop = FALSE]
    vals <- unique(as.character(rows[[aes_key_col]]))
    if (length(vals) > 1L) warning("multiple '", aes_key_col, "' for '", g, "'; using first")
    if (length(vals) == 0L) return(g)
    vals[1]
  }
  aes_ref <- vapply(res$ref, .derive_aes_val, character(1))
  aes_dbl <- vapply(res$dbl, .derive_aes_val, character(1))
  
  manual_ref <- !is.null(colorset_ref) || !is.null(pchset_ref)
  manual_dbl <- !is.null(colorset_dbl) || !is.null(pchset_dbl)
  
  if (manual_ref || manual_dbl) {
    col_ref <- if (!is.null(colorset_ref)) rep(colorset_ref, length.out = nrow(res)) else rep("black",  nrow(res))
    pch_ref <- if (!is.null(pchset_ref))   rep(pchset_ref,   length.out = nrow(res)) else rep(16L,      nrow(res))
    col_dbl <- if (!is.null(colorset_dbl)) rep(colorset_dbl, length.out = nrow(res)) else rep("gray50", nrow(res))
    pch_dbl <- if (!is.null(pchset_dbl))   rep(pchset_dbl,   length.out = nrow(res)) else rep(16L,      nrow(res))
    
  } else if (aes_source == "dati") {
    dati_tbl <- .get_global("dati")
    if (is.null(dati_tbl)) stop("aes_source = 'dati' but no 'dati' found in environment")
    all_aes <- aes_from_dati(unique(c(aes_ref, aes_dbl)), dati_tbl, key_col = aes_key_col)
    col_ref <- all_aes$col[match(aes_ref, all_aes$groups)]
    pch_ref <- all_aes$pch[match(aes_ref, all_aes$groups)]
    col_dbl <- all_aes$col[match(aes_dbl, all_aes$groups)]
    pch_dbl <- all_aes$pch[match(aes_dbl, all_aes$groups)]
    
  } else {  # dati3
    dati3_tbl <- .get_global("dati3")
    if (is.null(dati3_tbl)) stop("aes_source = 'dati3' but no 'dati3' found in environment")
    need <- c("config", "colN2", "colSma9", "pchN2", "pchSma9")
    if (!all(need %in% names(dati3_tbl)))
      stop("dati3 missing columns: ", paste(setdiff(need, names(dati3_tbl)), collapse = ", "))
    idx     <- match(res$ref, dati3_tbl$config)
    col_ref <- as.character(dati3_tbl$colN2[idx]);   col_ref[is.na(col_ref)] <- "black"
    pch_ref <- as.numeric(dati3_tbl$pchN2[idx]);     pch_ref[is.na(pch_ref)] <- 16L
    idx     <- match(res$dbl, dati3_tbl$config)
    col_dbl <- as.character(dati3_tbl$colSma9[idx]); col_dbl[is.na(col_dbl)] <- "gray50"
    pch_dbl <- as.numeric(dati3_tbl$pchSma9[idx]);   pch_dbl[is.na(pch_dbl)] <- 16L
  }
  
  # --- draw ---
  y <- seq_len(nrow(res))
  
  plot(NA, xlim = xlim, ylim = c(nrow(res) + 0.5, 0.5),
       yaxt = "n", xaxt = "n", xlab = "", ylab = "")
  axis(1, at = xticks, labels = xticks, mgp = c(3, 0.1, 0))
  if (ylab) {
    if (is.expression(partners_raw) || is.list(partners_raw)) {
      axis(2, at = y, labels = partners_raw, las = 1, mgp = c(3, 0.3, 0))
    } else if (category_col == "genotype") {
      #axis(2, at = y,
      #     labels = as.expression(lapply(res$partner, \(g) substitute(italic(x), list(x = g)))),
      #     las = 1, par(mgp = c(3, 0.3, 0)))
      axis_ital(2, at = y, labels = res$partner, las = 1, mgp = c(3, 0.3, 0), patterns = "-")
    } else {
      axis(2, at = y, labels = res$partner, las = 1, mgp = c(3, 0.3, 0))
    }
  }
 
  abline(v = seq(0, 100, by = 20), col = "gray92")
  mtext(title_txt, adj = 0.5, line = 0, cex = cex.mtext.legend)
  if (xlab) mtext("AUCnorm (% alive 2 — 3.5 h)", side = 1, line = 1.0, cex = cex.text, xpd = NA, adj = xlab_pos)
  
  y_ref <- y - pair_offset
  y_dbl <- y + pair_offset
  
  draw_arrow <- !is.na(res$ref_hat) & !is.na(res$dbl_hat)
  if (any(draw_arrow)) {
    arrows(res$ref_hat[draw_arrow], (y + arrow_y_adjust)[draw_arrow],
           res$dbl_hat[draw_arrow], (y + arrow_y_adjust)[draw_arrow],
           code = 2, angle = 25, length = 0.06, col = "gray45", lwd = 1.2)
  }
  
  if (ci %in% c("both"))
    errbar_h(res$ref_lo, res$ref_hi, y_ref, cap = error_bar_heights[1], col = col_ref, lwd = 1,   lend = "butt")
  if (ci %in% c("both", "double"))
    errbar_h(res$dbl_lo, res$dbl_hi, y_dbl, cap = error_bar_heights[2], col = col_dbl, lwd = 2, lend = "butt")
  
  bg_ref_final <- if (!is.null(bg_ref)) rep(bg_ref, length.out = nrow(res)) else col_ref
  bg_dbl_final <- if (!is.null(bg_dbl)) rep(bg_dbl, length.out = nrow(res)) else col_dbl
  points(res$ref_hat, y_ref, pch = pch_ref, col = col_ref, bg = bg_ref_final, cex = 1.0)
  points(res$dbl_hat, y_dbl, pch = pch_dbl, col = col_dbl, bg = bg_dbl_final, cex = 1.0)
  
  invisible(res)
}
# plot_auc_single ----
plot_auc_single <- function(dt_all, genotypes, labels,
                            hours_keep = c(2, 2.5, 3, 3.5), 
                            category_col = "genotype",  
                            aes_key_col  = NULL,          # defaults to category_col when NULL
                            aes_source = c("dati", "dati3"),
                            colorset = NULL,    
                            pchset   = NULL,    
                            xlim = c(0, 100), xticks = c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100),
                            ci = c("none", "bar"),
                            B = 2000, seed_base = 100,
                            xlab = TRUE, xlab_pos = 1, ylab = TRUE, cex.mtext.legend = 0.9,
                            title_txt = "",
                            error_bar_height = 0.12,
                            plain_labels = "wild type") {
  ci <- match.arg(ci)
  stopifnot(length(genotypes) == length(labels))
  
  labels_raw <- labels
  if (is.expression(labels_raw) || is.list(labels_raw)) {
    labels <- as.character(seq_along(genotypes))   # placeholder strings for res
  }
  
  res <- data.frame(genotype = genotypes,
                    label    = labels,
                    hat = NA_real_, lo = NA_real_, hi = NA_real_,
                    stringsAsFactors = FALSE)
  
  for (i in seq_len(nrow(res))) {
    r <- auc_one(dt_all, res$genotype[i], hours_keep, B = B, seed = seed_base + i,
                 category_col = category_col)
    res[i, c("hat", "lo", "hi")] <- r
  }
  
  aes_source <- match.arg(aes_source)
  if (is.null(aes_key_col)) aes_key_col <- category_col
  
  # Derive the aesthetic lookup values (may differ from genotypes when
  # category_col != aes_key_col, e.g. grouping by config but colouring by genotype)
  if (aes_key_col == category_col) {
    aes_values <- genotypes
  } else {
    aes_values <- vapply(genotypes, function(g) {
      rows <- dt_all[dt_all[[category_col]] == g, , drop = FALSE]
      vals <- unique(as.character(rows[[aes_key_col]]))
      if (length(vals) > 1L)
        warning("multiple '", aes_key_col, "' values for ", category_col,
                " = '", g, "'; using first: ", vals[1])
      if (length(vals) == 0L) return(g)
      vals[1]
    }, character(1))
  }
  
  if (!is.null(colorset) || !is.null(pchset)) {
    # manual override: recycle to length of genotypes
    cols <- if (!is.null(colorset)) rep(colorset, length.out = nrow(res)) else rep("black",  nrow(res))
    pchs <- if (!is.null(pchset))   rep(pchset,   length.out = nrow(res)) else rep(16L,      nrow(res))
    
  } else if (aes_source == "dati") {
    dati_tbl <- .get_global("dati")
    if (is.null(dati_tbl)) stop("aes_source = 'dati' but no 'dati' found in environment")
    aes  <- aes_from_dati(aes_values, dati_tbl, key_col = aes_key_col)
    cols <- aes$col[match(aes_values, aes$groups)]
    pchs <- aes$pch[match(aes_values, aes$groups)]
    
  } else {
    dati3_tbl <- .get_global("dati3")
    if (is.null(dati3_tbl)) stop("aes_source = 'dati3' but no 'dati3' found in environment")
    need <- c("config", "colN2", "colSma9", "pchN2", "pchSma9")
    if (!all(need %in% names(dati3_tbl)))
      stop("dati3 missing columns: ", paste(setdiff(need, names(dati3_tbl)), collapse = ", "))
    
    cols <- character(nrow(res))
    pchs <- integer(nrow(res))
    for (i in seq_len(nrow(res))) {
      rows    <- dt_all[dt_all[[category_col]] == res$genotype[i], , drop = FALSE]
      strains <- if ("strain" %in% names(rows)) unique(as.character(rows$strain)) else character(0)
      use_N2  <- "N2" %in% strains
      j       <- match(res$genotype[i], dati3_tbl$config)
      if (is.na(j)) {
        warning("'", res$genotype[i], "' not found in dati3$config; using fallback")
        cols[i] <- "gray50"; pchs[i] <- 16L; next
      }
      cols[i] <- as.character(if (use_N2) dati3_tbl$colN2[j]  else dati3_tbl$colSma9[j])
      pchs[i] <- as.integer( if (use_N2) dati3_tbl$pchN2[j]   else dati3_tbl$pchSma9[j])
    }
    cols[is.na(cols) | !nzchar(cols)] <- "gray50"
    pchs[is.na(pchs)]                  <- 16L
  }
  
  #par(mar = c(2.0, 3.4, 1.0, 0.4), las = 1)
  y <- seq_len(nrow(res))
  
  plot(NA, xlim = xlim, ylim = c(nrow(res) + 0.5, 0.5),
       yaxt = "n", xaxt = "n", xlab = "", ylab = "")
  axis(1, at = xticks, labels = xticks, par(mgp = c(3, 0.1, 0)))
  if (ylab) {
    if (is.expression(labels_raw) || is.list(labels_raw)) {
      axis(2, at = y, labels = labels_raw, las = 1, par(mgp = c(3, 0.3, 0)))
    } else if (category_col == "genotype") {
      axis(2, at = y,
           labels = as.expression(lapply(res$label, \(g) {
             if (g %in% plain_labels) g else substitute(italic(x), list(x = g))
           })),
           las = 1, par(mgp = c(3, 0.3, 0)))
    } else {
      axis(2, at = y,
           labels = as.expression(res$label),
           las = 1, par(mgp = c(3, 0.3, 0)))
    }
  }
 
  abline(v = seq(0, 100, by = 20), col = "gray92")
  mtext(title_txt, adj = 0.5, line = 0, cex = cex.mtext.legend)
  if (xlab) {
    mtext("AUCnorm (% alive 2 — 3.5 h)", side = 1, line = 1.0, cex = cex.text, xpd = NA, adj = xlab_pos)
  }
  
  if (ci == "bar") {
    errbar_h(res$lo, res$hi, y, cap = error_bar_height, col = cols, lwd = 1.5, lend = "butt")
  }
  
  points(res$hat, y, pch = pchs, col = cols, bg = cols, cex = 1.0)
  
  invisible(res)
}
# rbind_safe ----
rbind_safe <- function(...) {
  dfs  <- list(...)
  cols <- unique(unlist(lapply(dfs, names)))
  dfs  <- lapply(dfs, function(df) {
    missing <- setdiff(cols, names(df))
    if (length(missing)) {
      df[missing] <- NA
    }
    df[cols]   # enforce consistent column order
  })
  do.call(rbind, dfs)
}
# plot_go_breadth ---- 
plot_go_breadth <- function(
    full_tbls,
    contrast_names  = names(full_tbls),
    contrast_labels = gsub("_", " ", contrast_names),
    group_at        = c(2, 4),
    group_labels    = c("genotype effect", "heat effect", "interaction"),
    legend_position = "topright",
    legend_inset    = c(0.01, 0.01),
    fdr_cut         = 0.05,
    col_up          = "#d73027",
    col_dn          = "#4575b4",
    col_up_alpha    = 0.72,
    col_dn_alpha    = 0.72,
    show_n          = TRUE,
    show_total_n    = TRUE,
    y_pct           = TRUE,
    ylim            = NULL,
    bar_width       = 0.7,
    gap_width       = 0.6,
    cex.text        = 0.85,
    cex.label       = 0.75,
    par.mar         = c(1, 3.5, 2, 0.8),
    main            = "GO:BP pathway breadth across contrasts",
    fig_label_str   = NULL
) {
  
  ## ---- 1. Compute per-contrast counts --------------------------------
  nb <- length(contrast_names)
  n_up    <- numeric(nb)
  n_dn    <- numeric(nb)
  n_total <- numeric(nb)
  
  for (i in seq_len(nb)) {
    df  <- full_tbls[[ contrast_names[i] ]]
    ok  <- is.finite(df$NES) & is.finite(df$padj)
    sig <- ok & df$padj < fdr_cut
    n_total[i] <- sum(ok)
    n_up[i]    <- sum(sig & df$NES > 0)
    n_dn[i]    <- sum(sig & df$NES < 0)
  }
  
  scale  <- if (y_pct) 100 else 1
  pct_up <- n_up / n_total * scale
  pct_dn <- n_dn / n_total * scale
  
  ## ---- 2. Bar x-positions (with inter-group gaps) --------------------
  x_pos    <- numeric(nb)
  x_pos[1] <- 1
  if (nb > 1) {
    for (i in 2:nb) {
      extra    <- if ((i - 1) %in% group_at) gap_width else 0
      x_pos[i] <- x_pos[i - 1] + 1 + extra
    }
  }
  
  ## ---- 3. y-axis limits ----------------------------------------------
  max_val <- max(c(pct_up, pct_dn), na.rm = TRUE)
  if (!is.finite(max_val) || max_val == 0) max_val <- if (y_pct) 10 else 0.10
  if (is.null(ylim))
    ylim <- c(0, max_val * 1.25)   # headroom for n= labels and group labels
  
  ## ---- 4. Colours ----------------------------------------------------
  fill_up <- grDevices::adjustcolor(col_up, alpha.f = col_up_alpha)
  fill_dn <- grDevices::adjustcolor(col_dn, alpha.f = col_dn_alpha)
  
  ## ---- 5. Plot area --------------------------------------------------
  old_par <- par(mar = par.mar)
  on.exit(par(old_par), add = TRUE)
  
  x_range <- c(min(x_pos) - 0.8, max(x_pos) + 0.8)
  
  plot(NA, xlim = x_range, ylim = ylim,
       xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       xaxs = "i", yaxs = "i", bty = "n")
  
  ## light horizontal grid
  y_grid <- pretty(ylim, n = 6)
  y_grid <- y_grid[y_grid >= 0 & y_grid <= ylim[2]]
  abline(h = y_grid, col = "grey90", lwd = 0.6)
  abline(h = 0,      col = "grey60", lwd = 0.8)
  
  ## ---- 6. Bars -------------------------------------------------------
  hw <- bar_width / 2   # half-bar width
  
  for (i in seq_len(nb)) {
    xc <- x_pos[i]
    
    ## down bar — left half
    if (is.finite(pct_dn[i]) && pct_dn[i] > 0) {
      rect(xc - hw, 0, xc,       pct_dn[i],
           col = fill_dn, border = col_dn, lwd = 0.5)
    }
    
    ## up bar — right half
    if (is.finite(pct_up[i]) && pct_up[i] > 0) {
      rect(xc,       0, xc + hw, pct_up[i],
           col = fill_up, border = col_up, lwd = 0.5)
    }
    
    ## n= annotation: separate counts above each half-bar, coloured to match
    if (isTRUE(show_n)) {
      if (pct_dn[i] > 0)
        text(xc - hw/2, pct_dn[i] + diff(ylim) * 0.022,
             labels = paste0("n=", n_dn[i]),
             cex = cex.label * 0.9, adj = c(0.5, 0), col = col_dn)
      if (pct_up[i] > 0)
        text(xc + hw/2, pct_up[i] + diff(ylim) * 0.022,
             labels = paste0("n=", n_up[i]),
             cex = cex.label * 0.9, adj = c(0.5, 0), col = col_up)
    }
  }
  
  ## ---- 7. x-axis labels ----------------------------------------------
  ## Two-line labels need las=1 with line offset; use axis() directly.
  ## contrast_labels may contain "\n"; axis() renders them correctly.
  axis_ital(1, at = x_pos, labels = contrast_labels,
            las = 1, tick = TRUE, tcl = -0.15,
            cex.axis = cex.text, mgp = c(3, 0.4, 0))
  
  ## ---- 8. y-axis -----------------------------------------------------
  y_lab <- if (y_pct) "% of tested\nGO:BP terms" else
    "proportion of tested GO:BP terms"
  axis(2, at = y_grid, labels = y_grid,
       las = 1, cex.axis = cex.text,
       mgp = c(3, 0.3, 0), tcl = -0.15)
  title(ylab = y_lab, line = 1.3, cex.lab = cex.text, xpd = NA)
  
  box()
  
  ## ---- 9. Group labels above bars ------------------------------------
  if (!is.null(group_labels) && !is.null(group_at)) {
    starts <- c(1L, group_at + 1L)
    ends   <- c(group_at, nb)
    n_grp  <- length(starts)
    if (length(group_labels) == n_grp) {
      label_y <- ylim[2] * 0.99
      for (g in seq_len(n_grp)) {
        xmid <- mean(x_pos[ starts[g]:ends[g] ])
        text(xmid, label_y,
             labels = group_labels[g],
             cex = cex.label, adj = c(0.5, 1),
             col = "grey20", font = 2, xpd = NA)
      }
      ## thin vertical separators between groups
      if (length(group_at) > 0) {
        for (ga in group_at) {
          x_sep <- (x_pos[ga] + x_pos[ga + 1]) / 2
          abline(v = x_sep, col = "grey80", lwd = 0.6, lty = 2)
        }
      }
    }
  }
  
  ## ---- 10. Main title ------------------------------------------------
  if (!is.null(main) && nzchar(main))
    title(main = main, line = 0.3, cex.main = 0.90, font.main = 2, adj = 0.05)
  
  ## ---- 11. N= subtitle (total tested, shared denominator) ------------
  if (isTRUE(show_total_n)) {
    uniq_n <- unique(n_total)
    n_str  <- if (length(uniq_n) == 1)
      paste0("N = ", uniq_n, " GO:BP terms tested per contrast")
    else
      paste0("N tested: ",
             paste(contrast_names, n_total, sep = "=", collapse = ", "))
    mtext(n_str, side = 3, line = 0.1,
          cex = cex.label * 0.9, col = "grey45", adj = 1)
  }
  
  ## ---- 12. Legend ----------------------------------------------------
  legend(legend_position,
         legend = c(
           paste0("positive NES (FDR < ", fdr_cut, ")"),
           paste0("negative NES (FDR < ", fdr_cut, ")")
         ),
         fill   = c(fill_up, fill_dn),
         border = c(col_up,  col_dn),
         bty = "n", cex = cex.label, xpd = NA,
         inset = legend_inset)
  
  ## ---- 13. Figure label (A/B/C...) -----------------------------------
  if (!is.null(fig_label_str) && exists("fig_label", mode = "function"))
    fig_label(fig_label_str, cex = 1.5, font = 2)
  
  ## ---- Return summary table ------------------------------------------
  invisible(
    data.frame(
      contrast = contrast_names,
      n_tested = n_total,
      n_up     = n_up,
      n_dn     = n_dn,
      pct_up   = pct_up,
      pct_dn   = pct_dn,
      stringsAsFactors = FALSE
    )
  )
}
