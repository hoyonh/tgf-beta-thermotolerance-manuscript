## -----------------------------------------------------------------------
## build_page_matrices_modular()
##
## Module-founder method for selecting heatmap rows in v4_S12_GO.R.
## Mirrors the clustering logic in NES_with_modules_v3_fixed.R but:
##   - scoped to the focal contrast(s) for the current page
##   - reads raw CSV files directly (needs leadingEdge column)
##   - returns same list format as build_page_matrices() so the rest
##     of v4_S12_GO.R is unchanged
##
## Algorithm (per focal contrast):
##   1. Retain terms with padj <= fdr_cut
##   2. Build leading-edge gene incidence matrix
##   3. Connect pairs with Jaccard >= jaccard_thr AND overlap >= min_overlap
##   4. Connected components = modules; founder = lowest padj in module
##   5. Rank modules by founder padj; take top_n founders
##   When multiple focal contrasts: pool founders across contrasts,
##   union-deduplicated, preserving within-contrast rank order.
##
## Inputs
## ------
## gse_full_files  : named character vector of CSV paths (already in scope
##                   from prep_rnaseq_27Jun.R), must include leadingEdge
##                   or core_enrichment column
## full_tbls       : named list of data.frames with cols GO_ID, NES, padj
##                   (already in scope; used for all-5-contrast matrix fill)
## focal           : character vector of contrast names for this page
## top_n           : max founder terms to select per focal contrast
## fdr_cut         : inclusive significance threshold from rnaseq_sig
## jaccard_thr     : Jaccard similarity threshold for edge (default 0.3)
## min_overlap     : minimum shared leading-edge genes for edge (default 3)
## all_contrasts   : all 5 contrast names (for matrix column order)
## -----------------------------------------------------------------------

suppressPackageStartupMessages({
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("Package 'Matrix' required for module clustering.")
  if (!requireNamespace("igraph", quietly = TRUE))
    stop("Package 'igraph' required for module clustering.")
})

## Internal helpers (self-contained; no dependency on prep_rnaseq globals)

.split_genes <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x) || x == "") return(character(0))
  parts <- unlist(strsplit(as.character(x)[1], "[/;,]"))
  unique(trimws(parts[nzchar(trimws(parts))]))
}

.read_gse_with_le <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  find <- function(candidates) {
    cn <- names(df); low <- tolower(cn)
    for (cand in candidates) {
      hit <- which(low == tolower(cand))
      if (length(hit)) return(cn[hit[1]])
    }
    NA_character_
  }
  id_col   <- find(c("GO_ID", "ID", "pathway"))
  desc_col <- find(c("Description", "term", "name"))
  nes_col  <- find(c("NES"))
  padj_col <- find(c("padj", "p.adjust", "qvalue", "FDR"))
  le_col   <- find(c("leadingEdge", "core_enrichment"))
  if (any(is.na(c(id_col, desc_col, nes_col, padj_col, le_col))))
    stop("Missing required columns in: ", path,
         "\nColumns: ", paste(names(df), collapse = ", "))
  out <- data.frame(
    GO_ID       = as.character(df[[id_col]]),
    Description = as.character(df[[desc_col]]),
    NES         = as.numeric(df[[nes_col]]),
    padj        = as.numeric(df[[padj_col]]),
    leadingEdge = as.character(df[[le_col]]),
    stringsAsFactors = FALSE
  )
  out[!duplicated(out$GO_ID), ]
}

.cluster_contrast <- function(df_sig, jaccard_thr, min_overlap) {
  ## df_sig: data.frame with GO_ID, padj, NES, leadingEdge; already filtered to sig
  ## Returns data.frame: GO_ID, cluster_id (1 = best module, ordered by founder padj)
  n <- nrow(df_sig)
  if (n == 0) return(data.frame(GO_ID = character(0), cluster_id = integer(0)))
  
  gene_lists <- lapply(df_sig$leadingEdge, .split_genes)
  
  ## Sparse incidence matrix (genes x terms)
  all_genes <- sort(unique(unlist(gene_lists, use.names = FALSE)))
  if (!length(all_genes)) {
    ## No gene overlap possible — every term is its own singleton module
    return(data.frame(GO_ID = df_sig$GO_ID,
                      cluster_id = seq_len(n),
                      stringsAsFactors = FALSE))
  }
  gene_idx <- setNames(seq_along(all_genes), all_genes)
  ii <- jj <- integer(0)
  for (t in seq_len(n)) {
    g <- unique(gene_lists[[t]])
    g <- g[g %in% all_genes]
    if (!length(g)) next
    ii <- c(ii, unname(gene_idx[g]))
    jj <- c(jj, rep(t, length(g)))
  }
  M <- Matrix::sparseMatrix(i = ii, j = jj, x = 1L,
                            dims = c(length(all_genes), n))
  
  ## Jaccard via cross-product
  inter  <- Matrix::crossprod(M)          # n x n intersection counts
  sizes  <- Matrix::diag(inter)           # set sizes
  inter_u <- Matrix::triu(inter, k = 1)
  s <- Matrix::summary(inter_u)           # i, j, x
  
  edges <- NULL
  if (nrow(s)) {
    s <- s[s$x >= min_overlap, , drop = FALSE]
    if (nrow(s)) {
      union_ij <- sizes[s$i] + sizes[s$j] - s$x
      jac      <- as.numeric(s$x / union_ij)
      keep     <- which(jac >= jaccard_thr)
      if (length(keep)) edges <- cbind(s$i[keep], s$j[keep])
    }
  }
  
  ## Connected components
  g_igraph <- igraph::make_empty_graph(n = n, directed = FALSE)
  if (!is.null(edges) && nrow(edges))
    g_igraph <- igraph::add_edges(g_igraph, as.vector(t(edges)))
  comp_raw <- igraph::components(g_igraph)$membership  # length n
  
  ## Within each component: founder = row with min padj (tie: max |NES|, GO_ID)
  comp_list <- split(seq_len(n), comp_raw)
  comp_founders <- lapply(comp_list, function(idx) {
    sub <- df_sig[idx, , drop = FALSE]
    sub <- sub[order(sub$padj, -abs(sub$NES), sub$GO_ID), ]
    data.frame(founder_padj = sub$padj[1],
               founder_absNES = abs(sub$NES[1]),
               comp_raw = as.integer(names(comp_list)[match(list(idx), comp_list)]),
               stringsAsFactors = FALSE)
  })
  comp_df <- do.call(rbind, comp_founders)
  ## Rank components by founder padj -> cluster_id
  comp_df <- comp_df[order(comp_df$founder_padj, -comp_df$founder_absNES), ]
  comp_df$cluster_id <- seq_len(nrow(comp_df))
  
  ## Map back to individual terms
  comp_raw_to_cluster <- setNames(comp_df$cluster_id, as.character(comp_df$comp_raw))
  data.frame(
    GO_ID      = df_sig$GO_ID,
    cluster_id = as.integer(comp_raw_to_cluster[as.character(comp_raw)]),
    stringsAsFactors = FALSE
  )
}

build_page_matrices_modular <- function(
    gse_full_files,
    full_tbls,
    focal,
    top_n        = 25,
    fdr_cut      = rnaseq_sig$fdr,
    jaccard_thr  = 0.3,
    min_overlap  = 3,
    all_contrasts = names(full_tbls)
) {
  ## ---- 1. Cluster each focal contrast; collect ranked founder GO_IDs ----
  founder_ids_per_contrast <- vector("list", length(focal))
  names(founder_ids_per_contrast) <- focal
  
  for (fc in focal) {
    path   <- gse_full_files[[fc]]
    df_all <- .read_gse_with_le(path)
    
    ## Significant terms, sorted by padj for cluster ranking
    df_sig <- df_all[is_fdr_significant(df_all$padj, fdr_cut), ]
    df_sig <- df_sig[order(df_sig$padj, -abs(df_sig$NES), df_sig$GO_ID), ]
    
    if (nrow(df_sig) == 0) {
      message("No significant terms in ", fc, " at FDR <= ", fdr_cut)
      founder_ids_per_contrast[[fc]] <- character(0)
      next
    }
    
    cl <- .cluster_contrast(df_sig, jaccard_thr, min_overlap)
    df_sig$cluster_id <- cl$cluster_id[match(df_sig$GO_ID, cl$GO_ID)]
    
    ## Top top_n clusters; one founder per cluster
    top_clusters <- seq_len(min(top_n, max(df_sig$cluster_id, na.rm = TRUE)))
    founders <- vapply(top_clusters, function(k) {
      sub <- df_sig[!is.na(df_sig$cluster_id) & df_sig$cluster_id == k, ]
      if (nrow(sub) == 0) return(NA_character_)
      sub <- sub[order(sub$padj, -abs(sub$NES), sub$GO_ID), ]
      sub$GO_ID[1]
    }, character(1))
    founder_ids_per_contrast[[fc]] <- founders[!is.na(founders)]
  }
  
  ## ---- 2. Union across focal contrasts (preserve within-contrast rank order) ----
  row_ids <- character(0)
  for (fc in focal)
    row_ids <- union(row_ids, founder_ids_per_contrast[[fc]])
  
  if (!length(row_ids))
    stop("No founder terms selected for focal contrasts: ",
         paste(focal, collapse = ", "))
  
  ## ---- 3. Build full 5-contrast NES/padj matrices from full_tbls ----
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
  
  ## ---- 4. Display labels (Description), preferring focal contrasts ----
  desc_map <- setNames(rep(NA_character_, length(row_ids)), row_ids)
  for (co in c(focal, all_contrasts)) {
    if (!any(is.na(desc_map))) break
    df  <- full_tbls[[co]]
    idx <- match(row_ids, df$GO_ID)
    hit <- !is.na(idx) & is.na(desc_map)
    desc_map[row_ids[hit]] <- df$Description[idx[hit]]
  }
  display_labels <- ifelse(is.na(desc_map), row_ids, unname(desc_map))
  
  list(NES_mat        = NES_mat,
       padj_mat       = padj_mat,
       row_ids        = row_ids,
       display_labels = display_labels)
}
