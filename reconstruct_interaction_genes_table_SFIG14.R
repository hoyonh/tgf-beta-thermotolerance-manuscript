#!/usr/bin/env Rscript

# Reconstruct the interaction-gene table shown on historical SFig. 14 page 4.
# This script reads existing project inputs but writes outputs only beside itself.

script_directory <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]))))
  }
  normalizePath(getwd())
}

script_dir <- script_directory()
project_dir <- normalizePath(file.path(script_dir, ".."))

input_paths <- list(
  interaction = file.path(
    script_dir, "RNAseq_data", "results_de_shrunk_apeglm_ann",
    "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"
  ),
  heat_n2 = file.path(
    script_dir, "RNAseq_data", "results_de_shrunk_apeglm_ann",
    "DE_N2_heat_vs_control_apeglm.csv"
  ),
  heat_sma9 = file.path(
    script_dir, "RNAseq_data", "results_de_shrunk_apeglm_ann",
    "DE_107_heat_vs_control_apeglm.csv"
  ),
  annotation_master = file.path(
    project_dir, "RNAseq", "GO_CelEsT_supplement_data4",
    "GO_CelEsT_gene_level_master.csv"
  ),
  historical_reference = file.path(project_dir, "interaction_genes_annotated2.csv")
)

missing_inputs <- names(input_paths)[!file.exists(unlist(input_paths))]
if (length(missing_inputs)) {
  stop(
    "Missing required input(s): ",
    paste(sprintf("%s (%s)", missing_inputs, unlist(input_paths[missing_inputs])),
          collapse = "; ")
  )
}

read_de_table <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("WBGene", "Symbol", "log2FoldChange", "padj")
  missing <- setdiff(required, names(d))
  if (length(missing)) {
    stop("Missing column(s) ", paste(missing, collapse = ", "), " in ", path)
  }
  if (anyDuplicated(d$WBGene)) stop("Duplicate WBGene IDs in ", path)
  d
}

interaction <- read_de_table(input_paths$interaction)
heat_n2 <- read_de_table(input_paths$heat_n2)
heat_sma9 <- read_de_table(input_paths$heat_sma9)

# Historical selection criterion. FDR is strict (<); the LFC criterion is
# inclusive (>=). No gene lies exactly on either boundary in these inputs.
fdr_cut <- 0.05
interaction_lfc_cut <- 0.25
selected <- interaction[
  !is.na(interaction$padj) & interaction$padj < fdr_cut &
    !is.na(interaction$log2FoldChange) &
    abs(interaction$log2FoldChange) >= interaction_lfc_cut,
  , drop = FALSE
]
selected <- selected[order(selected$padj, -abs(selected$log2FoldChange)), , drop = FALSE]
selected$interaction_direction <- ifelse(
  selected$log2FoldChange < 0, "negative", "positive"
)

match_lfc <- function(ids, table, label) {
  idx <- match(ids, table$WBGene)
  if (anyNA(idx)) {
    stop("Selected WBGene IDs absent from ", label, ": ",
         paste(ids[is.na(idx)], collapse = ", "))
  }
  table$log2FoldChange[idx]
}

selected$N2_heat_log2FC_apeglm <- match_lfc(selected$WBGene, heat_n2, "N2 heat table")
selected$sma9_heat_log2FC_apeglm <- match_lfc(
  selected$WBGene, heat_sma9, "sma-9 heat table"
)

# Exact historical heat-response classification logic recovered from
# interaction_summary4.R and validated against interaction_label_volcano.csv.
classify_heat_response <- function(n2_lfc, sma9_lfc,
                                   response_threshold = 0.2,
                                   magnitude_tolerance = 0.15) {
  direction_of <- function(x) {
    ifelse(x > response_threshold, "up",
           ifelse(x < -response_threshold, "down", "~0"))
  }
  n2_direction <- direction_of(n2_lfc)
  sma9_direction <- direction_of(sma9_lfc)

  same_sign <- n2_direction == sma9_direction &
    n2_direction %in% c("up", "down")
  reversed <- n2_direction %in% c("up", "down") &
    sma9_direction %in% c("up", "down") &
    n2_direction != sma9_direction
  n2_zero_sma9_up <- n2_direction == "~0" & sma9_direction == "up"
  n2_zero_sma9_down <- n2_direction == "~0" & sma9_direction == "down"
  n2_up_sma9_zero <- n2_direction == "up" & sma9_direction == "~0"
  n2_down_sma9_zero <- n2_direction == "down" & sma9_direction == "~0"

  enhanced <- same_sign &
    abs(sma9_lfc) > abs(n2_lfc) + magnitude_tolerance
  dampened <- same_sign &
    abs(sma9_lfc) < abs(n2_lfc) - magnitude_tolerance
  similar <- same_sign & !(enhanced | dampened)

  relationship_code <- ifelse(
    reversed, "",
    ifelse(
      n2_zero_sma9_up | n2_zero_sma9_down |
        n2_up_sma9_zero | n2_down_sma9_zero, "",
      ifelse(
        similar & n2_direction == "up", "SIM↑",
        ifelse(
          similar & n2_direction == "down", "SIM↓",
          ifelse(
            enhanced, " more",
            ifelse(dampened, " less", "unclassified")
          )
        )
      )
    )
  )

  arrow <- function(x) ifelse(x == "up", "↑", ifelse(x == "down", "↓", "0"))
  historical <- paste0(
    "N2 ", arrow(n2_direction), " — 107 ", arrow(sma9_direction),
    relationship_code
  )

  data.frame(
    N2_response = n2_direction,
    sma9_response = sma9_direction,
    historical_string = historical,
    heat_response = sub("107", "sma-9", historical, fixed = TRUE),
    stringsAsFactors = FALSE
  )
}

heat_class <- classify_heat_response(
  selected$N2_heat_log2FC_apeglm,
  selected$sma9_heat_log2FC_apeglm
)
selected <- cbind(selected, heat_class)

# The historical gene-level master contains the same GO:BP and CelEsT universe
# used by v4_SFIG14_0704.R. Annotation is constant across contrasts, so retain
# one row per WBGene and verify that repeated calls are internally consistent.
annotation <- read.csv(
  input_paths$annotation_master,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
required_annotation <- c("WBGene", "Symbol", "has_GOBP", "in_CelEsT")
missing_annotation <- setdiff(required_annotation, names(annotation))
if (length(missing_annotation)) {
  stop("Annotation master missing column(s): ",
       paste(missing_annotation, collapse = ", "))
}

annotation_consistent <- function(values, ids, field) {
  bad <- vapply(split(values, ids), function(x) length(unique(x[!is.na(x)])) > 1L,
                logical(1))
  if (any(bad)) stop("Inconsistent ", field, " calls for: ",
                     paste(names(bad)[bad], collapse = ", "))
}
annotation_consistent(annotation$has_GOBP, annotation$WBGene, "GO:BP")
annotation_consistent(annotation$in_CelEsT, annotation$WBGene, "CelEsT")
annotation <- annotation[!duplicated(annotation$WBGene), required_annotation]
ann_idx <- match(selected$WBGene, annotation$WBGene)
if (anyNA(ann_idx)) stop("Selected genes missing from annotation master")
selected$GO_BP <- ifelse(annotation$has_GOBP[ann_idx], "Y", "-")
selected$CelEsT <- ifelse(annotation$in_CelEsT[ann_idx], "Y", "-")

# Preserve the historical page layout order: all negative genes first, then all
# positive genes; order within each group is inherited from the FDR/LFC sort.
selected <- rbind(
  selected[selected$interaction_direction == "negative", , drop = FALSE],
  selected[selected$interaction_direction == "positive", , drop = FALSE]
)
row.names(selected) <- NULL

if (sum(selected$interaction_direction == "negative") != 26L ||
    sum(selected$interaction_direction == "positive") != 6L) {
  stop("Historical 26-negative/6-positive interaction-gene counts were not recovered")
}

# Validate against the preserved machine-readable historical table. This is a
# check only; the reconstructed table above is generated from the DE and
# annotation inputs rather than copied from this reference.
historical <- read.csv(
  input_paths$historical_reference,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
historical <- historical[
  !is.na(historical$padj_interact) & historical$padj_interact < fdr_cut &
    abs(historical$lfc_interact) >= interaction_lfc_cut,
  , drop = FALSE
]
historical$interaction_direction <- ifelse(
  historical$lfc_interact < 0, "negative", "positive"
)
historical <- rbind(
  historical[historical$interaction_direction == "negative", , drop = FALSE],
  historical[historical$interaction_direction == "positive", , drop = FALSE]
)
historical_go <- ifelse(is.na(historical$GO_terms_gsego), "-", "Y")

if (!identical(selected$Symbol, historical$Symbol)) {
  stop("Reconstructed gene identities/order differ from the historical table")
}
if (!identical(selected$historical_string, historical$table_string)) {
  stop("Reconstructed heat-response descriptions differ from the historical table")
}
if (!identical(selected$GO_BP, historical_go)) {
  stop("Reconstructed GO:BP membership differs from the historical table")
}

output <- data.frame(
  WBGene = selected$WBGene,
  gene = selected$Symbol,
  interaction_direction = selected$interaction_direction,
  heat_response = selected$heat_response,
  GO_BP = selected$GO_BP,
  interaction_padj = selected$padj,
  interaction_log2FC_apeglm = selected$log2FoldChange,
  N2_heat_log2FC_apeglm = selected$N2_heat_log2FC_apeglm,
  sma9_heat_log2FC_apeglm = selected$sma9_heat_log2FC_apeglm,
  stringsAsFactors = FALSE
)
output_with_celest <- data.frame(
  output[, seq_len(5L), drop = FALSE],
  CelEsT = selected$CelEsT,
  output[, 6L:ncol(output), drop = FALSE],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

write.table(
  output,
  file.path(script_dir, "interaction_genes_table_no_CelEsT.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)
write.table(
  output_with_celest,
  file.path(script_dir, "interaction_genes_table_with_CelEsT.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

draw_standalone_table <- function(data, output_file, include_celest = FALSE) {
  cairo_pdf(output_file, width = 10.5, height = 8.0)
  pdf_device <- dev.cur()
  on.exit({
    open_devices <- dev.list()
    if (!is.null(open_devices) && pdf_device %in% open_devices) {
      dev.off(pdf_device)
    }
  }, add = TRUE)

  par(mar = c(0, 0, 0, 0), family = "sans")
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")

  text(0.04, 0.965, "Interaction genes with differential heat responses",
       adj = c(0, 0.5), font = 2, cex = 1.35)
  subtitle <- if (include_celest) {
    "Archival comparison table including CelEsT membership"
  } else {
    "Manuscript-candidate table (CelEsT omitted)"
  }
  text(0.04, 0.928, subtitle, adj = c(0, 0.5), cex = 0.88, col = "grey30")

  negative <- data[data$interaction_direction == "negative", , drop = FALSE]
  positive <- data[data$interaction_direction == "positive", , drop = FALSE]

  draw_group <- function(d, left, right, top, group_title, group_color) {
    n <- nrow(d)
    header_height <- 0.034
    row_height <- 0.0268
    group_height <- 0.038
    cols <- if (include_celest) {
      c("Gene", "Heat response", "GO:BP", "CelEsT")
    } else {
      c("Gene", "Heat response", "GO:BP")
    }
    widths <- if (include_celest) c(0.22, 0.54, 0.12, 0.12) else c(0.24, 0.60, 0.16)
    x_breaks <- left + c(0, cumsum(widths)) * (right - left)

    rect(left, top - group_height, right, top,
         col = adjustcolor(group_color, alpha.f = 0.13), border = NA)
    text(left + 0.012 * (right - left), top - group_height / 2,
         sprintf("%s (n = %d)", group_title, n),
         adj = c(0, 0.5), font = 2, cex = 0.88, col = group_color)

    header_top <- top - group_height - 0.006
    rect(left, header_top - header_height, right, header_top,
         col = "grey92", border = NA)
    for (j in seq_along(cols)) {
      xmid <- (x_breaks[j] + x_breaks[j + 1L]) / 2
      text(xmid, header_top - header_height / 2, cols[j], font = 2, cex = 0.76)
    }

    for (i in seq_len(n)) {
      y_top <- header_top - header_height - (i - 1L) * row_height
      y_bottom <- y_top - row_height
      if (i %% 2L == 0L) rect(left, y_bottom, right, y_top,
                              col = "grey97", border = NA)
      ymid <- (y_top + y_bottom) / 2
      text(x_breaks[1] + 0.012 * (right - left), ymid, d$gene[i],
           adj = c(0, 0.5), font = 3, cex = 0.72)
      text(x_breaks[2] + 0.012 * (right - left), ymid, d$heat_response[i],
           adj = c(0, 0.5), cex = 0.70)
      text((x_breaks[3] + x_breaks[4]) / 2, ymid, d$GO_BP[i], cex = 0.72)
      if (include_celest) {
        text((x_breaks[4] + x_breaks[5]) / 2, ymid, d$CelEsT[i], cex = 0.72)
      }
    }

    invisible(header_top - header_height - n * row_height)
  }

  draw_group(negative, 0.04, 0.535, 0.88,
             "Negative-interaction genes", "#3266ad")
  draw_group(positive, 0.56, 0.96, 0.88,
             "Positive-interaction genes", "#d64b3c")

  text(
    0.04, 0.055,
    "Selection: interaction FDR < 0.05 and |apeglm-shrunken interaction log2FC| >= 0.25.",
    adj = c(0, 0.5), cex = 0.70, col = "grey25"
  )
  text(
    0.04, 0.028,
    "Heat response: independently apeglm-shrunken N2 and sma-9 heat-vs-control LFCs; response threshold = 0.2 and more/less tolerance = 0.15. GO:BP indicates membership in the historical gseGO gene universe.",
    adj = c(0, 0.5), cex = 0.62, col = "grey35"
  )

  dev.off(pdf_device)
  on.exit(NULL, add = FALSE)
  invisible(output_file)
}

draw_standalone_table(
  output,
  file.path(script_dir, "interaction_genes_table_no_CelEsT.pdf"),
  include_celest = FALSE
)
draw_standalone_table(
  output_with_celest,
  file.path(script_dir, "interaction_genes_table_with_CelEsT.pdf"),
  include_celest = TRUE
)

message(
  "Reconstructed and validated ", nrow(output), " genes: ",
  sum(output$interaction_direction == "negative"), " negative and ",
  sum(output$interaction_direction == "positive"), " positive."
)
