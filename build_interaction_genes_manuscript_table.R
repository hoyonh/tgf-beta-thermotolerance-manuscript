#!/usr/bin/env Rscript

# Build a manuscript-facing interaction-gene table using only annotation
# already present in the project. No external databases are queried.

script_directory <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]))))
  }
  normalizePath(getwd())
}

script_dir <- script_directory()
project_dir <- normalizePath(file.path(script_dir, ".."))

quantitative_path <- file.path(
  script_dir, "interaction_genes_table_no_CelEsT.tsv"
)
annotation_path <- file.path(project_dir, "interaction_genes_annotated2.csv")

if (!file.exists(quantitative_path)) stop("Missing input: ", quantitative_path)
if (!file.exists(annotation_path)) stop("Missing input: ", annotation_path)

quantitative <- read.delim(
  quantitative_path, stringsAsFactors = FALSE, check.names = FALSE
)
annotation <- read.csv(
  annotation_path, stringsAsFactors = FALSE, check.names = FALSE
)

required_quantitative <- c(
  "WBGene", "gene", "interaction_direction", "heat_response",
  "interaction_padj", "interaction_log2FC_apeglm",
  "N2_heat_log2FC_apeglm", "sma9_heat_log2FC_apeglm"
)
required_annotation <- c(
  "Symbol", "WBGene", "Category 1", "Category 2", "Category 3",
  "Automated Description", "GO_terms_gsego"
)
missing_quantitative <- setdiff(required_quantitative, names(quantitative))
missing_annotation <- setdiff(required_annotation, names(annotation))
if (length(missing_quantitative)) {
  stop("Quantitative input missing: ", paste(missing_quantitative, collapse = ", "))
}
if (length(missing_annotation)) {
  stop("Annotation input missing: ", paste(missing_annotation, collapse = ", "))
}
if (anyDuplicated(quantitative$WBGene)) stop("Duplicate WBGene IDs in quantitative input")
if (anyDuplicated(annotation$WBGene)) stop("Duplicate WBGene IDs in annotation input")

annotation_index <- match(quantitative$WBGene, annotation$WBGene)
if (anyNA(annotation_index)) {
  stop("Missing project annotation for: ",
       paste(quantitative$WBGene[is.na(annotation_index)], collapse = ", "))
}
ann <- annotation[annotation_index, , drop = FALSE]
if (!identical(quantitative$gene, ann$Symbol)) {
  stop("WBGene-to-symbol mapping differs between quantitative and annotation inputs")
}

clean_annotation_text <- function(x) {
  x <- gsub("\\;", ";", x, fixed = TRUE)
  x <- gsub("\\/", "/", x, fixed = TRUE)
  trimws(x)
}

# Retain exact clauses from the frozen WormCat/WormBase automated description,
# preferring functional information over expression/perturbation catalogues.
make_brief_description <- function(description, symbol) {
  description <- clean_annotation_text(description)
  clauses <- trimws(strsplit(description, ";", fixed = TRUE)[[1]])
  functional <- grepl(
    "ortholog of|predicted to have|exhibits |is involved in|predicted to encode",
    clauses,
    ignore.case = TRUE
  )
  chosen <- clauses[functional]
  if (!length(chosen)) chosen <- clauses[1]
  chosen <- head(chosen, 2L)

  if (!grepl(paste0("^", gsub("([.\\-])", "\\\\\\1", symbol)), chosen[1])) {
    chosen[1] <- paste(symbol, chosen[1])
  }
  if (length(chosen) > 1L) {
    chosen[-1] <- sub("^is ", "", chosen[-1], ignore.case = TRUE)
  }
  result <- paste(chosen, collapse = "; ")
  if (!grepl("[.]$", result)) result <- paste0(result, ".")
  result
}

brief_description <- mapply(
  make_brief_description,
  ann$`Automated Description`,
  quantitative$gene,
  USE.NAMES = FALSE
)

# Select informative terms only from the historical gseGO GO:BP term strings.
# The priority list favors specific biology represented among these genes.
preferred_go_terms <- c(
  "defense response to Gram-negative bacterium",
  "defense response to bacterium",
  "defense response to fungus",
  "killing of cells of another organism",
  "innate immune response",
  "defense response to other organism",
  "neuropeptide signaling pathway",
  "G protein-coupled receptor signaling pathway",
  "sex differentiation",
  "developmental process involved in reproduction",
  "regulation of transcription by RNA polymerase II",
  "DNA-templated transcription",
  "regulation of DNA-templated transcription",
  "sterol biosynthetic process",
  "steroid biosynthetic process",
  "lipid catabolic process",
  "lipid metabolic process",
  "cell differentiation",
  "cell development",
  "anatomical structure development",
  "response to stress"
)

uninformative_go_terms <- c(
  "biological_process", "biological regulation", "cellular process",
  "metabolic process", "biosynthetic process", "catabolic process",
  "macromolecule biosynthetic process", "macromolecule metabolic process",
  "primary metabolic process", "gene expression", "signaling",
  "response to stimulus", "cellular response to stimulus",
  "regulation of biological process", "regulation of cellular process",
  "regulation of biosynthetic process", "regulation of metabolic process",
  "regulation of gene expression", "regulation of macromolecule biosynthetic process",
  "regulation of macromolecule metabolic process", "RNA metabolic process",
  "RNA biosynthetic process", "nucleic acid metabolic process",
  "nucleic acid biosynthetic process", "nucleobase-containing compound metabolic process",
  "nucleobase-containing compound biosynthetic process"
)

select_informative_go <- function(term_string, max_terms = 3L) {
  if (is.na(term_string) || !nzchar(term_string)) return(NA_character_)
  terms <- unique(trimws(strsplit(term_string, ";", fixed = TRUE)[[1]]))
  terms <- terms[!terms %in% uninformative_go_terms]
  if (!length(terms)) return(NA_character_)
  if ("defense response to Gram-negative bacterium" %in% terms) {
    terms <- setdiff(terms, "defense response to bacterium")
  }
  prioritized <- preferred_go_terms[preferred_go_terms %in% terms]
  remaining <- terms[!terms %in% prioritized]
  selected <- if (length(prioritized)) prioritized else remaining
  paste(head(selected, max_terms), collapse = "; ")
}

go_bp_terms <- vapply(ann$GO_terms_gsego, select_informative_go, character(1))

table_data <- data.frame(
  gene_symbol = quantitative$gene,
  WBGene_ID = quantitative$WBGene,
  brief_gene_description = brief_description,
  interaction_apeglm_log2FC = quantitative$interaction_log2FC_apeglm,
  interaction_FDR = quantitative$interaction_padj,
  N2_heat_response_apeglm_log2FC = quantitative$N2_heat_log2FC_apeglm,
  sma9_heat_response_apeglm_log2FC = quantitative$sma9_heat_log2FC_apeglm,
  heat_response_pattern = quantitative$heat_response,
  informative_GO_BP_terms = go_bp_terms,
  WormCat_category = ann$`Category 3`,
  interaction_direction = quantitative$interaction_direction,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (nrow(table_data) != 32L ||
    sum(table_data$interaction_direction == "negative") != 26L ||
    sum(table_data$interaction_direction == "positive") != 6L) {
  stop("Expected historical 26-negative/6-positive table was not recovered")
}
if (sum(!is.na(table_data$informative_GO_BP_terms)) != 13L) {
  stop("Expected GO:BP terms for 13 of 32 genes")
}

tsv_path <- file.path(script_dir, "interaction_genes_manuscript_table_annotated.tsv")
write.table(
  table_data,
  tsv_path,
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

wrap_cell <- function(x, width) {
  if (is.na(x) || !nzchar(x)) return("-")
  paste(strwrap(x, width = width, simplify = FALSE)[[1]], collapse = "\n")
}

draw_pdf <- function(data, output_file) {
  cairo_pdf(output_file, width = 11.7, height = 8.3, onefile = TRUE)
  pdf_device <- dev.cur()
  on.exit({
    open_devices <- dev.list()
    if (!is.null(open_devices) && pdf_device %in% open_devices) {
      dev.off(pdf_device)
    }
  }, add = TRUE)

  column_labels <- c(
    "Gene", "WBGene ID", "Brief gene description", "Interaction\nLFC",
    "Interaction\nFDR", "N2 heat\nLFC", "sma-9 heat\nLFC",
    "Heat-response pattern", "Informative GO:BP terms", "WormCat category"
  )
  widths <- c(0.06, 0.10, 0.23, 0.055, 0.065, 0.055, 0.055, 0.115, 0.145, 0.12)
  widths <- widths / sum(widths)
  left <- 0.018
  right <- 0.982
  x_breaks <- left + c(0, cumsum(widths)) * (right - left)
  wrap_widths <- c(12, 18, 48, 10, 11, 10, 10, 23, 31, 25)

  chunks <- list()
  for (direction in c("negative", "positive")) {
    d <- data[data$interaction_direction == direction, , drop = FALSE]
    starts <- seq.int(1L, nrow(d), by = 9L)
    for (start in starts) {
      stop_at <- min(start + 8L, nrow(d))
      chunks[[length(chunks) + 1L]] <- list(
        direction = direction,
        start = start,
        total = nrow(d),
        data = d[start:stop_at, , drop = FALSE]
      )
    }
  }

  for (page_index in seq_along(chunks)) {
    chunk <- chunks[[page_index]]
    d <- chunk$data
    n <- nrow(d)
    group_color <- if (chunk$direction == "negative") "#3266ad" else "#d64b3c"

    par(mar = c(0, 0, 0, 0), family = "sans")
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")

    text(left, 0.965, "Interaction genes with differential heat responses",
         adj = c(0, 0.5), font = 2, cex = 1.20)
    text(
      left, 0.925,
      sprintf(
        "%s-interaction genes (%d-%d of %d)",
        tools::toTitleCase(chunk$direction),
        chunk$start, chunk$start + n - 1L, chunk$total
      ),
      adj = c(0, 0.5), font = 2, cex = 0.82, col = group_color
    )
    text(right, 0.965, sprintf("Page %d of %d", page_index, length(chunks)),
         adj = c(1, 0.5), cex = 0.66, col = "grey40")

    header_top <- 0.885
    header_bottom <- 0.815
    rect(left, header_bottom, right, header_top, col = "grey90", border = NA)
    for (j in seq_along(column_labels)) {
      text((x_breaks[j] + x_breaks[j + 1L]) / 2,
           (header_top + header_bottom) / 2,
           column_labels[j], font = 2, cex = 0.55)
    }

    data_bottom <- 0.125
    row_height <- (header_bottom - data_bottom) / n
    for (i in seq_len(n)) {
      y_top <- header_bottom - (i - 1L) * row_height
      y_bottom <- y_top - row_height
      if (i %% 2L == 0L) {
        rect(left, y_bottom, right, y_top, col = "grey97", border = NA)
      }

      values <- c(
        d$gene_symbol[i],
        d$WBGene_ID[i],
        d$brief_gene_description[i],
        sprintf("%.2f", d$interaction_apeglm_log2FC[i]),
        formatC(d$interaction_FDR[i], format = "e", digits = 1),
        sprintf("%.2f", d$N2_heat_response_apeglm_log2FC[i]),
        sprintf("%.2f", d$sma9_heat_response_apeglm_log2FC[i]),
        d$heat_response_pattern[i],
        d$informative_GO_BP_terms[i],
        d$WormCat_category[i]
      )
      values <- mapply(wrap_cell, values, wrap_widths, USE.NAMES = FALSE)
      y_mid <- (y_top + y_bottom) / 2
      for (j in seq_along(values)) {
        numeric_col <- j %in% c(4L, 5L, 6L, 7L)
        centered_col <- j %in% c(1L, 2L, 4L, 5L, 6L, 7L)
        x <- if (centered_col) {
          (x_breaks[j] + x_breaks[j + 1L]) / 2
        } else {
          x_breaks[j] + 0.004
        }
        text(
          x, y_mid, values[j],
          adj = c(if (centered_col) 0.5 else 0, 0.5),
          cex = if (numeric_col) 0.53 else 0.50,
          font = if (j == 1L) 3 else 1
        )
      }
      segments(left, y_bottom, right, y_bottom, col = "grey90", lwd = 0.35)
    }

    text(
      left, 0.077,
      "Selection: interaction FDR < 0.05 and |apeglm-shrunken interaction log2FC| >= 0.25. Heat-response LFCs are independently apeglm-shrunken.",
      adj = c(0, 0.5), cex = 0.55, col = "grey25"
    )
    text(
      left, 0.045,
      "Annotations: existing project WormCat/WormBase reference (whole_genome_v2_nov-11-2021.csv) and historical GO:BP terms used by the RNA-seq gseGO analysis; no external annotation retrieval.",
      adj = c(0, 0.5), cex = 0.53, col = "grey35"
    )
  }

  dev.off(pdf_device)
  on.exit(NULL, add = FALSE)
  invisible(output_file)
}

pdf_path <- file.path(script_dir, "interaction_genes_manuscript_table_annotated.pdf")
draw_pdf(table_data, pdf_path)

message(
  "Created manuscript-facing table with ", nrow(table_data), " genes; ",
  sum(!is.na(table_data$informative_GO_BP_terms)), " have informative GO:BP terms."
)
