#!/usr/bin/env Rscript

# Build manuscript Table S3 from the packaged apeglm-shrunken DESeq2 results
# and frozen project annotations. No external databases are queried.

repo_root <- normalizePath(getwd())
de_dir <- file.path(repo_root, "data", "rnaseq", "differential_expression")
annotation_path <- file.path(
  repo_root, "data", "rnaseq", "annotations",
  "interaction_gene_annotations.csv"
)
go_coverage_path <- file.path(
  repo_root, "data", "rnaseq", "go_annotation_bias",
  "gene_level_go_annotation_and_wald_statistics.csv"
)
celest_coverage_path <- file.path(
  repo_root, "data", "rnaseq", "celest",
  "celest_target_wbgene_ids.tsv"
)
tsv_output_path <- file.path(
  repo_root, "outputs", "supplementary_tables",
  "Table_S3_interaction_genes.tsv"
)
csv_output_path <- file.path(
  repo_root, "outputs", "supplementary_tables",
  "Table_S3_interaction_genes.csv"
)

input_paths <- c(
  interaction = file.path(
    de_dir, "DE_interaction_(107-N2)_diff_in_heat_effect_apeglm.csv"
  ),
  heat_n2 = file.path(de_dir, "DE_N2_heat_vs_control_apeglm.csv"),
  heat_sma9 = file.path(de_dir, "DE_107_heat_vs_control_apeglm.csv"),
  annotation = annotation_path,
  go_coverage = go_coverage_path,
  celest_coverage = celest_coverage_path
)
missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs)) {
  stop("Missing required input(s): ", paste(missing_inputs, collapse = "; "))
}

read_de_table <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("WBGene", "Symbol", "log2FoldChange", "padj")
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(basename(path), " is missing: ", paste(missing, collapse = ", "))
  }
  if (anyNA(x$WBGene) || anyDuplicated(x$WBGene)) {
    stop(basename(path), " must contain unique, non-missing WBGene IDs")
  }
  x
}

interaction <- read_de_table(input_paths[["interaction"]])
heat_n2 <- read_de_table(input_paths[["heat_n2"]])
heat_sma9 <- read_de_table(input_paths[["heat_sma9"]])

interaction_fdr <- 0.05
interaction_abs_lfc <- 0.25
selected <- interaction[
  !is.na(interaction$padj) & interaction$padj < interaction_fdr &
    !is.na(interaction$log2FoldChange) &
    abs(interaction$log2FoldChange) >= interaction_abs_lfc,
  , drop = FALSE
]
selected <- selected[
  order(selected$padj, -abs(selected$log2FoldChange)),
  , drop = FALSE
]
selected$interaction_direction <- ifelse(
  selected$log2FoldChange < 0, "negative", "positive"
)

match_lfc <- function(ids, table, label) {
  idx <- match(ids, table$WBGene)
  if (anyNA(idx)) {
    stop(label, " is missing selected WBGene IDs: ",
         paste(ids[is.na(idx)], collapse = ", "))
  }
  table$log2FoldChange[idx]
}

selected$N2_heat_log2FC_apeglm <- match_lfc(
  selected$WBGene, heat_n2, "N2 heat-response table"
)
selected$sma9_heat_log2FC_apeglm <- match_lfc(
  selected$WBGene, heat_sma9, "sma-9 heat-response table"
)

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
  one_zero <- (n2_direction == "~0" & sma9_direction %in% c("up", "down")) |
    (sma9_direction == "~0" & n2_direction %in% c("up", "down"))
  enhanced <- same_sign &
    abs(sma9_lfc) > abs(n2_lfc) + magnitude_tolerance
  dampened <- same_sign &
    abs(sma9_lfc) < abs(n2_lfc) - magnitude_tolerance
  similar <- same_sign & !(enhanced | dampened)

  relationship_code <- ifelse(
    reversed | one_zero, "",
    ifelse(
      similar & n2_direction == "up", "SIM↑",
      ifelse(
        similar & n2_direction == "down", "SIM↓",
        ifelse(enhanced, " more", ifelse(dampened, " less", "unclassified"))
      )
    )
  )
  arrow <- function(x) ifelse(x == "up", "↑", ifelse(x == "down", "↓", "0"))
  paste0(
    "N2 ", arrow(n2_direction), " — sma-9 ", arrow(sma9_direction),
    relationship_code
  )
}

selected$heat_response <- classify_heat_response(
  selected$N2_heat_log2FC_apeglm,
  selected$sma9_heat_log2FC_apeglm
)

# Table order is negative-interaction genes followed by positive-interaction
# genes; within each direction, genes retain the FDR/effect-size ordering above.
selected <- rbind(
  selected[selected$interaction_direction == "negative", , drop = FALSE],
  selected[selected$interaction_direction == "positive", , drop = FALSE]
)
rownames(selected) <- NULL

annotation <- read.csv(
  annotation_path, stringsAsFactors = FALSE, check.names = FALSE
)
required_annotation <- c(
  "WBGene_ID", "gene_symbol", "WormCat_category",
  "automated_description", "GO_BP_terms"
)
missing_annotation <- setdiff(required_annotation, names(annotation))
if (length(missing_annotation)) {
  stop("Annotation input is missing: ", paste(missing_annotation, collapse = ", "))
}
if (anyNA(annotation$WBGene_ID) || anyDuplicated(annotation$WBGene_ID)) {
  stop("Annotation input must contain unique, non-missing WBGene IDs")
}
annotation_index <- match(selected$WBGene, annotation$WBGene_ID)
if (anyNA(annotation_index)) {
  stop("Missing annotation for: ",
       paste(selected$WBGene[is.na(annotation_index)], collapse = ", "))
}
ann <- annotation[annotation_index, , drop = FALSE]
if (!identical(selected$Symbol, ann$gene_symbol)) {
  stop("WBGene-to-symbol mapping differs between DE and annotation inputs")
}

clean_annotation_text <- function(x) {
  x <- gsub("\\;", ";", x, fixed = TRUE)
  x <- gsub("\\/", "/", x, fixed = TRUE)
  trimws(x)
}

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
  ann$automated_description,
  selected$Symbol,
  USE.NAMES = FALSE
)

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
  selected_terms <- if (length(prioritized)) prioritized else remaining
  paste(head(selected_terms, max_terms), collapse = "; ")
}

go_bp_terms <- vapply(ann$GO_BP_terms, select_informative_go, character(1))

# Coverage flags reproduce the Y/- convention used in the former SFIG14
# interaction-gene table. GO:BP means membership in the GO:BP gene universe
# used for gseGO; CelEsT means membership in the standard CelEsT target set.
go_coverage <- read.csv(
  go_coverage_path, stringsAsFactors = FALSE, check.names = FALSE
)
required_go_coverage <- c("WBGene", "has_GOBP")
missing_go_coverage <- setdiff(required_go_coverage, names(go_coverage))
if (length(missing_go_coverage)) {
  stop("GO coverage input is missing: ",
       paste(missing_go_coverage, collapse = ", "))
}
if (anyNA(go_coverage$WBGene) || anyDuplicated(go_coverage$WBGene)) {
  stop("GO coverage input must contain unique, non-missing WBGene IDs")
}
go_coverage_index <- match(selected$WBGene, go_coverage$WBGene)
if (anyNA(go_coverage_index)) {
  stop("GO coverage input is missing selected genes: ",
       paste(selected$WBGene[is.na(go_coverage_index)], collapse = ", "))
}
go_bp_coverage <- ifelse(
  go_coverage$has_GOBP[go_coverage_index], "Y", "-"
)

celest_coverage <- read.delim(
  celest_coverage_path, stringsAsFactors = FALSE, check.names = FALSE
)
if (!identical(names(celest_coverage), "WBGene_ID") ||
    anyNA(celest_coverage$WBGene_ID) ||
    anyDuplicated(celest_coverage$WBGene_ID)) {
  stop("CelEsT coverage input must contain one unique, non-missing WBGene_ID column")
}
celest_coverage_flag <- ifelse(
  selected$WBGene %in% celest_coverage$WBGene_ID, "Y", "-"
)

table_data <- data.frame(
  gene_symbol = selected$Symbol,
  WBGene_ID = selected$WBGene,
  brief_gene_description = brief_description,
  interaction_apeglm_log2FC = selected$log2FoldChange,
  interaction_FDR = selected$padj,
  N2_heat_response_apeglm_log2FC = selected$N2_heat_log2FC_apeglm,
  sma9_heat_response_apeglm_log2FC = selected$sma9_heat_log2FC_apeglm,
  heat_response_pattern = selected$heat_response,
  GO_BP_coverage = go_bp_coverage,
  CelEsT_coverage = celest_coverage_flag,
  informative_GO_BP_terms = go_bp_terms,
  WormCat_category = ann$WormCat_category,
  interaction_direction = selected$interaction_direction,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (nrow(table_data) != 32L ||
    sum(table_data$interaction_direction == "negative") != 26L ||
    sum(table_data$interaction_direction == "positive") != 6L) {
  stop("Expected 26 negative- and 6 positive-interaction genes")
}
if (sum(!is.na(table_data$informative_GO_BP_terms)) != 13L) {
  stop("Expected GO:BP terms for 13 of 32 genes")
}
if (sum(table_data$GO_BP_coverage == "Y") != 13L ||
    sum(table_data$CelEsT_coverage == "Y") != 29L) {
  stop("Expected GO:BP coverage for 13 genes and CelEsT coverage for 29 genes")
}

dir.create(dirname(tsv_output_path), recursive = TRUE, showWarnings = FALSE)
write.table(
  table_data,
  tsv_output_path,
  sep = "\t", quote = FALSE, row.names = FALSE, na = "",
  fileEncoding = "UTF-8"
)
write.csv(
  table_data,
  csv_output_path,
  row.names = FALSE, na = "", fileEncoding = "UTF-8"
)
message(
  "Created ", tsv_output_path, " and ", csv_output_path,
  " with ", nrow(table_data), " genes"
)
