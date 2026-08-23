#!/usr/bin/env Rscript

## Collect strain-specific small variants from snpEff-annotated VCF files.
## Base R only.
##
## Uniqueness is defined across all four sequenced strains. DHL133 is retained
## as a comparator, but only the three manuscript-relevant strains are reported.

## 0) Settings ---------------------------------------------------------------

comparison_samples <- c("DHL109", "DHL132", "DHL133", "DHL161")
report_samples <- c("DHL109", "DHL132", "DHL161")

sample_metadata <- data.frame(
  strain = c("DHL109", "DHL132", "DHL161"),
  modifier = c("ldh101", "ldh102", "ldh103"),
  candidate_gene = c("rbm-17", "dpy-18", "zip-3"),
  stringsAsFactors = FALSE
)

vcf_files <- setNames(
  file.path(
    "data", "wgs", "annotated_vcfs",
    paste0(comparison_samples, ".clair3.filtered.snpeff.vcf.gz")
  ),
  comparison_samples
)

out_dir <- file.path("outputs", "wgs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

keep_homozygous_alt_only <- TRUE

## Mapping regions supplied for the current manuscript.
## For ldh103, "right of II:13,478,359" is represented as the inclusive
## coordinate interval II:13,478,360-15,279,421.
chromosome_II_length_WS298 <- 15279421L

mapping_regions <- data.frame(
  strain = c("DHL109", "DHL132", "DHL161"),
  modifier = c("ldh101", "ldh102", "ldh103"),
  candidate_gene = c("rbm-17", "dpy-18", "zip-3"),
  chromosome = c("IV", "III", "II"),
  interval_start = c(10269267L, 10579270L, 13478360L),
  interval_end = c(13037787L, 11828116L, chromosome_II_length_WS298),
  interval_basis = c(
    "PCR-defined mapping interval",
    "PCR-defined mapping interval",
    "Best mapped region: right of II:13,478,359"
  ),
  stringsAsFactors = FALSE
)

## A high-confidence mapped-region subset is defined by allele fraction >= 0.80.
## Both the complete mapped-region table and the filtered subset are written so
## that the filtering remains explicit.
mapped_interval_min_allele_fraction <- 0.80

## 1) Helpers ----------------------------------------------------------------

ann_fields <- c(
  "Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID",
  "Feature_Type", "Feature_ID", "Transcript_BioType", "Rank", "HGVS_c",
  "HGVS_p", "cDNA_pos_len", "CDS_pos_len", "AA_pos_len", "Distance",
  "Errors_Warnings_Info"
)

impact_score <- c(MODIFIER = 1L, LOW = 2L, MODERATE = 3L, HIGH = 4L)

extract_info_value <- function(info, key) {
  prefix <- paste0(key, "=")
  vapply(strsplit(info, ";", fixed = TRUE), function(parts) {
    hit <- parts[startsWith(parts, prefix)]
    if (!length(hit)) return("")
    sub(prefix, "", hit[1], fixed = TRUE)
  }, character(1))
}

extract_format_field <- function(format_col, sample_col, key) {
  mapply(function(fmt, smp) {
    fmt_names <- strsplit(fmt, ":", fixed = TRUE)[[1]]
    fmt_values <- strsplit(smp, ":", fixed = TRUE)[[1]]
    i <- match(key, fmt_names)
    if (is.na(i) || i > length(fmt_values)) return("")
    fmt_values[i]
  }, format_col, sample_col, USE.NAMES = FALSE)
}

parse_ann <- function(ann_string) {
  if (is.na(ann_string) || !nzchar(ann_string)) {
    return(as.data.frame(
      setNames(replicate(length(ann_fields), character(0), simplify = FALSE), ann_fields),
      stringsAsFactors = FALSE
    ))
  }

  entries <- strsplit(ann_string, ",", fixed = TRUE)[[1]]
  rows <- lapply(entries, function(entry) {
    x <- strsplit(entry, "|", fixed = TRUE)[[1]]
    length(x) <- length(ann_fields)
    x[is.na(x)] <- ""
    setNames(as.list(x), ann_fields)
  })
  do.call(rbind.data.frame, c(rows, stringsAsFactors = FALSE))
}

choose_primary_annotation <- function(ann) {
  if (!nrow(ann)) return(NA_integer_)

  score <- unname(impact_score[ann$Annotation_Impact])
  score[is.na(score)] <- 0L

  order(
    -score,
    ann$Transcript_BioType != "protein_coding",
    !nzchar(ann$Gene_Name),
    ann$Gene_Name,
    ann$Feature_ID
  )[1]
}

collapse_unique <- function(x) {
  x <- unique(x[nzchar(x)])
  paste(x, collapse = ";")
}

variant_type <- function(ref, alt) {
  if (nchar(ref) == 1L && nchar(alt) == 1L) return("SNV")
  if (nchar(ref) == nchar(alt)) return("MNV")
  if (nchar(ref) < nchar(alt)) return("insertion")
  if (nchar(ref) > nchar(alt)) return("deletion")
  "complex"
}

chromosome_rank <- function(chrom) {
  standard <- c("I", "II", "III", "IV", "V", "X", "MtDNA")
  out <- match(chrom, standard)
  out[is.na(out)] <- length(standard) + seq_len(sum(is.na(out)))
  out
}

## 2) Read VCF files ----------------------------------------------------------

read_vcf <- function(path, strain) {
  header_con <- gzfile(path, open = "rt")
  on.exit(close(header_con), add = TRUE)

  header_line_num <- 0L
  repeat {
    line <- readLines(header_con, n = 1L)
    if (!length(line)) stop("No #CHROM header found in: ", path)
    header_line_num <- header_line_num + 1L
    if (startsWith(line, "#CHROM")) break
  }
  close(header_con)
  on.exit(NULL, add = FALSE)

  data_con <- gzfile(path, open = "rt")
  on.exit(close(data_con), add = TRUE)

  df <- read.delim(
    data_con,
    skip = header_line_num - 1L,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  names(df)[names(df) == "#CHROM"] <- "CHROM"
  names(df)[names(df) == "X.CHROM"] <- "CHROM"

  sample_column <- setdiff(names(df), c(
    "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"
  ))
  if (length(sample_column) != 1L) {
    stop("Expected one sample column in ", path, "; found: ", paste(sample_column, collapse = ", "))
  }

  df$strain <- strain
  df$GT <- extract_format_field(df$FORMAT, df[[sample_column]], "GT")
  df$GQ <- extract_format_field(df$FORMAT, df[[sample_column]], "GQ")
  df$DP <- extract_format_field(df$FORMAT, df[[sample_column]], "DP")
  df$AF <- extract_format_field(df$FORMAT, df[[sample_column]], "AF")
  df$ANN <- extract_info_value(df$INFO, "ANN")
  df$variant_id <- paste(df$CHROM, df$POS, df$REF, df$ALT, sep = ":")

  if (keep_homozygous_alt_only) {
    df <- df[df$GT %in% c("1/1", "1|1"), , drop = FALSE]
  }

  df
}

missing_files <- vcf_files[!file.exists(vcf_files)]
if (length(missing_files)) {
  stop("Missing VCF file(s): ", paste(missing_files, collapse = ", "))
}

vcf_list <- Map(read_vcf, vcf_files, names(vcf_files))
names(vcf_list) <- names(vcf_files)

## 3) Determine presence and uniqueness -------------------------------------

variant_info <- do.call(rbind, lapply(vcf_list, function(df) {
  df[, c("variant_id", "CHROM", "POS", "REF", "ALT"), drop = FALSE]
}))
variant_info <- variant_info[!duplicated(variant_info$variant_id), , drop = FALSE]

presence <- variant_info
for (s in comparison_samples) {
  presence[[s]] <- as.integer(presence$variant_id %in% vcf_list[[s]]$variant_id)
}
presence$n_present <- rowSums(presence[, comparison_samples, drop = FALSE])
presence$unique_owner <- ""
for (s in comparison_samples) {
  presence$unique_owner[presence$n_present == 1L & presence[[s]] == 1L] <- s
}

presence <- presence[
  order(chromosome_rank(presence$CHROM), presence$POS, presence$REF, presence$ALT),
  , drop = FALSE
]

write.table(
  presence,
  file = file.path(out_dir, "all_four_strains_variant_presence.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

## 4) Build reader-facing unique-variant tables ------------------------------

summary_rows <- list()
annotation_rows <- list()
summary_i <- 0L
annotation_i <- 0L

for (s in report_samples) {
  meta <- sample_metadata[sample_metadata$strain == s, , drop = FALSE]
  unique_ids <- presence$variant_id[
    presence$n_present == 1L & presence$unique_owner == s
  ]
  df <- vcf_list[[s]][match(unique_ids, vcf_list[[s]]$variant_id), , drop = FALSE]

  for (i in seq_len(nrow(df))) {
    r <- df[i, , drop = FALSE]
    ann <- parse_ann(r$ANN)
    primary_i <- choose_primary_annotation(ann)

    if (is.na(primary_i)) {
      primary <- as.data.frame(
        setNames(as.list(rep("", length(ann_fields))), ann_fields),
        stringsAsFactors = FALSE
      )
    } else {
      primary <- ann[primary_i, , drop = FALSE]
    }

    summary_i <- summary_i + 1L
    summary_rows[[summary_i]] <- data.frame(
      strain = s,
      modifier = meta$modifier,
      candidate_gene = meta$candidate_gene,
      candidate_gene_match = if (nrow(ann)) any(ann$Gene_Name == meta$candidate_gene) else FALSE,
      variant_id = r$variant_id,
      chromosome = r$CHROM,
      position = r$POS,
      ref = r$REF,
      alt = r$ALT,
      variant_type = variant_type(r$REF, r$ALT),
      qual = suppressWarnings(as.numeric(r$QUAL)),
      filter = r$FILTER,
      genotype = r$GT,
      genotype_quality = suppressWarnings(as.numeric(r$GQ)),
      read_depth = suppressWarnings(as.numeric(r$DP)),
      allele_fraction = suppressWarnings(as.numeric(r$AF)),
      max_impact = primary$Annotation_Impact,
      primary_consequence = primary$Annotation,
      primary_gene = primary$Gene_Name,
      primary_gene_id = primary$Gene_ID,
      primary_transcript = primary$Feature_ID,
      primary_biotype = primary$Transcript_BioType,
      exon_or_intron_rank = primary$Rank,
      hgvs_c = primary$HGVS_c,
      hgvs_p = primary$HGVS_p,
      all_genes = if (nrow(ann)) collapse_unique(ann$Gene_Name) else "",
      all_gene_ids = if (nrow(ann)) collapse_unique(ann$Gene_ID) else "",
      all_consequences = if (nrow(ann)) collapse_unique(ann$Annotation) else "",
      all_transcripts = if (nrow(ann)) collapse_unique(ann$Feature_ID) else "",
      annotation_count = nrow(ann),
      stringsAsFactors = FALSE
    )

    if (nrow(ann)) {
      for (j in seq_len(nrow(ann))) {
        annotation_i <- annotation_i + 1L
        annotation_rows[[annotation_i]] <- data.frame(
          strain = s,
          modifier = meta$modifier,
          candidate_gene = meta$candidate_gene,
          variant_id = r$variant_id,
          chromosome = r$CHROM,
          position = r$POS,
          ref = r$REF,
          alt = r$ALT,
          qual = suppressWarnings(as.numeric(r$QUAL)),
          genotype = r$GT,
          read_depth = suppressWarnings(as.numeric(r$DP)),
          allele_fraction = suppressWarnings(as.numeric(r$AF)),
          annotation_index = j,
          is_primary_annotation = j == primary_i,
          ann[j, , drop = FALSE],
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

variant_summary <- do.call(rbind, summary_rows)
variant_annotations <- do.call(rbind, annotation_rows)

variant_summary <- variant_summary[
  order(
    match(variant_summary$strain, report_samples),
    chromosome_rank(variant_summary$chromosome),
    variant_summary$position,
    variant_summary$ref,
    variant_summary$alt
  ),
  , drop = FALSE
]

variant_annotations <- variant_annotations[
  order(
    match(variant_annotations$strain, report_samples),
    chromosome_rank(variant_annotations$chromosome),
    variant_annotations$position,
    variant_annotations$annotation_index
  ),
  , drop = FALSE
]

high_moderate <- variant_summary[
  variant_summary$max_impact %in% c("HIGH", "MODERATE"),
  , drop = FALSE
]

candidate_small_variants <- variant_summary[
  variant_summary$candidate_gene_match,
  , drop = FALSE
]

counts <- do.call(rbind, lapply(report_samples, function(s) {
  x <- variant_summary[variant_summary$strain == s, , drop = FALSE]
  data.frame(
    strain = s,
    modifier = sample_metadata$modifier[sample_metadata$strain == s],
    candidate_gene = sample_metadata$candidate_gene[sample_metadata$strain == s],
    unique_variants = nrow(x),
    high_impact = sum(x$max_impact == "HIGH"),
    moderate_impact = sum(x$max_impact == "MODERATE"),
    low_impact = sum(x$max_impact == "LOW"),
    modifier_impact = sum(x$max_impact == "MODIFIER"),
    candidate_gene_rows = sum(x$candidate_gene_match),
    stringsAsFactors = FALSE
  )
}))

write.table(
  variant_summary,
  file = file.path(out_dir, "modifier_unique_variants.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  high_moderate,
  file = file.path(out_dir, "modifier_unique_variants_high_moderate.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  variant_annotations,
  file = file.path(out_dir, "modifier_unique_variant_annotations_long.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  candidate_small_variants,
  file = file.path(out_dir, "candidate_modifier_small_variants.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  counts,
  file = file.path(out_dir, "modifier_unique_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

## 5) Mapping-region tables ---------------------------------------------------

mapped_rows <- lapply(seq_len(nrow(mapping_regions)), function(i) {
  region <- mapping_regions[i, , drop = FALSE]
  x <- variant_summary[
    variant_summary$strain == region$strain &
      variant_summary$chromosome == region$chromosome &
      variant_summary$position >= region$interval_start &
      variant_summary$position <= region$interval_end,
    , drop = FALSE
  ]

  x$mapping_interval_start <- region$interval_start
  x$mapping_interval_end <- region$interval_end
  x$mapping_interval_basis <- region$interval_basis
  x
})

mapped_interval_all <- do.call(rbind, mapped_rows)

mapped_interval_high_confidence <- mapped_interval_all[
  !is.na(mapped_interval_all$allele_fraction) &
    mapped_interval_all$allele_fraction >= mapped_interval_min_allele_fraction,
  , drop = FALSE
]

mapping_interval_counts <- do.call(rbind, lapply(seq_len(nrow(mapping_regions)), function(i) {
  region <- mapping_regions[i, , drop = FALSE]
  all_x <- mapped_interval_all[mapped_interval_all$strain == region$strain, , drop = FALSE]
  hc_x <- mapped_interval_high_confidence[
    mapped_interval_high_confidence$strain == region$strain,
    , drop = FALSE
  ]

  data.frame(
    strain = region$strain,
    modifier = region$modifier,
    candidate_gene = region$candidate_gene,
    chromosome = region$chromosome,
    interval_start = region$interval_start,
    interval_end = region$interval_end,
    all_unique_vcf_calls = nrow(all_x),
    unique_calls_AF_ge_0.80 = nrow(hc_x),
    high_impact_AF_ge_0.80 = sum(hc_x$max_impact == "HIGH"),
    moderate_impact_AF_ge_0.80 = sum(hc_x$max_impact == "MODERATE"),
    candidate_gene_rows_AF_ge_0.80 = sum(hc_x$candidate_gene_match),
    stringsAsFactors = FALSE
  )
}))

mapping_region_metadata <- mapping_regions

write.table(
  mapping_region_metadata,
  file = file.path(out_dir, "modifier_mapping_regions.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  mapped_interval_all,
  file = file.path(out_dir, "modifier_unique_variants_in_defined_mapping_intervals_all_calls.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  mapped_interval_high_confidence,
  file = file.path(out_dir, "modifier_unique_variants_in_defined_mapping_intervals_AF0.80.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  mapping_interval_counts,
  file = file.path(out_dir, "modifier_mapping_interval_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

## 6) Console summary ---------------------------------------------------------

cat("\n=== Unique small-variant summary ===\n")
cat("Comparator set: ", paste(comparison_samples, collapse = ", "), "\n", sep = "")
for (i in seq_len(nrow(counts))) {
  cat(sprintf(
    "%s (%s; %s): %d unique variants; %d HIGH; %d MODERATE; %d candidate-gene row(s)\n",
    counts$strain[i], counts$modifier[i], counts$candidate_gene[i],
    counts$unique_variants[i], counts$high_impact[i], counts$moderate_impact[i],
    counts$candidate_gene_rows[i]
  ))
}
cat("\n=== Defined mapping intervals ===\n")
for (i in seq_len(nrow(mapping_interval_counts))) {
  cat(sprintf(
    "%s (%s; %s; %s:%d-%d): %d unique VCF calls; %d with AF >= %.2f\n",
    mapping_interval_counts$strain[i],
    mapping_interval_counts$modifier[i],
    mapping_interval_counts$candidate_gene[i],
    mapping_interval_counts$chromosome[i],
    mapping_interval_counts$interval_start[i],
    mapping_interval_counts$interval_end[i],
    mapping_interval_counts$all_unique_vcf_calls[i],
    mapping_interval_counts$unique_calls_AF_ge_0.80[i],
    mapped_interval_min_allele_fraction
  ))
}

cat("\nOutputs written to: ", normalizePath(out_dir), "\n", sep = "")
cat("Note: the complex ldh103/zip-3 structural variant was identified manually in IGV\n")
cat("and is not expected to appear in the Clair3 small-variant tables.\n\n")
