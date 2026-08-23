# Modifier-strain unique-variant extraction

## Purpose

This package identifies homozygous small variants that are unique to each sequenced modifier-bearing strain relative to the other concurrently processed strains.

Four strains are used to define variant presence and uniqueness:

- DHL109
- DHL132
- DHL133
- DHL161

DHL133 remains in the comparison set so that variants shared with it are not incorrectly classified as strain-specific. Because DHL133 is not discussed in the current manuscript, reader-facing unique-variant tables report only:

| Strain | Modifier | Candidate gene |
|---|---|---|
| DHL109 | ldh101 | rbm-17 |
| DHL132 | ldh102 | dpy-18 |
| DHL161 | ldh103 | zip-3 |

Uniqueness is based on an exact match of chromosome, position, reference allele, and alternate allele in the four consistently processed VCF files. Thus, “unique” means present in only one variant-call list; it does not by itself prove a confident homozygous-reference call at that position in every other strain.

## Run

Place the four compressed VCF files and `collect_modifier_unique_variants.R` in the same directory, then run:

```bash
Rscript collect_modifier_unique_variants.R
```

The script uses base R only and writes its results to `unique_variant_outputs/`.

## Output files

### `modifier_unique_variants.tsv`

Recommended reader-facing genome-wide table. It contains one row per unique variant in DHL109, DHL132, or DHL161. Columns include:

- strain and modifier identity;
- genomic coordinate and alleles;
- variant class;
- QUAL, genotype quality, read depth, and allele fraction;
- maximum SnpEff impact;
- a representative highest-impact annotation;
- gene, transcript, consequence, and HGVS fields;
- collapsed lists of all genes, consequences, and transcripts annotated for the variant.

The representative annotation is chosen first by SnpEff impact (`HIGH`, `MODERATE`, `LOW`, `MODIFIER`), with protein-coding transcripts preferred within the highest available impact category. Complete transcript-specific annotations remain available in the long table below.

### `modifier_unique_variants_high_moderate.tsv`

Convenience subset containing variants whose highest SnpEff annotation is `HIGH` or `MODERATE`.

### `modifier_unique_variant_annotations_long.tsv`

Complete SnpEff annotation table. It contains one row per annotation rather than one row per variant and preserves transcript-specific consequences.

### `candidate_modifier_small_variants.tsv`

Small convenience table containing unique variants annotated to the nominated candidate gene for each strain. It recovers:

- DHL109: `IV:11638477:G:T`, `rbm-17 c.103G>T`, `p.Ala35Ser`
- DHL132: `III:11374259:A:C`, `dpy-18 c.1347T>G`, `p.Tyr449*`

The table contains no DHL161/`zip-3` row because `ldh103` is a complex structural variant identified by manual IGV inspection and is not represented in these Clair3 small-variant VCF files.

### `modifier_unique_variant_counts.tsv`

Per-strain counts by maximum SnpEff impact.

### `all_four_strains_variant_presence.tsv`

Audit and provenance table for all distinct variants found among the four VCFs, with a 0/1 presence indicator for each strain and the number of strains containing each variant.

## Current counts

| Strain | Unique variants | HIGH | MODERATE | LOW | MODIFIER |
|---|---:|---:|---:|---:|---:|
| DHL109 | 367 | 4 | 27 | 13 | 323 |
| DHL132 | 202 | 3 | 6 | 11 | 182 |
| DHL161 | 289 | 2 | 33 | 12 | 242 |

## Mapping-region outputs

The mapping regions used for the manuscript are:

| Modifier strain | Modifier | Candidate | Mapped region |
|---|---|---|---|
| DHL109 | ldh101 | rbm-17 | IV:10,269,267–13,037,787 |
| DHL132 | ldh102 | dpy-18 | III:10,579,270–11,828,116 |
| DHL161 | ldh103 | zip-3 | Right of II:13,478,359 |

For tabulation, the DHL161 region is represented as the inclusive coordinate interval II:13,478,360–15,279,421 in WS298.

The following files are generated:

### `modifier_mapping_regions.tsv`

Records the two PCR-defined intervals and the best mapped `ldh103` region, right of II:13,478,359.

### `modifier_unique_variants_in_defined_mapping_intervals_all_calls.tsv`

Contains every unique homozygous-alt VCF call in the three mapped regions. Under the current exact-call definition, the DHL109 interval contains 22 calls, the DHL132 interval contains one, and the DHL161 region contains four small-variant calls.

### `modifier_unique_variants_in_defined_mapping_intervals_AF0.80.tsv`

High-confidence mapped-region subset retaining calls with variant allele fraction ≥0.80. This yields 16 DHL109 variants, one DHL132 variant, and two DHL161 small-variant calls.

The two retained DHL161 calls do not represent the causal `ldh103` lesion, which is a complex structural variant identified manually in IGV.

### `modifier_mapping_interval_variant_counts.tsv`

Compact count summary for all three mapped regions, showing both the complete call count and the allele-fraction-filtered count.
