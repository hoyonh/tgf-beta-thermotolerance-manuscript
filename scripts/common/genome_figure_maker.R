# ==============================================================================
# genome_figure_maker_v2.R
# Pure base R genome locus figure toolkit — zero external dependencies.
#
# Draws multi-panel publication figures showing gene models, transgene /
# construct annotations, deletion/interval brackets, primer annotations,
# point mutation lollipops, and deletion-insertion (delins) diagrams, in the
# style of C. elegans transgene mapping supplementary figures.
#
# GTF and GFF3 import are included so real annotation files can be used
# directly, alongside (or instead of) manually defined gene models.
#
# This is a single self-contained file. delins_addon_0602.R has been merged
# in directly (see section 2a/2b below, right after panel()) and is no
# longer needed as a separate source().
#
# ── Quick start ───────────────────────────────────────────────────────────────
#
#   source("genome_figure_maker_v2.R")
#
#   ## From a GTF / GFF3 file (plain or .gz):
#   gtf      <- read_gtf("Caenorhabditis_elegans.WBcel235.gtf.gz")
#   my_genes <- genes_from_gtf(gtf, gene_names = c("acs-1", "hpo-26"))
#
#   ## Or define gene models manually:
#   my_genes <- list(
#     gene("acs-1", "+", list(
#       exon(1000, 1080), exon(1150, 1230), exon(1300, 1380, "utr"))),
#     gene("hpo-26", "-", list(exon(1600, 1750)))
#   )
#
#   p <- panel(
#     genes      = my_genes,
#     constructs = list(construct("pHH11-1 in iwls110", 900, 1380, "+", 1)),
#     brackets   = list(bracket("ok123", 980, 1060))
#   )
#
#   plot_genome_figure(list(A = p))
#
#   ## Save to file:
#   pdf("figure.pdf", width = 9, height = 7)
#   plot_genome_figure(list(A = p, B = p2), ncol = 2)
#   dev.off()
#
# ── File map (jump to a line number, or search for the heading text) ──────────
#
#   Section 0   (~line 48)   GFM_STYLE  -- the global style list. Edit any
#                            entry here to change that property on EVERY
#                            panel at once (colours, sizes, gaps, default
#                            offsets, etc). Search for "GFM_STYLE <- list".
#   Section 1   (~line 138)  Low-level utilities (internal; rarely needed).
#   Section 2   (~line 162)  User-facing constructors -- the functions you
#                            call to build a figure:
#                              exon()        line ~170
#                              gene()        line ~193
#                              construct()   line ~244
#                              bracket()     line ~272
#                              primer()      line ~305
#                              point_mut()   line ~339
#                              scalebar()    line ~385
#                              panel()       line ~399
#   Section 2a  (~line 424)  delins()  -- deletion-insertion diagram object.
#   Section 2b  (~line 499)  Delins drawing helpers (internal).
#   Section 3   (~line 706)  GTF / GFF3 import: read_gtf(), genes_from_gtf().
#   Section 4   (~line 1355) Internal layout helpers (rarely needed).
#   Section 5   (~line 1442) plot_panel() (single panel) and
#                            plot_genome_figure() (multi-panel layout).
#
# ── Per-element label position adjustment, at a glance ─────────────────────────
#
#   Every annotation type below draws a text label. If a label collides with
#   a neighbouring element, an arrowhead, or wraps awkwardly, use the
#   adjustment columns to nudge it WITHOUT moving the underlying arrow,
#   bracket, or stem. Each "Per-call arg" overrides its "Global default" for
#   that one object only; omit the arg to use the global default; set the
#   global default once near the top of your script to change every
#   instance of that element at once.
#
#   Element      Per-call args              Global default (in GFM_STYLE)
#   ----------   ------------------------   --------------------------------
#   construct()  label_x_offset             ct_label_x_offset   (default 0)
#                label_y_offset             ct_label_y_offset   (default 0)
#                  x: genomic units, +right/-left. Does not move the arrow.
#                  y: plot units,    +up/-down.    Does not move the arrow.
#                  Useful for rebalancing a "\n"-wrapped two-line label that
#                  sits too close to its arrow (the cpr-1-style crowding
#                  case) -- try label_y_offset first for that, then
#                  label_x_offset if the wrap point itself also needs
#                  rebalancing.
#
#   bracket()    y_offset (only)            -- (no GFM_STYLE global yet)
#   primer()     y_offset (only)            -- (no GFM_STYLE global yet)
#   point_mut()  y_offset (only)            -- (no GFM_STYLE global yet)
#                  These three move the WHOLE element (line/arrowhead/stem
#                  AND its label) together, vertically only -- there is no
#                  independent label-only offset or x-axis offset for these
#                  three yet. If you need that level of control for a
#                  bracket, primer, or point_mut label specifically, the
#                  same label_x_offset / label_y_offset pattern used for
#                  construct() (search "this_x_offset" around line 1547)
#                  can be added to these the same way -- ask if needed.
#
#   gene()       (gene name / sublabel position is computed automatically
#                 from GFM_STYLE$lname_gap / lsub_gap; no per-gene override
#                 currently exists)
#
# ==============================================================================


# ── 0.  Global style ──────────────────────────────────────────────────────────
#
# Edit this list to change the appearance of all panels at once.
# y values are in dimensionless "plot units"; x values are genomic coords.
#
#
# For global lever on label add line -- GFM_STYLE$ct_label_y_offset <- 0.03

GFM_STYLE <- list(

  # ── Global text size ────────────────────────────────────────────────────────
  cex       = 0.85,          # all labels (gene names, sublabels, constructs,
  #   brackets, primers, point mutations)

  # ── Strand colours (blue / red-orange / grey) ───────────────────────────────
  fwd_col   = "#2166AC",     # + strand
  rev_col   = "#D6604D",     # - strand
  neu_col   = "#888888",     # unstranded / ncRNA / pseudogene

  # ── Exon boxes ──────────────────────────────────────────────────────────────
  cds_h     = 0.20,          # CDS exon half-height (plot units)
  utr_h     = 0.11,          # UTR exon half-height

  # ── Strand chevron ──────────────────────────────────────────────────────────
  # "terminus" -- one chevron just past the 3' end only (default)
  # "introns"  -- one chevron per intron midpoint plus the terminus
  # "none"     -- no chevrons
  chevrons  = "terminus",
  ch_frac   = 0.014,         # half-width as fraction of panel x-range
  ch_h      = 0.09,          # half-height in plot units

  # ── Gene labels ─────────────────────────────────────────────────────────────
  # Clearance below the exon box bottom before the label baseline.
  lname_gap = 0.06,          # gap to gene name
  lsub_gap  = 0.30,          # gap to sublabel (ncRNA, pseudogene, etc.)

  # ── Construct / transgene tracks ────────────────────────────────────────────
  ct_base   = 0.40,          # y of level-1 construct line (above gene track)
  ct_step   = 0.40,          # y increment per stacking level
  ct_arr_l  = 0.08,          # arrowhead length in inches
  ct_arr_a  = 22,            # arrowhead angle in degrees
  ct_label_x_offset = 0,     # global default horizontal nudge for construct
  #   labels (genomic units). Per-construct
  #   label_x_offset, if supplied, overrides this.
  ct_label_y_offset = 0,     # global default vertical nudge for construct
  #   labels (plot units), added on top of the
  #   existing 0.06 gap above the construct line.
  #   Per-construct label_y_offset, if supplied,
  #   overrides this.

  # ── Deletion / interval bracket ─────────────────────────────────────────────
  brk_tick  = 0.08,          # height of the end-ticks
  brk_gap   = 0.14,          # clearance below exon boxes to the bracket bar

  # ── Primer arrowheads ───────────────────────────────────────────────────────
  pr_w_frac = 0.012,         # arrowhead width as fraction of panel x-range
  pr_h      = 0.05,          # arrowhead half-height (plot units)
  pr_col    = "#1B7837",     # fill colour (dark green)
  pr_border = NA,            # border colour (NA = none)
  lpr_gap   = 0.04,          # gap between arrowhead tip and label

  # ── Point mutation lollipops ─────────────────────────────────────────────────
  pm_col    = "#8B0000",     # stem and circle colour (dark red)
  pm_r      = 0.006,         # circle radius as fraction of panel x-range
  pm_stem_h = 0.3,          # stem height above y_offset (plot units)
  pm_lwd    = 0.9,           # stem line width

  # ── Scale bar ──────────────────────────────────────────────────────────────
  sb_length = 1000,          # bar length in genomic units (bp)
  sb_lwd    = 1.2,           # bar line width
  sb_tick_h = 0.06,          # height of the end-ticks (plot units)
  sb_gap    = 0.12,          # clearance below the deepest label to bar top

  # ── Deletion-insertion (delins) diagrams ────────────────────────────────────
  # Merged in from delins_addon.R; see delins() and .draw_delins() below.
  di_col_del    = "#F0997B",   # deleted region fill
  di_col_del_b  = "#993C1D",   # deleted region border / text
  di_col_rc     = "#85B7EB",   # RC-source / RC-insert fill
  di_col_rc_b   = "#185FA5",   # RC border / text
  di_col_ttaa   = "#5DCAA5",   # TTAA insertion fill
  di_col_ttaa_b = "#0F6E56",   # TTAA border / text
  di_col_ref    = "gray98",    # flanking reference fill
  di_col_ref_b  = "#888780",   # flanking reference border
  di_col_arc    = "#378ADD",   # RC crossing arcs
  di_col_text   = "#2C2C2A",   # track labels
  di_cex        = 0.70,        # text size throughout diagram
  di_lwd_arc    = 1.4          # arc line width
)


# ── 1.  Low-level utilities ───────────────────────────────────────────────────

# Return the first non-NULL, non-NA value from ...
.coalesce <- function(...) {
  for (x in list(...)) {
    if (!is.null(x) && length(x) > 0L && !is.na(x[[1L]])) return(x[[1L]])
  }
  NA_character_
}

# Colour for a gene: non-coding genes (those with a sublabel) always use
# neu_col regardless of strand; coding genes use fwd/rev by strand.
.gene_col <- function(strand, sublabel = NULL) {
  if (!is.null(sublabel)) return(GFM_STYLE$neu_col)
  switch(strand,
         "+" = GFM_STYLE$fwd_col,
         "-" = GFM_STYLE$rev_col,
         GFM_STYLE$neu_col)
}

# Kept for backwards compatibility
.strand_col <- function(s) .gene_col(s, NULL)


# ── 2.  User-facing constructors ──────────────────────────────────────────────

#' One exon block
#'
#' @param start,end  Genomic coordinates (any consistent numeric unit).
#' @param type       "cds"  -> tall box (default);  "utr"  -> shorter box.
#'
#' @return An object of class gfm_exon.
exon <- function(start, end, type = "cds") {
  stopifnot(
    is.numeric(start), is.numeric(end), end >= start,
    type %in% c("cds", "utr")
  )
  structure(
    list(start = as.numeric(start), end = as.numeric(end), type = type),
    class = "gfm_exon"
  )
}


#' A gene model
#'
#' @param name      Gene / locus name -- drawn in italics below the model.
#' @param strand    "+" (blue, chevrons right), "-" (red, chevrons left),
#'                  or "." (grey, no preference).
#' @param exons     List of exon() objects in any order.
#' @param sublabel  Optional second label line, e.g. "ncRNA", "pseudogene".
#' @param y_offset  Vertical shift in plot units -- use this to separate
#'                  overlapping genes on the same locus (e.g. -0.6).
#'
#' @return An object of class gfm_gene.
gene <- function(name, strand = "+", exons, sublabel = NULL, y_offset = 0) {
  stopifnot(strand %in% c("+", "-", "."))
  ex <- do.call(rbind, lapply(exons, function(e)
    data.frame(start = e$start, end = e$end, type = e$type,
               stringsAsFactors = FALSE)))
  structure(
    list(
      name     = as.character(name),
      locus    = as.character(name),   # true gene name, always set; name may
      # be "" for non-labelled isoforms
      strand   = strand,
      exons    = ex[order(ex$start), ],
      sublabel = sublabel,
      y_offset = as.numeric(y_offset),
      start    = min(ex$start),
      end      = max(ex$end)
    ),
    class = "gfm_gene"
  )
}


#' A construct / transgene annotation
#'
#' Drawn as a horizontal line with a directional arrowhead and a text label
#' above the gene track.
#'
#' @param label   Text for the annotation.  Use "\n" for line-breaks.
#' @param start   Left coordinate (genomic units).
#' @param end     Right coordinate.
#' @param strand  "+"  -> arrowhead at right end;
#'                "-"  -> arrowhead at left end.
#' @param level   Stacking level: 1 = nearest the gene track, higher = further
#'                above.  Multiple constructs at the same level will overlap.
#'                Accepts any numeric value, not just whole numbers -- e.g.
#'                level = 2.5 places a construct exactly halfway between the
#'                level-2 and level-3 slots. Spacing between levels is set
#'                by GFM_STYLE$ct_step.
#' @param label_x_offset  Per-construct horizontal nudge for the label only,
#'                in genomic units (plot x-axis units). Does not move the
#'                arrow. Positive shifts right, negative shifts left.
#'                Default NULL falls back to the global
#'                GFM_STYLE$ct_label_x_offset (itself 0 unless changed).
#'                Set explicitly (including 0) to override the global default
#'                for this construct only.
#' @param label_y_offset  Per-construct vertical nudge for the label only,
#'                in plot units. Does not move the arrow. Positive shifts up,
#'                negative shifts down. Useful for separating a wrapped
#'                two-line label from the arrow beneath it.
#'                Default NULL falls back to the global
#'                GFM_STYLE$ct_label_y_offset (itself 0 unless changed).
#'                Set explicitly (including 0) to override the global default
#'                for this construct only.
#'
#' @return An object of class gfm_construct.
construct <- function(label, start, end, strand = "+", level = 1,
                      label_x_offset = NULL, label_y_offset = NULL) {
  structure(
    list(
      label  = as.character(label),
      start  = as.numeric(start),
      end    = as.numeric(end),
      strand = strand,
      level  = as.numeric(level),
      label_x_offset = label_x_offset,  # NULL = use global default at draw time
      label_y_offset = label_y_offset   # NULL = use global default at draw time
    ),
    class = "gfm_construct"
  )
}


#' A genomic interval bracket
#'
#' Drawn as  |----| just below the gene track, with an italic label beneath.
#' Typically used to mark deletion alleles.
#'
#' @param label     Allele name or other short text.
#' @param start,end Coordinates of the interval.
#' @param y_offset  Fine vertical adjustment in plot units (shifts the bracket
#'                  relative to the gene it most closely corresponds to).
#'
#' @return An object of class gfm_bracket.
bracket <- function(label, start, end, y_offset = 0) {
  structure(
    list(
      label    = as.character(label),
      start    = as.numeric(start),
      end      = as.numeric(end),
      y_offset = as.numeric(y_offset)
    ),
    class = "gfm_bracket"
  )
}


#' A primer annotation
#'
#' Drawn as a small filled arrowhead ON the gene track backbone, at the
#' primer's 5' end position, pointing in the direction of extension.
#'
#' @param label     Short primer name (drawn above the arrowhead).
#' @param position  Genomic coordinate of the primer's 5' end.
#' @param strand    "+" = forward (arrowhead points right);
#'                  "-" = reverse (arrowhead points left).
#' @param y_offset  Vertical position in plot units -- set to match the
#'                  y_offset of the gene the primer sits on.
#'
#' @return An object of class gfm_primer.
#'
#' @examples
#' # Forward primer at position 1500 on the main gene track
#' primer("oHY001", 1500, "+")
#'
#' # Reverse primer on a gene that is offset downward
#' primer("oHY002", 2800, "-", y_offset = -0.6)
primer <- function(label, position, strand = "+", y_offset = 0) {
  stopifnot(strand %in% c("+", "-"))
  structure(
    list(
      label    = as.character(label),
      position = as.numeric(position),
      strand   = strand,
      y_offset = as.numeric(y_offset)
    ),
    class = "gfm_primer"
  )
}


#' A point mutation annotation
#'
#' Drawn as a lollipop — a thin vertical stem rising from the gene track
#' to a filled circle, with a label above.
#'
#' @param label     Mutation name or description (drawn in italics above
#'                  the circle). Use "\n" for a two-line label.
#' @param position  Genomic coordinate of the mutation.
#' @param y_offset  Vertical position of the stem base in plot units.
#'                  Set to match the y_offset of the affected gene.
#' @param stem_h    Override the stem height (GFM_STYLE$pm_stem_h) for
#'                  this specific mutation, e.g. to avoid clashing with
#'                  a neighbouring lollipop.
#' @param col       Override the colour (default: GFM_STYLE$pm_col).
#'
#' @return An object of class gfm_point_mut.
#'
#' @examples
#' point_mut("iw88", 8586540)
#' point_mut("iw88 W130*", 8586540, y_offset = -0.6, stem_h = 0.5)
point_mut <- function(label, position, y_offset = 0,
                      stem_h = NULL, col = NULL) {
  structure(
    list(
      label    = as.character(label),
      position = as.numeric(position),
      y_offset = as.numeric(y_offset),
      stem_h   = stem_h,   # NULL = use GFM_STYLE$pm_stem_h
      col      = col       # NULL = use GFM_STYLE$pm_col
    ),
    class = "gfm_point_mut"
  )
}


#' One genomic panel (one subplot in the final figure)
#'
#' @param genes      List of gfm_gene objects.
#' @param constructs List of gfm_construct objects (may be an empty list).
#' @param brackets   List of gfm_bracket objects (may be an empty list).
#' @param xlim       c(xmin, xmax) -- supply to fix x limits; otherwise the
#'                   range of all gene coordinates plus padding is used.
#' @param padding    Fractional padding applied to each x-side when xlim = NULL.
#'
#' @return An object of class gfm_panel.
#' A scale bar annotation
#'
#' Draws a horizontal scale bar with end-ticks and a label (e.g. "1 kb")
#' below the gene track, right-anchored to the panel's right edge by default.
#'
#' @param length   Bar length in genomic units (bp).  Defaults to
#'                 GFM_STYLE$sb_length (1000 bp).  The label is generated
#'                 automatically: multiples of 1000 are shown as "N kb",
#'                 others as "N bp".
#' @param x        Right edge of the bar in genomic coordinates.  NULL =
#'                 auto (flush with the right edge of the panel).
#' @param y_offset Vertical position of the bar top in plot units.  NULL =
#'                 auto (just below the deepest gene label).
#' @param label    Override the auto-generated label.  NULL = auto.
#'
#' @return An object of class gfm_scalebar.
#'
#' @examples
#' panel(genes = g1, scalebar = scalebar())          # 1 kb, auto-positioned
#' panel(genes = g1, scalebar = scalebar(500))       # 500 bp
#' panel(genes = g1, scalebar = scalebar(2000, label = "2 kb"))
scalebar <- function(length = NULL, x = NULL, y_offset = NULL,
                     label = NULL) {
  structure(
    list(
      length   = length,    # NULL = use GFM_STYLE$sb_length
      x        = x,         # NULL = right edge of panel
      y_offset = y_offset,  # NULL = auto below deepest label
      label    = label      # NULL = auto ("N kb" or "N bp")
    ),
    class = "gfm_scalebar"
  )
}


panel <- function(genes, constructs = list(), brackets = list(),
                  primers = list(), mutations = list(),
                  delins = list(), scalebar = NULL,
                  xlim = NULL, padding = 0.08) {
  structure(
    list(
      genes      = genes,
      constructs = constructs,
      brackets   = brackets,
      primers    = primers,
      mutations  = mutations,
      delins     = delins,
      scalebar   = scalebar,
      xlim       = xlim,
      padding    = as.numeric(padding)
    ),
    class = "gfm_panel"
  )
}


# ── Deletion-insertion (delins) diagrams ─────────────────────────────────────
# Merged in from delins_addon_0602.R (originally a separate file sourced
# after this one; now folded in directly so only one file is needed).

# ── 2a.  Delins constructor ───────────────────────────────────────────────────

#' A genomic deletion-insertion diagram element
#'
#' Draws a reference track and a mutant track in the panel's genomic coordinate
#' space, with crossing arcs showing that the RC-source interval is reverse-
#' complemented and reinserted at the deletion site.
#'
#' Corresponds to a variant of the form:
#'   chrN:g.<del_l>_<del_r>delins[RC(chrN:<rc_l>_<rc_r>)<extra_seq>]
#'
#' @param del_l,del_r   Genomic coordinates of the deletion breakpoints.
#' @param rc_l,rc_r     Genomic coordinates of the reverse-complement source
#'                      interval on the reference.
#' @param ttaa_bp       True size (bp) of the small insertion flanking the RC
#'                      segment (e.g. 4 for TTAA). Set to 0 to omit.
#' @param ttaa_label    Label text for the small insertion (default "TTAA").
#' @param ttaa_scale    Draw the small insertion this many times wider than its
#'                      actual size so it is visible at the panel scale.
#' @param y_ref         Bottom y-coordinate of the reference track strip
#'                      (panel plot units).  Set so this track clears the gene
#'                      models and their brackets above it.
#' @param y_mut         Bottom y-coordinate of the mutant track strip
#'                      (panel plot units).  Must be below y_ref.
#' @param track_h       Height of each track strip in plot units.
#' @param show_coords   Logical.  Draw rotated coordinate tick labels above the
#'                      reference track?  Requires vertical clearance above
#'                      y_ref + track_h; use xpd = NA in the device.
#' @param hgvs          Optional character string (e.g. HGVS notation) drawn
#'                      above the coordinate labels in monospace font.
#'
#' @return An object of class gfm_delins.
#'
#' @examples
#' di <- delins(
#'   del_l = 13955349, del_r = 13956643,
#'   rc_l  = 13956120, rc_r  = 13958465,
#'   y_ref = -1.8, y_mut = -3.2, track_h = 0.25
#' )
delins <- function(del_l, del_r, rc_l, rc_r,
                   ttaa_bp     = 4,
                   ttaa_label  = "TTAA",
                   ttaa_scale  = 8,
                   y_ref       = -1.8,
                   y_mut       = -3.2,
                   track_h     = 0.25,
                   ttaa_brk_drop = 0.45,
                   show_coords = TRUE,
                   hgvs        = NULL) {
  stopifnot(
    is.numeric(del_l), is.numeric(del_r), del_r > del_l,
    is.numeric(rc_l),  is.numeric(rc_r),  rc_r  > rc_l,
    y_mut < y_ref,
    track_h > 0
  )
  structure(
    list(
      del_l       = as.numeric(del_l),
      del_r       = as.numeric(del_r),
      rc_l        = as.numeric(rc_l),
      rc_r        = as.numeric(rc_r),
      ttaa_bp     = as.numeric(ttaa_bp),
      ttaa_label  = as.character(ttaa_label),
      ttaa_scale  = as.numeric(ttaa_scale),
      y_ref       = as.numeric(y_ref),
      y_mut       = as.numeric(y_mut),
      track_h     = as.numeric(track_h),
      ttaa_brk_drop = as.numeric(ttaa_brk_drop),
      show_coords = isTRUE(show_coords),
      hgvs        = hgvs
    ),
    class = "gfm_delins"
  )
}

# ── 2b.  Delins drawing helpers ───────────────────────────────────────────────

# Cubic Bezier arc in data coordinates, with an arrowhead at the destination.
# Control points cx0/cy0 and cx1/cy1 follow the same convention as the
# standalone delins_diagram_v3.R (vertical handles: cx == endpoint x).
.di_arc <- function(x0, y0, x1, y1, cx0, cy0, cx1, cy1,
                    col = "#378ADD", lwd = 1.5, lty = 2) {
  t  <- seq(0, 1, length.out = 80)
  bx <- (1-t)^3*x0 + 3*(1-t)^2*t*cx0 + 3*(1-t)*t^2*cx1 + t^3*x1
  by <- (1-t)^3*y0 + 3*(1-t)^2*t*cy0 + 3*(1-t)*t^2*cy1 + t^3*y1
  lines(bx, by, col = col, lwd = lwd, lty = lty)
  n <- length(bx)
  arrows(bx[n-1L], by[n-1L], bx[n], by[n],
         length = 0.08, angle = 25, col = col, lwd = lwd)
}

# Up-facing size bracket  |---|  with optional label centred below.
# y       = bottom of the bracket bar (label goes further below).
# tick_h  = height of the two end ticks (in plot units).
.di_size_bracket <- function(xl, xr, y, col, label = "", cex = 0.7,
                             tick_h = 0.03) {
  segments(xl, y,         xl, y + tick_h, col = col, lwd = 0.8, lend = "butt")
  segments(xr, y,         xr, y + tick_h, col = col, lwd = 0.8, lend = "butt")
  segments(xl, y + tick_h, xr, y + tick_h, col = col, lwd = 0.8, lend = "butt")
  if (nzchar(label))
    text((xl + xr) / 2, y - tick_h * 0.4,
         label, cex = cex, col = col, adj = c(0.5, 1))
}

# Main rendering function — called once per gfm_delins object in plot_panel().
# xl, xr: left and right x-limits of the panel (genomic coordinates).
.draw_delins <- function(di, xl, xr) {
  S  <- GFM_STYLE
  th <- di$track_h

  # Derived widths in genomic coordinates
  ins_w  <- di$rc_r - di$rc_l            # RC insert width = RC source length
  ttaa_w <- di$ttaa_bp * di$ttaa_scale   # symbolic TTAA draw width (0 = none)

  y_rt <- di$y_ref + th    # top of reference track strip
  y_mt <- di$y_mut + th    # top of mutant track strip

  # ── Reference track ───────────────────────────────────────────────────────
  # Full flanking DNA bar
  rect(xl, di$y_ref, xr, y_rt,
       col = S$di_col_ref, border = S$di_col_ref_b, lwd = 0.6)
  # Deleted region overlay
  rect(di$del_l, di$y_ref, di$del_r, y_rt,
       col    = adjustcolor(S$di_col_del, alpha.f = 0.5),
       border = S$di_col_del_b, lwd = 1)
  # RC source overlay
  rect(di$rc_l, di$y_ref, di$rc_r, y_rt,
       col    = adjustcolor(S$di_col_rc, alpha.f = 0.5),
       border = S$di_col_rc_b, lwd = 1)
  # Track label inside left end of track
  text(xl + (xr - xl) * 0.01, di$y_ref + th * 0.50,
       "Reference", cex = S$di_cex, col = S$di_col_text, adj = 0)

  # ── Coordinate tick marks and rotated labels above reference track ─────────
  # Labels require vertical clearance above y_ref + track_h; xpd = NA allows
  # drawing outside the nominal clip region.
  if (di$show_coords) {
    for (pos in c(di$del_l, di$del_r, di$rc_l, di$rc_r)) {
      col_t <- if (pos %in% c(di$del_l, di$del_r)) S$di_col_del_b
      else                                 S$di_col_rc_b
      lty_t <- if (pos %in% c(di$del_l, di$del_r)) 2L else 3L
      # Dashed vertical tick from track bottom through to just above top
      segments(pos, di$y_ref, pos, y_rt + th * 0.08,
               col = col_t, lwd = 0.8, lty = lty_t)
      # Rotated coordinate label (characters extend upward from anchor point)
      text(pos, y_rt + th * 0.10,
           labels = formatC(pos, format = "d", big.mark = ","),
           cex = S$di_cex, col = col_t,
           adj = c(0, 0), srt = 90, xpd = NA)
    }
  }

  # ── Optional HGVS title ───────────────────────────────────────────────────
  if (!is.null(di$hgvs)) {
    # Placed above the coordinate labels; requires ample y clearance.
    text((xl + xr) / 2, y_rt + th * 1.80,
         labels = di$hgvs,
         cex    = S$di_cex, col = S$di_col_text,
         adj    = c(0.5, 0), xpd = NA, family = "mono")
  }

  # ── Breakpoint trapezoid (drawn before arcs so arcs are on top) ───────────
  x_trap <- c(di$del_l, di$del_r, di$del_l + ins_w + ttaa_w, di$del_l)
  y_trap <- c(di$y_ref, di$y_ref, y_mt,                       y_mt)
  polygon(x_trap, y_trap,
          col = adjustcolor(S$di_col_del, alpha.f = 0.10), border = NA)

  # ── Breakpoint connector lines ────────────────────────────────────────────
  # Left breakpoint (del_l): same x in reference and mutant → vertical line.
  segments(di$del_l, di$y_ref, di$del_l, y_mt,
           col = adjustcolor(S$di_col_del_b, alpha.f = 0.55),
           lwd = 0.9, lty = 3)
  # Right breakpoint (del_r in ref → right junction of insert in mutant).
  segments(di$del_r,                  di$y_ref,
           di$del_l + ins_w + ttaa_w, y_mt,
           col = adjustcolor(S$di_col_del_b, alpha.f = 0.55),
           lwd = 0.9, lty = 3)

  # ── RC crossing arcs ──────────────────────────────────────────────────────
  # Arc 1: rc_l (reference bottom) → del_l + ins_w (mutant top, right end of
  #         RC insert).  Vertical Bezier handles produce an S-curve.
  # Arc 2: rc_r (reference bottom) → del_l (mutant top, left end of RC
  #         insert).  The two arcs cross, illustrating the RC inversion.
  arc_ctrl_y <- (di$y_ref + y_mt) / 2

  .di_arc(di$rc_l,          di$y_ref,
          di$del_l + ins_w, y_mt,
          di$rc_l,          arc_ctrl_y,
          di$del_l + ins_w, arc_ctrl_y,
          col = S$di_col_arc, lwd = S$di_lwd_arc, lty = "72")

  .di_arc(di$rc_r,  di$y_ref,
          di$del_l, y_mt,
          di$rc_r,  arc_ctrl_y,
          di$del_l, arc_ctrl_y,
          col = S$di_col_arc, lwd = S$di_lwd_arc, lty = "72")

  # ── Legend between tracks (right side, clear of arcs) ────────────────────
  # Three small coloured rectangles with labels identifying the block colours.
  # Positioned at arc_ctrl_y on the right end of the panel.
  {
    lsw  <- (xr - xl) * 0.028   # swatch width
    lsh  <- th * 0.42            # swatch height
    lsp  <- th * 0.58            # vertical spacing between entries
    lx0  <- xr - lsw            # swatch left edge (flush with right)
    ltx  <- lx0 - (xr - xl) * 0.008  # label x (just left of swatch)
    # Centre the three entries around arc_ctrl_y
    ly   <- arc_ctrl_y + lsp     # top entry centre

    leg <- list(
      list(col = S$di_col_ref,  border = S$di_col_ref_b,  lab = "Flanking DNA"),
      list(col = S$di_col_del,  border = S$di_col_del_b,  lab = "Deleted region"),
      list(col = S$di_col_rc,   border = S$di_col_rc_b,   lab = "RC insert")
    )
    for (i in seq_along(leg)) {
      yc <- ly - (i - 1L) * lsp
      rect(lx0, yc - lsh / 2, xr, yc + lsh / 2,
           col    = adjustcolor(leg[[i]]$col, alpha.f = 0.6),
           border = leg[[i]]$border, lwd = 0.7)
      text(ltx, yc, labels = leg[[i]]$lab,
           cex = S$di_cex * 0.88, col = S$di_col_text, adj = c(1, 0.5))
    }
  }

  # ── Mutant track ──────────────────────────────────────────────────────────
  # Full flanking DNA bar (drawn after arcs so it covers any arc overshoot)
  rect(xl, di$y_mut, xr, y_mt,
       col = S$di_col_ref, border = S$di_col_ref_b, lwd = 0.6)
  # RC insert block
  rect(di$del_l,          di$y_mut,
       di$del_l + ins_w,  y_mt,
       col    = adjustcolor(S$di_col_rc, alpha.f = 0.5),
       border = S$di_col_rc_b, lwd = 1)
  # TTAA (or other small insertion) block — omitted if ttaa_bp == 0
  if (di$ttaa_bp > 0 && ttaa_w > 0) {
    rect(di$del_l + ins_w,          di$y_mut,
         di$del_l + ins_w + ttaa_w, y_mt,
         col    = S$di_col_ttaa,
         border = S$di_col_ttaa_b, lwd = 1)
    #text(di$del_l + ins_w + ttaa_w / 2, di$y_mut + th * 0.50,
    #     di$ttaa_label, cex = S$di_cex, col = S$di_col_ttaa_b, font = 2)
  }

  # Left-pointing arrow inside RC block -- offset scales with panel width
  # so it remains visible regardless of the RC insert size.
  mid_rc  <- (di$del_l + di$del_l + ins_w) / 2
  arr_off <- (xr - xl) * 0.025
  arrows(mid_rc + arr_off, di$y_mut + th * 0.65,
         mid_rc - arr_off, di$y_mut + th * 0.65,
         length = 0.10, angle = 25, col = S$di_col_rc_b, lwd = 1.4)
  text(mid_rc, di$y_mut + th * 0.28,
       "reverse complement",
       cex = S$di_cex, col = S$di_col_rc_b, font = 3)

  # Track label inside left end of track
  text(xl + (xr - xl) * 0.01, di$y_mut + th * 0.50,
       "Mutant", cex = S$di_cex, col = S$di_col_text, adj = 0)

  # ── Size brackets below mutant track ─────────────────────────────────────
  brk_tick <- th * 0.24
  brk_y1   <- di$y_mut - th * 0.80
  brk_y2   <- di$y_mut - th * (0.80 + di$ttaa_brk_drop)

  .di_size_bracket(
    di$del_l, di$del_l + ins_w,
    brk_y1, S$di_col_rc_b,
    label  = sprintf("RC insert  %s bp",
                     formatC(round(ins_w), format = "d", big.mark = ",")),
    cex    = S$di_cex, tick_h = brk_tick
  )
  if (di$ttaa_bp > 0 && ttaa_w > 0) {
    .di_size_bracket(
      di$del_l + ins_w, di$del_l + ins_w + ttaa_w,
      brk_y2, S$di_col_ttaa_b,
      label  = di$ttaa_label,
      cex    = S$di_cex, tick_h = brk_tick
    )
  }
}



# ── 3.  GTF / GFF3 import ─────────────────────────────────────────────────────

#' Parse a GTF or GFF3 annotation file
#'
#' Supports plain text and gzip-compressed (.gz) files.  The attribute format
#' (GTF-style key "value" pairs vs GFF3-style key=value pairs) is detected
#' automatically from the first data line.
#'
#' WormBase GFF3 is handled correctly: the human-readable locus name
#' (e.g. "acs-1") is recovered from the \code{locus=} attribute on CDS rows,
#' and the cosmid sequence name (e.g. "F46E10.17") is used as gene_id.
#' Exon-only rows (which carry only \code{Parent=Transcript:XXX.N}) have their
#' gene_id back-derived by stripping the isoform suffix from the transcript ID.
#'
#' @param file      Path to the GTF or GFF3 file (may end in .gz).
#' @param features  Feature types to retain.  The defaults cover everything
#'                  needed to reconstruct exon / CDS / UTR gene models.
#' @param seqnames  Character vector of chromosome names to keep.  NULL = all.
#'
#' @return A data.frame of class "gfm_gtf" with columns:
#'   seqname, source, feature, start, end, score, strand, frame, attributes,
#'   gene_id, gene_name, transcript_id, gene_biotype.
#'
#' @examples
#' gtf <- read_gtf("WS298.gff3.gz")
#' gtf <- read_gtf("gencode.v46.annotation.gtf.gz", seqnames = "chr17")
read_gtf <- function(file,
                     features = c("exon", "CDS",
                                  "UTR", "five_prime_UTR", "three_prime_UTR",
                                  "five_prime_utr", "three_prime_utr"),
                     seqnames = NULL) {

  # ── Open file (plain or gzip) ─────────────────────────────────────────────
  con   <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file) else file(file)
  lines <- readLines(con, warn = FALSE)
  close(con)

  # Strip comment / header lines
  lines <- lines[!grepl("^#", lines) & nzchar(trimws(lines))]
  if (length(lines) == 0L)
    stop("No data records found in '", file, "' (all lines were comments).")

  # ── Read as 9-column tab-delimited table ──────────────────────────────────
  gtf <- read.table(
    text             = lines,
    sep              = "\t",
    quote            = "",
    comment.char     = "",
    stringsAsFactors = FALSE,
    fill             = TRUE,
    col.names        = c("seqname", "source", "feature",
                         "start",   "end",    "score",
                         "strand",  "frame",  "attributes")
  )
  gtf$start <- as.integer(gtf$start)
  gtf$end   <- as.integer(gtf$end)

  # ── Filter chromosomes and features ───────────────────────────────────────
  if (!is.null(seqnames))
    gtf <- gtf[gtf$seqname %in% seqnames, ]

  gtf <- gtf[gtf$feature %in% features, ]

  if (nrow(gtf) == 0L) {
    warning("No records remain after filtering.  ",
            "Check the 'features' and 'seqnames' arguments.")
    class(gtf) <- c("gfm_gtf", "data.frame")
    return(gtf)
  }

  # ── Detect attribute format ───────────────────────────────────────────────
  # GTF:  gene_id "ENSG000..."; transcript_id "ENST...";
  # GFF3: ID=...; Parent=...; Name=...
  first_attr <- gtf$attributes[1L]
  is_gff3    <- grepl("=", first_attr) && !grepl('"', first_attr)
  parser     <- if (is_gff3) .parse_gff3_attrs else .parse_gtf_attrs

  # ── Parse every attribute string into a named list ────────────────────────
  attrs_list <- lapply(gtf$attributes, parser)

  if (is_gff3) {
    # WormBase GFF3 structure (key rows):
    #   gene   ID=Gene:WBGene00023193; sequence_name=Y74C9A.6; biotype=snoRNA
    #   snoRNA ID=Transcript:Y74C9A.6; Parent=Gene:WBGene00023193
    #   exon   Parent=Transcript:Y74C9A.6
    #   CDS    Name=Y74C9A.3; locus=homt-1; Parent=Transcript:Y74C9A.3.1
    #
    # The gene record is the authoritative source of biotype and cosmid name.
    # Re-read the file here to build sequence_name -> (display_name, biotype).

    # ── Step 0: gene-level map from "gene" feature rows ──────────────────────
    con2 <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file) else file(file)
    all_raw <- readLines(con2, warn = FALSE)
    close(con2)
    gene_lines <- all_raw[!grepl("^#", all_raw) & grepl("\tgene\t", all_raw)]

    gene_map <- NULL
    if (length(gene_lines) > 0L) {
      g_rec <- read.table(text = gene_lines, sep = "\t", quote = "",
                          comment.char = "", stringsAsFactors = FALSE,
                          fill = TRUE,
                          col.names = c("seqname","source","feature",
                                        "start","end","score",
                                        "strand","frame","attributes"))
      g_attrs  <- lapply(g_rec$attributes, .parse_gff3_attrs)
      g_seqnm  <- .extract_attr(g_attrs, "sequence_name")
      g_locus  <- .extract_attr(g_attrs, "locus")
      g_bio    <- .extract_attr(g_attrs, "biotype")
      g_name   <- ifelse(!is.na(g_locus), g_locus, g_seqnm)
      gene_map <- data.frame(seq_name = g_seqnm, display_name = g_name,
                             biotype = g_bio, stringsAsFactors = FALSE)
      gene_map <- gene_map[!is.na(gene_map$seq_name) &
                             !duplicated(gene_map$seq_name), ]
    }

    raw_name  <- .extract_attr(attrs_list, "Name")
    raw_locus <- .extract_attr(attrs_list, "locus")

    # Parent: take first comma-separated value, strip type prefix
    raw_parent_full <- .extract_attr(attrs_list, "Parent")
    raw_parent <- sapply(raw_parent_full, function(p) {
      if (is.na(p)) return(NA_character_)
      p <- strsplit(p, ",", fixed = TRUE)[[1L]][1L]
      sub("^[A-Za-z]+:", "", p)
    }, USE.NAMES = FALSE)

    parent_prefix <- sub(":.*", "", raw_parent_full)
    parent_prefix[is.na(parent_prefix)] <- ""

    # gene_id from CDS Name= ; for exon/UTR rows derive from Parent,
    # stripping trailing version number only if a dot remains afterwards
    derived_id <- sapply(raw_parent, function(p) {
      if (is.na(p)) return(NA_character_)
      stripped <- sub("\\.[0-9]+$", "", p)
      if (grepl("\\.", stripped)) stripped else p
    }, USE.NAMES = FALSE)

    gene_id_raw <- ifelse(!is.na(raw_name), raw_name, derived_id)
    gtf$gene_id <- sub("[a-z]+$", "", gene_id_raw)   # C10C6.7b -> C10C6.7

    gtf$transcript_id <- raw_parent

    # Expand multi-parent rows (e.g. CDS shared by two transcripts).
    # WormBase writes:  Parent=Transcript:F30F8.8.1,Transcript:F30F8.8.2
    # Taking only the first parent means the second transcript gets no CDS.
    # Fix: duplicate the row for each extra parent.
    multi <- grepl(",", raw_parent_full, fixed = TRUE) & !is.na(raw_parent_full)
    if (any(multi)) {
      extra_rows <- lapply(which(multi), function(i) {
        parents <- strsplit(raw_parent_full[i], ",", fixed = TRUE)[[1L]]
        parents <- sub("^[A-Za-z]+:", "", trimws(parents))
        # First parent already in the table; duplicate for the rest
        if (length(parents) < 2L) return(NULL)
        do.call(rbind, lapply(parents[-1L], function(par) {
          r <- gtf[i, ]
          r$transcript_id <- par
          r
        }))
      })
      extra_rows <- do.call(rbind, extra_rows[!sapply(extra_rows, is.null)])
      if (!is.null(extra_rows) && nrow(extra_rows) > 0L)
        gtf <- rbind(gtf, extra_rows)
    }

    # Recompute per-row vectors from gtf$attributes now that the table may
    # have been expanded by the multi-parent duplication above.
    attrs2        <- lapply(gtf$attributes, .parse_gff3_attrs)
    raw_locus2    <- .extract_attr(attrs2, "locus")
    raw_parent2   <- .extract_attr(attrs2, "Parent")
    parent_prefix2 <- sub(":.*", "", raw_parent2)
    parent_prefix2[is.na(parent_prefix2)] <- ""

    # gene_name: locus from CDS rows, propagated to sibling exon/UTR rows
    gtf$gene_name <- ifelse(!is.na(raw_locus2), raw_locus2, NA_character_)
    has_locus <- !is.na(raw_locus2)
    if (any(has_locus)) {
      locus_map <- unique(gtf[has_locus, c("gene_id", "gene_name")])
      locus_map <- locus_map[!duplicated(locus_map$gene_id), ]
      missing   <- is.na(gtf$gene_name)
      m         <- match(gtf$gene_id[missing], locus_map$gene_id)
      filled    <- locus_map$gene_name[m]
      gtf$gene_name[missing] <- ifelse(!is.na(filled), filled,
                                       gtf$gene_name[missing])
    }

    # Fill remaining NA gene_names and assign biotype from gene_map
    if (!is.null(gene_map)) {
      m2 <- match(gtf$gene_id, gene_map$seq_name)
      still_na <- is.na(gtf$gene_name)
      gtf$gene_name[still_na] <- gene_map$display_name[m2[still_na]]
      gtf$gene_biotype <- gene_map$biotype[m2]
      gtf$gene_biotype[is.na(gtf$gene_biotype) &
                         parent_prefix2 == "Pseudogene"] <- "pseudogene"
    } else {
      gtf$gene_name[is.na(gtf$gene_name)] <- gtf$gene_id[is.na(gtf$gene_name)]
      gtf$gene_biotype <- ifelse(parent_prefix2 == "Pseudogene",
                                 "pseudogene", NA_character_)
    }

  } else {
    # ── Standard GTF path (Ensembl, GENCODE, etc.) ───────────────────────────
    gtf$gene_id       <- .extract_attr(attrs_list,
                                       c("gene_id",  "gene", "geneID"))
    gtf$gene_name     <- .extract_attr(attrs_list,
                                       c("gene_name", "Name", "gene_id", "gene"))
    gtf$transcript_id <- .extract_attr(attrs_list,
                                       c("transcript_id", "Parent", "ID"))
    gtf$gene_biotype  <- .extract_attr(attrs_list,
                                       c("gene_biotype", "transcript_biotype",
                                         "gene_type",    "biotype"))

    missing_nm <- is.na(gtf$gene_name)
    gtf$gene_name[missing_nm] <- gtf$gene_id[missing_nm]
  }

  class(gtf) <- c("gfm_gtf", "data.frame")
  message(sprintf("read_gtf: retained %d records from '%s'.",
                  nrow(gtf), basename(file)))
  gtf
}


# ── GTF / GFF3 attribute parsers (internal) ────────────────────────────

# GTF:  gene_id "value"; key2 "value2";
.parse_gtf_attrs <- function(s) {
  m    <- gregexpr('([A-Za-z_][A-Za-z0-9_]*)\\s+"([^"]*)"', s, perl = TRUE)
  hits <- regmatches(s, m)[[1L]]
  if (length(hits) == 0L) return(list())
  kv     <- regmatches(hits,
                       regexec('^(\\S+)\\s+"([^"]*)"$', hits, perl = TRUE))
  keys   <- sapply(kv, `[[`, 2L)
  values <- sapply(kv, `[[`, 3L)
  setNames(as.list(values), keys)
}

# GFF3: key=value;key2=value2
.parse_gff3_attrs <- function(s) {
  parts <- strsplit(s, ";", fixed = TRUE)[[1L]]
  parts <- trimws(parts[nzchar(trimws(parts))])
  out   <- list()
  for (p in parts) {
    kv <- strsplit(p, "=", fixed = TRUE)[[1L]]
    if (length(kv) == 2L) out[[trimws(kv[1L])]] <- trimws(kv[2L])
  }
  out
}

# Extract a single named attribute from a list-of-attribute-lists.
# 'keys' may be a vector (tried in order) or a single string.
.extract_attr <- function(attrs_list, keys) {
  sapply(attrs_list, function(a) {
    for (k in keys) {
      v <- a[[k]]
      if (!is.null(v) && nzchar(v)) return(v)
    }
    NA_character_
  }, USE.NAMES = FALSE)
}


# Internal helper: strip trailing isoform letter(s) from cosmid-style gene
# names so that e.g. F30F8.10a, F30F8.10b, F30F8.10c are all recognised as
# belonging to the same gene F30F8.10.
# Names that don't follow the cosmid pattern (acs-1, taf-5, apb-3) are
# returned unchanged.
# Examples:
#   F30F8.10a  -> F30F8.10
#   Y74C9A.2a  -> Y74C9A.2
#   F30F8.5b   -> F30F8.5
#   taf-5      -> taf-5      (unchanged)
#   acs-1      -> acs-1      (unchanged)
.base_gene_name <- function(nm) {
  # Match: one or more uppercase letters/digits, a dot, one or more digits,
  # then one or more trailing lowercase letters (the isoform suffix).
  sub("^([A-Z0-9]+\\.[0-9]+)[a-z]+$", "\\1", nm)
}


# Internal helper: given exon and CDS data.frames (each with $start, $end),
# return a data.frame of UTR intervals -- the portions of exons not covered
# by any CDS interval.  Handles any number of overlapping CDS blocks per exon.
.compute_utrs <- function(exon_df, cds_df) {
  if (nrow(exon_df) == 0L || nrow(cds_df) == 0L)
    return(data.frame(start = integer(0), end = integer(0)))

  utr_segs <- list()

  for (i in seq_len(nrow(exon_df))) {
    es <- exon_df$start[i]
    ee <- exon_df$end[i]

    # CDS blocks overlapping this exon, sorted by start
    ov <- cds_df[cds_df$start <= ee & cds_df$end >= es, ]
    ov <- ov[order(ov$start), ]

    if (nrow(ov) == 0L) {
      # No CDS at all in this exon -- the whole thing is UTR
      utr_segs[[length(utr_segs) + 1L]] <- c(es, ee)
      next
    }

    # Walk along the exon, collecting gaps between CDS blocks
    pos <- es
    for (j in seq_len(nrow(ov))) {
      cs <- max(ov$start[j], es)
      ce <- min(ov$end[j],   ee)
      if (cs > pos)
        utr_segs[[length(utr_segs) + 1L]] <- c(pos, cs - 1L)
      pos <- ce + 1L
    }
    if (pos <= ee)
      utr_segs[[length(utr_segs) + 1L]] <- c(pos, ee)
  }

  if (length(utr_segs) == 0L)
    return(data.frame(start = integer(0), end = integer(0)))

  do.call(rbind, lapply(utr_segs, function(s)
    data.frame(start = as.integer(s[1L]), end = as.integer(s[2L]))))
}


#' Convert GTF records into gene model objects
#'
#' By default (all_transcripts = FALSE), each unique gene_id becomes one
#' gfm_gene, using the transcript with the most exon records.
#'
#' Set all_transcripts = TRUE to get one gfm_gene per transcript, stacked
#' vertically within each gene.  This is the right mode for showing
#' alternative splicing.
#'
#' @param gtf              Output of read_gtf().
#' @param gene_names       Keep only genes whose gene_name is in this vector.
#'                         NULL = keep all genes in the GTF.
#' @param region           c(seqname, start, end) -- keep only genes that
#'                         overlap this genomic window.  NULL = whole file.
#' @param transcript_ids   Restrict to these specific transcript IDs.  In
#'                         single-transcript mode this overrides the
#'                         "most exons" heuristic; in all_transcripts mode it
#'                         acts as a whitelist.
#' @param all_transcripts  If FALSE (default), one gfm_gene per gene_id.
#'                         If TRUE, one gfm_gene per transcript_id, auto-
#'                         stacked within each gene using transcript_spacing.
#' @param transcript_spacing  Vertical distance (plot units) between stacked
#'                         isoforms when all_transcripts = TRUE.  Negative
#'                         values stack downward (default -0.55).
#' @param label_isoforms   When all_transcripts = TRUE:
#'                         "first"  -- gene name shown only on the first
#'                                     isoform, others unlabelled (default).
#'                         "all"    -- every isoform labelled with gene name.
#'                         "txid"   -- every isoform labelled with its
#'                                     transcript ID (useful for debugging).
#' @param biotype_sublabel If TRUE (default), non-protein-coding genes get
#'                         their biotype as a sublabel (e.g. "ncRNA").
#' @param y_offsets        Named numeric vector of per-gene y_offset overrides,
#'                         applied to the FIRST (top) isoform of each gene;
#'                         subsequent isoforms are offset relative to that.
#'                         e.g. c("acs-1" = 0, "hpo-26" = -1.2).
#'                         In single-transcript mode, offsets each gene model.
#'
#' @return Named list of gfm_gene objects.
#'   single-transcript mode: names are gene_name.
#'   all_transcripts mode:   names are transcript_id (use names() to inspect).
#'
#' @examples
#' gtf <- read_gtf("WS298.gff3.gz")
#'
#' # One representative transcript per gene (default):
#' genes <- genes_from_gtf(gtf, gene_names = c("acs-1", "hpo-26"))
#'
#' # All isoforms, stacked downward:
#' genes <- genes_from_gtf(gtf, gene_names = "acs-1",
#'                          all_transcripts = TRUE)
#'
#' # All isoforms, wider spacing, label every isoform with its transcript ID:
#' genes <- genes_from_gtf(gtf, gene_names = "acs-1",
#'                          all_transcripts    = TRUE,
#'                          transcript_spacing = -0.7,
#'                          label_isoforms     = "txid")
genes_from_gtf <- function(gtf,
                           gene_names         = NULL,
                           region             = NULL,
                           transcript_ids     = NULL,
                           all_transcripts    = FALSE,
                           transcript_spacing = -0.55,
                           label_isoforms     = "first",
                           biotype_sublabel   = TRUE,
                           y_offsets          = NULL) {

  # ── Validate / repair class ───────────────────────────────────────────────
  if (!inherits(gtf, "gfm_gtf")) {
    required <- c("seqname", "feature", "start", "end", "strand",
                  "gene_id", "gene_name", "transcript_id")
    missing_cols <- setdiff(required, names(gtf))
    if (length(missing_cols) > 0L)
      stop("'gtf' is missing columns: ", paste(missing_cols, collapse = ", "),
           ".\n  Use read_gtf() to parse the annotation file, or ",
           "save_gtf_cache() / load_gtf_cache() to cache it as an RDS.\n",
           "  Do not save/reload via write.csv/read.csv -- it strips the class.")
    warning("'gtf' is a plain data.frame, not a gfm_gtf object.  ",
            "Re-attaching class.  Prefer save_gtf_cache() / load_gtf_cache().")
    class(gtf) <- c("gfm_gtf", "data.frame")
  }

  stopifnot(label_isoforms %in% c("first", "all", "txid", "none"))

  # ── Filter records ────────────────────────────────────────────────────────
  if (!is.null(region)) {
    gtf <- gtf[
      gtf$seqname == as.character(region[1]) &
        gtf$end     >= as.integer(region[2])   &
        gtf$start   <= as.integer(region[3]),
    ]
  }
  if (!is.null(gene_names))
    gtf <- gtf[!is.na(gtf$gene_name) & gtf$gene_name %in% gene_names, ]
  if (!is.null(transcript_ids))
    gtf <- gtf[!is.na(gtf$transcript_id) & gtf$transcript_id %in% transcript_ids, ]

  if (nrow(gtf) == 0L) {
    warning("No GTF records match the specified filters.")
    return(list())
  }

  # ── Internal helper: build exon list from a single-transcript data.frame ──
  #
  # UTR inference (for WormBase GFF3 and similar files):
  # When a file has CDS rows and exon rows but no explicit UTR rows, the UTR
  # is computed as the portion of each exon interval not covered by any CDS
  # interval.  Explicit UTR feature rows always take priority when present.
  .build_exon_list <- function(td) {
    cds_d <- td[td$feature == "CDS", ]
    utr_d <- td[td$feature %in% c("UTR",
                                  "five_prime_UTR",  "three_prime_UTR",
                                  "five_prime_utr",  "three_prime_utr"), ]
    ex_d  <- td[td$feature == "exon", ]

    exon_list <- list()

    if (nrow(cds_d) > 0L) {
      # Add CDS blocks
      for (i in seq_len(nrow(cds_d)))
        exon_list[[length(exon_list) + 1L]] <-
          exon(cds_d$start[i], cds_d$end[i], "cds")

      if (nrow(utr_d) > 0L) {
        # Explicit UTR rows present -- use them directly.
        # Skip zero-length features (start == end) which can occur in
        # WormBase GFF3 when the UTR is only 1 bp.
        for (i in seq_len(nrow(utr_d))) {
          if (utr_d$end[i] <= utr_d$start[i]) next
          exon_list[[length(exon_list) + 1L]] <-
            exon(utr_d$start[i], utr_d$end[i], "utr")
        }
      } else if (nrow(ex_d) > 0L) {
        # No explicit UTR rows -- infer UTR as exon minus CDS
        utr_inferred <- .compute_utrs(ex_d, cds_d)
        for (i in seq_len(nrow(utr_inferred)))
          exon_list[[length(exon_list) + 1L]] <-
            exon(utr_inferred$start[i], utr_inferred$end[i], "utr")
      }

    } else if (nrow(ex_d) > 0L) {
      # No CDS at all (ncRNA, snoRNA, pseudogene, etc.) -- draw at utr_h
      # so they are visually shorter than protein-coding exons.
      for (i in seq_len(nrow(ex_d)))
        exon_list[[length(exon_list) + 1L]] <-
          exon(ex_d$start[i], ex_d$end[i], "utr")
    }

    exon_list
  }

  # ── Branch: all transcripts vs. single representative ─────────────────────
  gene_ids <- unique(gtf$gene_id[!is.na(gtf$gene_id)])

  if (!all_transcripts) {

    # ── Single-transcript mode (original behaviour) ────────────────────────
    gene_list <- lapply(gene_ids, function(gid) {

      gd       <- gtf[!is.na(gtf$gene_id) & gtf$gene_id == gid, ]
      gname    <- .coalesce(gd$gene_name   [!is.na(gd$gene_name)][1L],    gid)
      gstrand  <- .coalesce(gd$strand      [!is.na(gd$strand)][1L],       ".")
      gbiotype <- .coalesce(gd$gene_biotype[!is.na(gd$gene_biotype)][1L])

      txids <- unique(gd$transcript_id[!is.na(gd$transcript_id)])
      if (length(txids) > 1L) {
        if (!is.null(transcript_ids) && any(txids %in% transcript_ids)) {
          txids <- intersect(txids, transcript_ids)[1L]
        } else {
          n_ex  <- sapply(txids, function(tid)
            sum(!is.na(gd$transcript_id) & gd$transcript_id == tid &
                  gd$feature == "exon"))
          txids <- txids[which.max(n_ex)][1L]
        }
      }

      td <- if (length(txids) == 1L && !is.na(txids))
        gd[!is.na(gd$transcript_id) & gd$transcript_id == txids, ] else gd

      exon_list <- .build_exon_list(td)
      if (length(exon_list) == 0L) return(NULL)

      sublabel <- if (biotype_sublabel && !is.na(gbiotype) &&
                      gbiotype != "protein_coding") gbiotype else NULL
      yo <- if (!is.null(y_offsets) && gname %in% names(y_offsets))
        as.numeric(y_offsets[[gname]]) else 0

      gene(gname, gstrand, exon_list, sublabel = sublabel, y_offset = yo)
    })

    gene_list <- gene_list[!sapply(gene_list, is.null)]
    names(gene_list) <- sapply(gene_list, `[[`, "name")

  } else {

    # ── All-transcripts mode ───────────────────────────────────────────────
    # Group by gene_name, not gene_id.  In WormBase GFF3 each isoform gets
    # its own gene_id (e.g. F46E10.1a, F46E10.1b), so grouping by gene_id
    # yields one transcript per group and spacing never fires.  Grouping by
    # gene_name (e.g. "acs-1") correctly collects all isoforms together.
    gene_list <- list()

    # Group by gene_name.  With the gene/mRNA hierarchy now used in read_gtf,
    # all isoforms of F30F8.10 share the same gene_name, so no name-stripping
    # heuristics are needed here.
    unique_gnames <- unique(gtf$gene_name[!is.na(gtf$gene_name)])

    for (gname in unique_gnames) {

      gd       <- gtf[!is.na(gtf$gene_name) & gtf$gene_name == gname, ]
      gstrand  <- .coalesce(gd$strand      [!is.na(gd$strand)][1L],       ".")
      gbiotype <- .coalesce(gd$gene_biotype[!is.na(gd$gene_biotype)][1L])

      sublabel <- if (biotype_sublabel && !is.na(gbiotype) &&
                      gbiotype != "protein_coding") gbiotype else NULL

      base_yo <- if (!is.null(y_offsets) && gname %in% names(y_offsets))
        as.numeric(y_offsets[[gname]]) else 0

      # All transcript IDs for this gene, sorted for deterministic order
      txids <- sort(unique(gd$transcript_id[!is.na(gd$transcript_id)]))

      k_drawn <- 0L
      for (tid in txids) {
        td <- gd[!is.na(gd$transcript_id) & gd$transcript_id == tid, ]

        exon_list <- .build_exon_list(td)
        if (length(exon_list) == 0L) next

        yo <- base_yo + k_drawn * transcript_spacing
        k_drawn <- k_drawn + 1L

        lbl <- switch(label_isoforms,
                      "first" = if (k_drawn == 1L) gname else "",
                      "all"   = gname,
                      "txid"  = tid,
                      "none"  = ""
        )
        sub <- if (k_drawn == 1L) sublabel else NULL

        g_obj       <- gene(lbl, gstrand, exon_list, sublabel = sub, y_offset = yo)
        g_obj$locus <- gname
        gene_list[[tid]] <- g_obj
      }
    }
  }

  # ── Final cleanup: replace any remaining WBGene IDs with the list key ──
  # The list key (transcript_id, e.g. "C10C6.8") is always the correct
  # cosmid name -- simply overwrite name and locus when they are WBGene IDs.
  for (k in names(gene_list)) {
    if (!is.null(gene_list[[k]]$name) &&
        !is.na(gene_list[[k]]$name) &&
        grepl("^WBGene", gene_list[[k]]$name)) {
      gene_list[[k]]$name  <- k
      gene_list[[k]]$locus <- k
    } else if (!is.null(gene_list[[k]]$locus) &&
               !is.na(gene_list[[k]]$locus) &&
               grepl("^WBGene", gene_list[[k]]$locus)) {
      gene_list[[k]]$locus <- k
    }
  }

  gene_list
}


#' print method for a parsed GTF object
print.gfm_gtf <- function(x, ...) {
  cat(sprintf(
    "gfm_gtf  [%d rows x %d cols]\n  chromosomes : %s\n  features    : %s\n  unique genes: %d\n",
    nrow(x), ncol(x),
    paste(sort(unique(x$seqname)),              collapse = ", "),
    paste(sort(unique(x$feature)),              collapse = ", "),
    length(unique(x$gene_id[!is.na(x$gene_id)]))
  ))
  invisible(x)
}


#' Save a parsed GTF object to disk for fast reloading
#'
#' Uses R's native RDS format, which preserves the "gfm_gtf" class and every
#' column type exactly -- unlike CSV, which discards class attributes and can
#' silently alter column types on reload.
#'
#' Typical workflow to avoid re-parsing a large GFF3 on every session:
#'
#'   # Once (slow):
#'   gtf <- read_gtf("WS298.gff3.gz")
#'   save_gtf_cache(gtf, "WS298_cache.rds")
#'
#'   # Every subsequent session (fast):
#'   gtf <- load_gtf_cache("WS298_cache.rds")
#'
#' @param gtf   A gfm_gtf data.frame returned by read_gtf().
#' @param file  Path for the output .rds file.
#'
#' @return Invisibly the file path.
save_gtf_cache <- function(gtf, file) {
  if (!inherits(gtf, "gfm_gtf"))
    stop("'gtf' must be a gfm_gtf object (output of read_gtf()).")
  saveRDS(gtf, file = file)
  message(sprintf("save_gtf_cache: wrote %d rows to '%s'.", nrow(gtf), file))
  invisible(file)
}


#' Load a previously cached GTF object
#'
#' Reads an RDS file written by save_gtf_cache() and confirms the returned
#' object is a valid gfm_gtf before handing it back.
#'
#' @param file  Path to the .rds file created by save_gtf_cache().
#'
#' @return A gfm_gtf data.frame ready to pass to genes_from_gtf().
load_gtf_cache <- function(file) {
  gtf <- readRDS(file)
  if (!inherits(gtf, "gfm_gtf"))
    stop("'", file, "' does not contain a gfm_gtf object.  ",
         "Was it saved with save_gtf_cache()?")
  message(sprintf("load_gtf_cache: loaded %d rows from '%s'.", nrow(gtf), file))
  gtf
}


# ── 4.  Internal layout helpers ───────────────────────────────────────────────

# x limits for one panel
.panel_xlim <- function(p) {
  if (!is.null(p$xlim)) return(as.numeric(p$xlim))
  x0  <- min(sapply(p$genes, `[[`, "start"))
  x1  <- max(sapply(p$genes, `[[`, "end"))
  # Expand to include the full arrowhead extent of each primer.
  # pr_w depends on xr, so we solve iteratively: compute a first-pass xr
  # from gene extent, derive pr_w, then compute the true expanded range.
  if (length(p$primers) > 0L) {
    xr_est <- (x1 - x0) * (1 + 2 * p$padding)   # rough estimate
    pr_w   <- xr_est * GFM_STYLE$pr_w_frac
    for (pr in p$primers) {
      if (pr$strand == "+") {
        x0 <- min(x0, pr$position)
        x1 <- max(x1, pr$position + pr_w)
      } else {
        x0 <- min(x0, pr$position - pr_w)
        x1 <- max(x1, pr$position)
      }
    }
  }
  pad <- (x1 - x0) * p$padding
  c(x0 - pad, x1 + pad)
}

# y limits for one panel (auto-scaled to content)
.panel_ylim <- function(p) {
  # Top: clear the highest construct level plus a margin
  n_lev <- if (length(p$constructs) > 0L)
    max(sapply(p$constructs, `[[`, "level")) else 0L
  ymax  <- GFM_STYLE$ct_base + n_lev * GFM_STYLE$ct_step + 0.25
  # Primer extents: computed now, incorporated into ymin/ymax below
  pr_top_ext <- if (length(p$primers) > 0L)
    max(sapply(p$primers, `[[`, "y_offset")) +
    GFM_STYLE$pr_h + GFM_STYLE$lpr_gap + 0.20
  else -Inf
  pr_bot_ext <- if (length(p$primers) > 0L)
    min(sapply(p$primers, `[[`, "y_offset")) - GFM_STYLE$pr_h
  else Inf
  ymax <- max(ymax, pr_top_ext)


  # Bottom: deepest gene track + its labels
  # Use the same box-bottom logic as the label pass in plot_panel.
  deep_y   <- min(sapply(p$genes, `[[`, "y_offset"))
  deep_gene <- p$genes[[which.min(sapply(p$genes, `[[`, "y_offset"))]]
  deep_box_h <- if (!is.null(deep_gene$sublabel)) GFM_STYLE$utr_h
  else GFM_STYLE$cds_h
  has_sub    <- any(!sapply(p$genes, function(g) is.null(g$sublabel)))
  label_gap  <- if (has_sub) GFM_STYLE$lsub_gap else GFM_STYLE$lname_gap
  text_h     <- GFM_STYLE$cex * 0.25          # approximate descender allowance
  ymin_lab   <- deep_y - deep_box_h - label_gap - text_h

  # Brackets may extend below the gene labels
  ymin_brk <- if (length(p$brackets) > 0L)
    min(sapply(p$brackets, function(b)
      b$y_offset - GFM_STYLE$cds_h -
        GFM_STYLE$brk_gap - GFM_STYLE$brk_tick - 0.20))
  else
    Inf

  ymin_di <- if (!is.null(p$delins) && length(p$delins) > 0L)
    min(sapply(p$delins, function(di) di$y_mut - di$track_h * 2.0))
  else Inf

  # Point mutations: lollipop tops sit above y_offset + stem_h
  if (!is.null(p$mutations) && length(p$mutations) > 0L) {
    pm_tops <- sapply(p$mutations, function(m) {
      sh <- if (!is.null(m$stem_h)) m$stem_h else GFM_STYLE$pm_stem_h
      m$y_offset + sh + 0.20   # stem + circle + label clearance
    })
    ymax <- max(ymax, max(pm_tops))
  }

  # Scale bar sits below the deepest content
  ymin_sb <- if (!is.null(p$scalebar))
    min(ymin_lab, ymin_brk, pr_bot_ext, ymin_di) -
    GFM_STYLE$sb_gap - GFM_STYLE$sb_tick_h - GFM_STYLE$cex * 0.30
  else Inf

  ymin <- min(ymin_lab, ymin_brk, pr_bot_ext, ymin_di, ymin_sb) - 0.20
  c(ymin, ymax)
}


# ── 5.  Single-panel renderer (pure base R) ───────────────────────────────────

#' Draw one genomic panel with base R graphics
#'
#' Usually called indirectly via plot_genome_figure(), but can be used on its
#' own to draw into the current device or into a specific layout() cell.
#'
#' @param p           A gfm_panel object from panel().
#' @param panel_label Single character printed in bold in the top-left corner.
#'
#' @return Invisibly NULL.  Called for its side effect of drawing.
plot_panel <- function(p, panel_label = NULL, line_h_mult = 1.2) {

  xl   <- .panel_xlim(p)
  yl   <- .panel_ylim(p)
  xr   <- xl[2L] - xl[1L]          # total x range
  ch_w <- xr * GFM_STYLE$ch_frac   # chevron half-width in data (x) units

  # ── Blank plot: correct coordinate system, no axes, no box ────────────────
  plot.new()
  plot.window(xlim = xl, ylim = yl, xaxs = "i", yaxs = "i")

  # ── Gene models ───────────────────────────────────────────────────────────
  for (g in p$genes) {
    col <- .gene_col(g$strand, g$sublabel)
    yo  <- g$y_offset
    ex  <- g$exons   # already sorted by start position

    ## 1. Thin backbone spanning the full gene extent
    segments(g$start, yo, g$end, yo, col = col, lwd = 0.8, lend = "butt")

    ## 2. Exon boxes (rect draws filled rectangles with no border)
    for (i in seq_len(nrow(ex))) {
      h <- if (ex$type[i] == "utr") GFM_STYLE$utr_h else GFM_STYLE$cds_h
      rect(ex$start[i], yo - h, ex$end[i], yo + h,
           col = col, border = NA)
    }

    ## 3. Directional chevron(s) -- controlled by GFM_STYLE$chevrons
    if (GFM_STYLE$chevrons != "none" && g$strand != ".") {
      ch_h <- GFM_STYLE$ch_h

      # The terminal chevron sits just past the 3' end of the gene
      term_x <- if (g$strand == "+") g$end + ch_w * 1.8 else g$start - ch_w * 1.8

      cx_positions <- switch(GFM_STYLE$chevrons,
                             "terminus" = term_x,
                             "introns"  = {
                               mids <- if (nrow(ex) >= 2L)
                                 (ex$end[-nrow(ex)] + ex$start[-1L]) / 2
                               else numeric(0)
                               c(mids, term_x)
                             },
                             term_x   # safe fallback
      )

      for (cx in cx_positions) {
        if (g$strand == "+") {
          xs <- c(cx - ch_w, cx, cx - ch_w)
        } else {
          xs <- c(cx + ch_w, cx, cx + ch_w)
        }
        ys <- c(yo + ch_h, yo, yo - ch_h)
        lines(xs, ys, col = col, lwd = 0.75, lend = "butt")
      }
    }
  }  # ── end gene model loop ─────────────────────────────────────────────────

  # ── Gene name labels ──────────────────────────────────────────────────────
  # Drawn in a separate pass AFTER all gene models, so the label is placed
  # once per unique name, below the lowest isoform in the group.
  # Genes with a blank name (unlabelled isoforms) are silently skipped.
  # Group by locus (true gene name), NOT by display name.
  # With label_isoforms="first", non-primary isoforms have name="" but still
  # carry their locus, so lowest_yo correctly reaches the bottom of the stack.
  all_loci    <- sapply(p$genes, `[[`, "locus")
  unique_loci <- unique(all_loci[nzchar(all_loci)])

  for (loc in unique_loci) {
    grp <- p$genes[all_loci == loc]

    # x: centre across the full span of all isoforms in this locus group
    lbl_x <- (min(sapply(grp, `[[`, "start")) +
                max(sapply(grp, `[[`, "end"))) / 2

    # y: below the lowest isoform in the group.
    # Compute from the actual box bottom so coding and non-coding genes
    # get equal visual clearance despite their different box heights.
    lowest_yo  <- min(sapply(grp, `[[`, "y_offset"))
    # The lowest isoform in the group determines the box height
    lowest_grp <- grp[[which.min(sapply(grp, `[[`, "y_offset"))]]
    has_sub    <- !is.null(lowest_grp$sublabel)
    box_h      <- if (has_sub) GFM_STYLE$utr_h else GFM_STYLE$cds_h
    box_bottom <- lowest_yo - box_h

    # Display label: use the first non-blank name in the group
    nm <- Filter(nzchar, sapply(grp, `[[`, "name"))
    if (length(nm) == 0L) next   # every isoform unlabelled -- skip
    nm <- nm[[1L]]

    text(lbl_x, box_bottom - GFM_STYLE$lname_gap,
         labels = nm,
         font   = 3,
         cex    = GFM_STYLE$cex,
         adj    = c(0.5, 1))

    # Sublabel (e.g. "ncRNA"): first group member that has one
    sub_vals <- Filter(Negate(is.null), lapply(grp, `[[`, "sublabel"))
    if (length(sub_vals) > 0L)
      text(lbl_x, box_bottom - GFM_STYLE$lsub_gap,
           labels = sub_vals[[1L]],
           font   = 1,
           cex    = GFM_STYLE$cex,
           col    = "grey30",
           adj    = c(0.5, 1), xpd = NA)
  }

  # ── Construct / transgene annotations ─────────────────────────────────────
  for (ct in p$constructs) {
    cy <- GFM_STYLE$ct_base + (ct$level - 1) * GFM_STYLE$ct_step

    # Horizontal line with a directional arrowhead
    arrows(
      x0     = ct$start,
      y0     = cy,
      x1     = ct$end,
      y1     = cy,
      code   = if (ct$strand == "+") 2L else 1L,  # 2 = head at x1, 1 = at x0
      length = GFM_STYLE$ct_arr_l,
      angle  = GFM_STYLE$ct_arr_a,
      lwd    = 0.9,
      col    = "black"
    )

    # Label above the line, flush with the non-arrow end
    lx  <- if (ct$strand == "+") ct$start else ct$end
    this_x_offset <- if (is.null(ct$label_x_offset)) GFM_STYLE$ct_label_x_offset else ct$label_x_offset
    this_y_offset <- if (is.null(ct$label_y_offset)) GFM_STYLE$ct_label_y_offset else ct$label_y_offset
    lx  <- lx + this_x_offset
    ly  <- cy + 0.06 + this_y_offset
    adj <- if (ct$strand == "+") c(0, 0)  else c(1, 0)
    text(lx, ly,
         labels = as.expression(text_ital(lx, ly, ct$label, italicize = "word", cex = GFM_STYLE$cex, adj = adj, xpd = NA,
                                          line_h_mult = line_h_mult)),
         cex    = GFM_STYLE$cex,
         adj    = adj,
         xpd    = NA)
  }

  # ── Deletion / interval brackets ──────────────────────────────────────────
  for (br in p$brackets) {
    yt <- br$y_offset - GFM_STYLE$cds_h - GFM_STYLE$brk_gap
    tk <- GFM_STYLE$brk_tick

    segments(br$start, yt,      br$end,   yt,      lwd = 0.8, lend = "butt")   # horizontal bar
    segments(br$start, yt,      br$start, yt - tk, lwd = 0.8, lend = "butt")   # left tick
    segments(br$end,   yt,      br$end,   yt - tk, lwd = 0.8, lend = "butt")   # right tick

    text((br$start + br$end) / 2, yt - tk - 0.03,
         labels = br$label,
         font   = 3,               # italic
         cex    = GFM_STYLE$cex,
         adj    = c(0.5, 1), xpd = NA)
  }

  # ── Primer annotations ────────────────────────────────────────────────────
  if (length(p$primers) > 0L) {
    pr_w <- xr * GFM_STYLE$pr_w_frac
    pr_h <- GFM_STYLE$pr_h
    for (pr in p$primers) {
      yo  <- pr$y_offset
      pos <- pr$position
      if (pr$strand == "+") {
        # Arrowhead pointing right: base at pos, tip at pos + pr_w
        px <- c(pos,        pos + pr_w, pos)
        py <- c(yo + pr_h,  yo,         yo - pr_h)
        lx  <- pos + pr_w / 2
        ladj <- c(0.5, 0)
        ly  <- yo + pr_h + GFM_STYLE$lpr_gap
      } else {
        # Arrowhead pointing left: base at pos, tip at pos - pr_w
        px <- c(pos,        pos - pr_w, pos)
        py <- c(yo + pr_h,  yo,         yo - pr_h)
        lx  <- pos - pr_w / 2
        ladj <- c(0.5, 0)
        ly  <- yo + pr_h + GFM_STYLE$lpr_gap
      }
      polygon(px, py,
              col    = GFM_STYLE$pr_col,
              border = GFM_STYLE$pr_border)
      if (nzchar(pr$label))
        text(lx, ly,
             labels = pr$label,
             cex    = GFM_STYLE$cex,
             adj    = ladj)
    }
  }

  # ── Delins diagrams ───────────────────────────────────────────────────────
  if (!is.null(p$delins) && length(p$delins) > 0L)
    for (di in p$delins) .draw_delins(di, xl[1L], xl[2L])

  # ── Point mutation lollipops ───────────────────────────────────────────────
  if (!is.null(p$mutations) && length(p$mutations) > 0L) {
    pm_r <- xr * GFM_STYLE$pm_r    # circle radius in data (x) units
    for (m in p$mutations) {
      sh  <- if (!is.null(m$stem_h)) m$stem_h else GFM_STYLE$pm_stem_h
      col <- if (!is.null(m$col))    m$col     else GFM_STYLE$pm_col
      yo  <- m$y_offset
      pos <- m$position
      tip_y <- yo + sh               # y of circle centre

      # Filled circle at the tip
      # Draw as a polygon approximating a circle in data coordinates.
      # x-radius = pm_r (data units); y-radius scaled by aspect ratio so the
      # circle actually looks round regardless of the panel's x:y data scale.
      yr <- pm_r * (yl[2L] - yl[1L]) / (xl[2L] - xl[1L]) *
        par("pin")[1L] / par("pin")[2L]

      # Stem: thin vertical line from gene backbone to circle bottom
      segments(pos, yo, pos, tip_y - yr,
               col = col, lwd = GFM_STYLE$pm_lwd, lend = "butt")

      theta <- seq(0, 2 * pi, length.out = 40)
      polygon(pos + pm_r * cos(theta),
              tip_y + yr * sin(theta),
              col = col, border = NA)

      # Label above the circle, italic
      if (nzchar(m$label))
        text(pos, tip_y + yr + GFM_STYLE$cex * 0.04,
             labels = as.expression(build_ital_label( m$label, italicize = "all" )),
             font   = 3,
             cex    = GFM_STYLE$cex,
             adj    = c(0.5, 0),
             col    = col)
    }
  }

  # ── Scale bar ─────────────────────────────────────────────────────────────
  if (!is.null(p$scalebar)) {
    sb     <- p$scalebar
    sb_len <- if (!is.null(sb$length)) as.numeric(sb$length)
    else GFM_STYLE$sb_length

    # x position: right edge flush with panel right, or user-supplied
    sb_x1 <- if (!is.null(sb$x)) as.numeric(sb$x) else xl[2L] - xr * 0.01
    sb_x0 <- sb_x1 - sb_len

    # y position: auto = just below the deepest content
    if (!is.null(sb$y_offset)) {
      sb_y <- as.numeric(sb$y_offset)
    } else {
      # Recompute deepest y the same way .panel_ylim does
      deep_y2    <- min(sapply(p$genes, `[[`, "y_offset"))
      deep_gene2 <- p$genes[[which.min(sapply(p$genes, `[[`, "y_offset"))]]
      deep_box2  <- if (!is.null(deep_gene2$sublabel)) GFM_STYLE$utr_h
      else GFM_STYLE$cds_h
      has_sub2   <- any(!sapply(p$genes, function(g) is.null(g$sublabel)))
      gap2       <- if (has_sub2) GFM_STYLE$lsub_gap else GFM_STYLE$lname_gap
      deepest    <- deep_y2 - deep_box2 - gap2 - GFM_STYLE$cex * 0.25
      brk_bot    <- if (length(p$brackets) > 0L)
        min(sapply(p$brackets, function(b)
          b$y_offset - GFM_STYLE$cds_h -
            GFM_STYLE$brk_gap - GFM_STYLE$brk_tick - 0.20))
      else Inf
      sb_y <- min(deepest, brk_bot) - GFM_STYLE$sb_gap
    }

    tk <- GFM_STYLE$sb_tick_h

    # Horizontal bar with end-ticks
    segments(sb_x0, sb_y, sb_x1, sb_y,
             lwd = GFM_STYLE$sb_lwd, lend = "butt")
    segments(sb_x0, sb_y, sb_x0, sb_y - tk, lwd = GFM_STYLE$sb_lwd, lend = "butt")
    segments(sb_x1, sb_y, sb_x1, sb_y - tk, lwd = GFM_STYLE$sb_lwd, lend = "butt")

    # Label: auto-generate as "N kb" or "N bp"
    sb_lab <- if (!is.null(sb$label)) {
      sb$label
    } else if (sb_len %% 1000 == 0) {
      paste0(sb_len / 1000, " kb")
    } else {
      paste0(formatC(sb_len, format = "d", big.mark = ","), " bp")
    }
    text((sb_x0 + sb_x1) / 2, sb_y - tk - 0.03,
         labels = sb_lab,
         cex    = GFM_STYLE$cex,
         adj    = c(0.5, 1))
  }

  # ── Panel letter (bold, top-left corner) ──────────────────────────────────
  if (!is.null(panel_label)) {

    text(xl[1L] + xr * 0.01, yl[2L],
         labels = panel_label,
         font   = 2,               # bold
         cex    = 1.4,
         adj    = c(0, 1))
  }

  invisible(NULL)
}
