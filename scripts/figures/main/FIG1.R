source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")

outdir <- normalizePath("outputs/figures/main", mustWork = FALSE)
cairo_pdf(file.path(outdir, "FIG1.pdf"), width = 7.2, height = 2.85 + 1.4*2 + 0.45 + 2) # 10 x 7.5 for slides

layout(mat = matrix(c(1,1,2,2, 3,4,4,5, 6,7,7,8, 9,9,9,9, 10,11,11,11),
                    ncol = 4, byrow = TRUE),
       widths = c(1, 0.5, 0.5, 1), heights = c(2.85, 1.55, 1.4, 0.3, 2))

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
    lwd = 0.8, tcl = -0.1)

par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

nodes_daf7 <- data.frame(
  name  = c("ligand", "receptor", "rsmads", "daf3_5", "output"),
  label = c("DAF-7\n(TGF-β ligand)",
            "DAF-1 / DAF-4\n(type I / type II receptors)",
            "DAF-8, DAF-14\n(R-Smads)",
            "DAF-3 (Co-Smad)\n+ DAF-5 (Sno/Ski)",
            "Dauer formation, metabolism,\nreproductive development"),
  x = c(0.4, 0.4, 0.4, 0.4, 0.4),
  y = c(0.88, 0.73, 0.58, 0.42, 0.26),
  stringsAsFactors = FALSE
)

nodes_daf7$type <- c("protein", "protein", "protein", "protein", "output")

arrows_daf7 <- data.frame(
  from  = c("ligand",  "receptor", "rsmads",   "daf3_5"),
  to    = c("receptor","rsmads",   "daf3_5",   "output"),
  label = c("",
            "",
            "inhibit",
            "transcriptional regulation"),
  type  = c("arrow", "arrow", "inhib", "arrow"),   # use T-bars for the last two
  label_h_offset = c(rep(0.02, 4)),
  label_v_offset = c(rep(-0.005, 4)),
  stringsAsFactors = FALSE
)

draw_empty_canvas(expression(bold(bolditalic("")~"DAF-7 TGF-β Pathway")), line = -0.6)

# receiving cell (minimal outline)
rect(0.02, 0.19, 0.98, 0.725, border = "black", lwd = 1, col = "gray96", xpd = NA)
text(0.94, 0.69, "receiving\ncell", adj = c(1, 1), xpd = NA, cex = 0.8)

# nucleus (inner box)
rect(0.08, 0.20, 0.92, 0.525, border = "black", lwd = 1, col = "gray90", xpd = NA)
text(0.88, 0.49, "nucleus", adj = c(1, 1), xpd = NA, cex = 0.8)

draw_nodes(nodes_daf7,
           box_w = 0.49,
           box_h = 0.10,
           cex_text = 0.8,
           text_vert_frac = 0.40,
           text_shift = -0.008, italicize = "none")
draw_arrows(nodes_daf7,
            arrows_daf7,
            cex_label = 0.8,
            box_h = 0.18,
            gap   = 0.03,
            label_x_left = 0.425)

par(new = TRUE)
par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

plot.new()

allele <- expression(
  italic("daf-7(ok3125)"),
  italic("daf-1(m40)"),
  italic("daf-14(ok3647)")
)

lesion <- c(
  "664 bp del - K60fs / 350 aa",
  "W170* / 669 aa",
  "707 bp del - D4fs / 287 aa"
)

#
#italic("daf-8(iw88)") ~ "Y130* / 546aa",
ys <- c(0.15, 0.10, 0.05, 0.00)  # tweak spacing as you like
ys <- c(0.13, 0.08, 0.03)

# allele column is right-aligned at xA; lesion column is left-aligned at xL
xA_left  <- 0.32; xL_left  <- 0.34

# ---- left block (rows 1:3) ----
text(rep(xA_left,  3), ys, labels = allele[1:4], adj = c(1, 0.5), xpd = NA, cex = cex.legend)
text(rep(xL_left,  3), ys+0.007, labels = lesion[1:4], adj = c(0, 0.5), xpd = NA, cex = cex.legend)

fig_label("A", cex = 1.5, font = 2, region = "plot")

allele <- expression(
  italic("daf-4(e1364)"),
  italic("daf-4(ok827)")
)

lesion <- c(
  "221 bp del - I195fs / 744 aa",
  "2721 bp del - G205fs"
)

ys <- c(0.15, 0.10, 0.05, 0.00)  # tweak spacing as you like
ys <- c(0.13, 0.08, 0.03)
ys <- c(0.85, 0.80)

# allele column is right-aligned at xA; lesion column is left-aligned at xL
xA_left  <- 0.89; xL_left  <- 0.91

# ---- left block (rows 1:3) ----
text(rep(xA_left,  2), ys, labels = allele[1:2], adj = c(1, 0.5), xpd = NA, cex = cex.legend)
text(rep(xL_left,  2), ys+0.007, labels = lesion[1:2], adj = c(0, 0.5), xpd = NA, cex = cex.legend)

nodes_dbl1 <- data.frame(
  name  = c("ligand", "receptor", "smad_complex", "tfs", "output"),
  label = c("DBL-1\n(TGF-β ligand)",
            "SMA-6 / DAF-4\n(type I / type II receptors)",
            "SMA-2, SMA-3 (R-Smads)\nSMA-4 (Co-Smad)",
            "SMA-9, LIN-31, MAB-31\n(transcription factors)",
            "Body size, male tail,\ninnate immunity"),
  x = c(0.56, 0.56, 0.56, 0.56, 0.56),
  y = c(0.88, 0.73, 0.58, 0.42, 0.26),
  stringsAsFactors = FALSE
)

nodes_dbl1$type <- c("protein", "protein", "protein", "protein", "output")

arrows_dbl1 <- data.frame(
  from  = c("ligand",   "receptor",     "smad_complex", "tfs"),
  to    = c("receptor", "smad_complex", "tfs",          "output"),
  label = c("",
            "",
            "complex with TFs",
            "transcriptional regulation"),
  type  = c("arrow", "arrow", "arrow", "arrow"),
  label_h_offset = c(rep(0.02, 4)),
  label_v_offset = c(rep(-0.005, 4)),
  stringsAsFactors = FALSE
)

par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

draw_empty_canvas(expression(bold(bolditalic("")~"DBL-1 TGF-β Pathway")), line = -0.6)

# receiving cell (minimal outline)
rect(0.02, 0.19, 0.98, 0.725, border = "black", lwd = 1, col = "gray96", xpd = NA)
text(0.06, 0.69, "receiving\ncell", adj = c(0, 1), xpd = NA, cex = 0.8)

# nucleus (inner box)
rect(0.08, 0.20, 0.92, 0.525, border = "black", lwd = 1, col = "gray90", xpd = NA)
text(0.12, 0.49, "nucleus", adj = c(0, 1), xpd = NA, cex = 0.8)

draw_nodes(nodes_dbl1,
           box_w = 0.46,
           box_h = 0.10,
           cex_text = 0.8,
           text_vert_frac = 0.40,
           text_shift = -0.008, italicize = "none")
draw_arrows(nodes_dbl1,
            arrows_dbl1,
            cex_label = 0.8,
            box_h = 0.18,
            gap   = 0.03,
            label_x_right = 0.575)

par(mar = c(0, 0, 0, 0))
par(new = TRUE)
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))  # ensures 0..1 coordinates

allele <- expression(
  italic("dbl-1(nk3)"),
  italic("dbl-1(ok3749)"),
  italic("sma-2(e502)"),
  italic("sma-3(e491)"),
  italic("sma-4(jj278)"),
  italic("sma-6(wk7)"),
  italic("sma-9(wk55)"),
  ""
)

lesion <- c(
  "5595 bp del - most",
  "783 bp del - S47fs",
  "G372D",
  "G348R",
  "3556 bp del - most",
  "Y72* / 636 aa",
  "R1059* / 2066 aa",
  ""
)

# y positions for 3 rows in each block
ys <- c(0.13, 0.08, 0.03)
ys <- c(0.14, 0.09, 0.04, -0.01)  # tweak spacing as you like

# ---- column anchors (tune these if needed) ----
# allele column is right-aligned at xA; lesion column is left-aligned at xL
xA_left  <- 0.10; xL_left  <- 0.12
xA_right <- 0.68; xL_right <- 0.70

# ---- left block (rows 1:4) ----
text(rep(xA_left,  4), ys, labels = allele[1:4], adj = c(1, 0.5), xpd = NA, cex = cex.legend)
text(rep(xL_left,  4), ys+0.007, labels = lesion[1:4], adj = c(0, 0.5), xpd = NA, cex = cex.legend)

# ---- right block (rows 5:7) ----
text(rep(xA_right, 3), ys, labels = allele[5:8], adj = c(1, 0.5), xpd = NA, cex = cex.legend)
text(rep(xL_right, 3), ys+0.007, labels = lesion[5:8], adj = c(0, 0.5), xpd = NA, cex = cex.legend)

##

par(mar = c(1.5, 2.7, 1.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "daf-7(ok3125)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = FALSE, ylab = TRUE,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("daf-7")), adj = 1, line = 0.4)
fig_label("B", cex = 1.5, font = 2)

genotypes <- c("wild type", "daf-1(m40)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
data <- data[data$strain != "DR40", ]
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = FALSE, ylab = FALSE,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("daf-1")), adj = 1, line = 0.4)

mtext("15 L4/plate initial minimum → 37 °C, 2 to 3.5 h → overnight recovery → alive / dead / censor", side = 3, line = 0.7,
     adj = 0.5, cex = cex.text)


genotypes <- c("wild type", "daf-14(ok3647)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = FALSE, ylab = FALSE,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("daf-14")), adj = 1, line = 0.4)


par(mar = c(1.5, 2.7, 0.8, 0.5)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "dbl-1(nk3)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = TRUE, ylab = FALSE,
                    p_y = 105, p_show_ns = TRUE, ypad = 15, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("dbl-1(nk3)")), cex.main = 0.9, adj = 1, line = 0.4)

genotypes <- c("wild type", "sma-4(jj278)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = FALSE, ylab = FALSE,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("sma-4")), cex.main = 0.9, adj = 1, line = 0.4)

genotypes <- c("wild type", "sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.46), xlab = FALSE, ylab = FALSE,
                    p_y = 105, p_show_ns = FALSE, limy = c(0, 107), show_legend = FALSE)
title(main = expression(italic("sma-9")), cex.main = 0.9, adj = 1, line = 0.4)

par(mar = c(0,0,0,0))

genotypes <- c("wild type", "dbl-1(nk3)", "daf-7(ok3125)", "sma-4(jj278)", "daf-1(m40)", "sma-9(wk55)", "daf-14(ok3647)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", hours = 2, legend_only = TRUE, legend_pos = "bottomright",
                    orderlabel = genotypes, trim = TRUE, legend_ncol = 4, legend_lty = 1, legend.y.intersp = 0.8,
                    legend.x.intersp = 0.4, legend.text.width = 0.09, inset = c(0.14, -0.16))
#par(new = TRUE)
#genotypes <- c("sma-2(e502)", "sma-3(e491)", "sma-6(wk7)")
#data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
#temp <- plot_thermo(dt = data, control = "genotype", hours = 2, legend_only = TRUE, legend_pos = "bottomright",
#                    orderlabel = genotypes, trim = TRUE, legend_ncol = 3, legend_lty = 1, 
#                    legend.x.intersp = 0.4, legend.text.width = 0.09, inset = c(0.60, -0.32))

###

par(mar = c(2.0, 3.1, 1.0, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "daf-1(m40)", "daf-7(ok3125)", "daf-14(ok3647)", 
               "dbl-1(nk3)", "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
data <- data[(data$strain != "VC546" & data$strain != "VC3044" & data$strain != "DR40" & data$strain != "CB4856"), ]

labels <- c("wild type", "daf-1", "daf-7", "daf-14", "dbl-1", "sma-2", "sma-3", "sma-4", "sma-6", "sma-9")

plot_auc_single(data, genotypes = genotypes, labels = labels,
               title_txt="", xlim = c(20, 70),
               hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati",
               ci="bar",
               error_bar_height = 0.18)
fig_label("C", cex = 1.5, font = 2)


par(mar = c(2.0, 3.0, 1.0, 0.5)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "dbl-1(nk3)", "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")

daty3 <- daty2[daty2$bacteria == "OP50", ]

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = TRUE,
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27, 41)
)

title(main = expression("L4 hermaphrodite size (width and length)"), line = 0.3)
fig_label("D", cex = 1.5, font = 2)

dev.off()