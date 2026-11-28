source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/main", mustWork = FALSE)
cairo_pdf(file.path(outdir, "FIG2.pdf"), width = 7.2, height = 8.2) # 10 x 7.5 for slides

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

base_par <- function() {
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, lwd = 0.8, tcl = -0.1)
}

layout(mat = matrix(c(1,2,3, 4,5,6, 7,8,9, 10,11,12), ncol = 3, byrow = TRUE))
base_par()

par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

nodes_sma6 <- data.frame(
  name  = c("LT186", "DHL108", "DHL109", "DHL110", "DHL115", "DHL116", "DHL167", "DHL168"),
  label = c("small\nLT186", "small\nDHL108", "small\nDHL109", "smaller\nDHL110", 
            "smaller\nDHL115", "smaller\nDHL116", "small\nDHL167", "smaller\nDHL168"),
  x = c(0.5, 0.2, 0.5, 0.8, 0.63, 0.88, 0.13, 0.380),
  y = c(0.8, 0.5, 0.5, 0.5, 0.2, 0.2, 0.2, 0.2),
  stringsAsFactors = FALSE
)

nodes_sma6$type <- c(rep("strain", 3), rep("special", 3), "strain", "special")

arrows_sma6 <- data.frame(
  from  = c("LT186",  "LT186",  "LT186",  "DHL110", "DHL110", "DHL108", "DHL108"),
  to    = c("DHL108", "DHL109", "DHL110", "DHL115", "DHL116", "DHL167", "DHL168"),
  label = c("", "", "backcross", "", "", "", ""),
  type  = c(rep("arrow", 7)),  
  label_h_offset = c(0, 0, 0.055, -0.295, 0, 0, 0),
  label_h_offset = c(rep(0.01, 7)),
  stringsAsFactors = FALSE
)

draw_empty_canvas(expression(bold(italic("")~"strain construction")))
draw_nodes(nodes_sma6,
           box_w = 0.24,
           box_h = 0.12,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           col_normal = "cyan4",
           col_special = "goldenrod1")
draw_arrows(nodes_sma6,
            arrows_sma6,
            box_h = 0.20,
            gap   = 0.03,
            cex_label = cex.text,
            label_x_right = 1.00,
            label_x_left = 0.37,
            direction = "vertical")

text_ital(x = 0.82, y = 0.80, txt = "sma-6(wk7);\nldh101 source", cex = cex.text)

#text_ital(x = 0.27, y = 0.80, txt = "sma-6;\nldh101", cex = cex.text)
text_ital(x = 0.13, y = 0.065, txt = "sma-6;\nldh101", cex = cex.text)
#text_ital(x = 0.38, y = 0.10, txt = "sma-6", cex = cex.text)
text_ital(x = 0.63, y = 0.065, txt = "sma-6(wk7)", cex = cex.text)
#text_ital(x = 0.88, y = 0.10, txt = "sma-6", cex = cex.text)
segments(x0 = 0.26, y0 = 0.1, x1 = 1, y1 = 0.1, lty = 1)
segments(x0 = 0.26, y0 = 0.1, x1 = 0.26, y1 = 0.12, lty = 1)
segments(x0 = 1, y0 = 0.1, x1 = 1, y1 = 0.12, lty = 1, xpd = NA)

fig_label("A", cex = 1.5, font = 2)

par(mar = c(2.0, 2.5, 1.0, 0.2)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-6(wk7)", "sma-6(wk7); rbm-17(ldh101)")
daty3 <- daty2[daty2$bacteria == "OP50", ]

plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, 
                 legend_pos = "bottomleft", inset = c(-0.0, -0.036), cex_ind = 0.25,
                 datg = datg_v2, lookup = TRUE, label_col = "label_ldh", xlab = FALSE,
                 pch_ind = 16, alpha_ind = 0.25,        
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))
title(main = expression(bold("L4 size (width and length)")))

fig_label("B", cex = 1.5, font = 2)

par(mar = c(2.0, 2.7, 1.6, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-6(wk7)", "sma-6(wk7); rbm-17(ldh101)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
data <- data[!(data$strain %in% c("DHL249", "DHL250")), ]
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.32),
                    datg = datg_v2, lookup = TRUE, label_col = "label_ldh", xlab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("C", cex = 1.5, font = 2)

par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

draw_empty_canvas(expression(italic("")~""))

nodes_sma2 <- data.frame(
  name  = c("CB502", "DHL105", "DHL145", "DHL160", "DHL161", "DHL169"),
  label = c("small\nCB502", "small\nDHL105", "small\nDHL145", "small\nDHL160", "smaller\nDHL161", "small\nDHL169"),
  x = c(0.4, 0.4, 0.4, 0.4, 0.7, 0.4),
  y = c(0.9, 0.7, 0.5, 0.3, 0.3, 0.1),
  stringsAsFactors = FALSE
)

nodes_sma2$type <- c(rep("strain", 4), "special", "strain")

arrows_sma2 <- data.frame(
  from  = c("CB502",  "DHL105",  "DHL145",  "DHL145", "DHL161"),
  to    = c("DHL105", "DHL145", "DHL160", "DHL161", "DHL169"),
  label = c("backcross", "", "", "", ""),
  type  = c(rep("arrow", 5)),   
  label_h_offset = c(0.02, 0.02, 0.02, 0.02,  0.02),
  label_v_offset = c(0,    0,    0,    0.02, -0.03),
  stringsAsFactors = FALSE
)

draw_nodes(nodes_sma2,
           box_w = 0.24,
           box_h = 0.12,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           col_normal = "royalblue1",
           col_special = "firebrick1")
draw_arrows(nodes_sma2,
            arrows_sma2,
            box_h = 0.20,
            gap   = 0.03,
            cex_label = cex.text,
            label_x_right = 0.95,
            label_x_left = 0.16,
            direction = "vertical")
text_ital(x = 0.73, y = 0.90, txt = "sma-2(e502)\nsource", cex = cex.text, patterns = c("-", "iw", "ldh", "e502"))

text_ital(x = 0.92, y = 0.30, txt = "sma-2;\nldh103", cex = cex.text)
text_ital(x = 0.16, y = 0.50, txt = "sma-2\n(e502)", cex = cex.text, patterns = c("-", "iw", "ldh", "e502"))
segments(x0 = 0.25, y0 = 0.96, x1 = 0.25, y1 = 0.04, lty = 1)
segments(x0 = 0.25, y0 = 0.96, x1 = 0.27, y1 = 0.96, lty = 1)
segments(x0 = 0.25, y0 = 0.04, x1 = 0.27, y1 = 0.04, lty = 1)

fig_label("D", cex = 1.5, font = 2)

##

par(mar = c(2.0, 2.5, 1.0, 0.2)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-2(e502)", "sma-2(e502); zip-3(ldh103)")
daty3 <- daty2[daty2$bacteria == "OP50", ]

plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, 
                 legend_pos = "bottomleft", inset = c(-0.00, -0.036), cex_ind = 0.25, 
                 datg = datg_v2, lookup = TRUE, label_col = "label_ldh", ylab = FALSE, xlab = FALSE,
                 pch_ind = 16, alpha_ind = 0.25,        
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))

fig_label("E", cex = 1.5, font = 2)

par(mar = c(2.0, 2.7, 1.6, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-2(e502)", "sma-2(e502); zip-3(ldh103)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, inset = c(0, -0.32), 
                    datg = datg_v2, lookup = TRUE, label_col = "label_ldh", ylab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("F", cex = 1.5, font = 2)


par(mar = c(0, 0, 0, 0)) #  c(bottom,left,top,right)

nodes_sma6 <- data.frame(
  name  = c("parent2", "DHL125", "DHL122", "DHL126", "DHL123", "DHL124", "DHL132"),
  label = c("parent\nB\u00B9", "small\nDHL125", "smaller\nDHL122", "smaller\nDHL126", "smaller\nDHL123", 
            "small\nDHL124", "small\nDHL132"),
  x = c(0.38, 0.13, 0.38, 0.38, 0.63, 0.88, 0.88),
  y = c(0.85, 0.6, 0.6, 0.48, 0.6, 0.6, 0.20),
  stringsAsFactors = FALSE
)

nodes_sma6$type <- c(rep("output", 1), rep("strain", 1), "special", "special", "special1", "special2", "special2")

arrows_sma6 <- data.frame(
  from  = c("parent2", "parent2", "parent2", "parent2", "DHL124"),
  to    = c("DHL122", "DHL123", "DHL124", "DHL125", "DHL132"),
  label = c(rep("", 4), "back\ncross"),
  type  = c(rep("arrow", 5)),  
  label_h_offset = c(rep(0.01, 5)), # label_h_offset = c(rep(-0.27, 5))
  label_v_offset = c(rep(0.00, 5)),
  stringsAsFactors = FALSE
)

draw_empty_canvas("", line = -0.5)
#draw_cell_and_nucleus()
draw_nodes(nodes_sma6,
           box_w = 0.24,
           box_h = 0.12,
           cex_text = cex.text, 
           text_vert_frac = 0.45,
           special = "special",
           special1 = "special1",
           special2 = "special2",
           col_normal = "indianred1",
           col_special = "lightgoldenrod2",
           col_special1 = "royalblue2",
           col_special2 = "darkorange1")
draw_arrows(nodes_sma6,
            arrows_sma6,
            cex_label = cex.text,
            box_w = 0.24,
            box_h = 0.12,
            gap   = -0.02)

text_ital(x = 0.74, y = 0.85, adj = 0.5, xpd = NA, cex = cex.text,
          txt = "+/sma-2; +/sma-9")
text_ital(x = 0.13, y = 0.47, adj = 0.5, xpd = NA, cex = cex.text,
          txt = "sma-2;\nsma-9")
text_ital(x = 0.38, y = 0.32, adj = 0.5, xpd = NA, cex = cex.text,
          txt = "sma-2;\nsma-9;\nldh102")
text_ital(x = 0.63, y = 0.47, adj = 0.5, xpd = NA, cex = cex.text,
          txt = "sma-9;\nldh102")
text_ital(x = 0.87, y = 0.10, adj = 0.5, xpd = NA, cex = cex.text,
          txt = "ldh102")
fig_label("G", cex = 1.5, font = 2)

par(mar = c(2.0, 2.5, 1.0, 0.2)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-2(e502); sma-9(wk55)", "sma-2(e502) dpy-18(ldh102); sma-9(wk55)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, 
                 legend_pos = "bottomleft", inset = c(-0.01, -0.02), cex_ind = 0.25,
                 datg = datg_v2, label_col = "label_ldh", lookup = TRUE, ylab = FALSE, legend_n = TRUE, limy = c(17, 45))

fig_label("H", cex = 1.5, font = 2)

genotypes <- c("wild type", "dpy-18(ldh102)", "sma-9(wk55)", "dpy-18(ldh102); sma-9(wk55)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, 
                 legend_pos = "bottomleft", inset = c(-0.01, -0.02), cex_ind = 0.25, ylab = FALSE,
                 datg = datg_v2, label_col = "label_ldh_allele", lookup = TRUE, xlab = FALSE, legend_n = TRUE, limy = c(17, 45))
fig_label("I", cex = 1.5, font = 2)

par(mar = c(2.0, 2.7, 1.6, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-2(e502); sma-9(wk55)", "sma-2(e502) dpy-18(ldh102); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, inset = c(0, -0.32), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    lookup = TRUE, label_col = "label_ldh", datg = datg_v2, legend_lty = 1)

fig_label("J", cex = 1.5, font = 2)

genotypes <- c("wild type", "dpy-18(ldh102)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
data <- data[!(data$strain %in% c("DHL232", "DHL246")),]
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, inset = c(0, -0.32), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    lookup = TRUE, label_col = "label_ldh", datg = datg_v2, ylab = FALSE, xlab = FALSE, legend_lty = 1)
fig_label("K", cex = 1.5, font = 2)

genotypes <- c("sma-9(wk55)", "dpy-18(ldh102); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
data <- data[!(data$strain %in% c("DHL244", "DHL246")),]
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, inset = c(0, -0.32), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    lookup = TRUE, label_col = "label_ldh", datg = datg_v2, ylab = FALSE, xlab = FALSE, legend_lty = 1)
fig_label("L", cex = 1.5, font = 2)

dev.off()