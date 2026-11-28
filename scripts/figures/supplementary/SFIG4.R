source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG4.pdf"), width = 7.2, height = 7.2 + 0.4) # 10 x 7.5 for slides

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

base_par <- function() {
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, lwd = 0.8, tcl = -0.1)
}

figtitle <- expression(bold("Thermotolerance of individual strains in suppressor- and enhancer-linked lineages"))
pagetitles <- c(expression(bold("(page 1) Suppressor-linked"~bolditalic("sma-6")~"lineage:"~bolditalic("ldh101"))),
                expression(bold("(page 2) Enhancer-linked lineage in"~bolditalic("sma-2; sma-9")~"construction:"~bolditalic("ldh102"))))
page_number <- 1

layout(mat = matrix(c(1,1,1, 2:8, 9,9, 0,9,9), ncol = 3, byrow = TRUE), 
       heights =c(0.4, rep(1.8, 4)))
base_par()

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.7, cex = par("cex.main"), adj = 0, xpd = NA, 
     labels = figtitle)
text(x = -0.03, y = 0.2, cex = par("cex.main"), adj = 0, xpd = NA,
     labels = pagetitles[page_number])
page_number <- page_number + 1

par(mar = c(1.0, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

list_strain <- c("DHL108", "DHL109", "DHL167", "DHL110", "DHL115", "DHL116", "DHL168", 
                "DHL105", "DHL145", "DHL160", "DHL169", "DHL161")
ylab_list <- c(TRUE, rep(FALSE, 11))
xlab_list <- c(rep(FALSE, 6), TRUE, FALSE, FALSE)

title_label <- c(expression("DHL108"~italic("sma-6; ldh101")),
                 expression("DHL109"~italic("sma-6; ldh101")),
                 expression("DHL167"~italic("sma-6; ldh101")),
                 expression("DHL110"~italic("sma-6(wk7)")),
                 expression("DHL115"~italic("sma-6")),
                 expression("DHL116"~italic("sma-6")),
                 expression("DHL168"~italic("sma-6"))
)

for (i in 1:7) {
  strains <- c("N2", list_strain[i])
  
  data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.40), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107), 
                      ylab = ylab_list[i], xlab = xlab_list[i], show_legend = FALSE)
  title(main = title_label[i], adj = 1, line = 0.3, font.main = 1)
}

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-6(wk7); rbm-17(ldh101)",
               "sma-6(wk7)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, legend_pos = "topleft", trim = FALSE,
                    lookup = TRUE, datg = datg_v2, label_col = "label_ldh", legend_ncol = 1, legend_lty = 1, inset = c(0, 0.1))

nodes_sma6 <- data.frame(
  name  = c("LT186", "DHL108", "DHL109", "DHL110", "DHL115", "DHL116", "DHL167", "DHL168", "NK"),
  label = c("small\nLT186 source", "small\nDHL108", "small\nDHL109", "smaller\nDHL110", 
            "smaller\nDHL115", "smaller\nDHL116", "small\nDHL167", "smaller\nDHL168", "small\nnot kept"),
  x = c(0.5, 0.2, 0.5, 0.8, 0.63, 0.88, 0.13, 0.380, 0.5),
  y = c(0.95, 0.35, 0.35, 0.35, 0.05, 0.05, 0.05, 0.05, 0.65),
  stringsAsFactors = FALSE
)

text(x = 0.51, y = 0.8, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
text(x = 0.51, y = 0.46, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
text(x = 0.70, y = 0.5, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
text(x = 0.30, y = 0.5, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 1)
text(x = 0.845, y = 0.22, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
text(x = 0.145, y = 0.18, labels = "3× backcross", cex = cex.text, xpd = NA, adj = 1)
text(x = 0.290, y = 0.22, labels = "4× backcross", cex = cex.text, xpd = NA, adj = 0)
text(x = 0.670, y = 0.18, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 1)

text(x = -0.42, y = 0.38, labels = "Only 3× and 4× backcrosses", cex = cex.text, xpd = NA, adj = 0)
text(x = -0.42, y = 0.32, labels = "involved following the molecular", cex = cex.text, xpd = NA, adj = 0)
text(x = -0.42, y = 0.26, labels = "lesion by a PCR-based method.", cex = cex.text, xpd = NA, adj = 0)

nodes_sma6$type <- c(rep("strain", 3), rep("special", 3), "strain", "special", "strain")

arrows_sma6 <- data.frame(
  from  = c("NK",  "NK",  "NK",  "DHL110", "DHL110", "DHL108", "DHL108", "LT186"),
  to    = c("DHL108", "DHL109", "DHL110", "DHL115", "DHL116", "DHL167", "DHL168", "NK"),
  label = c("", "", "", "", "", "", "", ""),
  type  = c(rep("arrow", 8)),  
  side  = c("", "", "right", "", "right", "", "", ""),   
  stringsAsFactors = FALSE
)

#draw_empty_canvas(expression(bold(italic("")~"strain construction")))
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
            cex_label = 0.9,
            label_x_right = 1.00,
            label_x_left = 0.37,
            direction = "vertical")

###

layout(mat = matrix(c(1,1,1, 2,2,2, 3:11), ncol = 3, byrow = TRUE), heights = c(0.4, 2.4, 1.6, 1.6, 1.6))
base_par()

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.7, cex = par("cex.main"), adj = 0, xpd = NA, 
     labels = figtitle)
text(x = -0.03, y = 0.2, cex = par("cex.main"), adj = 0, xpd = NA,
     labels = pagetitles[page_number])
page_number <- page_number + 1

par(mar = c(0.1, 0, 0, 0)) #  c(bottom,left,top,right)

nodes_sma6 <- data.frame(
  name  = c("parent1", "parent2", "parent3", "parent4", "DHL121", "DHL125", "DHL184", "DHL186", 
            "DHL122", "DHL126", "DHL123", "DHL124", "DHL132"),
  label = c("parent\nA", "parent\nB", "parent\nC", "parent\nD", "small\nDHL121", "small\nDHL125", "small\nDHL184", 
            "small\nDHL186", 
            "smaller\nDHL122", "smaller\nDHL126", "smaller\nDHL123", "small\nDHL124", "small\nDHL132"),
  x = c(0.21, 0.5, 0.71, 0.81, 0.21, 0.31, 0.71, 0.81, 
        0.31, 0.41, 0.51, 0.61, 0.61),
  y = c(0.85, 0.85, 0.85, 0.85, 0.6, 0.6, 0.6, 0.6, 
        0.35, 0.35, 0.35, 0.35, 0.1),
  stringsAsFactors = FALSE
)

nodes_sma6$type <- c(rep("output", 4), rep("strain", 4), "special", "special", "special1", "special2", "special2")

arrows_sma6 <- data.frame(
  from  = c("parent1", "parent2", "parent2", "parent2", "parent2", "parent2", "parent3", "parent4", "DHL124"),
  to    = c("DHL121", "DHL122", "DHL123", "DHL124", "DHL125", "DHL126", "DHL184", "DHL186", "DHL132"),
  label = c(rep("", 8), "4× backcross"),
  type  = c(rep("arrow", 9)),  
  label_h_offset = c(rep(0.005, 9)),  
  stringsAsFactors = FALSE
)

draw_empty_canvas(expression(bold(italic("")~"strain construction")), line = -0.5)
#draw_cell_and_nucleus()
draw_nodes(nodes_sma6,
           box_w = 0.08,
           box_h = 0.13,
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
            box_h = 0.22,
            gap   = 0.03,
            label_x_left = 0.525)

text(x = 0.16, y = 0.86, labels = expression(italic("+/sma-2; +/sma-9")), adj = 1, cex = cex.text)
text(x = 0.16, y = 0.6, labels = expression(italic("sma-2; sma-9")), adj = 1, cex = cex.text)
text(x = 0.25, y = 0.35, labels = expression(italic("sma-2; sma-9; ldh102")), adj = 1, cex = cex.text)
text(x = 0.51, y = 0.18, labels = expression(italic("sma-9;\nldh102")), adj = 0.5, cex = cex.text)
text(x = 0.66, y = 0.35, labels = expression(italic("ldh102")), xpd = NA, adj = 0, cex = cex.text)
text(x = 0.66, y = 0.1, labels = expression(italic("ldh102")), xpd = NA, adj = 0, cex = cex.text)

text(x = 0.03, y = 0.18, labels = expression("Strains were derived from four independent"~italic("")),
     xpd = NA, adj = 0, cex = cex.text)
text(x = 0.03, y = 0.11, labels = expression(italic("+/sma-2; +/sma-9")~"parents; the enhancer lineage"),
     xpd = NA, adj = 0, cex = cex.text)
text(x = 0.03, y = 0.04, labels = expression("originated from only one of these parents."~italic("")),
     xpd = NA, adj = 0, cex = cex.text)

#fig_label("A", cex = 1.5, font = 2, region = "plot")

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
par(new = TRUE)
genotypes <- c("wild type", "sma-2(e502); sma-9(wk55)", "sma-2(e502) dpy-18(ldh102); sma-9(wk55)", "dpy-18(ldh102); sma-9(wk55)",
               "dpy-18(ldh102)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, legend_pos = "bottomright",
                    lookup = TRUE, datg = datg_v2, label_col = "label_ldh", legend_ncol = 1, trim = FALSE, legend_lty = 1)


par(mar = c(1.9, 2.7, 1.4, 0.4)) #  c(bottom,left,top,right)

list_strain <- c("DHL121", "DHL125", "DHL184", "DHL186", "DHL122", "DHL126", "DHL123", "DHL124", "DHL132")
ylab_list <- c(TRUE, rep(FALSE, 8))
xlab_list <- c(rep(FALSE, 6), TRUE, FALSE, FALSE)

title_label <- c(expression("DHL121"~italic("sma-2; sma-9")),
                 expression("DHL125"~italic("sma-2; sma-9")),
                 expression("DHL184"~italic("sma-2; sma-9")),
                 expression("DHL186"~italic("sma-2; sma-9")),
                 expression("DHL122"~italic("sma-2; sma-9; ldh102")),
                 expression("DHL126"~italic("sma-2; sma-9; ldh102")),
                 expression("DHL123"~italic("sma-9; ldh102")),
                 expression("DHL124"~italic("ldh102")),
                 expression("DHL132"~italic("ldh102"))
)

for (i in 1:9) {
  strains <- c("N2", list_strain[i])
  
  data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.40), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107), 
                      ylab = ylab_list[i], xlab = xlab_list[i], show_legend = FALSE)
  title(main = title_label[i], adj = 1, line = 0.3, font.main = 1)
  
}

dev.off()