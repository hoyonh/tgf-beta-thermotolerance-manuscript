source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG5.pdf"), width = 7.2, height = 7.2 + 0.4) # 10 x 7.5 for slides

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

base_par <- function() {
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, lwd = 0.8, tcl = -0.1)
}

figtitle <- expression(bold("Fig S5. Thermotolerance of"~bolditalic("rbm-17, dpy-18,")~"and"~bolditalic("zip-3")~"strains made with additional backcrosses"))
pagetitles <- c(expression(bold("(page 1) Single mutant strains after backcrosses performed by following molecular lesions")),
                expression(bold("(page 2) Additional"~bolditalic("rbm-17")~"double mutants")),
                expression(bold("(page 3) Additional"~bolditalic("dpy-18")~"and"~bolditalic("zip-3")~"double mutants")),
                expression(bold("(page 4) Molecular lesions in"~bolditalic("rbm-17, dpy-18,")~"and"~bolditalic("zip-3"))))
page_number <- 1

layout(mat = matrix(c(1:5, 1, 6:9, 1, 10:13), ncol = 3, byrow = FALSE), heights = c(0.4, rep(1.8, 4)))
base_par()

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.7, cex = par("cex.main"), adj = 0, xpd = NA, 
     labels = figtitle)
text(x = -0.03, y = 0.2, cex = par("cex.main"), adj = 0, xpd = NA,
     labels = pagetitles[page_number])
page_number <- page_number + 1

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("LT186", "DHL107", "DHL167", "DHL231", "DHL256", "DHL269"),
  label = c("LT186", "DHL107", "DHL167", "DHL231", "DHL256", "DHL269"),
  x = c(0.5,  0.5, 0.5,  0.5, 0.5,  0.5),
  y = c(0.95, 0.77, 0.59, 0.41, 0.23, 0.05),
  stringsAsFactors = FALSE
)

nodes$type <- c(rep("special", 3), rep("strain", 3))

node_arrows <- data.frame(
  from  = c("LT186",  "DHL107",  "DHL167", "DHL231", "DHL256"),
  to    = c("DHL107", "DHL167", "DHL231", "DHL256", "DHL269"),
  label = c("backcross 4×", "backcross 3×", "backcross 8×", "backcross 5×", "backcross 4×"),
  type  = c(rep("arrow", 5)),  
  label_h_offset = c(rep(0.02, 5)),
  stringsAsFactors = FALSE
)

col_normal <- "goldenrod3"
col_special <- "cyan4"

plot.new()
draw_nodes(nodes,
           box_w = 0.24,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           col_normal = col_normal,
           col_special = col_special)
draw_arrows(nodes,
            node_arrows,
            box_w = 0.24,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text(x = 0.64, y = 0.59, labels = "WGS", adj = 0, cex = cex.text)

segments(x0 = 0.35, y0 = 0.99, x1 = 0.35, y1 = 0.55, lty = 1)
segments(x0 = 0.35, y0 = 0.99, x1 = 0.37, y1 = 0.99, lty = 1)
segments(x0 = 0.35, y0 = 0.55, x1 = 0.37, y1 = 0.55, lty = 1)
text_ital(x = 0.34, y = 0.76, txt = "sma-6;\nrbm-17", adj = 1, cex = cex.text)

segments(x0 = 0.35, y0 = 0.45, x1 = 0.35, y1 = 0.01, lty = 1)
segments(x0 = 0.35, y0 = 0.45, x1 = 0.37, y1 = 0.45, lty = 1)
segments(x0 = 0.35, y0 = 0.01, x1 = 0.37, y1 = 0.01, lty = 1)
text_ital(x = 0.34, y = 0.22, txt = "rbm-17", adj = 1, cex = cex.text)

fig_label("A", font = 2, cex = 1.5)

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL231")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL256")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL269")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

#

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL124", "notkept", "DHL132", "DHL232", "DHL254"),
  label = c("DHL124", "not kept", "DHL132", "DHL232", "DHL254"),
  x = c(0.5, 0.5, 0.5, 0.5, 0.5),
  y = c(0.9, 0.7, 0.5, 0.3, 0.1),
  stringsAsFactors = FALSE
)

nodes$type <- c(rep("strain", 5))

node_arrows <- data.frame(
  from  = c("DHL124", "notkept", "DHL132", "DHL232"),
  to    = c("notkept", "DHL132", "DHL232", "DHL254"),
  label = c("backcross 2×", "backcross 2×", "backcross 8×", "backcross 4×"),
  type  = c(rep("arrow", 4)),  
  label_h_offset = c(rep(0.02, 4)),
  stringsAsFactors = FALSE
)

col_normal <- "darkorange1"
col_special <- "firebrick1"

plot.new()
draw_nodes(nodes,
           box_w = 0.24,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           col_normal = col_normal,
           col_special = col_special)
draw_arrows(nodes,
            node_arrows,
            box_w = 0.24,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text(x = 0.64, y = 0.5, labels = "WGS", adj = 0, cex = cex.text)

segments(x0 = 0.35, y0 = 0.94, x1 = 0.35, y1 = 0.06, lty = 1)
segments(x0 = 0.35, y0 = 0.94, x1 = 0.37, y1 = 0.94, lty = 1)
segments(x0 = 0.35, y0 = 0.06, x1 = 0.37, y1 = 0.06, lty = 1)
text_ital(x = 0.34, y = 0.50, txt = "dpy-18", adj = 1, cex = cex.text)

fig_label("B", font = 2, cex = 1.5)

text(x = 0.9, y = -0.05, xpd = NA, cex = cex.text,
     labels = "DHL231, DHL232, and DHL234 were backcrossed simultaneously\nand apparently share common atypical improved thermotolerance.")

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL232")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL254")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)


par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "rbm-17(ldh101)", "dpy-18(ldh102)", "zip-3(ldh103)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("rbm-17") ~ "DHL231",
  italic("rbm-17") ~ "DHL256",
  italic("rbm-17") ~ "DHL269",
  italic("dpy-18") ~ "DHL124",
  italic("dpy-18") ~ "DHL132",
  italic("dpy-18") ~ "DHL232",
  italic("dpy-18") ~ "DHL254",
  italic("zip-3") ~ "DHL234",
  italic("zip-3") ~ "DHL261",
  italic("zip-3") ~ "DHL285"
)
strains <- c(
  "N2",
  "DHL231", "DHL256", "DHL269",
  "DHL124", "DHL132", "DHL232", "DHL254",
  "DHL234", "DHL261", "DHL285"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 70),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18)

fig_label("D", font = 2, cex = 1.5)

#

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL161", "DHL234", "DHL261", "DHL285"),
  label = c("DHL161", "DHL234", "DHL261", "DHL285"),
  x = c(0.5, 0.5, 0.5, 0.5),
  y = c(0.8, 0.6, 0.4, 0.2),
  stringsAsFactors = FALSE
)

nodes$type <- c(rep("special", 1), rep("strain", 3))

node_arrows <- data.frame(
  from  = c("DHL161", "DHL234", "DHL261"),
  to    = c("DHL234", "DHL261", "DHL285"),
  label = c("backcross 8×", "backcross 4×", "backcross 4×"),
  type  = c(rep("arrow", 3)),  
  label_h_offset = c(rep(0.02, 3)),  
  stringsAsFactors = FALSE
)

col_normal <- "lightgoldenrod4"
col_special <- "firebrick1"

plot.new()
draw_nodes(nodes,
           box_w = 0.24,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           col_normal = col_normal,
           col_special = col_special)
draw_arrows(nodes,
            node_arrows,
            box_w = 0.24,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text,
            label_x_left = 0.64,
            direction = "vertical")

text(x = 0.64, y = 0.8, labels = "WGS", adj = 0, cex = cex.text)
text_ital(x = 0.34, y = 0.80, txt = "zip-3;\nsma-2", adj = 1, cex = cex.text)

segments(x0 = 0.35, y0 = 0.64, x1 = 0.35, y1 = 0.16, lty = 1)
segments(x0 = 0.35, y0 = 0.64, x1 = 0.37, y1 = 0.64, lty = 1)
segments(x0 = 0.35, y0 = 0.16, x1 = 0.37, y1 = 0.16, lty = 1)
text_ital(x = 0.34, y = 0.40, txt = "zip-3", adj = 1, cex = cex.text)

fig_label("C", font = 2, cex = 1.5)

par(mar = c(2, 3, 2, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL234")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL261")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL285")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

###

layout(mat = matrix(c(1:5, 1, 6:9, 1, 10:13), ncol = 3, byrow = FALSE), heights = c(0.4, rep(1.8, 4)))
base_par()

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.7, cex = par("cex.main"), adj = 0, xpd = NA, 
     labels = figtitle)
text(x = -0.03, y = 0.2, cex = par("cex.main"), adj = 0, xpd = NA,
     labels = pagetitles[page_number])
page_number <- page_number + 1

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL256", "DHL266/7", "DHL106"),
  label = c("DHL256", "DHL266/7", "DHL106"),
  x = c(0.6, 0.6, 0.2),
  y = c(0.6, 0.4, 0.4),
  stringsAsFactors = FALSE
)

nodes$type <- c("strain", "special", "special1")

node_arrows <- data.frame(
  from  = c("DHL256", "DHL106"),
  to    = c("DHL266/7", "DHL266/7"),
  label = c("", ""),
  type  = c(rep("arrow", 2)),  
  direction  = c("vertical", "horizontal"),   
  stringsAsFactors = FALSE
)

col_normal <- "goldenrod3"
col_special <- "skyblue4"
col_special1 <- "chartreuse3"

plot.new()
draw_nodes(nodes,
           box_w = 0.30,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           special1 = "special1",
           col_normal = col_normal,
           col_special = col_special,
           col_special1 = col_special1,
           txt_special = "white")
draw_arrows(nodes,
            node_arrows,
            box_w = 0.30,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text_ital(x = 0.2, y = 0.3, txt = "sma-4", adj = 0.5, cex = cex.text)
text_ital(x = 0.77, y = 0.6, txt = "rbm-17", adj = 0, cex = cex.text)
text_ital(x = 0.77, y = 0.4, txt = "sma-4;\nrbm-17", adj = 0, cex = cex.text)

fig_label("A", font = 2, cex = 1.5)

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL266")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = TRUE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL267")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = TRUE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "rbm-17(ldh101)", "sma-4(jj278)", "sma-4(jj278); rbm-17(ldh101)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("rbm-17") ~ "DHL256",
  italic("sma-4") ~ "DHL106",
  "double DHL266",
  "double DHL267"
)
strains <- c(
  "N2", "DHL256",
  "DHL106", "DHL266", "DHL267"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18)

#

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL231", "DHL249/50", "DHL168"),
  label = c("DHL231", "DHL249/50", "DHL168"),
  x = c(0.6, 0.6, 0.2),
  y = c(0.6, 0.4, 0.4),
  stringsAsFactors = FALSE
)

nodes$type <- c("strain", "special", "special1")

node_arrows <- data.frame(
  from  = c("DHL231", "DHL168"),
  to    = c("DHL249/50", "DHL249/50"),
  label = c("", ""),
  type  = c(rep("arrow", 2)),  
  direction = c("vertical", "horizontal"),  
  stringsAsFactors = FALSE
)

col_normal <- "goldenrod3"
col_special <- "cyan4"
col_special1 <- "goldenrod1"

plot.new()
draw_nodes(nodes,
           box_w = 0.32,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           special1 = "special1",
           col_normal = col_normal,
           col_special = col_special,
           col_special1 = col_special1,
           txt_special = "black")
draw_arrows(nodes,
            node_arrows,
            box_w = 0.32,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text_ital(x = 0.2, y = 0.3, txt = "sma-6", adj = 0.5, cex = cex.text)
text_ital(x = 0.77, y = 0.6, txt = "rbm-17", adj = 0, cex = cex.text)
text_ital(x = 0.77, y = 0.4, txt = "sma-6;\nrbm-17", adj = 0, cex = cex.text)

fig_label("B", font = 2, cex = 1.5)

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL249")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL250")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "rbm-17(ldh101)", "sma-6(wk7)", "sma-6(wk7); rbm-17(ldh101)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("rbm-17") ~ "DHL231",
  italic("sma-6") ~ "DHL168",
  "double DHL249",
  "double DHL250"
)
strains <- c(
  "N2", "DHL231",
  "DHL168", "DHL249", "DHL250"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18, xlab = FALSE)

#

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL231", "DHL242/3", "DHL144"),
  label = c("DHL231", "DHL242/3", "DHL144"),
  x = c(0.6, 0.6, 0.2),
  y = c(0.6, 0.4, 0.4),
  stringsAsFactors = FALSE
)

nodes$type <- c("strain", "special", "special1")

node_arrows <- data.frame(
  from  = c("DHL231", "DHL144"),
  to    = c("DHL242/3", "DHL242/3"),
  label = c("", ""),
  type  = c(rep("arrow", 2)),  
  direction  = c("vertical", "horizontal"),   
  stringsAsFactors = FALSE
)

col_normal <- "goldenrod3"
col_special <- "royalblue4"
col_special1 <- "firebrick4"

plot.new()
draw_nodes(nodes,
           box_w = 0.30,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           special1 = "special1",
           col_normal = col_normal,
           col_special = col_special,
           col_special1 = col_special1,
           txt_special = "white")
draw_arrows(nodes,
            node_arrows,
            box_w = 0.30,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text_ital(x = 0.2, y = 0.3, txt = "sma-9", adj = 0.5, cex = cex.text)
text_ital(x = 0.77, y = 0.6, txt = "rbm-17", adj = 0, cex = cex.text)
text_ital(x = 0.77, y = 0.4, txt = "rbm-17;\nsma-9", adj = 0, cex = cex.text)

fig_label("C", font = 2, cex = 1.5)

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL242")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL243")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "rbm-17(ldh101)", "sma-9(wk55)", "rbm-17(ldh101); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("rbm-17") ~ "DHL231",
  italic("sma-9") ~ "DHL144",
  "double DHL242",
  "double DHL243"
)
strains <- c(
  "N2", "DHL231",
  "DHL144", "DHL242", "DHL243"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18, xlab = FALSE)

###

layout(mat = matrix(c(1:5, 1, 6:9, 1, 10:13), ncol = 3, byrow = FALSE), heights = c(0.4, rep(1.8, 4)))
base_par()

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.7, cex = par("cex.main"), adj = 0, xpd = NA, 
     labels = figtitle)
text(x = -0.03, y = 0.2, cex = par("cex.main"), adj = 0, xpd = NA,
     labels = pagetitles[page_number])
page_number <- page_number + 1

par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL232", "DHL244/6", "DHL144"),
  label = c("DHL232", "DHL244/6", "DHL144"),
  x = c(0.6, 0.6, 0.2),
  y = c(0.6, 0.4, 0.4),
  stringsAsFactors = FALSE
)

nodes$type <- c("strain", "special", "special1")

node_arrows <- data.frame(
  from  = c("DHL232", "DHL144"),
  to    = c("DHL244/6", "DHL244/6"),
  label = c("", ""),
  type  = c(rep("arrow", 2)),  
  label_h_offset = c(rep(0.0, 2)),
  direction = c("vertical", "horizontal"),
  stringsAsFactors = FALSE
)

col_normal <- "darkorange1"
col_special <- "royalblue2"
col_special1 <- "firebrick4"

plot.new()
draw_nodes(nodes,
           box_w = 0.30,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           special1 = "special1",
           col_normal = col_normal,
           col_special = col_special,
           col_special1 = col_special1,
           txt_special = "white")
draw_arrows(nodes,
            node_arrows,
            box_w = 0.30,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text_ital(x = 0.2, y = 0.3, txt = "sma-9", adj = 0.5, cex = cex.text)
text_ital(x = 0.77, y = 0.6, txt = "dpy-18", adj = 0, cex = cex.text)
text_ital(x = 0.77, y = 0.4, txt = "dpy-18;\nsma-9", adj = 0, cex = cex.text)

fig_label("A", font = 2, cex = 1.5)

par(mar = c(2.0, 3, 2.0, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL244")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = TRUE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL246")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = TRUE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "dpy-18(ldh102)", "sma-9(wk55)", "dpy-18(ldh102); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("dpy-18") ~ "DHL232",
  italic("sma-9") ~ "DHL144",
  "double DHL244",
  "double DHL246"
)
strains <- c(
  "N2", "DHL232",
  "DHL144", "DHL244", "DHL246"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18, xlab = TRUE)


par(mar = c(0,0,0,0))
nodes <- data.frame(
  name  = c("DHL234", "DHL251/2", "DHL144"),
  label = c("DHL234", "DHL251/2", "DHL144"),
  x = c(0.6, 0.6, 0.2),
  y = c(0.6, 0.4, 0.4),
  stringsAsFactors = FALSE
)

nodes$type <- c("strain", "special", "special1")

node_arrows <- data.frame(
  from  = c("DHL234", "DHL144"),
  to    = c("DHL251/2", "DHL251/2"),
  label = c(rep("", 2)),
  type  = c(rep("arrow", 2)),  
  direction  = c("vertical", "horizontal"),  
  stringsAsFactors = FALSE
)

col_normal <- "lightgoldenrod4"
col_special <- "salmon"
col_special1 <- "firebrick4"

plot.new()
draw_nodes(nodes,
           box_w = 0.30,
           box_h = 0.08,
           cex_text = cex.text, 
           text_vert_frac = 0.55,
           special = "special",
           special1 = "special1",
           col_normal = col_normal,
           col_special = col_special,
           col_special1 = col_special1,
           txt_special = "white")
draw_arrows(nodes,
            node_arrows,
            box_w = 0.30,
            box_h = 0.08,
            gap   = -0.02,
            cex_label = cex.text)

text_ital(x = 0.2, y = 0.3, txt = "sma-9", adj = 0.5, cex = cex.text)
text_ital(x = 0.77, y = 0.6, txt = "zip-3", adj = 0, cex = cex.text)
text_ital(x = 0.77, y = 0.4, txt = "zip-3;\nsma-9", adj = 0, cex = cex.text)

fig_label("B", font = 2, cex = 1.5)

par(mar = c(2, 3, 2, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL251")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

strains <- c("N2", "DHL252")
data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.34), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, show_legend = FALSE)
title(main = strains[2], adj = 1, line = 0.3, font.main = 1)

par(mar = c(2.0, 5.5, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "zip-3(ldh103)", "sma-9(wk55)", "zip-3(ldh103); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")

data$label <- paste(data$genotype, data$strain, sep = " ")

labels <- expression(
  "wild type N2",
  italic("zip-3") ~ "DHL234",
  italic("sma-9") ~ "DHL144",
  "double DHL251",
  "double DHL252"
)
strains <- c(
  "N2", "DHL234",
  "DHL144", "DHL251", "DHL252"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18, xlab = FALSE)

###

dev.off()
