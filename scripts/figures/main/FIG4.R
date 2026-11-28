source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/main", mustWork = FALSE)
cairo_pdf(file.path(outdir, "FIG4.pdf"), width = 7.2, 
          height = 3.4 + 0.3 + 1.7 * 2 + 1.2) 

layout(mat = matrix(c(1,2,3, 4,5,6, 4,5,7, 7,7,7, 8,9,13, 8,9,14, 10,11,14, 10,11,12, 15,15,15),
                    ncol = 3, byrow = TRUE),
       heights = c(1.7, 1.61, 0.09, 0.3, 1.2, 0.5, 0.7, 1, 1.2))

par(las=1)                      #  axis label always horizontal  ... =0 is always parallel to axis
par(font=1)                     #  1=plain, 2=bold, 3=italics, 4=bold italics
par(cex=1)                      #  font size (default = 1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)              #  main title size
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)                    #  line thickness (default = 1)
par(mgp=c(3,0.5,0))             #  c(label,tick mark label,tick mark) = these are positions
par(tck=-0.02)                  #  length of tick marks (default = -0.1)  ## must use separate axis line

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-9(wk55)", "dbl-1(nk3); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE)
title(main = expression(italic("dbl-1(nk3)")), adj = 1, line = 0.4)
fig_label("A", cex = 1.5, font = 2)

genotypes <- c("sma-9(wk55)", "sma-2(e502); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE)
title(main = expression(italic("sma-2(e502)")), adj = 1, line = 0.4)

genotypes <- c("sma-9(wk55)", "sma-3(e491); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE)
title(main = expression(italic("sma-3(e491)")), adj = 1, line = 0.4)

genotypes <- c("sma-9(wk55)", "sma-4(jj278); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    ylab = FALSE)
title(main = expression(italic("sma-4(jj278)")), adj = 1, line = 0.4)

genotypes <- c("sma-9(wk55)", "sma-6(wk7); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE)
title(main = expression(italic("sma-6(wk7)")), adj = 1, line = 0.4)

## ---------- Panel 6 prep: collect data once ----------
hours_keep <- c(2, 2.5, 3, 3.5)

dt_all <- select_set_unified(datv = datk3, 
                             genotype = c("sma-9(wk55)", "dbl-1(nk3); sma-9(wk55)", "sma-2(e502); sma-9(wk55)",
                                          "sma-3(e491); sma-9(wk55)", "sma-4(jj278); sma-9(wk55)", 
                                          "sma-6(wk7); sma-9(wk55)"),
                             culture = "20°C")
dt_all <- dt_all[dt_all$hours %in% hours_keep, , drop = FALSE]

pairs_all <- data.frame(
  ref = "sma-9(wk55)",
  dbl = c("dbl-1(nk3); sma-9(wk55)", "sma-2(e502); sma-9(wk55)",
          "sma-3(e491); sma-9(wk55)", "sma-4(jj278); sma-9(wk55)", "sma-6(wk7); sma-9(wk55)"),
  stringsAsFactors = FALSE
)

par(mar = c(2.0, 2.7, 1.0, 0.4)) # c(bottom,left,top,right)

plot_auc_pairs(dt_all, pairs_all, partners=c("dbl-1", "sma-2", "sma-3", "sma-4", "sma-6"),
               title_txt="", xlim = c(34, 71),
               hours_keep=hours_keep, aes_source = "dati",
               ci="both",
               arrow_y_adjust = 0.35,
               error_bar_heights = c(0.18, 0.24))
fig_label("B", cex = 1.5, font = 2)

par(mar = c(0,0,0,0))

genotypes <- c("sma-9(wk55)", "dbl-1(nk3); sma-9(wk55)", "sma-2(e502); sma-9(wk55)", "sma-3(e491); sma-9(wk55)",
               "sma-4(jj278); sma-9(wk55)", "sma-6(wk7); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, legend_only = TRUE, datg = datg_v2, lookup = TRUE, label_col = "label_allele",
                    legend_pos = "bottomright", legend_lty = 1, legend_ncol = 3, inset = c(-0.03, -0.15),
                    legend.x.intersp = 0.8, legend.y.intersp = 0.9, legend.text.width = 0.18)

####

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-9(wk55)", "tax-2(gk117937); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, inset = c(0, -0.55))
mtext(expression("grown at 20°C"), adj = 1.85, line = -0.2, cex = 0.9)
mtext(expression(italic("tax-2(gk117937)")), adj = 0.5, line = -0.2, cex = 0.9)
fig_label("C", cex = 1.5, font = 2)

genotypes <- c("daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, inset = c(0, -0.55))
mtext(expression(italic("dbl-1(nk3)")), adj = 0.5, line = -0.2, cex = 0.9)

genotypes <- c("sma-9(wk55)", "daf-2(e1370); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "15°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    ylab = FALSE, inset = c(0, -0.55))
mtext(expression(italic("daf-2(e1370)")), adj = 0.5, line = -0.2, cex = 0.9)
mtext(expression("grown at 15°C"), adj = 1.85, line = -0.2, cex = 0.9)

genotypes <- c("daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "15°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = TRUE, show_legend = FALSE, 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    xlab = FALSE, ylab = FALSE, inset = c(0, -0.55))
mtext(expression(italic("dbl-1(nk3)")), adj = 0.5, line = -0.2, cex = 0.9)

par(mar = c(0,0,0,0))

genotypes <- c("tax-2(gk117937); sma-9(wk55)", "sma-9(wk55)", "daf-2(e1370); sma-9(wk55)", 
               "daf-2(e1370); dbl-1(nk3)", "daf-2(e1370)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C", "15°C"))
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, trim = FALSE, legend_only = TRUE, datg = datg_v2, lookup = TRUE, label_col = "label",
                    legend_pos = "bottomleft", legend_lty = 1, legend_ncol = 1, inset = c(-0.00, -0.00),
                    legend.x.intersp = 0.7, legend.y.intersp = 0.9, legend.text.width = 0.31)

## ---------- Panel 6 prep: collect data once ----------
hours_keep <- c(2, 2.5, 3, 3.5)

dt20 <- select_set_unified(datv = datk3,
                           genotype = c("sma-9(wk55)", "tax-2(gk117937); sma-9(wk55)",
                                        "daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)"),
                           culture = "20°C")
dt20 <- dt20[dt20$hours %in% hours_keep, , drop=FALSE]

pairs20 <- data.frame(
  ref = c("sma-9(wk55)", "daf-2(e1370)"),
  dbl = c("tax-2(gk117937); sma-9(wk55)", "daf-2(e1370); dbl-1(nk3)"),
  stringsAsFactors = FALSE
)

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

plot_auc_pairs(dt20, pairs20, partners=c("tax-2","dbl-1"),
               title_txt="grown at 20°C", xlim = c(31, 90),
               hours_keep=hours_keep, aes_source = "dati",
               ci="both",
               arrow_y_adjust = 0.18,
               xlab = FALSE,
               error_bar_heights = c(0.10, 0.14))
fig_label("D", cex = 1.5, font = 2)

dt15 <- select_set_unified(datv = datk3,
                           genotype = c("sma-9(wk55)", "daf-2(e1370); sma-9(wk55)",
                                        "daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)"),
                           culture = "15°C")
dt15 <- dt15[dt15$hours %in% hours_keep, , drop=FALSE]

pairs15 <- data.frame(
  ref = c("sma-9(wk55)", "daf-2(e1370)"),
  dbl = c("daf-2(e1370); sma-9(wk55)", "daf-2(e1370); dbl-1(nk3)"),
  stringsAsFactors = FALSE
)

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

plot_auc_pairs(dt15, pairs15, partners=c("daf-2","dbl-1"),
               title_txt="grown at 15°C", xlim = c(31, 90),
               hours_keep=hours_keep, aes_source = "dati",
               ci="both",
               arrow_y_adjust = 0.20,
               xlab = TRUE,
               error_bar_heights = c(0.10, 0.14))
###

par(mar = c(0,0,1,0))

nodes_sma6 <- data.frame(
  name  = c("DBL-1", "state", "TAX-2", "DAF-2", "Temperature"),
  label = c("DBL-1/SMA",
            "Acute thermotolerance",
            "Sensory (TAX-2)",
            "Insulin/IGF (DAF-2)",
            "Growth temperature"),
  x = c(0.15, 0.50, 0.38, 0.62, 0.85),
  y = c(0.90, 0.15, 0.90, 0.90, 0.90),
  stringsAsFactors = FALSE
)

nodes_sma6$type <- c("strain", "special", "strain", "strain", "special1")

arrows_sma6 <- data.frame(
  from  = c("DBL-1", "TAX-2", "DAF-2", "Temperature"),
  to    = c("state", "state", "state", "state"),
  label = "",
  type  = rep("arrow", 4),  
  side  = c(rep("top", 3), "bottom"),   
  stringsAsFactors = FALSE
)

draw_empty_canvas(expression(bold(italic("")~"")), line = -0.5)
#draw_cell_and_nucleus()
draw_nodes(nodes_sma6,
           box_w = 0.22,
           box_h = 0.20,
           cex_text = 0.9, 
           text_vert_frac = 0.45,
           text_shift = 2,
           special = "special",
           special1 = "special1",
           special2 = "special2",
           col_normal = "royalblue1",
           col_special = "turquoise3",
           col_special1 = "gray85",
           col_special2 = "royalblue1",
           patterns = NULL)
draw_one_arrow(nodes_sma6, "DBL-1", "state", box_w = 0.22, box_h = 0.20, offset = 0.00, gap = 0.05)
draw_one_arrow(nodes_sma6, "TAX-2", "state", box_w = 0.22, box_h = 0.20, offset = 0.00, gap = 0.05)
draw_one_arrow(nodes_sma6, "DAF-2", "state", box_w = 0.22, box_h = 0.20, offset = 0.00, gap = 0.05)
draw_one_arrow(nodes_sma6, "Temperature", "state", box_w = 0.21, box_h = 0.20, offset = 0.00, gap = 0.05, col = "gray70")
#draw_one_arrow(nodes_sma6, "state", "Thermo", box_w = 0.21, box_h = 0.20, offset = 0.00)

text(0.015, 1, "E", cex = 1.5, font = 2, xpd = NA)

dev.off()