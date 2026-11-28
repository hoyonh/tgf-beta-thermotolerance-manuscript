source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
#

plot_thermo_bydate <- function(data = data, colorset = NULL, pchset = NULL, xaxtcontrol = TRUE, 
                               n_line = -0.45, ...) {
  data <- data[order(data$date_strain),]
  data$x <- 1:nrow(data)
  
  data$x <- ifelse(data$strain == "N2", data$x - 0.4, data$x)
  
  limx <- c(min(data$x)+0.5, max(data$x)-0.5)
  limy <- c(0, 100)
  
  plot(x = data$x, y = data$survival * 100, col = "white", ylab = "", xlab = "", xaxt = "n", xlim = limx, ylim = limy)
  # abline(v = axTicks(1), col = "gray96")
  abline(h = axTicks(2), col = "gray90")
  abline(v = seq(2.2, 100.2, by = 2))
  
  if (xaxtcontrol == TRUE) {
    axis(side = 1, at = data$x, labels = data$date_timelapse, las = 2, cex.axis = 1)
  }
  axis(side = 3, at = data$x, labels = paste("n=", data$mobile + data$immobile, sep = " "),
       las = 2, tick = FALSE, line = n_line, cex.axis = 0.55)
  
  if (is.null(colorset)) {
    colorset <- c("black", "firebrick4")
  }
  if (is.null(pchset)) {
    pchset <- c(21, 4)
  }
  
  dat1 <- data[data$strain == "N2", ]
  par(new = TRUE)
  plot(x = dat1$x, y = dat1$survival * 100, ylab = "", xlab = "", yaxt = "n", xaxt = "n", xlim = limx, ylim = limy, bty = "n", 
       col = colorset[1], bg = colorset[1], pch = pchset[1])
  
  dat1 <- data[data$strain != "N2", ]
  par(new = TRUE)
  plot(x = dat1$x, y = dat1$survival * 100, ylab = "", xlab = "", yaxt = "n", xaxt = "n", xlim = limx, ylim = limy, bty = "n", 
       col = colorset[2], bg = colorset[2], pch = pchset[2])
  
  
}

cairo_pdf(file.path(outdir, "SFIG11.pdf"), width = 7.2, height = 8.3) 

layout(mat = matrix(c(1,1,1,1, 2,2,2,2, 3,3,3,6, 4,4,4,6, 5,5,5,6,  
                      7,7,7,8, 9,10,11,11), 
                    ncol = 4, byrow = TRUE),
       widths = c(1, 1, 0.05, 0.95), 
       heights = c(0.4, 1.8, 1, 0.8, 0.8, 
                   1.4, 2.0))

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

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("Evaluation of large-scale synchronized growth regimes for thermotolerance assays")), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 1) Main Fig. 5C expanded: initial growth regimes and assay-format comparisons")),
     xpd = NA)

nodes_dbl1 <- data.frame(
  name  = c("sync_ad", "sync_L1", "ESK", "NGM", "heat"),
  label = c("synchronized adult", 
            "synchronized L1 larvae in small NGM plates",
            "grow to L4 in big E-SK plates (thick lawn)",
            "grow to L4 adding OP50 (thin lawn)",
            'heat stress in growth plate followed by image-based scoring or\nstandard 15 L4 heat stress assay in new NGM (1-day lawn)'),
  x = c(0.50, 0.50, 0.25, 0.75, 0.5),
  y = c(0.95, 0.65, 0.35, 0.35, 0.05),
  stringsAsFactors = FALSE
)

nodes_dbl1$type <- "nothing"

arrows_dbl1 <- data.frame(
  from  = c("sync_ad"),
  to    = c("sync_L1"),
  label = c("alkaline hypochlorite & seed eggs in empty NGM (dry)", "", ""),
  type  = "arrow",
  side  = "left",
  label_h_offset = c(rep(0.01, 1)),
  stringsAsFactors = FALSE
)

plot.new()
draw_nodes(nodes_dbl1,
           box_w = 0.44,
           box_h = 0.12,
           cex_text = cex.text,
           text_vert_frac = 0.65,
           text_shift = -0.008,
           italicize = "none")

draw_arrows(nodes_dbl1,
            arrows_dbl1,
            box_h = 0.12,
            gap   = 0.001,
            cex_label = cex.text,
            label_x_right = 0.52,
            label_x_left = 0.51)
draw_one_arrow(nodes_dbl1, "sync_L1", "ESK", box_w = 0.44, box_h = 0.12, offset = 0.00, gap = 0.035)
draw_one_arrow(nodes_dbl1, "sync_L1", "NGM", box_w = 0.44, box_h = 0.12, offset = 0.00, gap = 0.035)
draw_one_arrow(nodes_dbl1, "ESK", "heat", box_w = 0.44, box_h = 0.12, offset = 0.03, gap = 0.03)
draw_one_arrow(nodes_dbl1, "NGM", "heat", box_w = 0.44, box_h = 0.12, offset = -0.03, gap = 0.03)

text(x = 0.20, y = 0.9, labels = "growth regimes tested", font = 2, cex = cex.text)
#text(x = 0.15, y = 0.55, labels = "Trialed: E-SK thick lawn\n(variable; not used)", 
#     col = "orange2", cex = 0.75)
#text(x = 0.85, y = 0.55, labels = "Selected: NGM thin lawn\nRNA-seq: counted L1 → 1-day lawn plates", 
#     col = "green4", cex = 0.75)
text(x = 0.15, y = 0.23, labels = "(fewer trials; incubator capacity)\n4 °C storage not tracked", 
     col = "orange2", cex = 0.75)

fig_label("A", cex = 1.5, font = 2)

par(mar = c(0.2, 4.2, 2.6, 0.1)) #  c(bottom,left,top,right)
data <- dats[(dats$format == "small_starve" & dats$hours == 2.5), ]
plot_thermo_bydate(data, xaxtcontrol = FALSE, colorset = c("gray50", "firebrick2"))
title(ylab = "% alive", line = 1.4, xpd = NA)
mtext("2.5h", side = 2, las = 1, line = 2.3, xpd = NA, cex = cex.text)
mtext(expression(bold("Image-based scoring in growth plate")), side = 3, line = 1.5, adj = 0.5, cex = cex.text, 
      col = "black")
fig_label("B", cex = 1.5, font = 2)

par(mar = c(0.2, 4.2, 1.6, 0.1)) #  c(bottom,left,top,right)
data <- dats[(dats$format == "small_starve" & dats$hours == 3.0), ]
plot_thermo_bydate(data, xaxtcontrol = FALSE, colorset = c("gray50", "firebrick2"))
mtext("3h", side = 2, las = 1, line = 2.3, xpd = NA, cex = cex.text)

data <- dats[(dats$format == "small_starve" & dats$hours == 3.5), ]
plot_thermo_bydate(data, xaxtcontrol = FALSE, colorset = c("gray50", "firebrick2"))
mtext("3.5h", side = 2, las = 1, line = 2.3, xpd = NA, cex = cex.text)

mtext(expression("each box = one paired assay (WT & "*italic("sma-9")*"); symbols = % alive; n shown above."),
      side = 1, line = 0.2, xpd = NA, cex = cex.text)

par(mar = c(2.5, 3.0, 3.0, 0.4)) #  c(bottom,left,top,right)

data <- dats[dats$format == "small_starve", ]
colnames(data)[5:6] <- c("alive", "dead")
strains <- c("N2", "DHL107")
temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, hours = c(2, 2.5, 3, 3.5), 
                    colorset = c("gray50", "firebrick2"), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    jitter_by = "date_timelapse",
                    show_legend = TRUE, legendlabel = c("WT", expression(italic("sma-9(wk55)"))), inset = c(0, 0.03))
mtext(expression('Image-based scoring'), line = 0.7, side = 3, cex = cex.text) #, col = "green4")
mtext(expression("(NGM thin lawn — Sync L1)"), line = 0, side = 3, cex = cex.text) #, col = "green4")

####

par(mar = c(0.2, 4.2, 4.6, 0.1)) #  c(bottom,left,top,right)

data <- dats[(dats$format == "big_starve" & dats$hours == 3.0), ]
plot_thermo_bydate(data, xaxtcontrol = FALSE, colorset = c("gray50", "firebrick2"), n_line = -0.20)
title(ylab = "% alive", line = 1.4, xpd = NA)
mtext("3h\nonly", side = 2, las = 1, line = 3.25, xpd = NA, adj = 0.5, cex = cex.text)

mtext(expression('Image-based scoring (E-SK thick lawn — big plates — Sync L1)'), side = 3, line = 2.0, cex = cex.text,
      col = "orange2")
fig_label("C", cex = 1.5, font = 2)

par(mar = c(0.6, 3.0, 0.4, 0.4)) #  c(bottom,left,top,right)

data <- dats[dats$format == "big_starve", ]
colnames(data)[5:6] <- c("alive", "dead")
strains <- c("N2", "DHL107")
temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, show_legend = TRUE, 
                    hours = 3, jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    jitter_by = "date_timelapse",
                    colorset = c("gray50", "firebrick2"), legend_pos = "topleft", 
                    offset_range = 0.1, jitter_factor = 1, xlab = FALSE, legendlabel = c("WT", expression(italic("sma-9"))))


#####

par(mar = c(3.5, 2.9, 2.0, 0.4)) #  c(bottom,left,top,right)
strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")
data <- select_set_unified(datv = datk, strain = strainlist, config = "SS b-EPSK-Cu NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, hours = c(2, 2.5, 3, 3.5))
title(main = expression("E-SK growth → standard assay"), cex.main = 0.85, adj = 1, line = 0.4)

mtext("hours at 37 °C", xpd = NA, cex = cex.text, side = 1, line = 2.5) 
mtext(expression("WT vs"~italic("sma-9")~""), xpd = NA, cex = cex.text, side = 1, line = 1)
fig_label("D", cex = 1.5, font = 2)

par(mar = c(3.5, 2.9, 2.0, 0.4)) #  c(bottom,left,top,right)
strainlist <- "N2"
configlist <- c("SS b-EPSK-Cu NGM-1", "standard")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist, culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist, jitter = TRUE, 
                    aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))
title(main = expression("vs Standard"), cex.main = 0.85, adj = 1, line = 0.4)
mtext(expression("WT (N2)"~italic("")), xpd = NA, side = 1, line = 1, cex = cex.text)
mtext(expression(bold("Standard 15 L4 assay (same growth history, changed assay context)")), 
      cex = cex.text, side = 3, adj = 0.5, line = 0.7, xpd = NA)

par(new = TRUE)
par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist, inset = c(0, -0.03),
                    aes_source = "dati3", dati3_label_col = "label1",
                    legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("E-SK growth → standard", "Standard"),
                    legend.y.intersp = 0.8, legend_pos = "bottomright")


par(mar = c(3.5, 2.9, 2.0, 0.4)) #  c(bottom,left,top,right)
strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist, culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist, jitter = TRUE, 
                    aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))
title(main = expression("vs Standard"), cex.main = 0.85, adj = 1, line = 0.4)
mtext(expression(italic("sma-9")~"(DHL107)"), xpd = NA, side = 1, line = 1, cex = cex.text)

par(new = TRUE)
par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist, inset = c(0, -0.03),
                    aes_source = "dati3", dati3_label_col = "label1",
                    legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("E-SK growth → standard", "Standard"),
                    legend.y.intersp = 0.8, legend_pos = "bottomright")

######

layout(mat = matrix(c(1,1,1,1, 2,2,2,2, 3,3,3,4, 
                      5,5,6,6, 7,7,8,8, 9,9,10,10, 11,12,13,13), 
                    ncol = 4, byrow = TRUE),
       widths = c(1, 0.5, 0.5, 1), 
       heights = c(0.4, 1.8, 1.6,
                   1.6, 1.6, 0.8, 0.4))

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

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("Evaluation of large-scale synchronized growth regimes for thermotolerance assays")), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 2) Addition of a third growth regime and cross-regime comparison")),
     xpd = NA)

nodes_dbl1 <- data.frame(
  name  = c("sync_ad", "sync_egg", "ESK", "NGM", "heat"),
  label = c("synchronized adult", 
            "synchronized eggs in small NGM plates with bacterial lawn",
            "",
            "grow to L4 adding OP50 (thin lawn)",
            'heat stress in growth plate followed by image-based scoring or\nstandard 15 L4 heat stress assay in new NGM (1-day lawn)'),
  x = c(0.50, 0.50, 0.25, 0.50, 0.5),
  y = c(0.95, 0.65, 0.35, 0.35, 0.05),
  stringsAsFactors = FALSE
)

nodes_dbl1$type <- "nothing"

arrows_dbl1 <- data.frame(
  from  = c("sync_ad", "sync_egg", "NGM"),
  to    = c("sync_egg", "NGM", "heat"),
  label = c("alkaline hypochlorite treatment", "", ""),
  type  = "arrow",
  side  = "left",
  label_h_offset = c(rep(0.01, 3)),
  stringsAsFactors = FALSE
)

plot.new()
draw_nodes(nodes_dbl1,
           box_w = 0.44,
           box_h = 0.12,
           cex_text = cex.text,
           text_vert_frac = 0.65,
           text_shift = -0.008,
           italicize = "none")

draw_arrows(nodes_dbl1,
            arrows_dbl1,
            box_h = 0.18,
            gap   = 0.001,
            cex_label = cex.text,
            label_x_right = 0.52,
            label_x_left = 0.51)

text(x = 0.20, y = 0.90, labels = "Third large-scale growth regime tested", font = 2, cex = cex.text)

fig_label("A", cex = 1.5, font = 2)

par(mar = c(1.5, 3.0, 3.0, 0.1)) #  c(bottom,left,top,right)

data <- dats[(dats$format == "small_no_starve" & dats$hours == 3.0), ]
plot_thermo_bydate(data, xaxtcontrol = FALSE, colorset = c("gray50", "firebrick2"))
mtext("3h", side = 2, las = 1, line = 1.5, xpd = NA, cex = cex.text)

mtext(expression(bold('Image-based scoring (Sync eggs – NGM thin lawn)')), side = 3, line = 1.5, adj = 0.5, cex = cex.text, 
      col = "black")
mtext(expression("each box = one paired assay (WT & "*italic("sma-9")*
                   "); symbols = % alive; n shown above."),
      xpd = NA, cex = cex.text, side = 1, line = 0.5)
fig_label("B", cex = 1.5, font = 2)

par(mar = c(2, 3.0, 0.8, 0.4)) #  c(bottom,left,top,right)

data <- dats[dats$format == "small_no_starve", ]
colnames(data)[5:6] <- c("alive", "dead")
strains <- c("N2", "DHL107")
temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, colorset = c("gray50", "firebrick2"), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    jitter_by = "date_timelapse",
                    show_legend = TRUE, legendlabel = c("WT", expression(italic("sma-9"))), inset = c(0, -0.04))

####
par(mar = c(1.0, 7.0, 2, 0.4)) #  c(bottom,left,top,right)
strainlist <- c("N2", "DHL107") 

config1 <- c("small_no_starve", "small_starve", "big_starve")
dat1 <- select_set_unified(datv = datk_s, strain = strainlist, culture = "20°C", config = config1)
condition_labels <- c("Sync eggs NGM", "Sync L1 (dry) NGM", "Sync L1 enriched*")
plot_thermo_compare(dt = dat1, hour = 3, ref = "wild type", test = "sma-9(wk55)", xlab = TRUE, 
                    conditions = config1, condition_labels = condition_labels, aes_source = "dati",
                    draw_arrows = TRUE, arrow_y_adjust = 0.3)  
mtext('Image-based scoring in growth plate', side = 3, line = 0.1, cex = cex.text)
mtext(expression(bold("Cross regime summaries")),
      side = 3, line = 1.0, cex = cex.text, adj = 3)

fig_label("C", cex = 1.5, font = 2)

par(new = TRUE)
genotypes <- c("wild type", "sma-9(wk55)")
temp <- plot_thermo(dt = dat1, control = "genotype", hours = 3, legend_only = TRUE, legend_pos = "bottomright",
                    orderlabel = genotypes, trim = FALSE, lookup = TRUE, datg = datg_v2, label_col = "label", legend_ncol = 2, legend_lty = 1, 
                    inset = c(-0.10, -0.75))
text(x = -0.66, y = -0.92, labels = "*", font = 1, cex = cex.text, xpd = NA)
text(x = -0.65, y = -0.96, labels = "duration 4 °C storage not tracked for enriched plates", 
     font = 1, cex = cex.text, col = "orange2", adj = 0, xpd = NA)


config2 <- c("NS s-NGM NGM-1", "SS s-NGM NGM-1", "SS b-EPSK-Cu NGM-1")
dat2 <- select_set_unified(datv = datk, strain = strainlist, culture = "20°C", config = config2)
condition_labels <- c("Sync eggs NGM", "Sync L1 (dry) NGM", "Sync L1 enriched*")
plot_thermo_compare(dt = dat2, hour = 3, ref = "wild type", test = "sma-9(wk55)", xlab = TRUE, 
                    conditions = config2, condition_labels = condition_labels, aes_source = "dati",
                    draw_arrows = TRUE, arrow_y_adjust = 0.3)  
mtext("15 L4 assay in NGM (1-day)", side = 3, line = 0.1, cex = cex.text)

plot.new()

dat2$label <- paste(dat2$strain, dat2$config, sep = " ")
pairs_label <- data.frame(
  ref = c("N2 NS s-NGM NGM-1", "N2 SS s-NGM NGM-1", "N2 SS b-EPSK-Cu NGM-1"),
  dbl = c("DHL107 NS s-NGM NGM-1", "DHL107 SS s-NGM NGM-1", "DHL107 SS b-EPSK-Cu NGM-1"),
  stringsAsFactors = FALSE
)

plot_auc_pairs(dat2, pairs_label, category_col = "label", partners=c("Sync eggs NGM", "Sync L1 (dry) NGM", "Sync L1 enriched*"),
               title_txt="", xlim = c(20, 80), 
               pchset_ref = 21, pchset_dbl = 4, colorset_ref = "black", colorset_dbl = "firebrick4",
               hours_keep=c(2, 2.5, 3, 3.5),
               ci="both",
               arrow_y_adjust = 0.20,
               xlab = TRUE,
               error_bar_heights = c(0.10, 0.14))

dev.off()
