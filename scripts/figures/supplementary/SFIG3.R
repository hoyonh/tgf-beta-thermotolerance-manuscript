source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG3.pdf"), width = 7.2, height = 1.8*3+0.3) # 10 x 7.5 for slides

layout(mat = matrix(c(1,1,1, 2,2,2, 3,4,5, 6,7,8, 9,9,9), 
                    ncol = 3, byrow = TRUE), 
       heights =c(0.2, 1.8, 1.8, 1.8, 0.1))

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
text(x = -0.03, y = 0.5, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("Supplementary Fig. 3. Thermotolerance of"~
                                bolditalic("lin-31")~"backcross strains")), xpd = NA)

nodes_sma6 <- data.frame(
  name  = c("VC1270", "DHL128", "DHL157", "DHL166", "MT2131", "DHL195", "DHL219", "n1", "n2", "n3", "n4"),
  label = c("VC1270", "DHL128", "DHL157", "DHL166", "MT2131", "DHL195", "DHL219", "not kept", "not kept",
            "not kept", "not kept"),
  x = c(0.05, 0.35, 0.65, 0.95, 
        0.05, 0.65, 0.95,
        0.20, 0.35, 0.50, 0.80),
  y = c(0.75, 0.75, 0.75, 0.75, 
        0.40, 0.40, 0.40,
        0.40, 0.40, 0.40, 0.40),
  stringsAsFactors = FALSE
)

nodes_sma6$type <- c("output", "strain", "strain", "strain", 
                     "special", "special", "special", "output", "output", "output", "output"
                     )

arrows_sma6 <- data.frame(
  from  = c("VC1270", "DHL128", "DHL157", "MT2131", "n1", "n2", "n3", "DHL195", "n4"),
  to    = c("DHL128", "DHL157", "DHL166", "n1", "n2", "n3", "DHL195", "n4", "DHL219"),
  label = c(rep("backcross\n×4", 3), rep("bckrs\n×2", 6)),
  type  = c(rep("arrow", 9)),  
  side  = c(rep("top", 3), rep("bottom", 6)),   
  stringsAsFactors = FALSE
)

draw_empty_canvas(expression(bold(italic("")~"strain construction")), line = -0.5)
draw_nodes(nodes_sma6,
           box_w = 0.08,
           box_h = 0.12,
           cex_text = cex.text,
           text_vert_frac = 0.45,
           special = "special",
           special1 = "special1",
           special2 = "special2",
           col_normal = "royalblue1",
           col_special = "turquoise3",
           col_special1 = "turquoise3",
           col_special2 = "royalblue1")
draw_arrows(nodes_sma6,
            arrows_sma6,
            cex_label = cex.text,
            box_w = 0.085,
            gap   = 0.0,
            label_y_top  = 0.67,
            label_y_bottom = 0.48, label_adjust = 0.5,
            direction = "horizontal")

text(x = 0.01, y = 0.895, labels = expression(italic("lin-31(gk569)")), cex = cex.text, adj = 0)
text(x = 0.01, y = 0.545, labels = expression(italic("lin-31(n1053)")), cex = cex.text, adj = 0)

text(x = 0.10, y = 0.17, cex = cex.text, adj = 0, labels = 
       expression("NOTE: 2× backcrosses for"~italic("lin-31(n1053)")~
                    "did not involve following the molecular lesion by PCR"))

par(mar = c(0,0,0,0))
plot.new()
text(0, 1.05, 
     expression(italic("lin-31(gk569)")~"series"),
     adj=c(0,0.5), xpd = NA, cex = cex.text)
par(new = TRUE)

par(mar = c(1.8, 3, 1.1, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "DHL128")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = FALSE, limy = c(0, 107), ylab = TRUE)
title(main = expression("DHL128"), adj = 1, line = 0.4)

strains <- c("N2", "DHL157")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = FALSE, limy = c(0, 107), ylab = FALSE)
title(main = expression("DHL157"), adj = 1, line = 0.4)

strains <- c("N2", "DHL166")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = FALSE, limy = c(0, 107), ylab = FALSE)
title(main = expression("DHL166"), adj = 1, line = 0.4)

par(mar = c(0,0,0,0))
plot.new()
text(0, 1.05, 
     expression(italic("lin-31(n1053)")~"series"),
     adj=c(0,0.5), xpd = NA, cex = cex.text)
par(new = TRUE)
par(mar = c(2.4, 3, 1.1, 0.5)) #  c(bottom,left,top,right)

strains <- c("N2", "MT2131")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = TRUE, limy = c(0, 107), ylab = TRUE)
title(main = expression("MT2131"), adj = 1, line = 0.4)

strains <- c("N2", "DHL195")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = FALSE, limy = c(0, 107), ylab = FALSE)
title(main = expression("DHL195"), adj = 1, line = 0.4)

strains <- c("N2", "DHL219")
data <- select_set_unified(datv = datk3, strain = strains, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.50), 
                    hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, show_legend = FALSE,
                    xlab = FALSE, limy = c(0, 107), ylab = FALSE)
title(main = expression("DHL219"), cex.main = 0.9, adj = 1, line = 0.4)

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "lin-31(gk569)",
               "lin-31(n1053)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, 
                    legend_pos = "bottomright", xpd = NA,
                    lookup = TRUE, datg = datg_v2, label_col = "label", legend_ncol = 3, trim = FALSE, legend_lty = 1)


dev.off()