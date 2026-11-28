source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG6.pdf"), width = 7.2, height = 1.8 * 4 + 0.7)

layout(mat = matrix(c(1,1,1, 2,4,6, 3,5,7, 8,10,12, 9,11,13, 14,14,14), ncol = 3, byrow = TRUE),
       heights = c(0.2, rep(1.8, 4), 0.5))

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
     labels = expression(bold("Supplementary Fig. 6. Thermotolerance variability across"~
                                bolditalic("sma-9")~"double mutants")), xpd = NA)

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

list_strain <- c("DHL137", "DHL140", "DHL121", "DHL125", "DHL184", "DHL186",
                 "DHL113", "DHL114", "DHL149", "DHL150", "DHL151", "DHL152")
ylab_list <- c(TRUE, rep(FALSE, 11))
xlab_list <- c(rep(FALSE, 7), TRUE, rep(FALSE, 4))

title_label <- c(expression("DHL137"~italic("dbl-1; sma-9")),
                 expression("DHL140"~italic("dbl-1; sma-9")),
                 expression("DHL121"~italic("sma-2; sma-9")),
                 expression("DHL125"~italic("sma-2; sma-9")),
                 expression("DHL184"~italic("sma-2; sma-9")),
                 expression("DHL186"~italic("sma-2; sma-9")),
                 expression("DHL113"~italic("sma-3; sma-9")),
                 expression("DHL114"~italic("sma-3; sma-9")),
                 expression("DHL149"~italic("sma-4; sma-9")),
                 expression("DHL150"~italic("sma-4; sma-9")),
                 expression("DHL151"~italic("sma-6; sma-9")),
                 expression("DHL152"~italic("sma-6; sma-9"))
)

for (i in 1:12) {
  strains <- c("N2", list_strain[i])
  
  data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.40), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107), 
                      ylab = ylab_list[i], xlab = xlab_list[i], show_legend = FALSE)
  title(main = title_label[i], adj = 1, line = 0.3, font.main = 1)
  
}

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-3(e491); sma-9(wk55)", "dbl-1(nk3); sma-9(wk55)", 
               "sma-4(jj278); sma-9(wk55)", "sma-2(e502); sma-9(wk55)", "sma-6(wk7); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, legend_pos = "bottomright",
                    lookup = TRUE, datg = datg_v2, label_col = "label", legend_ncol = 3, trim = FALSE, legend_lty = 1)

dev.off()