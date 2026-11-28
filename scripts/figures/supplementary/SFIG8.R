source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG8.pdf"), width = 7.2, height = 0.4 + 1.8 * 2 + 1.7)

layout(mat = matrix(c(1,1,1, 2:13), ncol = 3, byrow = TRUE), heights = c(0.4, 1.8, 1.8, 1.0, 1.0))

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
text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     "Supplementary Fig. 8. Thermotolerance of selected cross-pathway double mutants", xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     "(page 1) Standard-condition comparisons.", xpd = NA)

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

list_strain <- c("IW412", "DHL164", "DHL165", "DHL136", "DHL162", "DHL163")
ylab_list <- c(TRUE, rep(FALSE, 11))
xlab_list <- c(rep(FALSE, 3), TRUE, rep(FALSE, 4))

title_label <- c(expression("IW412"~italic("tax-2")),
                 expression("DHL164"~italic("tax-2; sma-9")),
                 expression("DHL165"~italic("tax-2; sma-9")),
                 expression("DHL136"~italic("daf-2")),
                 expression("DHL162"~italic("daf-2; dbl-1")),
                 expression("DHL163"~italic("daf-2; dbl-1"))
)

for (i in 1:6) {
  strains <- c("N2", list_strain[i])
  
  data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.40), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107), 
                      ylab = ylab_list[i], xlab = xlab_list[i], show_legend = FALSE)
  title(main = title_label[i], adj = 1, line = 0.3, font.main = 1)
  
}

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)


plot.new()
plot.new()
#text(x = 0.5, y = 0.2, labels = expression(bold(italic("")~"Standard condition")), xpd = NA)

genotypes <- c("wild type", "tax-2(gk117937)", "tax-2(gk117937); sma-9(wk55)",
               "daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, 
                    legend_pos = "bottomright", inset = c(0, -0.1),
                    lookup = FALSE, legend_ncol = 1, trim = FALSE, legend_lty = 1)

#####

layout(mat = matrix(c(1,1,1, 2,4,6, 3,5,7, 8,9,10, 0,0,0), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 1.8, 1.8, 1.8, 0.2))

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
text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     "Supplementary Fig. 8. Thermotolerance of selected cross-pathway double mutants", xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     "(page 2) Growth at 15 °C", xpd = NA)

par(mar = c(1.5, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

list_strain <- c("CB1370-SNU", "DHL136", "DHL162", "DHL163", "DHL153", "DHL154", "IW412")
ylab_list <- c(TRUE, rep(FALSE, 11))
xlab_list <- c(rep(FALSE, 6), TRUE, rep(FALSE, 4))

title_label <- c(
                 expression("CB1370-SNU"~italic("daf-2")),
                 expression("DHL136"~italic("daf-2")),
                 expression("DHL162"~italic("daf-2; dbl-1")),
                 expression("DHL163"~italic("daf-2; dbl-1")),
                 expression("DHL153"~italic("daf-2; sma-9")),
                 expression("DHL154"~italic("daf-2; sma-9")),
                 expression("IW412"~italic("tax-2"))
)

for (i in 1:7) {
  strains <- c("N2", list_strain[i])
  
  data <- select_set_unified(datv = datk3, strain = strains, culture = "15°C")
  temp <- plot_thermo(dt = data, control = "genotype-strain", orderlabel = strains, trim = TRUE, inset = c(0, -0.40), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107), 
                      ylab = ylab_list[i], xlab = xlab_list[i], show_legend = FALSE)
  title(main = title_label[i], adj = 1, line = 0.3, font.main = 1)
  
}

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)

plot.new()

genotypes <- c("wild type", "daf-2(e1370)", "daf-2(e1370); dbl-1(nk3)", "daf-2(e1370); sma-9(wk55)", "tax-2(gk117937)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "15°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, legend_only = TRUE, 
                    legend_pos = "topright",
                    lookup = FALSE, legend_ncol = 1, trim = FALSE, legend_lty = 1)

dev.off()