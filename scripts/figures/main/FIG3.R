source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/main", mustWork = FALSE)
cairo_pdf(file.path(outdir, "FIG3.pdf"), width = 7.2, height = 8.2) # 10 x 7.5 for slides

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

base_par <- function() {
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, lwd = 0.8, tcl = -0.1)
}

layout(mat = matrix(c(1,1,1, 2,3,4, 5,6,7, 8,9,10), ncol = 3, byrow = TRUE))
base_par()

## Fig. 3A: modifier identity table

fig3a <- data.frame(
  modifier = c("ldh101", "ldh102", "ldh103"),
  candidate = c("rbm-17", "dpy-18", "zip-3"),
  allele_class = c(
    "A35S missense",
    "Y449stop /\n559 aa full-length",
    "1295-bp deletion /\n2349-bp insertion"
  ),
  mapping_note = c(
    "Chr IV interval with 16 strain-specific variants; rbm-17 was the only moderate-impact candidate.",
    "Chr III interval with a single strain-specific variant.",
    "Chr II interval with a single strain-specific structural variant identified by manual IGV inspection."
  ),
  stringsAsFactors = FALSE
)

op <- par(mar = c(0, 0, 0, 0))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))

x <- c(0.00, 0.135, 0.27, 0.47, 1.00)
y <- c(0.93, 0.73, 0.49, 0.25, 0.01)

headers <- c("Modifier", "Mapped\ncandidate", "Allele / class", "Mapping / identity note")

## Header background and row boxes
rect(x[1], y[2], x[5], y[1], col = "grey90", border = "black")
for (i in 2:4) {
  rect(x[1], y[i + 1], x[5], y[i], col = "white", border = "black")
}

## Vertical lines
for (xx in x[-c(1, 5)]) {
  segments(xx, y[5], xx, y[1])
}

## Header text
for (j in 1:4) {
  text((x[j] + x[j + 1]) / 2, (y[1] + y[2]) / 2,
       headers[j], font = 2, cex = 0.85)
}

## Body text
for (i in 1:3) {
  yy <- (y[i + 2] + y[i + 1]) / 2
  
  text_ital((x[1] + x[2]) / 2, yy, txt = fig3a$modifier[i], cex = cex.text)
  text_ital((x[2] + x[3]) / 2, yy, txt = fig3a$candidate[i], cex = cex.text)
  text((x[3] + x[4]) / 2, yy, fig3a$allele_class[i], cex = cex.text)
  
  note <- paste(strwrap(fig3a$mapping_note[i], width = 56), collapse = "\n")
  text(x[4] + 0.01, yy, note, adj = c(0, 0.5), cex = cex.text)
}

fig_label("A", cex = 1.5, font = 2)

par(op)

par(mar = c(2.0, 2.7, 1.7, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("sma-9(wk55)", "dpy-18(ldh102); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
data <- data[!(data$strain %in% c("DHL123")), ]
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label_allele", inset = c(-0.08, -0.32),
                    xlab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("B", cex = 1.5, font = 2)

genotypes <- c("sma-9(wk55)", "zip-3(ldh103); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", inset = c(-0.07, -0.32),
                    xlab = FALSE, ylab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("C", cex = 1.5, font = 2)

par(mar = c(2.0, 2.5, 1.0, 0.2)) #  c(bottom,left,top,right)
genotypes <- c("wild type", "sma-9(wk55)", "zip-3(ldh103); sma-9(wk55)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", 
                 legend_pos = "bottomleft", inset = c(-0.0, -0.036), cex_ind = 0.25,
                 xlab = TRUE, ylab = TRUE,
                 pch_ind = 16, alpha_ind = 0.25,        
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))
title(main = expression(bold("L4 size (width and length)")))
fig_label("D", cex = 1.5, font = 2)

par(mar = c(2.0, 2.7, 1.7, 0.4)) #  c(bottom,left,top,right)
genotypes <- c("sma-4(jj278)", "sma-4(jj278); rbm-17(ldh101)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label_allele", inset = c(-0.07, -0.32),
                    xlab = FALSE, ylab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("E", cex = 1.5, font = 2)

genotypes <- c("sma-6(wk7)", "sma-6(wk7); rbm-17(ldh101)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
data <- data[!(data$strain %in% c("DHL108", "DHL109", "DHL167")), ]
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label_allele", inset = c(-0.07, -0.32),
                    xlab = TRUE, ylab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("F", cex = 1.5, font = 2)

genotypes <- c("sma-9(wk55)", "rbm-17(ldh101); sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = c("20°C"))
temp <- plot_thermo(dt = data, control = "genotype", hours = c(2, 2.5, 3, 3.5), jitter = TRUE, 
                    orderlabel = genotypes, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", inset = c(-0.07, -0.32),
                    xlab = FALSE, ylab = FALSE, legend_lty = 1,
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
fig_label("G", cex = 1.5, font = 2)


par(mar = c(2.0, 2.5, 1.0, 0.2)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "sma-4(jj278)", "sma-4(jj278); rbm-17(ldh101)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", 
                 legend_pos = "bottomleft", inset = c(-0.0, -0.036), cex_ind = 0.25,
                 pch_ind = 16, alpha_ind = 0.25, xlab = FALSE,    
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))
title(main = expression(bold("L4 size (width and length)")))

fig_label("H", cex = 1.5, font = 2)

genotypes <- c("wild type", "sma-6(wk7)", "sma-6(wk7); rbm-17(ldh101)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
daty3 <- daty3[!(daty3$strain %in% c("DHL108", "DHL109", "DHL167")), ]

plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", 
                 legend_pos = "bottomleft", inset = c(-0.0, -0.036), cex_ind = 0.25,
                 xlab = TRUE, ylab = FALSE,
                 pch_ind = 16, alpha_ind = 0.25,        
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))

fig_label("I", cex = 1.5, font = 2)

genotypes <- c("wild type", "sma-9(wk55)", "rbm-17(ldh101); sma-9(wk55)")
daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(groups = genotypes, category = "genotype", datz = daty3, dati = dati, 
                 cxdata100 = cxdata100, strain_name = FALSE, trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label", 
                 legend_pos = "bottomleft", inset = c(-0.0, -0.036), cex_ind = 0.25,
                 xlab = FALSE, ylab = FALSE,
                 pch_ind = 16, alpha_ind = 0.25,        
                 cex_mean = 1.4, legend_n = TRUE, limy = c(17, 45))

fig_label("J", cex = 1.5, font = 2)


dev.off()