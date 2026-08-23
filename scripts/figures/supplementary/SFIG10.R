source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG10.pdf"), width = 7.2, height = 1.6*5) 

layout(mat = matrix(c(1,1,1, 2:19), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 0.2, rep(1.6, 4), 1.0))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 1) Expanded comparisons underlying Main Fig. 5A, B")), xpd = NA)

par(mar = c(0,0,0,0))

plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT vs"~italic("sma-9")~"(same condition)"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT: baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression(italic("sma-9")*": baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)

par(mar = c(1.5, 2.7, 1.0, 0.4))

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE)
title(main = expression("Sync eggs (baseline)"), adj = 1, line = 0.4)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")
plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")

data <- select_set_unified(datv = datk, strain = strainlist, config = "WSS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))
title(main = expression("Sync L1 (liquid hatch)"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "WSS s-NGM NGM-1"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "WSS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "WSS s-NGM NGM-1"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "WSS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

strainlist <- c("N2", "DHL107") 
data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM NGM-5")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("5-day lawn"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "NS s-NGM NGM-5"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "NS s-NGM NGM-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "NS s-NGM NGM-5"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "NS s-NGM NGM-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

strainlist <- c("N2", "DHL107") 
data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPSK-Cu")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("Cold-storage (4 °C)"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "NS s-NGM EPSK-Cu"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "NS s-NGM EPSK-Cu"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM NGM-1", "NS s-NGM EPSK-Cu"))
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM NGM-1", "NS s-NGM EPSK-Cu"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)

par(mar = c(0,0,0,0))

plot.new()
text(0.60, 0.07, cex = cex.text, "hours at 37 °C") 

strainlist <- "N2"
configlist <- c("NS s-NGM NGM-1", "WSS s-NGM NGM-1", "NS s-NGM NGM-5", "NS s-NGM EPSK-Cu")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    legendlabel = c("Sync eggs (baseline)", "Sync L1 (liquid)", "5-day lawn", "Cold-storage (4 °C)"),
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL)
text(x = 0.60, y = 0.95, labels = expression("WT (N2)"), cex = cex.text, xpd = NA, adj = 0.5)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    legendlabel = c("Sync eggs (baseline)", "Sync L1 (liquid)", "5-day lawn", "Cold-storage (4 °C)"),
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL)
text(x = 0.60, y = 0.952, labels = expression(italic("sma-9")~"(DHL107)"), cex = cex.text, xpd = NA, adj = 0.5)

#####

layout(mat = matrix(c(1,1,1, 2:16, 17,17,17), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 0.2, rep(1.6, 3), 0.8, 1.8))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 2) Bacterial lawn age in enriched medium (E-JS) & L1 synchronization with starvation effect")),
     xpd = NA)

par(mar = c(0,0,0,0))

plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT vs"~italic("sma-9")~"(same condition)"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT: baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression(italic("sma-9")*": baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)

par(mar = c(1.5, 2.7, 1.0, 0.4))

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPJS-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE)
title(main = expression("Sync eggs: 1-day lawn (E-JS)"), adj = 1, line = 0.4)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")
plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPJS-5")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("Sync eggs: 5-day lawn (E-JS)"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPJS-1", "NS s-NGM EPJS-5"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPJS-1", "NS s-NGM EPJS-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPJS-1", "NS s-NGM EPJS-5"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPJS-1", "NS s-NGM EPJS-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- c("N2", "DHL107") 
data <- select_set_unified(datv = datk, strain = strainlist, config = "WSS s-NGM EPJS-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("Sync L1 (liq): 1-day lawn (E-JS)"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPJS-1", "WSS s-NGM EPJS-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPJS-1", "WSS s-NGM EPJS-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPJS-1", "WSS s-NGM EPJS-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPJS-1", "WSS s-NGM EPJS-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

par(mar = c(0,0,0,0))

plot.new()
text(0.60, 0.07, "hours at 37 °C", cex = cex.text, xpd = NA) 

strainlist <- "N2"
configlist <- c("NS s-NGM EPJS-1", "NS s-NGM EPJS-5", "WSS s-NGM EPJS-1")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("1-day lawn (E-JS) (baseline)", "5-day lawn (E-JS)", "Sync L1 (liquid) (E-JS)"))
text(x = 0.60, y = 0.95, labels = expression("WT (N2)"), xpd = NA, adj = 0.5)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("1-day lawn (E-JS) (baseline)", "5-day lawn (E-JS)", "Sync L1 (liquid) (E-JS)"))
text(x = 0.60, y = 0.952, labels = expression(italic("sma-9")~"(DHL107)"),
     cex = cex.text, xpd = NA, adj = 0.5)

plot.new()
text(x = 0.5, y = 0.5, labels = "All assays in enriched media (JS) - 20 g Bacto peptone, 25 g agar, 1.2 g NaCl per liter",
     cex = cex.text, adj = 0.5)

##### E-SK

layout(mat = matrix(c(1,1,1, 2:13, 14,14,14, 15,15,15), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 0.2, rep(1.6, 2), 0.6, 0.7, 2.7))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 3) Bacterial lawn age in a second enriched medium (E-SK)")), xpd = NA)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT vs"~italic("sma-9")~"(same condition)"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT: baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression(italic("sma-9")*": baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)

par(mar = c(1.5, 2.7, 1.0, 0.4))

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPSK-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE)
title(main = expression("1-day lawn (E-SK)"), adj = 1, line = 0.4)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"), cex = cex.text, xpd = NA, adj = 0.5, col = "gray")
plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"), cex = cex.text, xpd = NA, adj = 0.5, col = "gray")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPSK-5")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("5-day lawn (E-SK)"), adj = 1, line = 0.4)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPSK-1", "NS s-NGM EPSK-5"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPSK-1", "NS s-NGM EPSK-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("NS s-NGM EPSK-1", "NS s-NGM EPSK-5"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("NS s-NGM EPSK-1", "NS s-NGM EPSK-5"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

par(mar = c(0,0,0,0))

plot.new()
text(0.60, 0.07, "hours at 37 °C", cex = cex.text, xpd = NA) 

strainlist <- "N2"
configlist <- c("NS s-NGM EPSK-1", "NS s-NGM EPSK-5")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("1-day lawn (E-SK) (baseline)", "5-day lawn (E-SK)"))
text(x = 0.60, y = 0.95, labels = expression("WT (N2)"), xpd = NA, adj = 0.5)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("1-day lawn (E-SK) (baseline)", "5-day lawn (E-SK)"))
text(x = 0.60, y = 0.952, labels = expression(italic("sma-9")~"(DHL107)"),
     cex = cex.text, xpd = NA, adj = 0.5)

plot.new()
text(x = 0.5, y = 0.5, labels = "All assays in enriched media (SK) - 15 g Bacto peptone, 26 g agar, 3 g NaCl per liter",
     cex = cex.text, adj = 0.5)

plot.new()

##### Sync Method

layout(mat = matrix(c(1,1,1, 2:16, 17,17,17), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 0.2, rep(1.6, 3), 0.8, 1.8))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 4) Effects of alternative L1 synchronization procedures in NGM")), xpd = NA)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT vs"~italic("sma-9")~"(same condition)"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT: baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression(italic("sma-9")*": baseline vs condition"),
     cex = cex.text, xpd = NA, adj = 0.5)

par(mar = c(1.5, 2.7, 1.0, 0.4))

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "WSS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE,
                    hours = c(2, 2.5, 3, 3.5))
title(main = expression("Sync L1 (liquid)"), adj = 1, line = 0.4)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")
plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"),
     cex = cex.text, xpd = NA, adj = 0.5, col = "gray")

data <- select_set_unified(datv = datk, strain = strainlist, config = "DSS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, hours = c(2, 2.5, 3, 3.5), ylab = FALSE)
title(main = expression("Sync L1 (dry-liquid)"), adj = 1, line = 0.4, xpd = NA)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("WSS s-NGM NGM-1", "DSS s-NGM NGM-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("WSS s-NGM NGM-1", "DSS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("WSS s-NGM NGM-1", "DSS s-NGM NGM-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("WSS s-NGM NGM-1", "DSS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- c("N2", "DHL107") 
data <- select_set_unified(datv = datk, strain = strainlist, config = "SS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, hours = c(2, 2.5, 3, 3.5), ylab = FALSE)
title(main = expression("Sync L1 (dry)"), adj = 1, line = 0.4, xpd = NA)

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("WSS s-NGM NGM-1", "SS s-NGM NGM-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("WSS s-NGM NGM-1", "SS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = c("WSS s-NGM NGM-1", "SS s-NGM NGM-1"), culture = "20°C")
temp <- plot_thermo(dt = data, control = "config", orderlabel = c("WSS s-NGM NGM-1", "SS s-NGM NGM-1"),
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

par(mar = c(0,0,0,0))

plot.new()
text(0.60, 0.07, "hours at 37 °C", cex = cex.text, xpd = NA) 

strainlist <- "N2"
configlist <- c("WSS s-NGM NGM-1", "DSS s-NGM NGM-1", "SS s-NGM NGM-1")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("Sync L1 (liquid) (baseline)", "Sync L1 (dry-liquid)", "Sync L1 (dry)"))
text(x = 0.60, y = 0.95, labels = expression("WT (N2)"), cex = cex.text, xpd = NA, adj = 0.5)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("Sync L1 (liquid) (baseline)", "Sync L1 (dry-liquid)", "Sync L1 (dry)"))
text(x = 0.60, y = 0.952, labels = expression(italic("sma-9")~"(DHL107)"),
     cex = cex.text, xpd = NA, adj = 0.5)

plot.new()
text(x = 0.5, y = 0.5, labels = "All assays in NGM; L1 handling varies (liquid vs dry-liquid vs dry)",
     cex = cex.text, adj = 0.5)

##### longer cold storage

layout(mat = matrix(c(1,1,1, 2:13, 14,14,14, 15,15,15), ncol = 3, byrow = TRUE), 
       heights = c(0.4, 0.2, rep(1.7, 2), 0.6, 0.7, 2.7))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 5) Prolonged 4 °C storage of enriched E-SK assay plates compared with the NGM baseline")), xpd = NA)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT vs"~italic("sma-9")~"(same condition)"), 
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression("WT: baseline vs condition"), 
     cex = cex.text, xpd = NA, adj = 0.5)
plot.new()
text(x = 0.5, y = 0.5, labels = expression(italic("sma-9")*": baseline vs condition"), 
     cex = cex.text, xpd = NA, adj = 0.5)

par(mar = c(1.5, 2.7, 1.0, 0.4))

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "DSS s-NGM NGM-1")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE)
title(main = expression("Sync L1 (dry-liquid): 1-day lawn"), adj = 1, line = 0.4)

plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"), cex = cex.text, xpd = NA, adj = 0.5, col = "gray")
plot.new()
text(x = 0.5, y = 0.5, labels = expression("(baseline reference)"), cex = cex.text, xpd = NA, adj = 0.5, col = "gray")

data <- select_set_unified(datv = datk, strain = strainlist, config = "DSS s-NGM EPSK-C2m")
data <- data[!(data$note == "different?"), ]
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE, 
                    aes_source = "dati3", p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("2+ month cold-store 4 °C (E-SK)"), adj = 1, line = 0.4, xpd = NA)

strainlist <- "N2"
configlist <- c("DSS s-NGM NGM-1", "DSS s-NGM EPSK-C2m")
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist, culture = "20°C")
data <- data[!(data$note == "different?"), ]
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist, culture = "20°C")
data <- data[!(data$note == "different?"), ]
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    jitter = TRUE, aes_source = "dati3", dati3_label_col = "label1",
                    p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                    show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))

par(mar = c(0,0,0,0))

plot.new()

text(0.60, 0.07, "hours at 37 °C", cex = cex.text, xpd = NA) 

strainlist <- "N2"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("Sync L1 (dry-liquid) (baseline)", "Cold-store 2+ month (E-SK)"))
text(x = 0.60, y = 0.95, labels = expression("WT (N2)"), cex = cex.text, xpd = NA, adj = 0.5)

strainlist <- "DHL107"
data <- select_set_unified(datv = datk, strain = strainlist, config = configlist)
temp <- plot_thermo(dt = data, control = "config", orderlabel = configlist,
                    aes_source = "dati3", dati3_label_col = "label1",
                    inset = c(0, 0.25), legend_only = TRUE, legend_lty = 1, pattern = NULL,
                    legendlabel = c("Sync L1 (dry-liquid) (baseline)", "Cold-store 2+ month (E-SK)"))
text(x = 0.60, y = 0.952, labels = expression(italic("sma-9")~"(DHL107)"), 
     cex = cex.text, xpd = NA, adj = 0.5)

plot.new()
text(x = 0.5, y = 0.5, labels = "baseline NGM plate vs enriched plate (SK) with continuous 2-3 month cold (4 °C) storage",
     cex = cex.text, adj = 0.5)

#####

layout(mat = matrix(c(1,2,3), ncol = 1, byrow = TRUE), 
       heights = c(0.4, 3.8, 3.8))

par(las=1)
par(font=1)
par(cex=1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)
cex.text <- 0.85
cex.legend <- 0.75
par(lwd=0.8)
par(mgp=c(3,0.5,0))
par(tck=-0.02)

par(mar = c(0,0,0,0))
plot.new()
text(x = -0.03, y = 0.8, cex = par("cex.main"), font = 2, adj = 0, 
     labels = 
       expression(bold("Fig S10: Heat stress environment, culture history, and thermotolerance in wild type and"~
                         bolditalic("sma-9"))), xpd = NA)
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 6) AUCnorm overview across environmental and culture-history conditions")), xpd = NA)


par(mar = c(1.9, 20, 0.5, 0.4))
configlist <- c("standard", 
                "NS s-NGM NGM-1", "NS s-NGM NGM-5", 
                "NS s-NGM EPSK-1", "NS s-NGM EPSK-5",
                "NS s-NGM EPJS-1", "NS s-NGM EPJS-5", "WSS s-NGM EPJS-1",
                "WSS s-NGM NGM-1", "DSS s-NGM NGM-1", "SS s-NGM NGM-1",
                "NS s-NGM EPSK-Cu", "DSS s-NGM EPSK-C2m")
config_labels <- c("Standard", 
                   'Sync eggs', 'Sync eggs: 5-day lawn', 
                   'Sync eggs: 1-day lawn (E-SK)', 'Sync eggs: 5-day lawn (E-SK)',
                   'Sync eggs: 1-day lawn (E-JS)', 'Sync eggs: 5-day lawn (E-JS)', 'Sync L1 (liquid): 1-day lawn (E-JS)',
                   'Sync L1 (liquid)', 'Sync L1 (dry-liquid)', 'Sync L1 (dry)',
                   '4 °C Cold-storage (E-SK 2-3 weeks) + Sync eggs', 
                   '4 °C Cold-storage (E-SK 2-3 months) + Sync L1 (dry-liquid)')

data <- select_set_unified(datv = datk, strain = "N2", config = configlist)
plot_auc_single(dt_all = data, genotypes = configlist, labels = config_labels, category_col = "config", xlab = FALSE,
               aes_source = "dati3", ci="bar", error_bar_height = 0.18, xlim = c(20, 80))
mtext(expression("N2 wild type"~italic("")), side = 3, line = -0.2, cex = cex.text, xpd = NA, adj = 0.5)

data <- select_set_unified(datv = datk, strain = "DHL107", config = configlist)
plot_auc_single(dt_all = data, genotypes = configlist, labels = config_labels, category_col = "config", xlab = FALSE,
                aes_source = "dati3", ci="bar", error_bar_height = 0.18, xlim = c(20, 80))
mtext("AUCnorm (% alive 2 — 3.5 h)", side = 1, line = 1.0, cex = cex.text, xpd = NA, adj = 0.5)
mtext(expression("DHL107"~italic("sma-9(wk55)")), side = 3, line = -0.2, cex = cex.text, xpd = NA, adj = 0.5)

dev.off()