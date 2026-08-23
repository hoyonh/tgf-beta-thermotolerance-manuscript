source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")

outdir <- normalizePath("outputs/figures/main", mustWork = FALSE)
cairo_pdf(file.path(outdir, "FIG5.pdf"), width = 7.2, height = 1.6*4 + 1.4 + 0.4) # 10 x 7.5 for slides

layout(mat = matrix(c(1,2,5, 3,4,6, 7,8,9, 10,11,14, 13,12,14, 0,0,0),
                    ncol = 3, byrow = TRUE),
       heights = c(1.6, 1.6, 1.4, 1.6, 1.6, 0.4), widths = c(1, 1, 1))

par(las=1)                      #  axis label always horizontal  ... =0 is always parallel to axis
par(font=1)                     #  1=plain, 2=bold, 3=italics, 4=bold italics
par(cex=1)                      #  font size (default = 1)
par(cex.axis=0.85)
par(cex.lab=0.85)
par(cex.main=0.90)              #  main title size
cex.text <- 0.85
cex.legend <- 0.75
cex.label.small <- 0.65
par(lwd=0.8)                    #  line thickness (default = 1)
par(mgp=c(3,0.5,0))             #  c(label,tick mark label,tick mark) = these are positions
par(tck=-0.02)                  #  length of tick marks (default = -0.1)  ## must use separate axis line

par(mar = c(2.0, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)

strainlist <- c("N2", "DHL107") 
genotypelist <- c("wild type", "sma-9(wk55)")

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM NGM-1")
plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE,
            pchset = c(21,4), colorset = c("black", "firebrick4"), p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
            show_legend = FALSE, xlab = FALSE)
title(main = expression("Sync eggs"), adj = 1, line = 0.4)
fig_label("A", cex = 1.5, font = 2)

data <- select_set_unified(datv = datk, strain = strainlist, config = "WSS s-NGM NGM-1")
plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE,
            pchset = c(21,4), colorset = c("black", "firebrick4"), p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
            show_legend = FALSE, xlab = FALSE, ylab = FALSE, hours = c(2, 2.5, 3, 3.5))
title(main = expression("Sync L1 (hatch in liquid)"), adj = 1, line = 0.4)

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM NGM-5")
plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE,
            pchset = c(21,4), colorset = c("black", "firebrick4"), p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
            show_legend = FALSE, xlab = TRUE, ylab = FALSE)
title(main = expression("5-day lawn"), adj = 1, line = 0.4)

data <- select_set_unified(datv = datk, strain = strainlist, config = "NS s-NGM EPSK-Cu")
plot_thermo(dt = data, control = "genotype", orderlabel = genotypelist, jitter = TRUE,
            pchset = c(21,4), colorset = c("black", "firebrick4"), p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
            show_legend = FALSE, xlab = FALSE, ylab = FALSE)
title(main = expression("Cold-storage (4 °C)"), adj = 1, line = 0.4)

par(mar = c(1.9, 4.9, 0.5, 0.4)) #  c(bottom,left,top,right)
configlist <- c("standard", "NS s-NGM NGM-1", "WSS s-NGM NGM-1", "NS s-NGM NGM-5", "NS s-NGM EPSK-Cu")
config_labels <- c("Standard", "Sync eggs", "Sync L1 (liq)", "5-day lawn", "Cold-storage")
data <- select_set_unified(datv = datk, strain = "N2", config = configlist)
plot_auc_single(dt_all = data, genotypes = configlist, labels = config_labels, category_col = "config", xlab = FALSE,
                pchset = 21, colorset = "black", ci="bar", error_bar_height = 0.18, xlim = c(20, 80))
fig_label("B", cex = 1.5, font = 2)

data <- select_set_unified(datv = datk, strain = "DHL107", config = configlist)
plot_auc_single(dt_all = data, genotypes = configlist, labels = config_labels, category_col = "config",
                pchset = 4, colorset = "firebrick4", ci="bar", error_bar_height = 0.18, xlim = c(20, 80),)

##

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)

nodes_dbl1 <- data.frame(
  name  = c("sync_L1", "ESK", "NGM"),
  label = c("synchronized L1 larvae",
            "grow to L4\nin enriched\n(smaller separation)",
            "grow to L4\nin NGM\n(larger separation)"),
  x = c(0.55, 0.25, 0.85),
  y = c(0.75, 0.25, 0.25),
  stringsAsFactors = FALSE
)

nodes_dbl1$type <- "nothing"

plot.new()
draw_nodes(nodes_dbl1,
           box_w = 0.44,
           box_h = 0.2,
           cex_text = cex.text,
           text_vert_frac = 1,
           text_shift = -0.008)

#draw_one_arrow(nodes_dbl1, "sync_L1", "ESK", box_w = 0.44, box_h = 0.2, offset = 0.00, gap = 0.07)
#draw_one_arrow(nodes_dbl1, "sync_L1", "NGM", box_w = 0.44, box_h = 0.2, offset = 0.00, gap = 0.07)
arrows(0.5, 0.68, 0.35, 0.42, lwd = 1.5, length = 0.06)
arrows(0.6, 0.68, 0.75, 0.42, lwd = 1.5, length = 0.06)

text(x = 0.55, y = 0.9, labels = "large-scale growth regime test", font = 1, cex = cex.text)
#text(x = 0.85, y = 0.16, labels = "*", font = 1, cex = cex.text)
#text(x = 0.856, y = 0.12, labels = "4°C storage not tracked", font = 1, cex = cex.text, col = "orange2", adj = 0, xpd = NA)

fig_label("C", cex = 1.5, font = 2)

par(mar = c(2.2, 3.6, 1.2, 0.4)) #  c(bottom,left,top,right)

config1 <- c("big_starve", "small_starve")
dat1 <- select_set_unified(datv = datk_s, strain = strainlist, culture = "20°C", config = config1)
condition_labels <- c("enriched", "NGM")
plot_thermo_compare(dt = dat1, hour = 3, ref = "wild type", test = "sma-9(wk55)", xlab = TRUE, 
                    conditions = config1, condition_labels = condition_labels, aes_source = "dati",
                    draw_arrows = FALSE, arrow_y_adjust = 0.3)  
mtext('image-based scoring in growth plate', side = 3, line = 0, cex = cex.text)
text(x = 85, y = 1, labels = "weaker\nseparation", cex = cex.label.small, xpd = NA, adj = 0.5)

par(new = TRUE)
genotypes <- c("wild type", "sma-9(wk55)")
temp <- plot_thermo(dt = dat1, control = "genotype", hours = 3, legend_only = TRUE, legend_pos = "top",
                    orderlabel = genotypes, trim = TRUE, legend_ncol = 2, legend_lty = 1, 
                    inset = c(0, -0.65))

config2 <- c("SS b-EPSK-Cu NGM-1", "SS s-NGM NGM-1")
dat2 <- select_set_unified(datv = datk, strain = strainlist, culture = "20°C", config = config2)
condition_labels <- c("enriched", "NGM")
plot_thermo_compare(dt = dat2, hour = 3, ref = "wild type", test = "sma-9(wk55)", xlab = TRUE, 
                    conditions = config2, condition_labels = condition_labels, aes_source = "dati",
                    draw_arrows = FALSE, arrow_y_adjust = 0.3)  
mtext("standard 15 L4 assay", side = 3, line = 0, cex = cex.text)
text(x = 85, y = 1, labels = "restored\nseparation", cex = cex.label.small, xpd = NA, adj = 0.5)

####

list_genotypes <- c("wild type", "daf-7(ok3125)", "daf-4(e1364)")

list_strains <- c("DHL144", "DHL288")
list_titles <- c(expression("wild type"~italic("")), expression(italic("daf-7")~""), expression(italic("daf-4(e1364)")~""),
                 expression(italic("daf-1")~"— 3 strains"), expression(italic("daf-14")~"— 2 strains")) # daf-1 & daf-14 unused
list_titles2 <- c(expression(italic("sma-9")~""), expression(italic("daf-2")~"— DHL136")) # daf-2 unused

list_xlabs <- c(rep(FALSE, 2), FALSE)
list_xlabs2 <- c(TRUE, FALSE)
list_ylabs <- c(TRUE, rep(FALSE, 8))
list_ylabs2 <- c(FALSE, FALSE)
legendposes <- c("top", "top", "top")
#orderlabel <- c("6C4M", "OP50")

for (i in 1:length(list_genotypes)) {
  
  par(mar = c(2.0, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
  
  genotypes <- list_genotypes[i]
  data <- select_set_unified(datv = datk3, genotype = genotypes, bacteria = c("OP50", "6C4M"), culture = "20°C")
  data <- data[data$strain != "CB1364", ]
  
  temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = FALSE, 
                      pchset = c(21, 6), colorset = c("dodgerblue", "black"), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                      ylab = list_ylabs[i], xlab = list_xlabs[i])
  
  
  title(main = list_titles[i], adj = 1, line = 0.4, font.main = 1, xpd = NA)
  
  if (i == 1) {
    fig_label("D", cex = 1.5, font = 2)
  } else if (i == 3) {
    text(x = 3, y = -85, labels = expression("backcrossed"~italic("daf-4")~"mutants do not grow well at 20 °C with OP50 or OP50-1 alone"), 
         xpd = NA, cex = cex.text)
  } else if (i == 2) {
    par(new = TRUE)
    temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = TRUE, legend_only = TRUE,
                        pchset = c(21, 6), colorset = c("dodgerblue", "black"), legend_pos = "bottom", inset = c(0, -2.20),
                        hours = c(2, 2.5, 3, 3.5), 
                        legendlabel = list(bquote(italic("Sphingomonas") ~ "+ OP50-1"), "OP50-1"), pattern = c("iw", "dhl"))
  }
}

for (i in 1:1) {
  
  par(mar = c(2.0, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
  
  strains <- list_strains
  data <- select_set_unified(datv = datk3, strain = strains, bacteria = c("OP50", "6C4M"), culture = "20°C")
  temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = FALSE, 
                      pchset = c(21, 6), colorset = c("dodgerblue", "black"), 
                      hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                      ylab = list_ylabs2[i], xlab = list_xlabs2[i])
  title(main = list_titles2[i], adj = 1, line = 0.4, font.main = 1, xpd = NA)
}


par(mar = c(1.9, 5, 0.5, 0.4)) #  c(bottom,left,top,right)

make_bact_pairs <- function(genotypes, ref_bact, dbl_bact, sep = " ") {
  data.frame(
    ref = paste(genotypes, ref_bact, sep = sep),
    dbl = paste(genotypes, dbl_bact, sep = sep),
    stringsAsFactors = FALSE
  )
}

dt20 <- select_set_unified(datv = datk3,
                           genotype = c("wild type", "daf-4(e1364)", "daf-4(ok827)", "daf-7(ok3125)", "daf-1(m40)", 
                                        "daf-14(ok3647)", "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)",
                                        "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)", "daf-2(e1370)"),
                           culture = "20°C", bacteria = c("OP50", "6C4M"))
dt20a <- dt20[(dt20$strain %in% c("DHL129", "DHL264", "DHL273")), ]

strains_op50  <- unique(datk3$strain[datk3$bacteria == "OP50"])
strains_6c4m <- unique(datk3$strain[datk3$bacteria == "6C4M"])
strains_both  <- intersect(strains_op50, strains_6c4m)

dt20 <- datk3[datk3$strain %in% strains_both & datk3$culture == "20°C", ]
dt20 <- dt20[!(dt20$strain %in% c("DR40", "VC546")), ]
dt20 <- dt20[!(dt20$genotype %in% c("daf-8(iw88)")), ]

dt20 <- rbind(dt20, dt20a)
hours_keep <- c(2, 2.5, 3, 3.5)
dt20 <- dt20[dt20$hours %in% hours_keep, ]

dt20$label <- paste(dt20$genotype, dt20$bacteria, sep = " ")
partners <- c("wild type", "daf-7(ok3125)", "sma-6(wk7)", "sma-9(wk55)", "daf-4(e1364)", "daf-4(ok827)")
pairs20 <- make_bact_pairs(partners, ref_bact = "OP50", dbl_bact = "6C4M")

plot_auc_pairs(dt20, pairs20, partners=partners,
               title_txt="", xlim = c(20, 74),
               hours_keep=hours_keep, aes_source = "dati",
               ci="both",
               colorset_ref = "black",
               colorset_dbl = "dodgerblue",
               pchset_ref   = 6,
               pchset_dbl   = 21,
               category_col = "label",
               aes_key_col = "genotype",
               arrow_y_adjust = 0, pair_offset = 0.2,
               error_bar_heights = c(0.10, 0.14), xlab_pos = 1, ylab = FALSE)
axis(2, at = 1:6, labels = c("wild type",
                             expression(italic("daf-7")),
                             expression(italic("sma-6")),
                             expression(italic("sma-9")),
                             expression(italic("daf-4(e1364)")),
                             expression(italic("daf-4(ok827)"))),
     las = 1, par(mgp = c(3, 0.3, 0)))

fig_label("E", cex = 1.5, font = 2)


dev.off()
