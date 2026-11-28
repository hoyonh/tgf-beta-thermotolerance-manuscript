source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG9.pdf"), width = 7.2, height = 1.7*3 + 0.2*3)

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

base_par <- function() {
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, lwd = 0.8, tcl = -0.1)
}

titles <- c(expression(bold("Supplementary Fig. 9. Growth-temperature comparisons across selected genotypes")),
            expression(bold("Supplementary Fig. 9. Growth-temperature comparisons across selected genotypes")), 
            expression(bold("Supplementary Fig. 9. Growth-temperature comparisons across selected genotypes"))
)
titles2 <- c(expression(bold("(page 1) Wild type,"~bolditalic("tax-2")~", and"~bolditalic("daf-2"))),
             expression(bold("(page 2) DAF-7 mutants")), 
             expression(bold("(page 3) DBL-1/SMA pathway mutants"))
)


list_strains <- list( c("N2", "IW412", "DHL136", "skip", "legend", "skip", "diag", "hold", "none"),
                      c("IW849", "DHL120", "skip", "skip", "legend", rep("skip", 2), "hold", "skip"),
                      c("IW959", "DHL105", "DHL104", "DHL106", "DHL110", "DHL115", "DHL116", "DHL107", "legend")
                      )
list_titles <- list( c(expression("N2 wild type"~italic("")), expression("IW412"~italic("tax-2(gk117937)")), 
                       expression("DHL136"~italic("daf-2(e1370)"))),
                     
                     c(expression("IW849"~italic("daf-7(ok3125)")), expression("DHL120"~italic("daf-7"))),
                     
                     c(expression("IW959"~italic("dbl-1(nk3)")), expression("DHL105"~italic("sma-2(e502)")),
                       expression("DHL104"~italic("sma-3(e491)")), expression("DHL106"~italic("sma-4(jj278)")),
                       expression("DHL110"~italic("sma-6(wk7)")), expression("DHL115"~italic("sma-6")),
                       expression("DHL116"~italic("sma-6")), expression("DHL107"~italic("sma-9(wk55)")))
                     )
list_xlabs <- list( c(TRUE, rep(FALSE, 8)),
                    c(TRUE, rep(FALSE, 8)),
                    c(rep(FALSE, 6), TRUE, FALSE, FALSE)
                    )
list_ylabs <- c(TRUE, rep(FALSE, 8))
legendposes <- c("top", "top", "top")

for (i in 1:length(titles)) {
  
  layout(mat = matrix(c(1,1,1, 2,3,4, 5,6,7, 8,9,10, 0,0,0), ncol = 3, byrow = TRUE),
         heights = c(0.4, 1.7, 1.7, 1.7, 0.2))
  base_par()
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles[i], xpd = NA)
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = titles2[i], xpd = NA)
  
  par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
  for (j in 1:9) {
    
    if (list_strains[[i]][j] == "legend") {
      par(mar = c(1,1,1,1))
      data <- select_set_unified(datv = datk3, strain = strains, culture = c("15°C", "20°C"))
      temp <- plot_thermo(dt = data, control = "culture", pchset = c(21, 2), legend_pos = legendposes[i],
                          hours = c(2, 2.5, 3, 3.5), legend_only = TRUE, legendlabel = c("15 °C", "20 °C"), legend_lty = 1)
    } else if (list_strains[[i]][j] == "diag") {
      
      par(mar = c(0,0,0,0))
      plot.new()
      nodes <- data.frame(
        name  = c("CB1370—SNU", "DHL136", "source"),
        label = c("CB1370", "DHL136", "source (SNU)"),
        x = c(0.5, 0.5, 0.85),
        y = c(0.9, 0.5, 0.9),
        stringsAsFactors = FALSE
      )
      
      nodes$type <- c("strain", "strain", "nothing")
      
      node_arrows <- data.frame(
        from  = c("CB1370—SNU"),
        to    = c("DHL136"),
        label = c("backcross 10×"),
        type  = c("arrow"),  
        side  = c("left"),  
        label_h_offset = c(rep(0.01, 1)),
        stringsAsFactors = FALSE
      )
      
      col_normal <- "slateblue1"
      
      draw_nodes(nodes,
                 box_w = 0.25,
                 box_h = 0.12,
                 cex_text = cex.text, 
                 text_vert_frac = 0.55,
                 special = "special",
                 col_normal = col_normal)
      draw_arrows(nodes,
                  node_arrows,
                  box_h = 0.20,
                  gap   = 0.03,
                  cex_label = cex.text,
                  label_x_left = 0.52,
                  direction = "vertical")
      text_ital(0.36, 0.9, txt = "daf-2", cex = cex.text, adj = 1)
      
      par(new = TRUE)
      genotypes <- c("wild type", "daf-2(e1370)")
      data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "15°C")
      temp <- plot_thermo(dt = data, control = "genotype", trim = FALSE, legend_only = TRUE,
                          legend_pos = "bottomright", inset = c(0, 0), legend_lty = 1, lookup = TRUE, datg = datg_v2, label_col = "label",
                          hours = c(2, 2.5, 3, 3.5))
      
    } else if (list_strains[[i]][j] == "hold") {
      
      if (i == 1) {
        par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
        
        strains <- c("N2", "CB1370-SNU")
        data <- select_set_unified(datv = datk3, strain = strains, culture = "15°C")
        temp <- plot_thermo(dt = data, control = "strain", trim = TRUE, show_legend = FALSE, 
                            legend_pos = "bottomleft", inset = c(-1.0, 0), legend_lty = 1, orderlabel = strains, 
                            hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
        title(main = expression("grown at 15 °C — CB1370-SNU"), adj = 1, line = 0.4, font.main = 1, xpd = NA)
        
        strains <- c("N2", "DHL136")
        data <- select_set_unified(datv = datk3, strain = strains, culture = "15°C")
        temp <- plot_thermo(dt = data, control = "strain", trim = TRUE, show_legend = FALSE, 
                            legend_pos = "bottomleft", inset = c(-1.0, 0), legend_lty = 1, orderlabel = strains, 
                            hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107))
        title(main = expression("grown at 15 °C — DHL136"), adj = 1, line = 0.4, font.main = 1, xpd = NA)
      } else {
        par (mar = c(0,0,0,0))
        plot.new()
        text(x = 0.5, y = 0.5, labels = expression("Additional DAF-7 dauer-associated pathway mutants were not assayed at 15 °C."), 
             xpd = NA, cex = cex.text)
      }
      
    } else if  (list_strains[[i]][j] != "skip" & list_strains[[i]][j] != "none") {
      strains <- list_strains[[i]][j]
      data <- select_set_unified(datv = datk3, strain = strains, culture = c("15°C", "20°C"))
      temp <- plot_thermo(dt = data, control = "culture", trim = TRUE, show_legend = FALSE, pchset = c(21, 2),
                          hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                          xlab = list_xlabs[[i]][j], ylab = list_ylabs[j])
      title(main = list_titles[[i]][j], adj = 1, line = 0.4, font.main = 1, xpd = NA)
      
    } else if (list_strains[[i]][j] == "none") {}
    else if (list_strains[[i]][j] == "skip") plot.new()
  }
}


dev.off()
