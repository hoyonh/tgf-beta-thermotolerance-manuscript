source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG12.pdf"), width = 7.2, height = 1.6*5 + 0.2*2)

cex.text        <- 0.85
cex.legend      <- 0.75
cex.label.small <- 0.65

mgp.x = c(3, 0.1, 0)
mgp.y = c(3, 0.3, 0)

analyses <- c("survival", "rupture")
limys <- list(c(0, 107), c(0, 50))
p_ys <- c(105, 48)

titles <- c(expression(bold("Cross-genotype comparison of sensitivity to mixed lawn with"~bolditalic("Sphingomonas echinoides"))))
stitles <- c(expression(bold("(page 1) Overview of thermotolerance survival with and without"~bolditalic("Sphingomonas"))),
             expression(bold("(page 7) Overview of rupture with and without"~bolditalic("Sphingomonas"))))

for (j in 1:length(analyses)) {
  
  layout(mat = matrix(c(1,1,1, 2,3,9, 4,5,6, 10,11,12, 13,14,7, 8,15,16), ncol = 3, byrow = TRUE),
         heights = c(0.4, 1.6, 1.6, 1.6, 1.6, 1.6))
  
  par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
      lwd = 0.8, tcl = -0.1)
  
  list_genotypes <- c("wild type", "daf-4(e1364)", "daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)", "sma-6(wk7)", "sma-9(wk55)")
  
  list_strains <- c("DHL273", "DHL258", "DHL274", "DHL169", "DHL271", "DHL270", "DHL136")
  list_titles <- c(expression("wild type"~italic("")), 
                   expression(italic("daf-4(e1364)")~"— 2 strains"), 
                   expression(italic("daf-7(ok3125)")~"— 3 strains"), 
                   expression(italic("daf-1(m40)")~"— 2 strains"), expression(italic("daf-14(ok3647)")~"— 2 strains"),
                   expression(italic("sma-6(wk7)")~"- 2 strains"),
                   expression(italic("sma-9(wk55)")~"— 2 strains"))
  list_titles2 <- c(expression(italic("daf-4(ok827)")~"- DHL273"),
                    expression(italic("dbl-1(nk3)")~"- DHL258"),
                    expression(italic("dbl-1(ok3749)")~"- DHL274"),
                    expression(italic("sma-2(e502)")~"- DHL169"),
                    expression(italic("sma-3(e491)")~"- DHL271"),
                    expression(italic("sma-4(jj278)")~"- DHL270"),
                   expression(italic("daf-2(e1370)")~"— DHL136"))
  if (j == 2) {  # alleles of single mutants were shown on page 1; later pages use gene names
    list_titles <- c(expression("wild type"~italic("")),
                     expression(italic("daf-4(e1364)")~"— 2 strains"),
                     expression(italic("daf-7")~"— 3 strains"),
                     expression(italic("daf-1")~"— 2 strains"), expression(italic("daf-14")~"— 2 strains"),
                     expression(italic("sma-6")~"- 2 strains"),
                     expression(italic("sma-9")~"— 2 strains"))
    list_titles2 <- c(expression(italic("daf-4(ok827)")~"- DHL273"),
                      expression(italic("dbl-1(nk3)")~"- DHL258"),
                      expression(italic("dbl-1(ok3749)")~"- DHL274"),
                      expression(italic("sma-2")~"- DHL169"),
                      expression(italic("sma-3")~"- DHL271"),
                      expression(italic("sma-4")~"- DHL270"),
                      expression(italic("daf-2")~"— DHL136"))
  }
  
  list_xlabs <- c(rep(FALSE, 6), TRUE)
  list_xlabs2 <- c(rep(FALSE, 5), FALSE, FALSE, FALSE)
  list_ylabs <- c(TRUE, rep(FALSE, 10))
  list_ylabs2 <- c(rep(FALSE, 8))
  legendposes <- c("top", "top", "top")
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles, xpd = NA)
  text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = stitles[j], xpd = NA)
  
  for (i in 1:length(list_genotypes)) {
    
    par(mar = c(1.9, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
    
    genotypes <- list_genotypes[i]
    data <- select_set_unified(datv = datk3, genotype = genotypes, bacteria = c("OP50", "6C4M"), culture = "20°C")
    data <- data[!(data$strain == "DR40" | data$strain == "CB1364" | data$strain == "DHL107" | data$strain == "DHL110" |
                     data$strain == "DHL116" | data$strain == "DHL168"), ]
    temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = FALSE, 
                        pchset = c(21, 6), colorset = c("black", "dodgerblue"), analysis = analyses[j],
                        hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = p_ys[j], p_show_ns = TRUE, limy = limys[[j]],
                        ylab = list_ylabs[i], xlab = list_xlabs[i])
    title(main = list_titles[i], adj = 1, line = 0.4, font.main = 1, xpd = NA)
  }
  
  
  for (i in 1:length(list_strains)) {
    
    par(mar = c(1.9, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
    
    strains <- list_strains[i]
    data <- select_set_unified(datv = datk3, strain = strains, bacteria = c("OP50", "6C4M"), culture = "20°C")
    temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = FALSE, 
                        pchset = c(21, 6), colorset = c("black", "dodgerblue"), analysis = analyses[j],
                        hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = p_ys[j], p_show_ns = TRUE, limy = limys[[j]],
                        ylab = list_ylabs2[i], xlab = list_xlabs2[i])
    title(main = list_titles2[i], adj = 1, line = 0.4, font.main = 1, xpd = NA)
  }
  
  par(mar = c(1,1,1,1))
  temp <- plot_thermo(dt = data, control = "bacteria", trim = TRUE, show_legend = TRUE, legend_only = TRUE,
                      pchset = c(21, 6), colorset = c("black", "dodgerblue"), legend_pos = "top", legend_lty = 1,
                      hours = c(2, 2.5, 3, 3.5),
                      legendlabel = list(bquote(italic("Sphingomonas") ~ "+ OP50-1"), "OP50-1"), pattern = c("iw", "dhl"))
  
  par(new = TRUE)
  par(mar = c(0,0,0,0))
  plot.new()
  text(x = 0.5, y = 0.50, labels = expression("All strains grown at 20°C"), 
       xpd = NA, cex = cex.text)
  
  text(x = 0.5, y = 0.25, labels = expression(italic("daf-4")~"mutants cannot be grown"), 
       xpd = NA, cex = cex.text)
  text(x = 0.5, y = 0.15, labels = expression("at 20°C with OP50-1 alone"), 
       xpd = NA, cex = cex.text)
  
  ####### steps below is done once
  if (j == 1) {
   
    layout(mat = matrix(c(1,1,1, 2,2,3), ncol = 3, byrow = TRUE),
           heights = c(0.4, 1.6*5))
    
    par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
        lwd = 0.8, tcl = -0.1)
    
    par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
    plot.new()
    text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles)
    text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
         labels = expression(bold("(page 2) AUCnorm overview of thermotolerance: from OP50-1 to mixed-lawn")))
    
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
    dt20 <- dt20[dt20$strain != "C4H8", ]  # DHL287 sibling with initial bacterial contamination, assays not completed, strain not kept
    dt20a <- dt20[(dt20$strain %in% c("DHL129", "DHL264", "DHL273")), ]
    
    strains_op50  <- unique(datk3$strain[datk3$bacteria == "OP50"])
    strains_6c4m <- unique(datk3$strain[datk3$bacteria == "6C4M"])
    strains_both  <- intersect(strains_op50, strains_6c4m)
    
    dt20 <- datk3[datk3$strain %in% strains_both & datk3$culture == "20°C", ]
    dt20 <- dt20[!(dt20$strain %in% c("DR40", "VC546", "C4H8")), ]
    dt20 <- dt20[!(dt20$genotype %in% c("daf-8(iw88)")), ]
    
    dt20 <- rbind(dt20, dt20a)
    hours_keep <- c(2, 2.5, 3, 3.5)
    dt20 <- dt20[dt20$hours %in% hours_keep, ]
    
    dt20$label <- paste(dt20$genotype, dt20$bacteria, sep = " ")
    partners <- c("wild type", "daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)", "dbl-1(nk3)", "dbl-1(ok3749)",
                  "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)", "daf-4(e1364)", "daf-4(ok827)",
                  "daf-2(e1370)")
    pairs20 <- make_bact_pairs(partners, ref_bact = "OP50", dbl_bact = "6C4M")
    
    ##
    
    dt20$label <- paste(dt20$strain, dt20$bacteria, sep = " ")
    
    genotype_order <- c("wild type", "daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)",
                        "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)",
                        "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)", "daf-4(e1364)",
                        "daf-4(ok827)", "daf-2(e1370)")
    
    strains <- dt20[!duplicated(dt20$strain), c("strain", "genotype")]
    strains$genotype <- factor(strains$genotype, levels = genotype_order)
    strains <- strains[order(strains$genotype, strains$strain), ]
    strain_vec <- strains$strain
    
    pairs20 <- make_bact_pairs(strain_vec, ref_bact = "OP50", dbl_bact = "6C4M")

    # y-axis label: "genotype (strain)" to show both; wild type is plain, mutants italic
    partners <- expression()
    for (i in seq_len(nrow(strains))) {
      geno  <- as.character(strains$genotype[i])
      geno  <- ifelse(is.na(datg_v2$label[match(geno, datg_v2$genotype)]), geno, datg_v2$label[match(geno, datg_v2$genotype)])
      strain <- strains$strain[i]
      partners[[i]] <- if (grepl("-", geno)) bquote(italic(.(geno)) ~ .(strain)) else bquote(.(geno) ~ .(strain))
    }
    par(mar = c(2, 9, 0.5, 0.4)) #  c(bottom,left,top,right)
    
    plot_auc_pairs(dt20, pairs20, partners=partners,
                   title_txt="", xlim = c(10, 90),
                   hours_keep=hours_keep, aes_source = "dati",
                   ci="both",
                   category_col = "label",
                   aes_key_col = "genotype",
                   pchset_ref = 6, colorset_ref = "dodgerblue", bg_ref = "white",   # open symbol = OP50-1
                   pchset_dbl = 21, colorset_dbl = "black", bg_dbl = "black",       # filled symbol = mixed lawn (bg = col_dbl)
                   arrow_y_adjust = 0, pair_offset = 0.2,
                   error_bar_heights = c(0.10, 0.14), xlab_pos = 0.5)
    
    par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
    
    data <- select_set_unified(datv = datk3, genotype = genotype_order, culture = "20°C", bacteria = "6C4M")
    # Compact condition legend: open circle = OP50-1, filled circle = mixed lawn
    # Genotype color legend is secondary and drawn smaller below
    plot.new()
    legend("center",
           legend = c("OP50-1", expression(italic("Sphingomonas") ~ "+ OP50-1")),
           pch    = c(6, 21),
           pt.bg  = c("white", "black"),
           col    = c("dodgerblue", "black"),
           lty    = c(1, 1),
           lwd    = c(1, 2),
           pt.cex = 1.1,
           cex    = cex.legend,
           bty    = "n",
           title  = expression(bold("condition")),
           title.adj = 0.5)
    # Genotype color legend in smaller text below
    #temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotype_order, inset = c(0, 0),
    #                    legend_only = TRUE, legend_pos = "bottom", legend_lty = 1)
    
    #################################################################
    
    titles2 <- c(
      expression(bold("(page 3): Thermotolerance of"~bolditalic("daf-4")~"mutants")),
      expression(bold("(page 4): Thermotolerance of DAF-7 pathway mutants")),
      expression(bold("(page 5): Thermotolerance of DBL-1/SMA pathway mutants")),
      expression(bold("(page 6): Thermotolerance of"~ bolditalic("daf-2")~"mutant"))
    )
    
    list_strains <- list(c("DHL129", "DHL264", "lineage1", "legend", "skip", "skip", "DHL273", "lineage2"),
                         c("IW849", "DHL120", "DHL262", "DHL112", "DHL260", "skip", "IW908", "DHL257", "legend"), 
                         c("DHL258", "skip", "DHL274", "DHL169", "skip", "DHL271", "DHL270", "legend", "DHL115", 
                           "DHL287", "skip", "DHL144", "DHL288"),
                         c("DHL136", "legend", "skip", "lineage3")
    )
    list_genotypes <- list(c("wild type", "daf-4(e1364)", "daf-4(ok827)"),
                           c("wild type", "daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)"),
                           c("wild type", "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)",
                             "sma-6(wk7)", "sma-9(wk55)"),
                           c("wild type", "daf-2(e1370)"))
    
    list_ylabs <- list( list( c(TRUE, rep(FALSE, 12))),
                        list( c(TRUE, rep(FALSE, 12))),
                        list( c(TRUE, rep(FALSE, 12))),
                        list( c(TRUE, rep(FALSE, 12)))
    )
    list_xlabs <- list( list( c(rep(FALSE, 6), TRUE, rep(FALSE, 3) )),
                        list( c(rep(FALSE, 6), TRUE, rep(FALSE, 3) )),
                        list( c(rep(FALSE, 11), TRUE, rep(FALSE, 4) )),
                        list( c(TRUE, rep(FALSE, 9) ))
    )
    
    for (i in 1:length(titles2)) {
      
      layout(mat = matrix(c(1,1,1, 2,0,0, 3,4,5, 6,7,8, 9,10,11, 12,13,14, 15,0,0), ncol = 3, byrow = TRUE),
             heights = c(0.4, 0.2, rep(1.6, 5)))
      
      par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
          lwd = 0.8, tcl = -0.1)
      
      par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
      plot.new()
      text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles)
      text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = titles2[i])
      
      plot.new()
      text(x = 0.1, y = 0.5, labels = expression("Mixed-lawn growth: OP50-1 +"~italic("Sphingomonas")), xpd = NA, adj = 0)
      
      par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
      
      for (j in 1:length(list_strains[[i]])) {
        if (list_strains[[i]][j] != "skip" & list_strains[[i]][j] != "lineage1" & list_strains[[i]][j] != "lineage2" &
            list_strains[[i]][j] != "lineage3" & list_strains[[i]][j] != "legend") {
          
          par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
          
          strains <- c("N2", list_strains[[i]][j])
          data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C", bacteria = "6C4M")
          temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, show_legend = FALSE, 
                              hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                              xlab = list_xlabs[[i]][[1]][j], ylab = list_ylabs[[i]][[1]][j])
          title(main = list_strains[[i]][j], adj = 1, line = 0.2, font.main = 1)
          
        } else if (list_strains[[i]][j] == "lineage1") {
          
          nodes <- data.frame(
            name  = c("CB1364", "IW850", "IW935", "DHL129", "DHL264", "source"),
            label = c("CB1364", "IW850", "IW935", "DHL129", "DHL264", "source"),
            x = c(0.21, 0.21, 0.21, 0.21, 0.21, 0.45),
            y = c(0.9, 0.6, 0.3, 0.0, -0.3, 0.9),
            stringsAsFactors = FALSE
          )
          
          nodes$type <- c("output", "output", "output", "strain", "strain", "nothing")
          
          node_arrows <- data.frame(
            from  = c("CB1364",  "IW850",  "IW935", "DHL129"),
            to    = c("IW850", "IW935", "DHL129", "DHL264"),
            label = c("backcross 4×", "change in dauer phenotype", "backcross 5×", "backcross 4×"),
            type  = c(rep("arrow", 4)),  
            label_h_offset = c(0.02, 0.02, 0.02, 0.02),
            stringsAsFactors = FALSE
          )
          
          col_normal <- "goldenrod3"
          
          par(mar = c(1,0,0,0))
          plot.new()
          draw_nodes(nodes,
                     box_w = 0.24,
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
                      label_x_left = 0.23,
                      direction = "vertical")
          
          text(x = 0.58, y = 0.32, labels = "(suppression)", cex = cex.text)
          
        } else if (list_strains[[i]][j] == "lineage2") {
          
          nodes <- data.frame(
            name  = c("VC546", "DHL273", "source"),
            label = c("VC546", "DHL273", "source"),
            x = c(0.22, 0.22, 0.46),
            y = c(0.9, 0.6, 0.9),
            stringsAsFactors = FALSE
          )
          
          nodes$type <- c("output", "strain", "nothing")
          
          node_arrows <- data.frame(
            from  = c("VC546"),
            to    = c("DHL273"),
            label = c("backcross 6×"),
            type  = c(rep("arrow", 1)),  
            label_h_offset = c(0.02),
            stringsAsFactors = FALSE
          )
          
          col_normal <- "goldenrod2"
          
          par(mar = c(0,0,1,0))
          plot.new()
          draw_nodes(nodes,
                     box_w = 0.24,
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
                      label_x_left = 0.24,
                      direction = "vertical")
          
        } else if (list_strains[[i]][j] == "lineage3") {
          nodes <- data.frame(
            name  = c("CB1370", "DHL136", "source"),
            label = c("CB1370", "DHL136", "source"),
            x = c(0.62, 0.62, 0.86),
            y = c(0.9, 0.6, 0.9),
            stringsAsFactors = FALSE
          )
          
          nodes$type <- c("output", "strain", "nothing")
          
          node_arrows <- data.frame(
            from  = c("CB1370"),
            to    = c("DHL136"),
            label = c("backcross 10×"),
            type  = c(rep("arrow", 1)),   
            label_h_offset = c(0.02),
            stringsAsFactors = FALSE
          )
          
          col_normal <- "slateblue1"
          
          par(mar = c(0,0,1,0))
          plot.new()
          draw_nodes(nodes,
                     box_w = 0.24,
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
                      label_x_left = 0.64,
                      direction = "vertical")
          
        } else if (list_strains[[i]][j] == "legend") {
          par(mar = c(0,0,0,0))
          genotypes <- list_genotypes[[i]]
          data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C", bacteria = "6C4M")
          temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, inset = c(0, 0.1),
                              legend_only = TRUE, legend_pos = "center", legend_lty = 1,
                              lookup = TRUE, datg = datg_v2, label_col = "label", trim = FALSE)
        } else plot.new()
      }
    } 
     
  }
}

####################################################

layout(mat = matrix(c(1,1, 2:9),
                    ncol = 2, byrow = TRUE), heights = c(0.4, 2, 2, 2, 2))

par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
    lwd = 0.8, tcl = -0.1)

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     labels = titles, xpd = NA)
text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA,
     labels = expression(bold("(page 8) Comparison of L4 sizes with and without"~bolditalic("Sphingomonas"))))

par(mar = c(2.0, 3.0, 1.0, 0.5)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)", 
               "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")
xlabs <- c(rep(FALSE, 6), TRUE, FALSE)
ylabs <- c(TRUE, rep(FALSE, 7))

for (i in 1:8) {
  
  groups <- c("OP50", "6C4M")
  legendlabel <- c("OP50-1", "mixed")
  category = "bacteria"
  temp1 <- daty2[daty2$genotype == genotypes[i] & daty2$bacteria == "OP50" & daty2$source == 4, ]
  temp2 <- daty2[daty2$genotype == genotypes[i] & daty2$bacteria == "6C4M" & daty2$source == 3, ]
  temp <- rbind(temp1, temp2)
  pchset <- NULL
  pchset = c(6, 21); colset = c("dodgerblue", "black")
  
  plotdim_combined(
    groups = groups,
    category = category,
    datz = temp, dati = NULL,
    strain_name = FALSE, 
    trim = FALSE, pattern = "daf-4",
    pchset = pchset, colset = colset,
    cex_ind = 0.45,
    pch_ind = 16, alpha_ind = 0.35,        # NEW
    cex_mean = 1.4,                        # NEW
    legendlabel = legendlabel,
    legend_n = TRUE,                       # NEW
    legend_pos = "topleft",
    inset = c(0, 0),
    limx = c(315, 785), limy = c(26, 46),
    xlab = xlabs[i], ylab = ylabs[i]
  )
  mtext_ital(text = ifelse(is.na(datg_v2$label[match(genotypes[i], datg_v2$genotype)]), genotypes[i], datg_v2$label[match(genotypes[i], datg_v2$genotype)]), side = 3, cex = cex.text, line = 0.4)
}

##

layout(mat = matrix(c(1,1, 2,3, 4,4),
                    ncol = 2, byrow = TRUE), heights = c(0.4, 2, 6))

par(las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90,
    lwd = 0.8, tcl = -0.1)


par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     labels = titles, xpd = NA)
text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, xpd = NA, 
     labels = expression(bold("(page 9) L4 sizes following growth with"~bolditalic("Sphingomonas"))))

par(mar = c(2.0, 3.0, 1.0, 0.5)) #  c(bottom,left,top,right)

genotypes <- c("daf-4(e1364)", "daf-4(ok827)")
xlabs <- c(rep(FALSE, 6), TRUE, FALSE)
ylabs <- c(TRUE, rep(FALSE, 7))

groups <- c("daf-4(e1364)", "daf-4(ok827)")
legendlabel <- c("3 days", "4 days")
category <- "source"
temp <- daty2[daty2$genotype == "daf-4(e1364)", ]
groups <- c(3, 4)
pchset <- c(24, 25) # not being used with dati = dati below
#pchset <- NULL

plotdim_combined(
  groups = groups,
  category = category,
  datz = temp, dati = NULL, # make dati = NULL to use pchset
  strain_name = FALSE, 
  trim = FALSE, pattern = "daf-4",
  pchset = pchset,
  cex_ind = 0.45,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  legendlabel = legendlabel,
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(315, 785), limy = c(26, 46),
  xlab = TRUE, ylab = TRUE
)
mtext_ital(text = genotypes[1], side = 3, cex = cex.text, line = 0.4, patterns = "daf-4")

temp <- daty2[daty2$genotype == "daf-4(ok827)", ]
groups <- c(3, 4)
pchset <- c(24, 25) # not being used with dati = dati below

plotdim_combined(
  groups = groups,
  category = category,
  datz = temp, dati = dati, # make dati = NULL to use pchset
  strain_name = FALSE, 
  trim = FALSE, pattern = "daf-4",
  pchset = pchset,
  cex_ind = 0.45,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  legendlabel = legendlabel,
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(315, 785), limy = c(26, 46),
  xlab = FALSE, ylab = FALSE
)
mtext_ital(text = genotypes[2], side = 3, cex = cex.text, line = 0.4, patterns = "daf-4")

genotypes <- c("wild type", "daf-4(e1364)", "daf-4(ok827)", "dbl-1(nk3)", "sma-2(e502)", "sma-3(e491)", 
               "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")
data <- daty2[daty2$bacteria == "6C4M" & daty2$source == 3, ]
plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = data, dati = dati,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.35,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(500, 750), limy = c(32, 46)
) 
mtext(text = "L4 larvae collected 3 days after seeding of L4 parents", cex = cex.text)

dev.off()