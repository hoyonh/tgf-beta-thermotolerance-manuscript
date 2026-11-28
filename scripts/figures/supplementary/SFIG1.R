source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG1.pdf"), width = 7.2, height = 1.7*2 + 0.2*4)

layout(mat = matrix(c(1,1,1, 2,0,0, 3,4,5, 6,7,8, 0,0,0), ncol = 3, byrow = TRUE),
       heights = c(0.4, 0.2, 1.7, 1.7, 0.2))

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

titles <- c(expression(bold("Thermotolerance comparisons for dauer-associated TGF-β pathway backcross isolates")), 
            expression(bold("Thermotolerance comparisons for dauer-associated TGF-β pathway backcross isolates")),
            expression(bold("Thermotolerance comparisons for dauer-associated TGF-β pathway backcross isolates"))
)
titles2 <- c(expression(bold("(page 1)"~bolditalic("daf-7(ok3125)")~"strains")), 
             expression(bold("(page 2)"~bolditalic("daf-1(m40)")~"strains")),
             expression(bold("(page 3)"~bolditalic("daf-14(ok3647)")~"strains"))
)

list_strains <- list(c("IW849", "DHL120", "DHL262"), 
                c("DHL112", "DHL260", "skip"),
                c("IW908", "DHL257", "skip"),
                c("DHL129", "DHL264", "skip")
)

# list_genotypes <- c("daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)", "daf-4(e1364)")
list_genotypes <- c("daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)")

list_ylabs <- list( list( c(TRUE, FALSE, FALSE), c(FALSE, FALSE, FALSE)),
                    list( c(TRUE, FALSE, FALSE), c(FALSE, FALSE, FALSE)),
                    list( c(TRUE, FALSE, FALSE), c(FALSE, FALSE, FALSE)),
                    list( c(TRUE, FALSE, FALSE), c(TRUE, FALSE, FALSE))
                    )
list_xlabs <- list( list( c(FALSE, FALSE, FALSE), c(TRUE, FALSE, FALSE)),
                    list( c(FALSE, FALSE, FALSE), c(TRUE, FALSE, FALSE)),
                    list( c(FALSE, FALSE, FALSE), c(TRUE, FALSE, FALSE)),
                    list( c(TRUE, FALSE, FALSE), c(TRUE, FALSE, FALSE))
                    )

for (i in 1:length(list_genotypes)) {
  
  if (i == 1) {
    nodes <- data.frame(
      name  = c("RB2302", "IW849", "DHL120", "DHL262", "source"),
      label = c("RB2302", "IW849", "DHL120", "DHL262", "source"),
      x = c(0.62, 0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.0, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", rep("strain", 3), "nothing")
    
    node_arrows <- data.frame(
      from  = c("RB2302",  "IW849",  "DHL120"),
      to    = c("IW849", "DHL120", "DHL262"),
      label = c("backcross 4×", "backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 3)),  
      side  = c(rep("left", 3)),  
      label_h_offset = c(rep(0.01, 3)),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "seagreen3"
    
  } else if (i == 2) {
    nodes <- data.frame(
      name  = c("DR40", "DHL112", "DHL260", "source"),
      label = c("DR40", "DHL112", "DHL260", "source"),
      x = c(0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", rep("strain", 2), "nothing")
    
    node_arrows <- data.frame(
      from  = c("DR40",  "DHL112"),
      to    = c("DHL112", "DHL260"),
      label = c("backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 2)),  
      side  = c("left", "left"),   
      label_h_offset = c(rep(0.01, 2)),
      stringsAsFactors = FALSE
    )
    
    col_normal = "royalblue2"
    
  } else if (i == 3) {
    
    nodes <- data.frame(
      name  = c("RB2620", "IW908", "DHL100", "DHL257", "source", "IW959"),
      label = c("RB2620", "IW908", "DHL100", "DHL257", "source", "IW959"),
      x = c(0.62, 0.62, 0.62, 0.62, 0.86, 0.12),
      y = c(0.9, 0.6, 0.3, 0.0, 0.9, 0.3),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "output", "strain", "nothing", "output")
    
    node_arrows <- data.frame(
      from  = c("RB2620",  "IW908",  "DHL100"),
      to    = c("IW908", "DHL100", "DHL257"),
      label = c("backcross 8×", "double mutant", "backcross 4×"),
      type  = c(rep("arrow", 3)),  
      side  = c(rep("left", 3)),   
      label_h_offset = c(rep(0.01, 3)),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "chartreuse3"
    
  } else {
    nodes <- data.frame(
      name  = c("CB1364", "IW850", "IW935", "DHL129", "DHL264", "source"),
      label = c("CB1364", "IW850", "IW935", "DHL129", "DHL264", "source"),
      x = c(0.62, 0.62, 0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.0, -0.3, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "output", "output", "strain", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("CB1364",  "IW850",  "IW935", "DHL129"),
      to    = c("IW850", "IW935", "DHL129", "DHL264"),
      label = c("backcross 4×", "change in dauer phenotype (suppression)", "backcross 5×", "backcross 4×"),
      type  = c(rep("arrow", 4)),  
      side  = c(rep("left", 4)),   
      stringsAsFactors = FALSE
    )
    
    col_normal <- "goldenrod3"
    
  }
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles[i])
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = titles2[i])
 
    plot.new()
    text(x = 0.1, y = 0.5, labels = expression("Standard condition"), xpd = NA, adj = 0)
    
    par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
    
    for (j in 1:3) {
      if (list_strains[[i]][j] != "skip") {
        strains <- c("N2", list_strains[[i]][j])
        data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
        temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, show_legend = FALSE, 
                            hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                            xlab = list_xlabs[[i]][[2]][j], ylab = list_ylabs[[i]][[1]][j])
        title(main = list_strains[[i]][j], adj = 1, line = 0.2, font.main = 1)
        
      } else plot.new()
    }

  par(mar = c(0,0,0,0))
  genotypes <- c("wild type", list_genotypes[i])
  data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, inset = c(0, 0.1),
                      legend_only = TRUE, legend_pos = "top", legend_lty = 1,
                      lookup = TRUE, datg = datg_v2, label_col = "label", trim = FALSE)
  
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
  
  if (i == 3) {
    draw_one_arrow(nodes, "IW959", "DHL100", box_w = 0.24, box_h = 0.12)
  }
  
  plot.new()
}

dev.off()