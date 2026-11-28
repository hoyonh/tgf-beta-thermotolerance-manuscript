source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)
cairo_pdf(file.path(outdir, "SFIG2.pdf"), width = 7.2, height = 1.7*2 + 0.2*4)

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

titles <- c(expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")), 
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates")),
            expression(bold("Supplementary Fig. 2. Thermotolerance variability across DBL-1/SMA pathway backcross isolates"))
)
titles2 <- c(expression(bold("(page 1)"~bolditalic("dbl-1(nk3)")~"strains")), 
             expression(bold("(page 2)"~bolditalic("dbl-1(ok3749)")~"strains")), 
             expression(bold("(page 3)"~bolditalic("sma-2(e502)")~"strains")),
             expression(bold("(page 4)"~bolditalic("sma-3(e491)")~"strains")),
             expression(bold("(page 5)"~bolditalic("sma-4(jj278)")~"strains")),
             expression(bold("(page 6)"~bolditalic("sma-6(wk7)")~"strains")),
             expression(bold("(page 7)"~bolditalic("sma-9(wk55)")~"strains")),
             expression(bold("(page 8) AUCnorm summary"))
)

list_strains <- list(c("IW959", "DHL258", "skip", "skip"), 
                     c("DHL274", "skip", "skip", "skip"),
                     c("DHL105", "DHL145", "DHL160", "DHL169"),
                     c("DHL104", "DHL271", "skip", "skip"),
                     c("DHL106", "DHL270", "skip", "skip"),
                     c("DHL110", "DHL115", "DHL116", "DHL168", "DHL287"),
                     c("DHL107", "DHL144", "DHL288", "skip")
)

list_genotypes <- c("dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")

list_ylabs <- c(TRUE, FALSE, FALSE, FALSE, FALSE)
list_xlabs <- list( c(TRUE, FALSE, FALSE, FALSE, FALSE), 
                    c(TRUE, FALSE, FALSE, FALSE, FALSE),
                    c(FALSE, FALSE, FALSE, TRUE, FALSE),
                    c(TRUE, FALSE, FALSE, FALSE, FALSE), 
                    c(TRUE, FALSE, FALSE, FALSE, FALSE), 
                    c(FALSE, FALSE, FALSE, TRUE, FALSE),
                    c(TRUE, FALSE, FALSE, FALSE, FALSE)
                    )

for (i in 1:length(list_genotypes)) {
  
  if (i == 1) {
    nodes <- data.frame(
      name  = c("NU3", "IW959", "DHL258", "source"),
      label = c("NU3", "IW959", "DHL258", "source"),
      x = c(0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("NU3",  "IW959"),
      to    = c("IW959", "DHL258"),
      label = c("backcross 4×", "backcross 4×"),
      label_h_offset = c(0.01, 0.01),
      type  = c(rep("arrow", 2)),  
      stringsAsFactors = FALSE
    )
    
    col_normal <- "skyblue1"
    
  } else if (i == 2) {
    nodes <- data.frame(
      name  = c("VC3044", "DHL274", "source"),
      label = c("VC3044", "DHL274", "source"),
      x = c(0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("VC3044"),
      to    = c("DHL274"),
      label = c("backcross 6×"),
      type  = c(rep("arrow", 1)),   
      label_h_offset = c(0.01),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "skyblue3"
    
  } else if (i == 3) {
    nodes <- data.frame(
      name  = c("CB502", "DHL105", "DHL145", "DHL160", "DHL161", "DHL169", "source"),
      label = c("CB502", "DHL105", "DHL145", "DHL160", "DHL161", "DHL169", "source"),
      x = c(0.62, 0.62, 0.62, 0.62, 0.20, 0.62, 0.86),
      y = c(0.9, 0.65, 0.4, 0.15, 0.15, -0.1, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", rep("strain", 3), "output", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("CB502",  "DHL105",  "DHL145"),
      to    = c("DHL105", "DHL145", "DHL160"),
      label = c("backcross 4×", "backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 3)),  
      label_h_offset = c(0.02, 0.02, 0.02),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "royalblue1"
    
  } else if (i == 4) {
    
    nodes <- data.frame(
      name  = c("CB491", "DHL104", "DHL271", "source"),
      label = c("CB491", "DHL104", "DHL271", "source"),
      x = c(0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("CB491",  "DHL104"),
      to    = c("DHL104", "DHL271"),
      label = c("backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 2)),  
      label_h_offset = c(0.01, 0.01),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "dodgerblue1"
    
  } else if (i == 5) {
    nodes <- data.frame(
      name  = c("LW5558", "DHL106", "DHL270", "source"),
      label = c("LW5558", "DHL106", "DHL270", "source"),
      x = c(0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("LW5558",  "DHL106"),
      to    = c("DHL106", "DHL270"),
      label = c("backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 2)),  
      label_h_offset = c(0.01, 0.01),
      stringsAsFactors = FALSE
    )
   
    col_normal <- "chartreuse3"
    
  } else if (i == 6) {
    nodes <- data.frame(
      name  = c("LT186", "source", "NK", "DHL108",  "DHL110", "DHL115", "DHL116",  "DHL168", "DHL287"),
      label = c("LT186", "source", "not kept", "DHL108",  "DHL110", "DHL115", "DHL116",  "DHL168", "DHL287"),
      x = c(0.6, 0.84, 0.6,  0.3,  0.9, 0.65, 0.9,  0.3, 0.65),
      y = c(1.04,1.04, 0.79, 0.5,  0.5, 0.25, 0.25,  0.15, -0.1),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "nothing", "output", "output", rep("strain", 5))
    
    node_arrows <- data.frame(
      from  = c("LT186", "NK",      "NK",     "DHL110", "DHL110", "DHL108", "DHL115"),
      to    = c("NK", "DHL108",  "DHL110", "DHL115", "DHL116", "DHL168", "DHL287"),
      label = c(rep("backcross 2×", 2), "", "backcross 2×", "", "backcross\n4×", "backcross\n4×"),
      type  = c(rep("arrow", 7)),  
      label_h_offset = c(0.02,-0.02, 0, -0.4,  0, -0.3, 0.02), 
      label_v_offset = c(0,   -0.05, 0,  0.02, 0,    0, 0),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "goldenrod1"
    
  } else if (i == 7) {
    nodes <- data.frame(
      name  = c("CS1", "DHL107", "DHL144", "DHL288", "source"),
      label = c("CS1", "DHL107", "DHL144", "DHL288", "source"),
      x = c(0.62, 0.62, 0.62, 0.62, 0.86),
      y = c(0.9, 0.6, 0.3, 0.0, 0.9),
      stringsAsFactors = FALSE
    )
    
    nodes$type <- c("output", "strain", "strain", "strain", "nothing")
    
    node_arrows <- data.frame(
      from  = c("CS1",  "DHL107", "DHL144"),
      to    = c("DHL107", "DHL144", "DHL288"),
      label = c("backcross 5×", "backcross 4×", "backcross 4×"),
      type  = c(rep("arrow", 3)),  
      label_h_offset = c(0.01, 0.01, 0.01),
      stringsAsFactors = FALSE
    )
    
    col_normal <- "firebrick4"
    
  }
  
  par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
  plot.new()
  text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles[i])
  text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = titles2[i])
  
  plot.new()
  text(x = 0.1, y = 0.5, labels = expression("Standard condition"), xpd = NA, adj = 0)
  
  par(mar = c(1.5, 2.7, 0.8, 0.4)) #  c(bottom,left,top,right)
  
  for (j in 1:4) {
    if (list_strains[[i]][j] != "skip") {
      strains <- c("N2", list_strains[[i]][j])
      data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
      temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, show_legend = FALSE, 
                          hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                          xlab = list_xlabs[[i]][j], ylab = list_ylabs[j])
      title(main = list_strains[[i]][j], adj = 1, line = 0.2, font.main = 1, xpd = NA)
      
    } else plot.new()
  }
  
  if (i == 6) {
    strains <- c("N2", list_strains[[i]][j+1])
    data <- select_set_unified(datv = datk3, strain = strains, culture = "20°C")
    temp <- plot_thermo(dt = data, control = "strain", orderlabel = strains, trim = TRUE, show_legend = FALSE, 
                        hours = c(2, 2.5, 3, 3.5), jitter = TRUE, p_y = 105, p_show_ns = TRUE, limy = c(0, 107),
                        xlab = list_xlabs[[i]][j+1], ylab = list_ylabs[j+1])
    title(main = list_strains[[i]][j+1], adj = 1, line = 0.2, font.main = 1, xpd = NA)
  }
  
  par(mar = c(0,0,0,0))
  genotypes <- c("wild type", list_genotypes[i])
  data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
  temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, inset = c(-0.02, 0),
                      legend_only = TRUE, legend_pos = "topleft", legend_lty = 1,
                      lookup = TRUE, datg = datg_v2, label_col = "label", trim = FALSE)
  
  if (i != 6) plot.new()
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
    draw_one_arrow(nodes, "DHL145", "DHL161", box_w = 0.24, box_h = 0.12)
    draw_one_arrow(nodes, "DHL161", "DHL169", box_w = 0.24, box_h = 0.12)
    text(x = 0.25, y = 0.35, labels = "backcross 4×", cex = cex.text)
    text(x = 0.25, y = -0.05, labels = "backcross 4×", cex = cex.text, xpd = NA)
  } else if (i == 3) {
    
    
  } else if (i == 6) {
    #text(x = 0.31, y = 0.8, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
    #text(x = 0.51, y = 0.5, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
    #text(x = 0.09, y = 0.5, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 1)
    ##text(x = 0.66, y = 0.2, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 0)
    #text(x = -0.01, y = 0.2, labels = "4× backcross", cex = cex.text, xpd = NA, adj = 1)
    #text(x = 0.48, y = 0.2, labels = "2× backcross", cex = cex.text, xpd = NA, adj = 1)
    
  }
  
}




layout(mat = matrix(c(1,1,1, 2,2,3, 2,2,3, 2,2,3, 2,2,3), ncol = 3, byrow = TRUE),
       heights = c(0.4, 0.2, 3, 0.4, 0.2))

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
text(x = -0.03, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, labels = titles[8])
text(x = -0.03, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, labels = titles2[8])

par(mar = c(2.0, 8, 0.5, 0.4)) #  c(bottom,left,top,right)

genotypes <- c("wild type", "daf-1(m40)", "daf-7(ok3125)", "daf-14(ok3647)", 
               "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2(e502)", "sma-3(e491)", "sma-4(jj278)", "sma-6(wk7)", "sma-9(wk55)")
data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
data <- data[(data$strain != "VC546" & data$strain != "VC3044" & data$strain != "DR40" & data$strain != "CB4856" &
                data$strain != "C4H8"), ]

data$label <- paste(data$genotype, data$strain, sep = " ")
#labels <- c("wild type", "daf-1", "daf-7", "daf-14", "dbl-1(nk3)", "dbl-1(ok3749)", "sma-2", "sma-3", "sma-4", "sma-6", "sma-9")

labels <- expression(
  "wild type N2",
  italic("daf-1") ~ "DHL112",
  italic("daf-1") ~ "DHL260",
  italic("daf-7") ~ "IW849",
  italic("daf-7") ~ "DHL120",
  italic("daf-7") ~ "DHL262",
  italic("daf-14") ~ "IW908",
  italic("daf-14") ~ "DHL257",
  italic("dbl-1(nk3)") ~ "IW959",
  italic("dbl-1(nk3)") ~ "DHL258",
  italic("dbl-1(ok3749)") ~ "DHL274",
  italic("sma-2") ~ "DHL105",
  italic("sma-2") ~ "DHL145",
  italic("sma-2") ~ "DHL160",
  italic("sma-2") ~ "DHL169",
  italic("sma-3") ~ "DHL104",
  italic("sma-3") ~ "DHL271",
  italic("sma-4") ~ "DHL106",
  italic("sma-4") ~ "DHL270",
  italic("sma-6") ~ "DHL110",
  italic("sma-6") ~ "DHL115",
  italic("sma-6") ~ "DHL116",
  italic("sma-6") ~ "DHL168",
  italic("sma-6") ~ "DHL287",
  italic("sma-9") ~ "DHL107",
  italic("sma-9") ~ "DHL144",
  italic("sma-9") ~ "DHL288"
)
strains <- c(
  "N2",
  "DHL112", "DHL260",
  "IW849", "DHL120", "DHL262",
  "IW908", "DHL257",
  "IW959", "DHL258", "DHL274",
  "DHL105", "DHL145", "DHL160", "DHL169",
  "DHL104", "DHL271",
  "DHL106", "DHL270",
  "DHL110", "DHL115", "DHL116", "DHL168", "DHL287",
  "DHL107", "DHL144", "DHL288"
)

plot_auc_single(data, genotypes = strains, labels = labels, category_col = "strain",
                title_txt="", xlim = c(20, 80),
                hours_keep=c(2, 2.5, 3, 3.5), aes_source = "dati", aes_key_col = "genotype",
                ci="bar", xlab_pos = 0.5,
                error_bar_height = 0.18)


par(mar = c(0,0,0,0))

data <- select_set_unified(datv = datk3, genotype = genotypes, culture = "20°C")
temp <- plot_thermo(dt = data, control = "genotype", orderlabel = genotypes, inset = c(0, 0),
                    legend_only = TRUE, legend_pos = "center", legend_lty = 1,
                    lookup = TRUE, datg = datg_v2, label_col = "label", trim = FALSE)

dev.off()