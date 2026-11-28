source("scripts/common/plot_functions.R")
source("scripts/common/load_phenotype_data.R")
source("scripts/common/genotype_labels.R")

outdir <- normalizePath("outputs/figures/supplementary", mustWork = FALSE)

daty4 <- daty2[daty2$genotype == "daf-2(e1370)", ]
genotypes <- c("daf-2(e1370)")

cxdata104 <- daty4 %>%
  group_by(genotype, temperature) %>%
  summarise(
    N = n(),
    mean_length = mean(length),
    sd_length = sd(length),
    se_length = sd_length / sqrt(N), 
    mean_width = mean(width),
    sd_width = sd(width),
    se_width = sd_width / sqrt(N),
    .groups = "drop"
  )

cairo_pdf(file.path(outdir, "SFIG7.pdf"), width = 7.2, height = 7.1 + 0.4) # 10 x 7.5 for slides

layout(mat = matrix(c(1,1, 2:5),
                    ncol = 2, byrow = TRUE), heights = c(0.4, 3.05, 3.05))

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
text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("L4 body size comparisons of"~
                                bolditalic("sma-9")~"double mutants and related single mutants")), xpd = NA)
text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 1) Double mutants of"~
                                bolditalic("sma-2, sma-3, sma-4, sma-6")~"")), xpd = NA)

par(mar = c(2.0, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)
genotypes <- c("wild type", "sma-2(e502)", "sma-9(wk55)", "sma-2(e502); sma-9(wk55)")

daty3 <- daty2[daty2$bacteria == "OP50", ]
plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27.5, 41.5),
  xlab = FALSE
)

title(main = expression(bold("L4 hermaphrodite size (width and length)")), line = 0.5)

genotypes <- c("wild type", "sma-3(e491)", "sma-9(wk55)", "sma-3(e491); sma-9(wk55)")

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27.5, 41.5),
  ylab = FALSE, xlab = FALSE
)


genotypes <- c("wild type", "sma-4(jj278)", "sma-9(wk55)", "sma-4(jj278); sma-9(wk55)")

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27.5, 41.5),
  ylab = FALSE
)

genotypes <- c("wild type", "sma-6(wk7)", "sma-9(wk55)", "sma-6(wk7); sma-9(wk55)")

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27.5, 41.5),
  ylab = FALSE, xlab = FALSE
)

###############################

par(mar = c(0,0,0,0)) #  c(bottom,left,top,right)
plot.new()
text(x = -0.04, y = 0.7, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("L4 body size comparisons of"~
                                bolditalic("sma-9")~"double mutants and related single mutants")), xpd = NA)
text(x = -0.04, y = 0.3, cex = par("cex.main"), font = 2, adj = 0, 
     labels = expression(bold("(page 2) Double mutants of"~
                                bolditalic("dbl-1")~"and"~bolditalic("daf-2")~"& growth temperature effect for"~
                                bolditalic("daf-2")~"mutants")), xpd = NA)

par(mar = c(2.0, 2.7, 1.0, 0.4)) #  c(bottom,left,top,right)
genotypes <- c("wild type", "dbl-1(nk3)", "sma-9(wk55)", "dbl-1(nk3); sma-9(wk55)")

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 735), limy = c(27.5, 41.5),
  xlab = FALSE
)

title(main = expression(bold("L4 hermaphrodite size (width and length)")), line = 0.5)

daty3 <- daty2[daty2$temperature == "20°C", ]
daty3 <- daty3[daty3$bacteria == "OP50", ]

genotypes <- c("wild type", "daf-2(e1370)", "sma-9(wk55)", "daf-2(e1370); sma-9(wk55)")

plotdim_combined(
  groups = genotypes,
  category = "genotype",
  datz = daty3, dati = dati,
  cxdata100 = cxdata100,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.25,
  pch_ind = 16, alpha_ind = 0.35,        # NEW
  cex_mean = 1.4,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  limx = c(330, 865), limy = c(27.5, 45),
  inset = c(0, 0),
  ylab = FALSE, xlab = FALSE
)

title(main = expression("note: axes different;"~italic("")*"all grown at 20 °C"), line = 0.5, col.main = "gray50")

plot.new()

text(x = 0.1, y = 0.5, labels = expression("NOTE: All strains grown at 20 °C"), cex = cex.text, xpd = NA, adj = 0)
text(x = 0.1, y = 0.43, labels = expression("except"~italic("daf-2")~"also grown at 15 °C."), 
     cex = cex.text, xpd = NA, adj = 0)

daty4 <- daty2[daty2$genotype == "daf-2(e1370)" & daty2$bacteria == "OP50", ]
temperatures <- c("15°C", "20°C")

plotdim_combined(
  groups = temperatures,
  category = "temperature",
  datz = daty4, dati = dati,
  cxdata100 = cxdata104,
  strain_name = FALSE, 
  trim = FALSE, datg = datg_v2, lookup = TRUE, label_col = "label",
  cex_ind = 0.50,
  pch_ind = 16, alpha_ind = 0.45,        # NEW
  cex_mean = 1.5,                        # NEW
  label_means = NULL, # c("WT","dbl-1","sma-2","sma-3","sma-4","sma-6","sma-9"),  # NEW (or NULL)
  legend_n = TRUE,                       # NEW
  legend_pos = "topleft",
  inset = c(0, 0),
  limx = c(330, 865), limy = c(27.5, 45),
  ylab = FALSE,
  legendlabel = c("15 °C", "20 °C")
)

title(main = expression(bold(bolditalic("daf-2(e1370)")~"grown at two temperatures")), line = 0.5)

dev.off()