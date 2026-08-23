phenotype_dir <- file.path("data", "phenotypes")
plotting_metadata_dir <- file.path("data", "plotting_metadata")

dati <- read.csv(file.path(plotting_metadata_dir, "strain_styles.csv"))
datg <- read.csv(file.path(plotting_metadata_dir, "genotype_labels.csv"))
datk <- read.csv(file.path(phenotype_dir, "thermotolerance.csv"))
daty2 <- read.csv(file.path(phenotype_dir, "l4_body_size.csv"))
dati3 <- read.csv(file.path(plotting_metadata_dir, "synchronization_plot_metadata.csv"))

datk$total <- datk$alive + datk$dead + datk$suicide + datk$Rup + datk$missing
datk$id <- as.character(datk$strain) # keep strain record as recorded in database
datk$strain <- sapply(1:nrow(datk), function(i) strsplit(datk[i, "id"], " ")[[1]][[1]]) # proper strainID (remove excess)

datl <- datk[datk$total != 15, ]
datl <- datl[!(grepl("total", datl$note)), ]

datk <- datk[(datk$total >= 15),]  

datk <- datk[datk$note != "10 total", ]

datk3 <- datk[datk$config == "standard", ]
datk4 <- datk[datk$config %in% c("SS b-SSH NGM1", "SS s-NGM NGM1", "NS s-NGM NGM1", "NS s-NGM SSH"), ]
datk8 <- rbind(datk4, datk[datk$expt == "629misc", ])

library(dplyr, quietly = TRUE)
ckdata100s <- datk3 %>%
  group_by(genotype, strain, culture, bacteria, hours) %>%
  summarise(
    N = n(),
    mean = mean( (alive/(alive+dead)) ) * 100,
    sd = sd( (alive/(alive+dead)) ) * 100,
    se = sd / sqrt(N),
    pRup = mean(Rup / total) * 100,
    .groups = "drop"
  )
ckdata100mi <- datk8 %>%
  group_by(genotype, strain, config, culture, hours) %>%
  summarise(
    N = n(),
    mean = mean( (alive/(alive+dead)) ) * 100,
    sd = sd( (alive/(alive+dead)) ) * 100,
    se = sd / sqrt(N),
    pRup = mean(Rup / total) * 100,
    .groups = "drop"
  )

csdata100 <- daty2 %>%
  group_by(genotype, strain, bacteria, source, temperature) %>%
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

csdata101 <- daty2 %>%
  group_by(genotype, date, strain, bacteria, source, temperature) %>%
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

normalize_sync_source <- function(ds) {
  ds <- ds[, c("date_timelapse", "hours", "strain", "genotype",
               "mobile", "immobile", "format", "note")]              # keep survival already computed
  names(ds)[names(ds) == "date_timelapse"] <- "date"
  names(ds)[names(ds) == "mobile"]         <- "alive"
  names(ds)[names(ds) == "immobile"]       <- "dead"
  names(ds)[names(ds) == "format"]         <- "config"
  
  ds$culture  <- "20°C"
  ds$bacteria <- "OP50"           # or "timelapse" if you want to flag origin
  ds$Rup      <- 0L
  ds$suicide  <- 0L
  ds$missing  <- 0L
  
  ds
}

dats <- read.csv(file.path(phenotype_dir, "thermotolerance_synchronization.csv"))
dats$date_timelapse <- as.Date(dats$date_timelapse)   # used as x-axis labels in plot_thermo_bydate
dats$survival <- dats$mobile / (dats$mobile + dats$immobile)  # used in plot_thermo_bydate and checked first by AUC functions
dats$date_strain <- paste(dats$date_timelapse, dats$strain, sep = "-")  # used for ordering in plot_thermo_bydate
dats$dev_start <- ifelse(grepl("no_starve", dats$format), "egg", "L1")  # same as below
datk_s <- normalize_sync_source(dats)   # datk-compatible form of dats
