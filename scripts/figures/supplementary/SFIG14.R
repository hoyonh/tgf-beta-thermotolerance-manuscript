# Supplementary figure: survival by row position (SKKU without / with the inner container; JHU data of Hwang et al. 2020).
# Input: the viewer's "Selected data CSV" for the question "Does row position matter?" (SKKU release file through 2026-07-25 + public JHU CSV).
# Style follows the manuscript figures (par settings, grey grid, fig_label panel letters). No error bars (SEs are in the values CSV).
# Usage (from the repository root): Rscript scripts/figures/supplementary/SFIG14.R [selected_rows.csv] [out_prefix]
source("scripts/common/plot_functions.R")
args <- commandArgs(TRUE)
inp <- if (length(args) >= 1) args[1] else "data/position_effect/row_position_selected_rows.csv"
out <- if (length(args) >= 2) args[2] else "outputs/figures/supplementary/SFIG14"
d <- read.csv(inp, check.names = FALSE, stringsAsFactors = FALSE)
d <- d[is.finite(d$survival_pct) & is.finite(d$row) & d$row == round(d$row), ]
d$panel <- paste(d$source, d$config)
# name, title, last row of the first shelf (0 = single shelf), last plotted row
panels <- list(c("JHU standard", "JHU, no inner container", 0, 11),
               c("SKKU bare", "SKKU, no inner container", 6, 12),
               c("SKKU standard", "SKKU, with inner container", 0, 6))
hrs <- c(2, 2.5, 3, 3.5)
rowstat <- function(x) {   # mean of the four hourly means; SE propagated from the hourly SEs; n = plates per row over the four durations
  do.call(rbind, lapply(sort(unique(x$row)), function(r) {
    z <- x[x$row == r, ]
    m <- sapply(hrs, function(h) mean(z$survival_pct[z$hours == h])); n <- sapply(hrs, function(h) sum(z$hours == h))
    s <- sapply(hrs, function(h) { v <- z$survival_pct[z$hours == h]; if (length(v) > 1) sd(v) / sqrt(length(v)) else NA })
    data.frame(row = r, mean = if (all(is.finite(m))) mean(m) else NA, se = if (all(is.finite(s))) sqrt(sum(s^2)) / 4 else NA, n = sum(n)) })) }
adj <- function(x, key) {  # plate minus its genotype's mean at that duration (viewer definition); genotypes seen in >= 2 rows only
  res <- list()
  for (idx in split(seq_len(nrow(x)), key)) { z <- x[idx, ]; if (length(unique(z$row)) < 2) next; res[[length(res) + 1]] <- data.frame(row = z$row, dev = z$survival_pct - mean(z$survival_pct)) }
  if (!length(res)) return(data.frame(row = numeric(0), adj = numeric(0), se = numeric(0), n = numeric(0)))
  a <- do.call(rbind, res)
  do.call(rbind, lapply(sort(unique(a$row)), function(r) { v <- a$dev[a$row == r]; data.frame(row = r, adj = mean(v), se = if (length(v) > 1) sd(v) / sqrt(length(v)) else NA, n = length(v)) })) }
shelflines <- function(x, y, b, ...) { if (b > 0) { i <- x <= b; if (any(i)) lines(x[i], y[i], ...); if (any(!i)) lines(x[!i], y[!i], ...) } else lines(x, y, ...) }
bars <- function(x, y, se, col) { ok <- is.finite(se); if (any(ok)) arrows(x[ok], (y - se)[ok], x[ok], (y + se)[ok], angle = 90, code = 3, length = 0.025, col = col, lwd = 0.8) }
dots <- function(x, y, n, col) points(x, y, pch = 21, col = col, bg = ifelse(n < 30, "white", col), cex = 0.8)   # hollow: fewer than 30 plates
col1 <- "black"; col2 <- "royalblue2"

draw <- function(file, type) {
  if (type == "pdf") cairo_pdf(file, width = 7.2, height = 4.3) else png(file, width = 7.2, height = 4.3, units = "in", res = 300, type = "cairo")
  par(mfrow = c(2, 3), las = 1, font = 1, cex = 1, cex.axis = 0.85, cex.lab = 0.85, cex.main = 0.90, font.main = 1, lwd = 0.8, mgp = c(3, 0.5, 0), tck = -0.02)
  tab <- list(); cex.legend <- 0.75
  for (row_i in 1:2) for (k in seq_along(panels)) {
    p <- panels[[k]]; x <- d[d$panel == p[1], ]; b <- as.numeric(p[3]); xm <- as.numeric(p[4])
    par(mar = if (row_i == 1) c(1.5, 3.6, 1.2, 0.4) else c(3.0, 3.6, 0.6, 0.4))
    xt <- if (xm <= 6) 1:6 else 1:xm
    if (row_i == 1) {
      rs <- rowstat(x); rs <- rs[is.finite(rs$mean) & rs$n >= 10, ]
      plot(NA, xlim = c(0.5, xm + 0.5), ylim = c(0, 100), xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
      abline(v = xt, col = "gray92"); abline(h = seq(0, 100, 25), col = "gray88"); box(col = "gray60")
      axis(1, at = xt, labels = FALSE); axis(2, at = seq(0, 100, 25))
      if (k == 1) mtext("% alive", side = 2, line = 2.2, las = 0, cex = 0.85)
      if (b > 0) abline(v = b + 0.5, lty = 2, col = "gray50")
      shelflines(rs$row, rs$mean, b, col = col1); dots(rs$row, rs$mean, rs$n, col1)
      title(main = p[2], adj = 1, line = 0.4)
      if (k == 1) fig_label("A", cex = 1.5, font = 2) else if (k == 2) fig_label("B", cex = 1.5, font = 2) else fig_label("C", cex = 1.5, font = 2)
      tab[[length(tab) + 1]] <- cbind(panel = p[1], metric = "mean_2_3.5h", rs)
    } else {
      g <- adj(x, paste(x$genotype, x$hours)); m <- adj(x, paste(x$run_id, x$genotype, x$hours)); g <- g[g$n >= 10, ]; m <- m[m$n >= 10, ]
      plot(NA, xlim = c(0.5, xm + 0.5), ylim = c(-15, 28), xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
      abline(v = xt, col = "gray92"); abline(h = seq(-10, 20, 10), col = "gray88"); abline(h = 0, col = "gray60"); box(col = "gray60")
      axis(1, at = xt, labels = FALSE); for (v in (if (xm <= 6) xt else xt[xt %% 2 == 1])) mtext(v, side = 1, at = v, line = 0.5, cex = 0.85); axis(2, at = seq(-10, 20, 10))
      mtext("Row position", side = 1, line = 1.7, cex = 0.85)
      if (k == 1) mtext("Deviation from mean\n(percentage points)", side = 2, line = 2.0, las = 0, cex = 0.72, at = -1)
      if (b > 0) abline(v = b + 0.5, lty = 2, col = "gray50")
      if (nrow(m)) { shelflines(m$row, m$adj, b, col = col2, lty = 2); dots(m$row, m$adj, m$n, col2) }
      shelflines(g$row, g$adj, b, col = col1); dots(g$row, g$adj, g$n, col1)
      if (k == 1) fig_label("D", cex = 1.5, font = 2) else if (k == 2) fig_label("E", cex = 1.5, font = 2) else fig_label("F", cex = 1.5, font = 2)
      if (k == 3) legend("topright", c("genotype", "genotype + experiment"), col = c(col1, col2), pt.bg = c(col1, col2), pch = 21, lty = c(1, 2), bty = "n", cex = 0.7, seg.len = 1.0, x.intersp = 0.6, y.intersp = 0.9)
      tab[[length(tab) + 1]] <- cbind(panel = p[1], metric = "genotype_adjusted", g)
      if (nrow(m)) tab[[length(tab) + 1]] <- cbind(panel = p[1], metric = "genotype_experiment_adjusted", m)
    }
  }
  dev.off(); invisible(tab)
}
tab <- draw(paste0(out, ".pdf"), "pdf"); draw(paste0(out, ".png"), "png")
fx <- do.call(rbind, lapply(tab, function(z) { names(z)[3:ncol(z)] <- c("row", "value", "se", "plates")[seq_len(ncol(z) - 2)]; z[, c("panel", "metric", "row", "value", "se", "plates")] }))
write.csv(fx, paste0(out, "_values.csv"), row.names = FALSE)
