# Abbildung 1 des GFREEPARK Manuskripts, MDS-UPDRS Teil III.
# a  Beobachtete Mittelwerte mit punktweisen 95 Prozent t Intervallen je Visite und Gruppe.
# b  Modelladjustierte Differenz GFD minus Kontrolle je Visite nach Studienbeginn aus dem
#    marginalen Modell mit unstrukturierter Kovarianz, mit 95 Prozent Intervallen.
# Eingaben sind die aggregierten Dateien der eigenen Nachrechnung vom 8. Dezember 2026.
# Aufruf: Rscript Figure1_MDS_UPDRS_III.R <Klinische_Nachrechnung/Ergebnisse> <Ausgabeordner>
args <- commandArgs(trailingOnly = TRUE)
res_dir <- args[1]; out_dir <- args[2]
obs <- read.csv(file.path(res_dir, "MDS_UPDRS_III_beobachtet.csv"))
vis <- read.csv(file.path(res_dir, "Modelle_alle_Visiten.csv"))
vis <- vis[vis$endpoint == "mdsupdrs_iii", ]
stopifnot(nrow(obs) == 10, nrow(vis) == 4)
cols <- c(Control = "#0072B2", GFD = "#D55E00")
shapes <- c(Control = 16, GFD = 17)
months <- c(0, 1.5, 6, 9, 12)
offset <- c(Control = -0.18, GFD = 0.18)

draw <- function() {
  par(mfrow = c(1, 2), oma = c(0, 0, 0, 0), las = 1, mgp = c(2.7, .8, 0), font.main = 1)
  # Panel a
  par(mar = c(7.2, 4.6, 3.0, 1.0))
  stopifnot(min(obs$lower) > 8, max(obs$upper) < 30)
  plot(NA, xlim = c(-0.6, 12.6), ylim = c(10, 30), xaxt = "n", bty = "l",
       xlab = "", ylab = "MDS-UPDRS Part III (points)", main = "a  Observed means", cex.main = 1.05)
  axis(1, at = months, labels = months)
  mtext("Month", 1, line = 2.1)
  abline(h = seq(10, 30, 5), col = "#EAEAEA", lwd = .6)
  for (g in names(cols)) {
    z <- obs[obs$group == g, ]; z <- z[order(z$month), ]
    x <- z$month + offset[g]
    lines(x, z$mean, col = cols[g], lwd = 1.5)
    arrows(x, z$lower, x, z$upper, angle = 90, code = 3, length = .035, col = cols[g], lwd = 1.2)
    points(x, z$mean, pch = shapes[g], col = cols[g], cex = .9)
    mtext(z$n, side = 1, at = z$month, line = if (g == "Control") 3.6 else 4.7, col = cols[g], cex = .7)
  }
  mtext("Number observed, Control and GFD", 1, line = 5.8, cex = .65)
  legend("topleft", c("Control", "GFD"), col = cols, pch = shapes, lty = 1, bty = "n", cex = .82)
  mtext("Higher scores indicate more motor impairment", 3, line = 0.2, cex = .62, col = "#555555")
  # Panel b
  par(mar = c(7.2, 4.6, 3.0, 1.0))
  stopifnot(min(vis$lower) > -8, max(vis$upper) < 8)
  plot(NA, xlim = c(0, 12.6), ylim = c(-8, 8), xaxt = "n", bty = "l",
       xlab = "", ylab = "GFD minus Control (points)",
       main = "b  Model adjusted difference", cex.main = 1.05)
  axis(1, at = months[-1], labels = months[-1])
  mtext("Month", 1, line = 2.1)
  abline(h = 0, lty = 2, col = "#888888")
  arrows(vis$month, vis$lower, vis$month, vis$upper, angle = 90, code = 3, length = .04, lwd = 1.3)
  points(vis$month, vis$estimate, pch = 15, cex = .95)
  text(12, vis$lower[vis$visit == 6] - 0.7,
       sprintf("%.2f (%.2f to %.2f)", vis$estimate[vis$visit == 6], vis$lower[vis$visit == 6],
               vis$upper[vis$visit == 6]), cex = .68, adj = c(.8, 1))
  mtext("Values below 0 indicate lower (better) scores with GFD", 3, line = 0.2, cex = .62, col = "#555555")
}
for (ext in c("pdf", "png")) {
  f <- file.path(out_dir, paste0("Figure1_MDS_UPDRS_III.", ext))
  if (ext == "pdf") pdf(f, width = 10, height = 5.2, family = "Helvetica", useDingbats = FALSE)
  else png(f, width = 10, height = 5.2, units = "in", res = 300, type = "quartz", bg = "white")
  tryCatch(draw(), finally = dev.off())
  stopifnot(file.info(f)$size > 1000)
}
cat("Abbildung geschrieben\n")
