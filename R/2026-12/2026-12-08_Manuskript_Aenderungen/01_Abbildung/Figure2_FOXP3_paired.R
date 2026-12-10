# Figure 2 of the GFREEPARK main manuscript with the paired panel only.
# The former panel b (adjusted geometric mean ratio) was removed on 8 December 2026.
# Drawing code follows draw_immune() in 2026-12-06_Baseline_CONSORT/02_Analysis/GFREEPARK_Hauptmanuskript.R.
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else
  "/Volumes/Lucies_Sortierlabor/50_FORSCHUNG_UND_STUDIEN/PROJEKTE/GFREEPARK_Polakova/2026-11-24_npjPD_Submission/02_Analysis/private_inputs/tregs_input.csv"
out_dir <- if (length(args) >= 2) args[2] else getwd()
tregs <- read.csv(input)
tregs$group <- factor(ifelse(tregs$group == "STD", "Control", tregs$group), levels = c("Control", "GFD"))
stopifnot(nrow(tregs) == 57, !anyDuplicated(toupper(tregs$record_id)), all(complete.cases(tregs)),
          sum(tregs$group == "Control") == 27, sum(tregs$group == "GFD") == 30,
          all(tregs$baseline > 0), all(tregs$month12 > 0), max(tregs$baseline, tregs$month12) < 8)
cols <- c(Control = "#0072B2", GFD = "#D55E00")
shapes <- c(Control = 16, GFD = 17)
draw <- function() {
  par(mar = c(4.6, 4.6, 1.2, 1.1), mgp = c(2.7, .8, 0), las = 1, font.main = 1, font.lab = 1)
  plot(NA, xlim = c(0, 8), ylim = c(0, 8), asp = 1,
       xlab = "FOXP3+ at baseline (%)", ylab = "FOXP3+ at month 12 (%)", bty = "l")
  abline(0, 1, lty = 2, col = "#999999")
  for (g in names(cols)) {
    z <- tregs[tregs$group == g, ]
    points(z$baseline, z$month12, col = cols[g], pch = shapes[g], cex = .85)
  }
  legend("topleft", c("Control (n = 27)", "GFD (n = 30)"), col = cols, pch = shapes, bty = "n", cex = .85)
}
for (ext in c("pdf", "png")) {
  f <- file.path(out_dir, paste0("Figure2_FOXP3_paired.", ext))
  if (ext == "pdf") pdf(f, width = 5, height = 5, family = "Helvetica", useDingbats = FALSE)
  else png(f, width = 5, height = 5, units = "in", res = 300, type = "quartz", bg = "white")
  tryCatch(draw(), finally = dev.off())
  stopifnot(file.info(f)$size > 1000)
}
cat("points drawn:", nrow(tregs), "\n")
