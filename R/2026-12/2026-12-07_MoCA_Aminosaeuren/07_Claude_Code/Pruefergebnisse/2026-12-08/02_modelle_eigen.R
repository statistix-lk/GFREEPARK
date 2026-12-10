# Eigene Nachrechnung der Aminosaeureauswertung, Claude Code, 8. Dezember 2026.
# Die bisherigen Programme 02_analyse.R und 03_gegenpruefung.py wurden fuer diese Rechnung
# weder ausgefuehrt noch eingebunden. OLS, HC3 und Kontraste sind hier mit Matrixalgebra
# implementiert. sandwich::vcovHC dient nur als Gegenkontrolle der HC3 Matrix.
#
# Aufruf: Rscript 02_modelle_eigen.R <privat/Datensatz_eigen.csv> <Ausgabeordner>

suppressPackageStartupMessages(library(sandwich))
args <- commandArgs(trailingOnly = TRUE)
dat <- read.csv(args[1], stringsAsFactors = FALSE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out, "privat"), showWarnings = FALSE)
Sys.chmod(file.path(out, "privat"), mode = "0700")

AA <- c("alanine", "asparagine", "glutamine", "glycine", "isoleucine", "leucine", "lysine",
        "ornithine", "phenylalanine", "threonine", "tryptophan", "tyrosine", "valine")
stopifnot(nrow(dat) == 57, !anyNA(dat[, c(paste0(AA, "_0"), paste0(AA, "_12"))]),
          all(dat[, c(paste0(AA, "_0"), paste0(AA, "_12"))] > 0))

# Gruppenregel, unabhaengig von den gespeicherten Gruppen erneut gebildet
regroup <- function(diet, delta, thr) ifelse(diet == 1, ifelse(delta >= thr, "A", "B"),
                                              ifelse(delta >= thr, "D", "C"))
dat$g2 <- regroup(dat$diet, dat$delta_moca, 2)
stopifnot(all(dat$g2 == dat$group))
dat$g3 <- regroup(dat$diet, dat$delta_moca, 3)

# ------------------------------------------------------------------ Kernfunktion
# Modell y ~ Gruppe + Kovariaten mit Referenzgruppe A. Kontraste A minus B und A minus C.
fit_one <- function(d, aa, covars, scale = "log2", grp = "grp", comps = c("B", "C")) {
  y <- d[[paste0(aa, "_12")]]; y0 <- d[[paste0(aa, "_0")]]
  if (scale == "log2") { y <- log2(y); y0 <- log2(y0) } else { y <- y / 1e6; y0 <- y0 / 1e6 }
  g <- d[[grp]]
  X <- cbind(`(Intercept)` = 1, sapply(comps, function(k) as.numeric(g == k)))
  colnames(X)[2:(1 + length(comps))] <- paste0("grp", comps)
  cv <- list(y0 = y0, moca0 = d$moca0, age = d$age, duration = d$duration)
  for (k in covars) X <- cbind(X, cv[[k]]); colnames(X)[(ncol(X) - length(covars) + 1):ncol(X)] <- covars
  n <- nrow(X); p <- ncol(X); rk <- qr(X)$rank
  qx <- qr(X); stopifnot(qx$rank == ncol(X))
  XtXi <- chol2inv(qr.R(qx))
  b <- drop(XtXi %*% crossprod(X, y))
  e <- drop(y - X %*% b)
  h <- rowSums((X %*% XtXi) * X)
  V_hc3 <- XtXi %*% crossprod(X * (e / (1 - h)), X * (e / (1 - h))) %*% XtXi
  V_ols <- XtXi * sum(e^2) / (n - p)
  # Gegenkontrolle der HC3 Matrix
  V_sw <- unname(vcovHC(lm(y ~ X - 1), type = "HC3"))
  dfr <- n - p
  rows <- lapply(comps, function(k) {
    L <- setNames(numeric(p), colnames(X)); L[paste0("grp", k)] <- -1   # A minus k
    est <- sum(L * b); se <- sqrt(drop(t(L) %*% V_hc3 %*% L))
    se_sw <- sqrt(drop(t(L) %*% V_sw %*% L)); se_o <- sqrt(drop(t(L) %*% V_ols %*% L))
    tq <- qt(.975, dfr); lo <- est - tq * se; hi <- est + tq * se
    pv <- 2 * pt(-abs(est / se), dfr)
    data.frame(aminoacid = aa, contrast = paste0("A-", k), unit = if (scale == "log2") "log2 ratio" else "signal / 1e6", n_model = n,
               n_A = sum(g == "A"), n_comparison = sum(g == k), parameters = p, rank = rk,
               df = dfr, estimate = est, se_hc3 = se, se_hc3_sandwich = se_sw, se_ols = se_o,
               lower = lo, upper = hi, t = est / se, p = pv,
               ratio = if (scale == "log2") 2^est else NA, ratio_lower = if (scale == "log2") 2^lo else NA,
               ratio_upper = if (scale == "log2") 2^hi else NA,
               pct = if (scale == "log2") 100 * (2^est - 1) else NA,
               pct_lower = if (scale == "log2") 100 * (2^lo - 1) else NA,
               pct_upper = if (scale == "log2") 100 * (2^hi - 1) else NA)
  })
  list(tab = do.call(rbind, rows), resid = e, fitted = drop(X %*% b), hat = h, X = X, y = y)
}

run_family <- function(d, label, covars, scale = "log2", comps = c("B", "C"), aas = AA) {
  tab <- do.call(rbind, lapply(aas, function(a) fit_one(d, a, covars, scale, comps = comps)$tab))
  tab$variant <- label
  tab$q_BH <- p.adjust(tab$p, "BH"); tab$p_Holm <- p.adjust(tab$p, "holm")
  tab
}

# ------------------------------------------------------------------ Hauptanalyse
main_d <- dat[dat$g2 %in% c("A", "B", "C"), ]; main_d$grp <- main_d$g2
stopifnot(nrow(main_d) == 49)
main <- run_family(main_d, "main", c("y0", "moca0"))
stopifnot(all(main$rank == main$parameters), all(main$df == 44))
stopifnot(max(abs(main$se_hc3 - main$se_hc3_sandwich)) < 1e-10)
write.csv(main, file.path(out, "Hauptvergleiche_eigen.csv"), row.names = FALSE)

# Dimethylglycin getrennt und Familie aus 28 Kontrasten
dmg <- fit_one(main_d, "dimethylglycine", c("y0", "moca0"))$tab
dmg$variant <- "main, dimethylglycine"
fam28 <- rbind(main[, names(dmg)], dmg)
fam28$q_BH_28 <- p.adjust(fam28$p, "BH"); fam28$p_Holm_28 <- p.adjust(fam28$p, "holm")
write.csv(fam28, file.path(out, "Dimethylglycin_und_Familie28_eigen.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Sensitivitaeten
sens <- list()
sens[[1]] <- run_family(main_d, "1 without baseline MoCA", c("y0"))
sens[[2]] <- run_family(main_d, "2 plus age and disease duration", c("y0", "moca0", "age", "duration"))
sens[[3]] <- run_family(main_d, "3 original signal scale", c("y0", "moca0"), scale = "raw")
d4 <- main_d[main_d$moca0 <= 28, ]
sens[[4]] <- run_family(d4, "4 baseline MoCA at most 28", c("y0", "moca0"))
d5 <- dat; d5$grp <- ifelse(d5$diet == 0, "K", d5$g2)
sens[[5]] <- run_family(d5, "5 all controls", c("y0", "moca0"), comps = c("B", "K"))
d6 <- dat[(dat$diet == 1 & (dat$delta_moca >= 2 | dat$delta_moca <= 0)) |
          (dat$diet == 0 & dat$delta_moca <= 0), ]
d6$grp <- ifelse(d6$diet == 1, ifelse(d6$delta_moca >= 2, "A", "B"), "C")
sens[[6]] <- run_family(d6, "6 unchanged or worse comparators", c("y0", "moca0"))
d7 <- dat[dat$g3 %in% c("A", "B", "C"), ]; d7$grp <- d7$g3
sens[[7]] <- run_family(d7, "7 threshold 3 points", c("y0", "moca0"))
sens_all <- do.call(rbind, sens)
write.csv(sens_all, file.path(out, "Sensitivitaeten_eigen.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Weglassen einzelner Personen
loo <- function(d, label) {
  base <- run_family(d, label, c("y0", "moca0"))
  res <- list()
  for (i in seq_len(nrow(d))) {
    di <- d[-i, ]
    t <- do.call(rbind, lapply(AA, function(a) fit_one(di, a, c("y0", "moca0"))$tab))
    t$omitted_row <- d$row_id[i]; t$omitted_group <- d$grp[i]
    res[[i]] <- t
  }
  r <- do.call(rbind, res)
  key <- paste(r$aminoacid, r$contrast); bkey <- paste(base$aminoacid, base$contrast)
  summ <- do.call(rbind, lapply(unique(bkey), function(k) {
    z <- r[key == k, ]; b0 <- base[bkey == k, ]
    data.frame(variant = label, aminoacid = b0$aminoacid, contrast = b0$contrast,
               estimate_full = b0$estimate, pct_full = b0$pct,
               estimate_min = min(z$estimate), estimate_max = max(z$estimate),
               pct_min = 100 * (2^min(z$estimate) - 1), pct_max = 100 * (2^max(z$estimate) - 1),
               sign_changes = sum(sign(z$estimate) != sign(b0$estimate)),
               p_min = min(z$p), p_max = max(z$p), runs = nrow(z))
  }))
  list(summary = summ, detail = r)
}
loo_main <- loo(main_d, "main")
loo_narrow <- loo(d6, "6 unchanged or worse comparators")
write.csv(rbind(loo_main$summary, loo_narrow$summary), file.path(out, "Weglassen_einzelner_Personen_eigen.csv"),
          row.names = FALSE)
# Einzelergebnisse ohne Personenkennung, nur Laufnummer und Gruppe der weggelassenen Person
det <- rbind(loo_main$detail, loo_narrow$detail)
det$omitted_row <- NULL
write.csv(det, file.path(out, "privat", "Weglassen_Einzellaeufe.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Beschreibungen
desc <- do.call(rbind, lapply(c("A", "B", "C", "D"), function(g) {
  z <- dat[dat$g2 == g, ]
  data.frame(group = g, n = nrow(z), moca0_mean = mean(z$moca0), moca0_sd = sd(z$moca0),
             moca0_median = median(z$moca0), moca0_q1 = quantile(z$moca0, .25), moca0_q3 = quantile(z$moca0, .75),
             moca0_min = min(z$moca0), moca0_max = max(z$moca0), n_moca0_29_30 = sum(z$moca0 >= 29),
             moca12_mean = mean(z$moca12), delta_mean = mean(z$delta_moca), delta_sd = sd(z$delta_moca),
             delta_median = median(z$delta_moca), age_mean = mean(z$age), age_sd = sd(z$age),
             duration_mean = mean(z$duration), duration_sd = sd(z$duration),
             sex_code_1 = sum(z$sex_code == 1), sex_code_0 = sum(z$sex_code == 0))
}))
write.csv(desc, file.path(out, "Gruppenbeschreibung_eigen.csv"), row.names = FALSE)

traj <- do.call(rbind, lapply(c("A", "B", "C", "D"), function(g) do.call(rbind, lapply(c(AA, "dimethylglycine"), function(a) {
  z <- dat[dat$g2 == g, ]; x0 <- z[[paste0(a, "_0")]]; x1 <- z[[paste0(a, "_12")]]
  lr <- log2(x1 / x0); n <- length(lr); m <- mean(lr); s <- sd(lr); tq <- qt(.975, n - 1)
  data.frame(group = g, aminoacid = a, n = n,
             median_0 = median(x0), q1_0 = quantile(x0, .25), q3_0 = quantile(x0, .75),
             median_12 = median(x1), q1_12 = quantile(x1, .25), q3_12 = quantile(x1, .75),
             median_abs_change = median(x1 - x0),
             geo_mean_ratio = 2^m, geo_ratio_lower = 2^(m - tq * s / sqrt(n)), geo_ratio_upper = 2^(m + tq * s / sqrt(n)))
}))))
write.csv(traj, file.path(out, "Verlauf_eigen.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Diagnostik der Hauptmodelle
dg <- list()
pdf(file.path(out, "Diagnostik_Hauptmodelle_eigen.pdf"), width = 8.5, height = 11)
par(mfrow = c(4, 2), mar = c(4, 4, 2.5, 1), las = 1)
for (a in AA) {
  f <- fit_one(main_d, a, c("y0", "moca0"))
  n <- length(f$resid); p <- ncol(f$X)
  s <- sqrt(sum(f$resid^2) / (n - p)); rs <- f$resid / (s * sqrt(1 - f$hat))
  cook <- rs^2 * f$hat / (p * (1 - f$hat))
  dg[[a]] <- data.frame(aminoacid = a, shapiro_p = shapiro.test(rs)$p.value, max_abs_std_resid = max(abs(rs)),
                        max_leverage = max(f$hat), max_cook = max(cook), n_cook_above_4_over_n = sum(cook > 4 / n))
  plot(f$fitted, rs, pch = 16, cex = .6, col = "#0072B2", xlab = "Fitted log2 signal", ylab = "Studentised residual", main = a)
  abline(h = 0, lty = 2)
  qqnorm(rs, pch = 16, cex = .6, col = "#0072B2", main = paste(a, "normal QQ")); qqline(rs)
}
dev.off()
write.csv(do.call(rbind, dg), file.path(out, "Diagnostik_Hauptmodelle_eigen.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo_eigen.txt"))
cat("Fertig. Hauptmodelle n =", nrow(main_d), ", df =", unique(main$df), "\n")
