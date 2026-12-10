# Unabhaengige Nachrechnung der klinischen Auswertung mit Schwerpunkt MDS-UPDRS III.
# Eigener Code, geschrieben am 8. Dezember 2026. Das vorhandene Skript
# GFREEPARK_Hauptmanuskript.R wurde gelesen, aber nicht ausgefuehrt und nicht eingebunden.
#
# Aufruf
#   Rscript mds_updrs_iii_nachrechnung.R <analysis_long.csv> <privat/redcap_v3.csv> <Ausgabeordner>
#
# Individuelle Daten werden nur gelesen. Alle Ausgaben sind aggregiert.

suppressPackageStartupMessages({
  library(nlme)
  library(emmeans)
  library(sandwich)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
long_path <- args[1]; v3_path <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
log_lines <- character()
logm <- function(...) { s <- paste0(...); log_lines <<- c(log_lines, s); cat(s, "\n") }

# ---------------------------------------------------------------- 1. Daten
raw <- read.csv(long_path, stringsAsFactors = FALSE, check.names = FALSE)
logm("Zeilen in analysis_long.csv: ", nrow(raw))
stopifnot(nrow(raw) == 285)

# Der ausgeschlossene Datensatz muss ein exaktes Duplikat sein.
excl <- raw[raw$longitudinal_eligible != 1, ]
stopifnot(nrow(excl) == 1)
twin <- raw[raw$record_id == excl$record_id & raw$visit == excl$visit & raw$longitudinal_eligible == 1, ]
stopifnot(nrow(twin) == 1)
cmp_cols <- setdiff(names(raw), c("source_excel_row", "duplicate_visit", "longitudinal_eligible"))
same <- mapply(function(a, b) identical(a, b) || (is.na(a) && is.na(b)), excl[cmp_cols], twin[cmp_cols])
logm("Ausgeschlossene Zeile identisch mit verbleibender Zeile in allen ", length(cmp_cols),
     " Inhaltsspalten: ", all(same))
stopifnot(all(same))

d <- raw[raw$longitudinal_eligible == 1, ]
d$id <- toupper(d$record_id)
stopifnot(!anyDuplicated(d[, c("id", "visit")]))
alloc <- tapply(d$diet, d$id, function(x) length(unique(x)))
stopifnot(all(alloc == 1))
stopifnot(all(d$visit %in% c(1, 2, 4, 5, 6)))
d$group <- factor(ifelse(d$diet == 1, "GFD", "Control"), levels = c("Control", "GFD"))
month_of <- c(`1` = 0, `2` = 1.5, `3` = 3, `4` = 6, `5` = 9, `6` = 12)
d$month <- unname(month_of[as.character(d$visit)])
d$updrs_total <- d$mdsupdrs_i + d$mdsupdrs_ii + d$mdsupdrs_iii + d$mdsupdrs_iv
logm("Personen: ", length(unique(d$id)), ", Kontrolle ",
     length(unique(d$id[d$group == "Control"])), ", GFD ", length(unique(d$id[d$group == "GFD"])))

# Short FES-I: Summe der sieben Items gegen fes_score pruefen
fes_items <- paste0("fes_", letters[1:7])
fes_sum <- rowSums(d[, fes_items])
logm("fes_score gleich Summe der sieben Items, wo vollstaendig: ",
     all(abs(fes_sum - d$fes_score) < 1e-9, na.rm = TRUE))

# ---------------------------------------------------------------- 2. Beobachtete Werte
obs_rows <- list()
for (g in levels(d$group)) for (v in c(1, 2, 4, 5, 6)) {
  y <- d$mdsupdrs_iii[d$group == g & d$visit == v]
  y <- y[!is.na(y)]
  n <- length(y); m <- mean(y); s <- sd(y); h <- qt(.975, n - 1) * s / sqrt(n)
  obs_rows[[length(obs_rows) + 1]] <- data.frame(endpoint = "mdsupdrs_iii", group = g, visit = v,
    month = month_of[as.character(v)], n = n, mean = m, sd = s, lower = m - h, upper = m + h,
    median = median(y), q1 = quantile(y, .25), q3 = quantile(y, .75))
}
obs <- do.call(rbind, obs_rows); rownames(obs) <- NULL
write.csv(obs, file.path(out, "MDS_UPDRS_III_beobachtet.csv"), row.names = FALSE)

# Veraenderung bis Monat 12 je Person
w <- reshape(d[d$visit %in% c(1, 6), c("id", "group", "visit", "mdsupdrs_iii")],
             idvar = c("id", "group"), timevar = "visit", direction = "wide")
w$change <- w$mdsupdrs_iii.6 - w$mdsupdrs_iii.1
chg <- do.call(rbind, lapply(levels(d$group), function(g) {
  x <- w$change[w$group == g & !is.na(w$change)]
  data.frame(group = g, n = length(x), mean_change = mean(x), sd_change = sd(x),
             median_change = median(x), n_improved_4 = sum(x <= -4), n_worsened_5 = sum(x >= 5))
}))
write.csv(chg, file.path(out, "MDS_UPDRS_III_Veraenderung_Monat12.csv"), row.names = FALSE)

# ---------------------------------------------------------------- 3. Marginales Modell
post_visits <- c(2, 4, 5, 6)
build <- function(v, data = d, visits = post_visits) {
  base <- data[data$visit == 1, c("id", v)]; names(base)[2] <- "y0"
  p <- data[data$visit %in% visits, c("id", "group", "visit", v)]
  names(p)[4] <- "y"
  p$y0 <- base$y0[match(p$id, base$id)]
  p <- p[!is.na(p$y) & !is.na(p$y0), ]
  p$visitf <- factor(p$visit, levels = visits)
  p$vi <- as.integer(p$visitf)
  p[order(p$id, p$visit), ]
}

fit_un <- function(p) {
  warns <- character()
  f <- withCallingHandlers(
    gls(y ~ y0 * visitf + group * visitf, data = p, method = "REML",
        correlation = corSymm(form = ~ vi | id), weights = varIdent(form = ~ 1 | visitf),
        control = glsControl(maxIter = 500, msMaxIter = 500, opt = "optim")),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(fit = f, warnings = warns)
}

# Kontrast GFD minus Kontrolle zur letzten Visite direkt aus den Koeffizienten
contrast_last <- function(f, last_level) {
  b <- coef(f); V <- vcov(f)
  L <- setNames(numeric(length(b)), names(b))
  L["groupGFD"] <- 1
  ia <- paste0("visitf", last_level, ":groupGFD")
  if (ia %in% names(b)) L[ia] <- 1
  est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
  list(est = est, se = se, L = L)
}

endpoints <- c(mdsupdrs_iii = "MDS-UPDRS Part III", updrs_total = "MDS-UPDRS total (Parts I to IV)",
               mdsupdrs_i = "MDS-UPDRS Part I", mdsupdrs_ii = "MDS-UPDRS Part II",
               mdsupdrs_iv = "MDS-UPDRS Part IV", tug_cas = "Timed Up and Go (s)",
               rychla_chuze_rychlost = "Fast gait speed (m/s)", fes_score = "Short FES-I")
res <- list(); vis <- list(); adj <- list(); fits <- list()
for (v in names(endpoints)) {
  p <- build(v)
  ft <- fit_un(p); f <- ft$fit; fits[[v]] <- f
  apv_ok <- is.matrix(f$apVar)
  cl <- contrast_last(f, "6")
  set.seed(20261208)
  em <- emmeans(f, ~ group | visitf, data = p, mode = "appx-satterthwaite")
  ct <- as.data.frame(summary(contrast(em, list(`GFD - Control` = c(-1, 1))), infer = TRUE))
  am <- as.data.frame(summary(em, infer = TRUE))
  r12 <- ct[ct$visitf == "6", ]
  stopifnot(abs(r12$estimate - cl$est) < 1e-8, abs(r12$SE - cl$se) < 1e-8)
  n12 <- tapply(p$id[p$visit == 6], p$group[p$visit == 6], length)
  res[[v]] <- data.frame(endpoint = v, label = endpoints[[v]], covariance = "unstructured",
    n_participants = length(unique(p$id)), n_obs_postbaseline = nrow(p),
    n12_control = n12[["Control"]], n12_gfd = n12[["GFD"]],
    estimate = r12$estimate, se = r12$SE, df = r12$df, lower = r12$lower.CL, upper = r12$upper.CL,
    p = r12$p.value, converged = TRUE, apVar_positive_definite = apv_ok,
    warnings = paste(ft$warnings, collapse = " | "))
  vis[[v]] <- data.frame(endpoint = v, visit = as.integer(as.character(ct$visitf)),
    month = month_of[as.character(ct$visitf)], estimate = ct$estimate, se = ct$SE, df = ct$df,
    lower = ct$lower.CL, upper = ct$upper.CL, p = ct$p.value)
  adj[[v]] <- data.frame(endpoint = v, group = am$group, visit = as.integer(as.character(am$visitf)),
    month = month_of[as.character(am$visitf)], emmean = am$emmean, se = am$SE, df = am$df,
    lower = am$lower.CL, upper = am$upper.CL)
}
res <- do.call(rbind, res); vis <- do.call(rbind, vis); adj <- do.call(rbind, adj)
rownames(res) <- rownames(vis) <- rownames(adj) <- NULL

# Familie der sieben weiteren sekundaeren Endpunkte, wie im bestehenden Analyseplan
other7 <- c("mdsupdrs_i", "mdsupdrs_ii", "mdsupdrs_iii", "mdsupdrs_iv", "tug_cas",
            "rychla_chuze_rychlost", "fes_score")
res$family <- ifelse(res$endpoint == "updrs_total", "registered primary", "other secondary (7)")
res$p_BH_family7 <- NA_real_
i7 <- match(other7, res$endpoint)
res$p_BH_family7[i7] <- p.adjust(res$p[i7], method = "BH")
res$p_Holm_family7 <- NA_real_
res$p_Holm_family7[i7] <- p.adjust(res$p[i7], method = "holm")
write.csv(res, file.path(out, "Modelle_Monat12.csv"), row.names = FALSE)
write.csv(vis, file.path(out, "Modelle_alle_Visiten.csv"), row.names = FALSE)
write.csv(adj, file.path(out, "Adjustierte_Mittelwerte.csv"), row.names = FALSE)

# ---------------------------------------------------------------- 4. Pruefungen zu MDS-UPDRS III
f3 <- fits[["mdsupdrs_iii"]]; p3 <- build("mdsupdrs_iii")
cl3 <- contrast_last(f3, "6")
checks <- list()

# 4a Freiheitsgrade, Stabilitaet der stochastischen Naeherung ueber zehn Startwerte
dfs <- sapply(1:10, function(s) {
  set.seed(s)
  em <- emmeans(f3, ~ group | visitf, data = p3, mode = "appx-satterthwaite")
  ct <- as.data.frame(summary(contrast(em, list(c(-1, 1)))))
  ct$df[ct$visitf == "6"]
})
checks$df_appx_range <- range(dfs)
# Intervall mit den Querschnittsfreiheitsgraden n minus 3 Parameter einer ANCOVA
df_alt <- length(unique(p3$id)) - 3
checks$ci_df54 <- cl3$est + c(-1, 1) * qt(.975, df_alt) * cl3$se
checks$p_df54 <- 2 * pt(-abs(cl3$est / cl3$se), df_alt)
checks$ci_normal <- cl3$est + c(-1, 1) * qnorm(.975) * cl3$se

# 4b Haendische GLS Schaetzung mit der geschaetzten Kovarianz
Sig <- getVarCov(f3)  # Kovarianz fuer vollstaendige Personen
X <- model.matrix(~ y0 * visitf + group * visitf, data = p3)
stopifnot(qr(X)$rank == ncol(X))
XtSX <- matrix(0, ncol(X), ncol(X)); XtSy <- numeric(ncol(X))
sds <- c(1, coef(f3$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE))
R <- corMatrix(f3$modelStruct$corStruct)[[1]]
Sfull <- diag(sds[levels(p3$visitf)] ) %*% R %*% diag(sds[levels(p3$visitf)]) * f3$sigma^2
for (i in unique(p3$id)) {
  idx <- which(p3$id == i); k <- p3$vi[idx]
  Si <- solve(Sfull[k, k, drop = FALSE])
  XtSX <- XtSX + t(X[idx, , drop = FALSE]) %*% Si %*% X[idx, , drop = FALSE]
  XtSy <- XtSy + t(X[idx, , drop = FALSE]) %*% Si %*% p3$y[idx]
}
b_hand <- solve(XtSX, XtSy)
checks$max_abs_diff_coef_hand_vs_gls <- max(abs(b_hand - coef(f3)))
checks$max_abs_diff_se_hand_vs_gls <- max(abs(sqrt(diag(solve(XtSX))) - sqrt(diag(vcov(f3)))))
checks$correlation_matrix <- round(R, 3)
checks$sd_by_visit <- round(f3$sigma * sds[levels(p3$visitf)], 3)

# 4c Vollstaendige ANCOVA zu Monat 12 als unabhaengiger Vergleich
w12 <- merge(d[d$visit == 1, c("id", "group", "mdsupdrs_iii")],
             d[d$visit == 6, c("id", "mdsupdrs_iii")], by = "id", suffixes = c("_0", "_12"))
an <- lm(mdsupdrs_iii_12 ~ mdsupdrs_iii_0 + group, data = w12)
se_ols <- sqrt(vcov(an)["groupGFD", "groupGFD"]); se_hc3 <- sqrt(vcovHC(an, type = "HC3")["groupGFD", "groupGFD"])
b_an <- coef(an)[["groupGFD"]]; dfr <- df.residual(an)
checks$ancova <- list(n = nrow(w12), estimate = b_an, se = se_ols, df = dfr,
  lower = b_an - qt(.975, dfr) * se_ols, upper = b_an + qt(.975, dfr) * se_ols,
  p = 2 * pt(-abs(b_an / se_ols), dfr), se_hc3 = se_hc3,
  lower_hc3 = b_an - qt(.975, dfr) * se_hc3, upper_hc3 = b_an + qt(.975, dfr) * se_hc3,
  p_hc3 = 2 * pt(-abs(b_an / se_hc3), dfr))

# 4d Alternative Kovarianzstrukturen fuer MDS-UPDRS III
alt <- list()
for (s in c("CS", "HCS", "AR1het")) {
  f <- switch(s,
    CS = gls(y ~ y0 * visitf + group * visitf, data = p3, method = "REML", correlation = corCompSymm(form = ~ vi | id)),
    HCS = gls(y ~ y0 * visitf + group * visitf, data = p3, method = "REML", correlation = corCompSymm(form = ~ vi | id),
              weights = varIdent(form = ~ 1 | visitf)),
    AR1het = gls(y ~ y0 * visitf + group * visitf, data = p3, method = "REML", correlation = corAR1(form = ~ vi | id),
                 weights = varIdent(form = ~ 1 | visitf)))
  c2 <- contrast_last(f, "6")
  alt[[s]] <- data.frame(covariance = s, estimate = c2$est, se = c2$se, AIC = AIC(f))
}
alt[["UN"]] <- data.frame(covariance = "UN", estimate = cl3$est, se = cl3$se, AIC = AIC(f3))
alt <- do.call(rbind, alt)
write.csv(alt, file.path(out, "MDS_UPDRS_III_Kovarianzstrukturen.csv"), row.names = FALSE)

# 4e Sensitivitaet mit Monat 3 aus REDCap (V3, in der Analysedatei nicht enthalten)
v3 <- read.csv(v3_path, stringsAsFactors = FALSE)
v3 <- v3[!is.na(v3$mdsupdrs_iii), ]
v3$id <- toupper(v3$record_id)
stopifnot(all(v3$id %in% d$id), !anyDuplicated(v3$id))
d3 <- d[, c("id", "group", "visit", "mdsupdrs_iii")]
add <- data.frame(id = v3$id, group = d$group[match(v3$id, d$id)], visit = 3, mdsupdrs_iii = v3$mdsupdrs_iii)
d3 <- rbind(d3, add)
p3b <- build("mdsupdrs_iii", d3, c(2, 3, 4, 5, 6))
f3b <- fit_un(p3b)$fit
set.seed(20261208)
em_b <- emmeans(f3b, ~ group | visitf, data = p3b, mode = "appx-satterthwaite")
ct_b <- as.data.frame(summary(contrast(em_b, list(c(-1, 1))), infer = TRUE))
checks$with_v3 <- list(n_v3 = nrow(add), n_v3_by_group = table(add$group), n_obs = nrow(p3b),
  month12 = ct_b[ct_b$visitf == "6", c("estimate", "SE", "df", "lower.CL", "upper.CL", "p.value")])

# Tabelle der Sensitivitaetsanalysen fuer das Supplement
an <- checks$ancova; m3 <- checks$with_v3$month12
sens_tab <- rbind(
  data.frame(analysis = "Complete case ANCOVA, month 12", n = an$n, estimate = an$estimate,
             lower = an$lower, upper = an$upper, p = an$p, se = an$se),
  data.frame(analysis = "Complete case ANCOVA with HC3 standard errors", n = an$n, estimate = an$estimate,
             lower = an$lower_hc3, upper = an$upper_hc3, p = an$p_hc3, se = an$se_hc3),
  data.frame(analysis = "Marginal model including month 3 values", n = length(unique(p3b$id)), estimate = m3$estimate,
             lower = m3$lower.CL, upper = m3$upper.CL, p = m3$p.value, se = m3$SE))
write.csv(sens_tab, file.path(out, "MDS_UPDRS_III_Sensitivitaet.csv"), row.names = FALSE)

# ---------------------------------------------------------------- 5. Ausgabe
sink(file.path(out, "Pruefungen_MDS_UPDRS_III.txt"))
cat("Unstrukturiertes Modell, Kontrast GFD minus Kontrolle zu Monat 12\n")
print(res[res$endpoint == "mdsupdrs_iii", ])
cat("\nSpannweite der genaeherten Satterthwaite Freiheitsgrade ueber zehn Startwerte\n"); print(checks$df_appx_range)
cat("\n95 Prozent Intervall mit 54 Freiheitsgraden\n"); print(checks$ci_df54); cat("p ", checks$p_df54, "\n")
cat("\n95 Prozent Intervall Normalverteilung\n"); print(checks$ci_normal)
cat("\nHaendische GLS, maximale Abweichung der Koeffizienten und Standardfehler\n")
print(c(checks$max_abs_diff_coef_hand_vs_gls, checks$max_abs_diff_se_hand_vs_gls))
cat("\nGeschaetzte Korrelationen der Visiten nach Studienbeginn\n"); print(checks$correlation_matrix)
cat("\nGeschaetzte Standardabweichungen je Visite\n"); print(checks$sd_by_visit)
cat("\nANCOVA zu Monat 12 mit vollstaendigen Daten\n"); str(checks$ancova)
cat("\nAlternative Kovarianzstrukturen\n"); print(alt)
cat("\nMit Monat 3 aus REDCap\n"); str(checks$with_v3)
cat("\nMDS-UPDRS III Veraenderung bis Monat 12\n"); print(chg)
sink()
writeLines(log_lines, file.path(out, "Protokoll.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
cat("Fertig\n")
