# Prueft Tabelle 3 (klinische Aenderungsgruppen und FOXP3 Quotienten) gegen die individuellen Daten.
# Aufruf: Rscript tabelle3_pruefung.R <analysis_long.csv> <tregs_input.csv> <Verlaufsgruppen.csv> <Ausgabe.csv>
a <- commandArgs(trailingOnly = TRUE)
d <- read.csv(a[1]); d <- d[d$longitudinal_eligible == 1, ]; d$id <- toupper(d$record_id)
t <- read.csv(a[2]); t$id <- toupper(t$record_id)
w <- merge(d[d$visit == 1, c("id", "diet", "moca", "mdsupdrs_iii")], d[d$visit == 6, c("id", "moca", "mdsupdrs_iii")],
           by = "id", suffixes = c("0", "12"))
w <- merge(w, t[, c("id", "baseline", "month12")], by = "id")
stopifnot(nrow(w) == 57)
w$dm <- w$moca12 - w$moca0; w$du <- w$mdsupdrs_iii12 - w$mdsupdrs_iii0; w$ratio <- w$month12 / w$baseline
w$moca_cat <- ifelse(w$dm >= 2, "Improved", ifelse(w$dm <= -2, "Worsened", "Intermediate"))
w$motor_cat <- ifelse(w$du <= -4, "Improved", ifelse(w$du >= 5, "Worsened", "Intermediate"))
res <- do.call(rbind, lapply(list(c("moca", "moca_cat"), c("motor", "motor_cat")), function(o) {
  do.call(rbind, lapply(c("Improved", "Intermediate", "Worsened"), function(k) {
    z <- w[w[[o[2]]] == k, ]
    data.frame(outcome = o[1], category = k, n = nrow(z), GFD = sum(z$diet == 1), STD = sum(z$diet == 0),
               fold_median = median(z$ratio), fold_Q1 = unname(quantile(z$ratio, .25)), fold_Q3 = unname(quantile(z$ratio, .75)))
  }))
}))
old <- read.csv(a[3])
m <- merge(res, old, by = c("outcome", "category"), suffixes = c("_new", "_old"))
m$counts_equal <- m$n_new == m$n_old & m$GFD_new == m$GFD_old & m$STD_new == m$STD_old
m$max_abs_diff_fold <- pmax(abs(m$fold_median - m$treg_fold_median), abs(m$fold_Q1 - m$treg_fold_Q1), abs(m$fold_Q3 - m$treg_fold_Q3))
write.csv(m, a[4], row.names = FALSE)
print(m[, c("outcome", "category", "n_new", "GFD_new", "STD_new", "fold_median", "fold_Q1", "fold_Q3", "counts_equal", "max_abs_diff_fold")])
