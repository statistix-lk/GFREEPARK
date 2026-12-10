#!/usr/bin/env Rscript
# GFREEPARK exploratory FOXP3 associations with MoCA and MDS-UPDRS III.
# Run with Source in RStudio or with Rscript. Use --help with Rscript.
# Uses the existing paired data without participant identifiers.
# All model specifications, HC3 inference and Holm correction are retained.
# Additional figures use ggplot2, patchwork and xml2.

# 01. Paths and command line options ----
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) == 1L) {
  script_path <- sub("^--file=", "", script_arg[1])
  cli_args <- commandArgs(trailingOnly = TRUE)
} else {
  source_paths <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1]
  }, character(1))
  source_paths <- source_paths[nzchar(source_paths)]
  script_path <- if (length(source_paths)) tail(source_paths, 1) else ""
  if (!nzchar(script_path) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    script_path <- rstudioapi::getSourceEditorContext()$path
  }
  if (!nzchar(script_path)) stop("Save the script, then use Source in RStudio or run it with Rscript.")
  cli_args <- character()
}
script_path <- normalizePath(script_path, mustWork = TRUE)
script_dir <- dirname(script_path)
read_options <- function(args, defaults, help_text) {
  if (identical(args, "--help")) {
    cat(help_text, "\n")
    quit(save = "no", status = 0L)
  }
  if (length(args) %% 2L != 0L) stop("Options require a value. Use --help for usage.")
  if (length(args)) {
    keys <- args[seq.int(1L, length(args), 2L)]
    values <- args[seq.int(2L, length(args), 2L)]
    if (anyDuplicated(keys) || any(!keys %in% names(defaults))) stop("Unknown or repeated option. Use --help.")
    defaults[keys] <- as.list(values)
  }
  defaults
}

options_side <- read_options(cli_args, list(
  "--input-file" = file.path(script_dir, "private_inputs", "paired_no_identifiers.csv"),
  "--output-dir" = dirname(script_dir),
  "--signal-input-dir" = file.path(dirname(dirname(script_dir)), "2026-11-24_npjPD_Submission/02_Analysis/private_inputs"),
  "--redcap-xml" = file.path(dirname(dirname(script_dir)), "2026-12-04_REDCap_XML/GFREEPARK_2026-12-03_2223.REDCap.xml")
), paste(
  "Usage: Rscript GFREEPARK_Nebenmanuskript.R [--input-file PATH] [--output-dir PATH] [--signal-input-dir PATH] [--redcap-xml PATH]",
  "Default input: private_inputs/paired_no_identifiers.csv next to this script.",
  "Default output: the parent of this script's 01_Analyse directory.",
  "Outputs: 02_Ergebnisse and 04_Arbeitsnachweise.", sep = "\n"
))
input_file <- normalizePath(options_side[["--input-file"]], mustWork = TRUE)
out <- normalizePath(options_side[["--output-dir"]], mustWork = FALSE)
for (directory in file.path(out, c("02_Ergebnisse", "04_Arbeitsnachweise"))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# Reusable correlation map function ----
# Plot aggregate coefficients. This function does not calculate correlations or P values.
# Required columns are variable, target, domain and rho. Additional columns are retained.
plot_correlation_map <- function(z, title, row_order, row_labels,
                                 target_labels, domain_order, domain_labels = domain_order,
                                 label_threshold = .20, max_size = 10.5,
                                 label_size = 2.1, label_nudge = .17) {
  stopifnot(is.data.frame(z), nrow(z) > 0L,
            all(c("variable", "target", "domain", "rho") %in% names(z)),
            is.numeric(z$rho), all(is.na(z$rho) | (is.finite(z$rho) & abs(z$rho) <= 1)),
            !anyDuplicated(z[c("variable", "target")]),
            !anyNA(z[c("variable", "target", "domain")]),
            !anyDuplicated(row_order), !anyDuplicated(names(target_labels)),
            all(z$variable %in% row_order), all(z$variable %in% names(row_labels)),
            all(z$target %in% names(target_labels)), all(z$domain %in% domain_order))
  if (is.null(names(domain_labels))) names(domain_labels) <- domain_order
  stopifnot(all(z$domain %in% names(domain_labels)))
  z$row <- factor(z$variable, levels = rev(row_order))
  z$target <- factor(z$target, levels = names(target_labels))
  z$domain <- factor(z$domain, levels = domain_order)
  z$direction <- factor(ifelse(z$rho < 0, "Negative", "Positive"),
                        levels = c("Negative", "Positive"))
  z$abs_rho <- abs(z$rho)
  p <-
  ggplot2::ggplot(z, ggplot2::aes(x = target, y = row)) +
    ggplot2::geom_point(ggplot2::aes(size = abs_rho, colour = direction), na.rm = TRUE) +
    ggplot2::geom_text(data = z[!is.na(z$abs_rho) & z$abs_rho >= label_threshold, , drop = FALSE], ggplot2::aes(label = sprintf("%.2f", rho)),
              colour = "#333333", size = label_size, nudge_x = label_nudge, hjust = 0) +
    ggplot2::facet_grid(domain ~ ., scales = "free_y", space = "free_y", switch = "y",
      labeller = ggplot2::labeller(domain = domain_labels)) +
    ggplot2::scale_size_area(max_size = max_size, limits = c(0, 1), breaks = c(.1, .2, .3, .4), name = expression(abs(rho))) +
    ggplot2::scale_colour_manual(values = c(Negative = "#c0392b", Positive = "#2c5f8a"), name = "Direction", drop = FALSE, na.translate = FALSE) +
    ggplot2::scale_x_discrete(labels = target_labels, expand = ggplot2::expansion(add = .5)) +
    ggplot2::scale_y_discrete(labels = row_labels, expand = ggplot2::expansion(add = .5)) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, override.aes = list(size = 3)),
           size = ggplot2::guide_legend(order = 2, override.aes = list(colour = "#444444"))) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = .3),
          panel.grid.minor = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "grey65", linewidth = .45),
          axis.ticks = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = "#333333"),
          axis.text.x = ggplot2::element_text(size = 8.5, lineheight = 1.1),
          axis.text.y = ggplot2::element_text(size = 8.5),
          strip.placement = "outside", strip.background = ggplot2::element_blank(),
          strip.text.y.left = ggplot2::element_text(angle = 90, size = 8, colour = "grey40"),
          panel.spacing.y = grid::unit(2.5, "mm"),
          plot.title = ggplot2::element_text(size = 11, face = "plain", margin = ggplot2::margin(b = 8)),
          legend.title = ggplot2::element_text(size = 9), legend.text = ggplot2::element_text(size = 8),
          legend.key.height = grid::unit(7, "mm"),
          plot.margin = ggplot2::margin(6, 8, 6, 8))
  # Missing estimates remain visible. Exact zero has a hollow marker.
  if (anyNA(z$rho)) {
    p <- p + ggplot2::geom_point(data = z[is.na(z$rho), , drop = FALSE],
                                shape = 4, size = 1.5, colour = "grey65")
  }
  if (any(z$rho == 0, na.rm = TRUE)) {
    p <- p + ggplot2::geom_point(data = z[!is.na(z$rho) & z$rho == 0, , drop = FALSE],
                                shape = 1, size = 1.2, colour = "grey50")
  }
  p
}

# 02. Primary models and model diagnostics ----

d <- read.csv(input_file)

options(digits = 16)

hc3 <- function(fit) {
    x <- model.matrix(fit)
    e <- residuals(fit)
    h <- hatvalues(fit)
    b <- solve(crossprod(x))
    s <- x * as.numeric(e/(1 - h))
    b %*% crossprod(s) %*% b
}

summary_row <- function(fit, label) {
    v <- hc3(fit)
    j <- which(names(coef(fit)) == "log_treg_change")
    se <- sqrt(v[j, j])
    b <- coef(fit)[j]
    df <- df.residual(fit)
    ci <- b + c(-1, 1) * qt(0.975, df) * se
    data.frame(model = label, n = nobs(fit), parameters = length(coef(fit)), df = df, beta_log10 = unname(b), 
        se_log10 = se, effect_doubling = unname(b) * log10(2), lower = ci[1] * log10(2), upper = ci[2] * 
            log10(2), t = unname(b)/se, p = 2 * pt(-abs(b/se), df))
}

fits <- list(MoCA = lm(moca12 ~ moca0 + gfd + log_treg0 + log_treg_change, data = d), MDS_UPDRS_III = lm(motor12 ~ 
    motor0 + gfd + log_treg0 + log_treg_change + I(ledd0/100), data = d))

primary <- do.call(rbind, lapply(names(fits), function(k) summary_row(fits[[k]], k)))

primary$p_Holm <- p.adjust(primary$p, method = "holm")

write.csv(primary, file.path(out, "02_Ergebnisse/Hauptmodelle.csv"), row.names = FALSE)

sens <- summary_row(lm(motor12 ~ motor0 + gfd + log_treg0 + log_treg_change + I(ledd0/100) + I(delta_ledd/100), 
    data = d), "MDS_UPDRS_III_delta_LEDD")

write.csv(sens, file.path(out, "02_Ergebnisse/Sensitivitaet_LEDD.csv"), row.names = FALSE)

diag <- do.call(rbind, lapply(names(fits), function(k) {
    f <- fits[[k]]
    x <- model.matrix(f)
    loo <- sapply(seq_len(nrow(d)), function(i) coef(update(f, data = d[-i, ]))["log_treg_change"] * 
        log10(2))
    data.frame(model = k, rank = f$rank, R2 = summary(f)$r.squared, max_leverage = max(hatvalues(f)), 
        max_cooks_distance = max(cooks.distance(f)), n_cooks_over_4_n = sum(cooks.distance(f) > 
            4/nrow(d)), fitted_min = min(fitted(f)), fitted_max = max(fitted(f)), fitted_over_scale = sum(fitted(f) > 
            (if (k == "MoCA") 30 else 132)), leave_one_out_beta_min = min(loo), leave_one_out_beta_max = max(loo), 
        max_abs_studentized = max(abs(rstudent(f))))
}))

write.csv(diag, file.path(out, "02_Ergebnisse/Modelldiagnostik.csv"), row.names = FALSE)

pdf(file.path(out, "04_Arbeitsnachweise/Modelldiagnostik.pdf"), width = 9, height = 7)

for (k in names(fits)) {
    f <- fits[[k]]
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    plot(fitted(f), residuals(f), main = paste(k, "residuals"), xlab = "Fitted score", ylab = "Residual")
    abline(h = 0, col = "grey50")
    lines(lowess(fitted(f), residuals(f)), col = "blue")
    qqnorm(rstandard(f), main = paste(k, "normal quantiles"))
    qqline(rstandard(f), col = "blue")
    plot(hatvalues(f), residuals(f), main = "Leverage and residual", xlab = "Leverage", ylab = "Residual")
    plot(d$log_treg_change, residuals(f), main = "Residual and immune change", xlab = "Change in log10 FOXP3 percentage", 
        ylab = "Residual")
}

dev.off()

coef_all <- do.call(rbind, lapply(names(fits), function(k) {
    f <- fits[[k]]
    v <- hc3(f)
    data.frame(model = k, term = names(coef(f)), estimate = unname(coef(f)), se_HC3 = sqrt(diag(v)))
}))

write.csv(coef_all, file.path(out, "02_Ergebnisse/Alle_Koeffizienten.csv"), row.names = FALSE)

capture.output(sessionInfo(), file = file.path(out, "04_Arbeitsnachweise/R_sessionInfo.txt"))

print(primary, row.names = FALSE)

print(sens, row.names = FALSE)

print(diag, row.names = FALSE)

# 03. Descriptive summaries and adjusted associations ----

summary <- do.call(rbind, lapply(c(0, 1), function(g) {
    z <- d[d$gfd == g, ]
    r <- data.frame(group = if (g == 1) 
        "GFD"
    else "STD", n = nrow(z))
    for (v in c("age0", "duration0", "moca0", "moca12", "delta_moca", "motor0", "motor12", "delta_motor", 
        "ledd0", "ledd12", "delta_ledd", "treg0", "treg12")) {
        r[[paste0(v, "_mean")]] <- mean(z[[v]])
        r[[paste0(v, "_sd")]] <- sd(z[[v]])
    }
    r$treg0_geomean <- exp(mean(log(z$treg0)))
    r$treg12_geomean <- exp(mean(log(z$treg12)))
    r$moca0_ge29 <- sum(z$moca0 >= 29)
    r$moca0_eq30 <- sum(z$moca0 == 30)
    r$moca12_eq30 <- sum(z$moca12 == 30)
    r
}))

write.csv(summary, file.path(out, "02_Ergebnisse/Beschreibung.csv"), row.names = FALSE)

categories <- do.call(rbind, lapply(c("moca", "motor"), function(k) {
    delta <- d[[paste0("delta_", k)]]
    grp <- if (k == "moca") 
        ifelse(delta >= 2, "Improved", ifelse(delta <= -2, "Worsened", "Intermediate"))
    else ifelse(delta <= -4, "Improved", ifelse(delta >= 5, "Worsened", "Intermediate"))
    do.call(rbind, lapply(c("Improved", "Intermediate", "Worsened"), function(g) {
        z <- d[grp == g, ]
        data.frame(outcome = k, category = g, n = nrow(z), GFD = sum(z$gfd == 1), STD = sum(z$gfd == 
            0), treg0_median = median(z$treg0), treg12_median = median(z$treg12), treg_fold_median = median(z$treg12/z$treg0), 
            treg_fold_Q1 = unname(quantile(z$treg12/z$treg0, 0.25)), treg_fold_Q3 = unname(quantile(z$treg12/z$treg0, 
                0.75)))
    }))
}))

write.csv(categories, file.path(out, "02_Ergebnisse/Verlaufsgruppen.csv"), row.names = FALSE)

draw <- function() {
    par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), mgp = c(3, 1, 0), family = "sans", cex = 0.95, font.main = 1)
    cols <- ifelse(d$gfd == 1, "#A34728", "#345D80")
    pch <- ifelse(d$gfd == 1, 16, 17)
    for (k in names(fits)) {
        f <- fits[[k]]
        x <- model.matrix(f)
        j <- which(colnames(x) == "log_treg_change")
        z <- x[, -j, drop = FALSE]
        rx <- lm.fit(z, x[, j])$residuals/log10(2)
        ry <- lm.fit(z, model.response(model.frame(f)))$residuals
        lab <- if (k == "MoCA") 
            "MoCA"
        else "MDS-UPDRS III"
        plot(rx, ry, pch = pch, col = cols, xlab = "Residual log2 fold change in FOXP3 percentage", 
            ylab = paste("Residual month 12", lab, "(points)"), main = lab, bty = "l", cex = 0.9)
        abline(h = 0, v = 0, lty = 3, col = "grey75")
        abline(a = 0, b = coef(f)[j] * log10(2), col = "#333333", lwd = 1.5)
        legend("topleft", legend = c("Gluten free diet", "Usual diet"), pch = c(16, 17), col = c("#A34728", 
            "#345D80"), bty = "n", cex = 0.8)
    }
}

png(file.path(out, "02_Ergebnisse/Figure1_Adjusted_associations.png"), width = 3000, height = 1500, 
    res = 300, type = "quartz")

draw()

dev.off()

pdf(file.path(out, "02_Ergebnisse/Figure1_Adjusted_associations.pdf"), width = 10, height = 5)

draw()

dev.off()

for (k in names(fits)) {
    f <- fits[[k]]
    png(file.path(out, "04_Arbeitsnachweise", paste0("Diagnostics_", k, ".png")), width = 1600, 
        height = 1200, res = 150, type = "quartz")
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    plot(fitted(f), residuals(f), main = paste(k, "residuals"), xlab = "Fitted score", ylab = "Residual")
    abline(h = 0, col = "grey50")
    lines(lowess(fitted(f), residuals(f)), col = "blue")
    qqnorm(rstandard(f), main = paste(k, "normal quantiles"))
    qqline(rstandard(f), col = "blue")
    plot(hatvalues(f), residuals(f), main = "Leverage and residual", xlab = "Leverage", ylab = "Residual")
    plot(d$log_treg_change, residuals(f), main = "Residual and immune change", xlab = "Change in log10 FOXP3 percentage", 
        ylab = "Residual")
    dev.off()
}

print(categories, row.names = FALSE)

alt <- do.call(rbind, lapply(c(0, 1), function(g) {
    z <- d[d$gfd == g, ]
    data.frame(group = if (g == 1) 
        "GFD"
    else "STD", improved = sum(z$delta_moca >= 3), intermediate = sum(z$delta_moca > -3 & z$delta_moca < 
        3), worsened = sum(z$delta_moca <= -3))
}))

write.csv(alt, file.path(out, "02_Ergebnisse/MoCA_Sensitivitaet_3_Punkte.csv"), row.names = FALSE)

# 04. Clinical change groups ----
library(ggplot2)

# Voraussetzung: `d` ist aus `paired_no_identifiers.csv` geladen
# Erwartete Spalten in `d`: gfd (0/1), delta_moca, delta_motor, treg0, treg12

prep_change_df <- function(df) {
  moca_cat <- ifelse(
    df$delta_moca >= 2, "Improved",
    ifelse(df$delta_moca <= -2, "Worsened", "Intermediate")
  )
  motor_cat <- ifelse(
    df$delta_motor <= -4, "Improved",
    ifelse(df$delta_motor >= 5, "Worsened", "Intermediate")
  )
  
  cat_levels <- c("Improved", "Intermediate", "Worsened")
  grp_labels <- ifelse(df$gfd == 1, "GFD", "STD")
  foxp3_ratio <- df$treg12 / df$treg0
  
  out_moca <- data.frame(
    outcome = "MoCA (≥ +2 / ≤ −2)",
    category = factor(moca_cat, levels = cat_levels),
    group = factor(grp_labels, levels = c("GFD", "STD")),
    foxp3_ratio = foxp3_ratio,
    stringsAsFactors = FALSE
  )
  
  out_motor <- data.frame(
    outcome = "MDS-UPDRS III (≤ −4 / ≥ +5)",
    category = factor(motor_cat, levels = cat_levels),
    group = factor(grp_labels, levels = c("GFD", "STD")),
    foxp3_ratio = foxp3_ratio,
    stringsAsFactors = FALSE
  )
  
  rbind(out_moca, out_motor)
}

plot_df <- prep_change_df(d)
pal_grp <- c("GFD" = "#A34728", "STD" = "#345D80")

# Panel A: Anzahl (n) je Kategorie, Outcome und Diätgruppe
cnt_df <- as.data.frame(table(
  outcome = plot_df$outcome,
  category = plot_df$category,
  group = plot_df$group
), stringsAsFactors = FALSE)
cnt_df$category <- factor(cnt_df$category, levels = c("Improved", "Intermediate", "Worsened"))
cnt_df$group <- factor(cnt_df$group, levels = c("GFD", "STD"))

change_labels <- c(
  "MoCA (≥ +2 / ≤ −2)" = "MoCA\nImproved ≥2, worsened ≤−2 points",
  "MDS-UPDRS III (≤ −4 / ≥ +5)" = "MDS-UPDRS III\nImproved ≤−4, worsened ≥5 points"
)

p_counts <- ggplot(cnt_df, aes(x = category, y = Freq, fill = group)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(aes(label = Freq), position = position_dodge(width = 0.72),
            vjust = -0.35, size = 3.2) +
  facet_wrap(~ outcome, ncol = 1, labeller = as_labeller(change_labels)) +
  scale_fill_manual(values = pal_grp, name = "Diet") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = "a  Participants", x = NULL, y = "Participants (n)") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "plain", hjust = 0),
        legend.position = "top")

# Median FOXP3 ratios pooled across diet groups, as in the original figure.
med_df <- do.call(rbind, lapply(split(plot_df, list(plot_df$outcome, plot_df$category), drop = TRUE), function(z) {
  data.frame(outcome = z$outcome[1], category = z$category[1],
             med_ratio = median(z$foxp3_ratio, na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
med_df$category <- factor(med_df$category, levels = c("Improved", "Intermediate", "Worsened"))

p_foxp3 <- ggplot(plot_df, aes(x = category, y = foxp3_ratio)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey55", linewidth = 0.6) +
  geom_point(aes(color = group, shape = group),
             position = position_jitter(width = 0.14, height = 0, seed = 20261206),
             size = 2.1, alpha = 0.85) +
  geom_errorbar(data = med_df,
                aes(x = category, y = med_ratio, ymin = med_ratio, ymax = med_ratio),
                width = 0.36, color = "#111111", linewidth = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ outcome, ncol = 1, labeller = as_labeller(change_labels)) +
  scale_color_manual(values = pal_grp, name = "Diet") +
  scale_shape_manual(values = c("GFD" = 16, "STD" = 17), name = "Diet") +
  labs(title = "b  FOXP3 ratio", x = NULL,
       y = "FOXP3 percentage ratio\n(month 12 / baseline)") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "plain", hjust = 0),
        legend.position = "top")

# Quartz supports the mathematical symbols without an X11 installation.
figure_dir <- file.path(out, "02_Ergebnisse")
save_change_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  grDevices::quartz(type = "pdf", file = pdf_path, width = width, height = height, bg = "white")
  tryCatch(print(plot), finally = grDevices::dev.off())
  stopifnot(file.exists(pdf_path), file.info(pdf_path)$size > 1000)
  ggsave(file.path(figure_dir, paste0(stem, ".png")),
         plot, width = width, height = height, dpi = 300, bg = "white")
}
if (requireNamespace("patchwork", quietly = TRUE)) {
  fig_combined <- patchwork::wrap_plots(p_counts, p_foxp3, ncol = 2)
  save_change_plot(fig_combined, "Figure_exploratory_change_groups", 10, 6.2)
  if (interactive()) print(fig_combined)
} else {
  save_change_plot(p_counts, "Figure_exploratory_change_counts", 5.2, 6.2)
  save_change_plot(p_foxp3, "Figure_exploratory_change_foxp3_ratio", 5.2, 6.2)
  if (interactive()) { print(p_counts); print(p_foxp3) }
}
capture.output(sessionInfo(), file = file.path(out, "04_Arbeitsnachweise/R_sessionInfo.txt"))
cat("Exploratory change figure saved in", figure_dir, "\n")

# 05. Six exploratory correlations and adjusted effect figure ----
# Visual references: ReDS bubble matrix and the existing coefficient display.
# These six unadjusted correlations are a separate exploratory analysis.
# The original regression models and their Holm correction are unchanged.

spearman_boot_pair <- function(data, outcome, scope, seed, B = 5000L) {
  z <- data
  if (scope == "GFD") z <- z[z$gfd == 1, , drop = FALSE]
  if (scope == "Control") z <- z[z$gfd == 0, , drop = FALSE]
  stopifnot(all(complete.cases(z[c("treg0", "treg12", "gfd", outcome)])),
            all(z$treg0 > 0), all(z$treg12 > 0))
  z <- data.frame(x = z$treg12 / z$treg0, y = z[[outcome]], group = z$gfd)
  stopifnot(nrow(z) >= 5L, length(unique(z$x)) > 1L, length(unique(z$y)) > 1L)
  ct <- stats::cor.test(z$x, z$y, method = "spearman", exact = FALSE)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  statistic <- function(dat, indices) {
    x <- dat$x[indices]; y <- dat$y[indices]
    if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
    stats::cor(x, y, method = "spearman")
  }
  bt <- boot::boot(z, statistic = statistic, R = B, strata = z$group)
  stopifnot(all(is.finite(bt$t)))
  ci <- unname(stats::quantile(bt$t[, 1], c(.025, .975), type = 7))
  data.frame(outcome = outcome, scope = scope, n = nrow(z),
             rho = unname(ct$estimate), lower = ci[1], upper = ci[2],
             p_raw = ct$p.value, bootstrap_replicates = B, seed = seed)
}

corr_outcomes <- c("delta_moca", "delta_motor")
corr_scopes <- c("Overall", "GFD", "Control")
corr_rows <- list()
for (ov in corr_outcomes) {
  for (sc in corr_scopes) {
    j <- length(corr_rows) + 1L
    corr_rows[[j]] <- spearman_boot_pair(d, ov, sc, seed = 202612060L + j)
  }
}
corr_results <- do.call(rbind, corr_rows)
# Adjust full precision p values across exactly these six additional correlations.
corr_results$q_BH6 <- stats::p.adjust(corr_results$p_raw, method = "BH")
stopifnot(nrow(corr_results) == 6L, all(is.finite(corr_results$rho)))
write.csv(corr_results, file.path(figure_dir, "Explorative_Spearman_Korrelationen.csv"), row.names = FALSE)

# Reuse the two existing HC3 estimates without fitting a new regression.
forest_results <- primary
forest_results$outcome_label <- factor(forest_results$model,
                                       levels = c("MDS_UPDRS_III", "MoCA"), labels = c("MDS-UPDRS III", "MoCA"))
p_adjusted_effects <- ggplot(forest_results, aes(x = effect_doubling, y = outcome_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65", linewidth = .45) +
  geom_segment(aes(x = lower, xend = upper, yend = outcome_label), linewidth = .7, colour = "#444444") +
  geom_point(size = 3, colour = "#345D80") +
  scale_y_discrete(expand = expansion(add = .7)) +
  labs(title = "Adjusted clinical associations",
       subtitle = "57 participants in each model",
       x = "Score points per doubling of the FOXP3 ratio", y = NULL,
       caption = paste("Points show the adjusted coefficients. Lines show nominal 95% HC3 intervals.",
                       "Models adjust for baseline clinical score, diet and baseline FOXP3 percentage.",
                       "The motor model also adjusts for baseline LEDD. Holm correction covers two tests.", sep = "\n")) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(size = 13, face = "plain"),
        plot.subtitle = element_text(size = 10),
        plot.caption = element_text(size = 8, hjust = 0))
save_change_plot(p_adjusted_effects, "Figure_adjusted_effects_forest", 8.5, 3.8)

writeLines(c(
  "Adjusted clinical associations.",
  "Points show the adjusted coefficients per doubling of the FOXP3 ratio. Lines show nominal 95% HC3 confidence intervals. Both models adjust for baseline clinical score, diet and baseline FOXP3 percentage. The motor model also adjusts for baseline LEDD. Holm correction covers two tests."
), file.path(figure_dir, "ReDS_Grafiken_Bildunterschriften.txt"))
if (interactive()) print(p_adjusted_effects)


# 06. Broad correlation map inputs and variable definitions ----
# ReDS-inspired exploratory signal map. Existing regressions are not refitted here.
# All candidate features are baseline measurements except the two labelled changes.
# Sex comes from the REDCap export, not the contradictory old Excel column header.

dir.create(file.path(out, "04_Arbeitsnachweise", "ReDS_Grafiken"), recursive = TRUE, showWarnings = FALSE)
signal_input_dir <- normalizePath(options_side[["--signal-input-dir"]], mustWork = TRUE)
signal_redcap_xml <- normalizePath(options_side[["--redcap-xml"]], mustWork = TRUE)
if (!requireNamespace("xml2", quietly = TRUE)) {
  signal_libs <- c(file.path(dirname(dirname(script_dir)), "2026-12-06_Baseline_CONSORT/02_Analysis/R_library"),
    "/Users/lucie.kretzler/Documents/ChatGPT/Mein Computer/M1_Projekte/park/work/20261206_Baseline_CONSORT/R_library")
  .libPaths(c(signal_libs[dir.exists(signal_libs)], .libPaths()))
}
stopifnot(requireNamespace("xml2", quietly = TRUE), requireNamespace("patchwork", quietly = TRUE))
signal_norm <- function(x) gsub("[[:space:]]+", "-", toupper(trimws(as.character(x))))
signal_raw <- read.csv(file.path(signal_input_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
signal_raw <- signal_raw[signal_raw$longitudinal_eligible == 1, , drop = FALSE]
signal_raw$record_id <- signal_norm(signal_raw$record_id)
stopifnot(!anyDuplicated(signal_raw[c("record_id", "visit")]))
signal_immune <- read.csv(file.path(signal_input_dir, "tregs_input.csv"), stringsAsFactors = FALSE)
signal_immune$record_id <- signal_norm(signal_immune$record_id)
signal_base <- signal_raw[signal_raw$visit == 1, , drop = FALSE]
signal_end <- signal_raw[signal_raw$visit == 6, , drop = FALSE]
stopifnot(nrow(signal_base) == 57L, nrow(signal_end) == 57L, nrow(signal_immune) == 57L,
          !anyDuplicated(signal_immune$record_id),
          setequal(signal_base$record_id, signal_end$record_id),
          setequal(signal_base$record_id, signal_immune$record_id))
signal_base <- signal_base[match(signal_immune$record_id, signal_base$record_id), , drop = FALSE]
signal_end <- signal_end[match(signal_immune$record_id, signal_end$record_id), , drop = FALSE]
signal_gfd <- as.integer(signal_immune$group == "GFD")
stopifnot(all(signal_immune$group %in% c("STD", "GFD", "Control")),
          identical(as.integer(signal_base$diet), signal_gfd),
          identical(as.integer(signal_end$diet), signal_gfd), sum(signal_gfd) == 30L,
          all(is.finite(signal_immune$baseline)), all(is.finite(signal_immune$month12)),
          all(signal_immune$baseline > 0 & signal_immune$baseline < 100),
          all(signal_immune$month12 > 0 & signal_immune$month12 < 100))

# Verify the same paired cohort and measurements as the identifier-free side input.
signal_pair_check <- data.frame(gfd = signal_gfd, treg0 = signal_immune$baseline,
  treg12 = signal_immune$month12, moca0 = signal_base$moca, moca12 = signal_end$moca,
  motor0 = signal_base$mdsupdrs_iii, motor12 = signal_end$mdsupdrs_iii,
  ledd0 = signal_base$ledd, ledd12 = signal_end$ledd,
  age0 = signal_base$age, duration0 = signal_base$disease_duration_years)
signal_sort <- function(z) {
  z <- z[do.call(order, z), , drop = FALSE]
  rownames(z) <- NULL
  z[] <- lapply(z, as.numeric)
  z
}
stopifnot(isTRUE(all.equal(signal_sort(signal_pair_check),
                          signal_sort(d[names(signal_pair_check)]), tolerance = 1e-10)))

# Resolve sex from REDCap metadata and observations, including consistency over visits.
signal_xml <- xml2::read_xml(signal_redcap_xml)
xml2::xml_ns_strip(signal_xml)
sex_choices <- xml2::xml_find_all(signal_xml, ".//CodeList[@OID='scopa_aut_gender.choices']/CodeListItem")
sex_labels <- setNames(trimws(xml2::xml_text(xml2::xml_find_first(sex_choices, "./Decode/TranslatedText"))),
                       xml2::xml_attr(sex_choices, "CodedValue"))
stopifnot(identical(unname(sex_labels[c("1", "2")]), c("MUŽ", "ŽENA")))
signal_subjects <- xml2::xml_find_all(signal_xml, ".//SubjectData")
signal_subject_keys <- signal_norm(xml2::xml_attr(signal_subjects, "SubjectKey"))
stopifnot(!anyDuplicated(signal_subject_keys[signal_subject_keys %in% signal_immune$record_id]),
          all(signal_immune$record_id %in% signal_subject_keys))
signal_subjects <- signal_subjects[match(signal_immune$record_id, signal_subject_keys)]
signal_sex_code <- vapply(seq_along(signal_subjects), function(i) {
  subject <- signal_subjects[[i]]
  ids <- unique(signal_norm(xml2::xml_attr(xml2::xml_find_all(subject, ".//*[@ItemOID='record_id']"), "Value")))
  stopifnot(length(ids) == 1L, ids == signal_immune$record_id[i])
  values <- unique(xml2::xml_attr(xml2::xml_find_all(subject, ".//*[@ItemOID='scopa_aut_gender']"), "Value"))
  values <- values[!is.na(values) & nzchar(values)]
  stopifnot(length(values) == 1L, values %in% c("1", "2"))
  as.integer(values)
}, integer(1))
signal_base$female <- as.integer(signal_sex_code == 2L)
stopifnot(sum(signal_base$female) == 25L, sum(signal_sex_code == 1L) == 32L,
          all(signal_base$sex == 1L - signal_base$female))

# Reuse the clinical score definitions from the main manuscript.
signal_l3 <- read.csv(file.path(signal_input_dir, "source_List3.csv"), stringsAsFactors = FALSE)
signal_l3$record_id <- signal_norm(signal_l3$record_id)
signal_l3_key <- paste(signal_l3$record_id, signal_l3$event, sep = "|")
stopifnot(!anyDuplicated(signal_l3_key))
signal_bdi_index <- match(paste(signal_base$record_id, signal_base$event, sep = "|"), signal_l3_key)
stopifnot(!anyNA(signal_bdi_index))
signal_base$bdi <- signal_l3$beck_scale[signal_bdi_index]
signal_base$updrs_total <- rowSums(signal_base[paste0("mdsupdrs_", c("i", "ii", "iii", "iv"))])
signal_pdq <- as.matrix(signal_base[paste0("pdq39_", 1:8)])
signal_pdq_max <- 4 * c(10, 6, 6, 4, 3, 4, 3, 3)
stopifnot(all(signal_pdq >= 0), all(sweep(signal_pdq, 2, signal_pdq_max, "<=")))
signal_base$pdq39_si <- rowMeans(sweep(signal_pdq, 2, signal_pdq_max, "/") * 100)
signal_base$psqi_global <- rowSums(signal_base[paste0("psqi_", 1:7)])
signal_base$delta_moca <- signal_end$moca - signal_base$moca
signal_base$delta_motor <- signal_end$mdsupdrs_iii - signal_base$mdsupdrs_iii
stopifnot(all(signal_base$psqi_global >= 0 & signal_base$psqi_global <= 21),
          all(signal_base$pdq39_si >= 0 & signal_base$pdq39_si <= 100))

signal_catalogue <- function(domain, labels) data.frame(
  variable = names(labels), label = unname(labels), domain = domain,
  time = "Baseline", stringsAsFactors = FALSE)
signal_features <- rbind(
  signal_catalogue("Demographics", c(age = "Age", female = "Female sex", disease_duration_years = "Disease duration",
    educ_yeae = "Education", height = "Height", weight_kg = "Weight", bmi_con = "BMI")),
  signal_catalogue("Clinical features", c(ledd = "LEDD", stupnice_hy = "Hoehn and Yahr stage",
    moca = "MoCA", mdsupdrs_i = "MDS-UPDRS I", mdsupdrs_ii = "MDS-UPDRS II",
    mdsupdrs_iii = "MDS-UPDRS III", mdsupdrs_iv = "MDS-UPDRS IV", updrs_total = "MDS-UPDRS total",
    pdq39_si = "PDQ-39 summary index", scopa_aut_skore = "SCOPA-AUT", psqi_global = "PSQI global",
    bdi = "Beck Depression Inventory", fes_score = "FES-I", tug_cas = "Timed Up and Go",
    prefer_chuze_rychlost = "Preferred gait speed", rychla_chuze_rychlost = "Fast gait speed")),
  signal_catalogue("Body composition", c(sval = "Muscle mass", tuk = "Fat mass", voda = "Body water",
    pbf = "Body fat percentage", whr = "Waist to hip ratio", bmr = "Basal metabolic rate")),
  signal_catalogue("Laboratory markers", c(ldl_cholesterol = "LDL cholesterol", hdl_cholesterol = "HDL cholesterol",
    triacylglycerol = "Triglycerides", celkov_cholesterol = "Total cholesterol", glykemie = "Glucose (laboratory)",
    crp = "CRP", albumin = "Albumin", celkov_bk = "Total protein", prealbumin = "Prealbumin", hba1c = "HbA1c",
    wbc = "White blood cells", rbc = "Red blood cells", hemoglobin = "Haemoglobin", hct = "Haematocrit",
    erytro_fl = "MCV", trombocyty = "Platelets")),
  signal_catalogue("Clinical changes", c(delta_moca = "MoCA change", delta_motor = "MDS-UPDRS III change")),
  signal_catalogue("Metabolites", c(formate = "Formate", adenine = "Adenine", histamine = "Histamine",
    tryptophan = "Tryptophan", phenylalanine = "Phenylalanine", tyrosine = "Tyrosine", glucose = "Glucose (NMR)",
    mannose = "Mannose", ascorbate = "Ascorbate", lactose = "Lactose", threonine = "Threonine", lactate = "Lactate",
    glycerol = "Glycerol", glycine = "Glycine", dimethyl_sulfone = "Dimethyl sulfone", ornithine = "Ornithine",
    lysine = "Lysine", dimethylglycine = "Dimethylglycine", asparagine = "Asparagine", dimethylamine = "Dimethylamine",
    citrate = "Citrate", glutamine = "Glutamine", acetate = "Acetate", alanine = "Alanine",
    v_3_hydroxyisovalerate = "3-Hydroxyisovalerate", v_3_hydroxybutyrate = "3-Hydroxybutyrate",
    v_3_me_2_oxovalerate = "3-Methyl-2-oxovalerate", isoleucine = "Isoleucine", valine = "Valine", leucine = "Leucine",
    v_2_oxoisocaproate = "2-Oxoisocaproate", v_2_hydroxybutyrate = "2-Hydroxybutyrate")))
signal_features$time[signal_features$domain == "Clinical changes"] <- "Month 12 minus baseline"
stopifnot(!anyDuplicated(signal_features$variable), !anyDuplicated(signal_features$label),
          all(signal_features$variable %in% names(signal_base)))
signal_features$n <- vapply(signal_features$variable, function(v) sum(is.finite(signal_base[[v]])), integer(1))
signal_features$label_n <- ifelse(signal_features$n == 57L, signal_features$label,
                                 paste0(signal_features$label, " (n = ", signal_features$n, ")"))
# 07. Spearman correlations and multiplicity correction ----
signal_targets <- data.frame(baseline = signal_immune$baseline, month12 = signal_immune$month12,
                             ratio = signal_immune$month12 / signal_immune$baseline)
signal_target_labels <- c(baseline = "Baseline\nFOXP3", month12 = "Month 12\nFOXP3", ratio = "FOXP3 ratio\nmonth 12 / baseline")
signal_correlations <- do.call(rbind, lapply(seq_len(nrow(signal_features)), function(i) {
  do.call(rbind, lapply(names(signal_targets), function(target) {
    x <- signal_base[[signal_features$variable[i]]]; y <- signal_targets[[target]]
    keep <- is.finite(x) & is.finite(y)
    stopifnot(sum(keep) >= 5L, length(unique(x[keep])) > 1L, length(unique(y[keep])) > 1L)
    test <- stats::cor.test(x[keep], y[keep], method = "spearman", exact = FALSE, alternative = "two.sided")
    data.frame(variable = signal_features$variable[i], label = signal_features$label[i],
      domain = signal_features$domain[i], feature_time = signal_features$time[i], target = target,
      n = sum(keep), rho = unname(test$estimate), p_raw = test$p.value, stringsAsFactors = FALSE)
  }))
}))
signal_correlations$q_BH <- stats::p.adjust(signal_correlations$p_raw, method = "BH")
signal_correlations$family_n <- nrow(signal_correlations)
stopifnot(nrow(signal_correlations) == 3L * nrow(signal_features),
          all(is.finite(signal_correlations$rho)), all(is.finite(signal_correlations$q_BH)))
write.csv(signal_features, file.path(figure_dir, "Signalmap_Variablen.csv"), row.names = FALSE)
write.csv(signal_correlations, file.path(figure_dir, "Signalmap_Spearman_alle_Variablen.csv"), row.names = FALSE)

# 08. Correlation map figures and captions ----
signal_order <- aggregate(abs(rho) ~ variable, signal_correlations, mean)
names(signal_order)[2] <- "mean_abs_rho"
signal_features$mean_abs_rho <- signal_order$mean_abs_rho[match(signal_features$variable, signal_order$variable)]
signal_domain_order <- c("Demographics", "Clinical features", "Clinical changes", "Body composition", "Laboratory markers", "Metabolites")
signal_features <- signal_features[order(match(signal_features$domain, signal_domain_order),
                                         -signal_features$mean_abs_rho, signal_features$label), , drop = FALSE]
signal_plot_data <- signal_correlations
signal_row_labels <- setNames(signal_features$label_n, signal_features$variable)
draw_signal_map <- function(z, title) {
  plot_correlation_map(z, title, row_order = signal_features$variable,
    row_labels = signal_row_labels, target_labels = signal_target_labels,
    domain_order = signal_domain_order,
    domain_labels = setNames(c("Demographics", "Clinical features", "Changes",
                              "Body composition", "Laboratory markers", "Metabolites"),
                            signal_domain_order))
}
signal_n_sig <- sum(signal_correlations$q_BH < .05)
signal_bh_text <- if (signal_n_sig == 0L) {
  sprintf("BH adjustment across all %d correlations. None had adjusted P < 0.05 (smallest adjusted P = %.3f).",
          nrow(signal_correlations), min(signal_correlations$q_BH))
} else {
  sprintf("BH adjustment across all %d correlations. %d had adjusted P < 0.05 (smallest adjusted P = %.3f).",
          nrow(signal_correlations), signal_n_sig, min(signal_correlations$q_BH))
}
signal_caption <- paste(
  "Rows use baseline measurements, except MoCA change and MDS-UPDRS III change (month 12 minus baseline).",
  "Circle area shows |rho| and colour its direction. Values are labelled when |rho| is at least 0.20.",
  "Both diet groups are pooled. Pairwise n is 57 unless shown beside the marker. Female sex is coded 1 and male sex 0.",
  signal_bh_text, sep = "\n")
p_signal_clinical <- draw_signal_map(signal_plot_data[signal_plot_data$domain != "Metabolites", ],
                                    "a  Clinical features and laboratory markers")
p_signal_metabolites <- draw_signal_map(signal_plot_data[signal_plot_data$domain == "Metabolites", ],
                                       "b  Metabolites (normalised NMR signals)")
p_correlation_matrix <- patchwork::wrap_plots(p_signal_clinical, p_signal_metabolites,
  ncol = 2, widths = c(1.05, 1), guides = "collect") +
  patchwork::plot_annotation(title = "Exploratory FOXP3 signal map",
    subtitle = sprintf("%d markers and %d Spearman correlations in 57 participants", nrow(signal_features), nrow(signal_correlations)),
    caption = signal_caption,
    theme = theme(plot.title = element_text(size = 16, face = "plain"),
                  plot.subtitle = element_text(size = 11),
                  plot.caption = element_text(size = 9, hjust = 0, lineheight = 1.2),
                  plot.margin = margin(12, 12, 12, 12)))
save_change_plot(p_correlation_matrix, "Figure_correlations_bubble_matrix", 13, 14.8)
save_change_plot(p_signal_clinical + labs(caption = signal_caption) +
  theme(plot.caption = element_text(size = 7, hjust = 0)), "Figure_signalmap_clinical_laboratory", 8.5, 14.8)
save_change_plot(p_signal_metabolites + labs(caption = paste(
  "Baseline NMR signals normalised to total spectral area. Both diet groups are pooled.",
  "All pairs have n = 57. Size and colour scales match the clinical panel.", signal_bh_text, sep = "\n")) +
  theme(plot.caption = element_text(size = 8, hjust = 0)), "Figure_signalmap_metabolites", 8.5, 10.5)
writeLines(c("Exploratory FOXP3 signal map.",
  sprintf("Spearman correlations of %d candidate markers with baseline FOXP3 percentage, month 12 FOXP3 percentage and their ratio (month 12 / baseline).", nrow(signal_features)),
  signal_caption,
  "Metabolites are relative NMR signals normalised to total spectral area, not absolute concentrations.",
  "All correlations use pairwise available measurements. Raw P values are two sided asymptotic Spearman tests. Every marker is shown regardless of its P value.",
  "These exploratory correlations are unadjusted for covariates and do not estimate diet effects. Baseline associations with a ratio can reflect its denominator as well as biological change.",
  "The new BH family covers this map only. It does not replace the original Holm adjustment for the two regression coefficients or the separate six correlation analysis.",
  "Higher MoCA scores are favourable. Higher MDS-UPDRS III scores indicate greater impairment."
), file.path(figure_dir, "Signalmap_Bildunterschrift.txt"))
signal_validation <- data.frame(check = c("Paired cohort matches side analysis", "REDCap sex consistent across visits",
  "Male participants", "Female participants", "Markers", "Correlations", "Minimum pairwise n", "BH family size"),
  value = c("TRUE", "TRUE", sum(signal_sex_code == 1L), sum(signal_sex_code == 2L),
            nrow(signal_features), nrow(signal_correlations), min(signal_correlations$n), nrow(signal_correlations)))
write.csv(signal_validation, file.path(out, "04_Arbeitsnachweise/ReDS_Grafiken/Breite_Matrix_Pruefung.csv"), row.names = FALSE)
signal_source_paths <- c(file.path(signal_input_dir, c("analysis_long.csv", "source_List3.csv", "tregs_input.csv")), signal_redcap_xml)
write.csv(data.frame(source = basename(signal_source_paths), md5 = unname(tools::md5sum(signal_source_paths))),
          file.path(out, "04_Arbeitsnachweise/ReDS_Grafiken/Breite_Matrix_Quellen.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "04_Arbeitsnachweise/R_sessionInfo.txt"))
cat(nrow(signal_features), "markers and", nrow(signal_correlations), "correlations saved.\n")
if (interactive()) print(p_correlation_matrix)

# 09. RStudio preview ----
# Keep the exported aspect ratio when viewing a tall matrix in RStudio.
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  signal_view_dir <- tempfile("GFREEPARK_signalmap_")
  dir.create(signal_view_dir)
  file.copy(file.path(figure_dir, "Figure_correlations_bubble_matrix.png"),
            file.path(signal_view_dir, "matrix.png"))
  signal_view_html <- file.path(signal_view_dir, "index.html")
  writeLines(c(
    '<!doctype html><html lang="de"><meta charset="utf-8"><title>FOXP3 Korrelationsmatrix</title>',
    '<style>body{margin:12px;background:white;font:14px Arial,sans-serif}img{display:block;width:100%;height:auto;margin-top:12px}#detail:checked~img{width:1600px;max-width:none}label{cursor:pointer}</style>',
    '<input type="checkbox" id="detail"><label for="detail">Vergrössern</label>',
    '<img src="matrix.png" alt="FOXP3 Korrelationsmatrix mit 79 Merkmalen und 237 Korrelationen"></html>'
  ), signal_view_html, useBytes = TRUE)
  rstudioapi::viewer(signal_view_html, height = "maximize")
}