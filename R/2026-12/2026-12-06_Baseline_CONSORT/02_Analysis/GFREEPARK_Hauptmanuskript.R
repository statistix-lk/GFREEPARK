#!/usr/bin/env Rscript
# GFREEPARK main manuscript analyses, baseline table and participant flow.
# Run with Rscript. Use --help for input and output options.
# Requires R packages nlme, lme4, lmerTest, emmeans, jsonlite, sandwich,
# gtsummary, gt, tidyselect and ggplot2. No packages are installed by this script.
# Model specifications, random seeds and analysis expressions are retained.

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript followed by its full path.")
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)
script_dir <- dirname(script_path)
cli_args <- commandArgs(trailingOnly = TRUE)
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

options_main <- read_options(cli_args, list(
  "--input-dir" = file.path(dirname(dirname(script_dir)), "2026-11-24_npjPD_Submission", "02_Analysis", "private_inputs"),
  "--output-dir" = dirname(script_dir),
  "--library" = Sys.getenv("GFREEPARK_R_LIBRARY", unset = "")
), paste(
  "Usage: Rscript GFREEPARK_Hauptmanuskript.R [--input-dir PATH] [--output-dir PATH] [--library PATH]",
  "Inputs: analysis_long.csv, source_List3.csv, tregs_input.csv.",
  "Default input directory: 2026-11-24_npjPD_Submission/02_Analysis/private_inputs.",
  "Default output directory: the parent of this script's 02_Analysis directory.",
  "Outputs: 02_Analysis/results/clinical_immune, 02_Analysis/results (baseline and flow),",
  "02_Analysis/validation/clinical_immune, 02_Analysis/private_models, 03_Figures.",
  sep = "\n"
))
input_dir <- normalizePath(options_main[["--input-dir"]], mustWork = TRUE)
project_root <- normalizePath(options_main[["--output-dir"]], mustWork = FALSE)
library_candidates <- c(options_main[["--library"]], file.path(script_dir, "R_library"),
  "/Users/lucie.kretzler/Documents/ChatGPT/Mein Computer/M1_Projekte/park/work/20261206_Baseline_CONSORT/R_library")
if (nzchar(options_main[["--library"]]) && !dir.exists(options_main[["--library"]])) stop("Requested R library does not exist.")
.libPaths(c(library_candidates[nzchar(library_candidates) & dir.exists(library_candidates)], .libPaths()))
required_packages <- c("nlme", "lme4", "lmerTest", "emmeans", "jsonlite", "sandwich", "gtsummary", "gt", "tidyselect", "ggplot2")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop(paste("Missing R packages:", paste(missing_packages, collapse = ", ")))
required_inputs <- file.path(input_dir, c("analysis_long.csv", "source_List3.csv", "tregs_input.csv"))
if (!all(file.exists(required_inputs))) stop("One or more required input CSV files are missing.")
result_dir <- file.path(project_root, "02_Analysis", "results", "clinical_immune")
validation_dir <- file.path(project_root, "02_Analysis", "validation", "clinical_immune")
model_dir <- file.path(project_root, "02_Analysis", "private_models")
for (directory in c(result_dir, validation_dir, model_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
run_log <- file.path(validation_dir, "run_log.txt")
writeLines(character(), run_log)
log_msg <- function(msg) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", msg)
  cat(line, "\n")
  cat(line, "\n", file = run_log, append = TRUE)
}
log_msg("GFREEPARK main manuscript analysis started")
si_path <- file.path(result_dir, "sessionInfo.txt")
writeLines(capture.output(print(sessionInfo())), si_path)
run_warnings <- character()
withCallingHandlers({

module <- "clinical_models.R"

# BEGIN CLINICAL_MODELS
# clinical_models.R - GFREEPARK clinical endpoints
# Sourced by GFREEPARK_submission_analysis.R; uses shared path objects:
#   input_dir, result_dir, validation_dir, model_dir
# Leaves: d (clean data frame), mm (fitted MMRM list), moca_lmm (MoCA LMM list)

library(nlme)
library(lme4)
library(lmerTest)
library(emmeans)
library(jsonlite)

# --- 1. Data loading ----------------------------------------------------------
raw <- read.csv(file.path(input_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 285, ncol(raw) == 131)

# Filter eligible longitudinal rows
d <- raw[raw$longitudinal_eligible == 1, , drop = FALSE]
stopifnot(nrow(d) == 284)
stopifnot(length(unique(d$record_id)) == 57)
stopifnot(!anyDuplicated(d[, c("record_id", "visit")]))

# Allocation check
n_gfd     <- length(unique(d$record_id[d$diet == 1]))
n_control <- length(unique(d$record_id[d$diet == 0]))
stopifnot(n_gfd == 30, n_control == 27)

# Invariant allocation: each participant in exactly one group
alloc_tab <- table(d$record_id, d$diet)
stopifnot(all(rowSums(alloc_tab > 0) == 1), ncol(alloc_tab) == 2)

# Excluded row diagnostic (private only)
excluded <- raw[raw$longitudinal_eligible != 1, ]
log_msg(paste0("Excluded 1 row (source_excel_row = ", excluded$source_excel_row, ")"))

# --- 2. Source List3 join -----------------------------------------------------
l3 <- read.csv(file.path(input_dir, "source_List3.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(l3) == 286)

# A key must identify exactly one source record before joining.
stopifnot(!anyDuplicated(l3[, c("record_id", "event")]))

l3_sel <- l3[, c("record_id", "event", "beck_scale", "pd_medication",
                 "anam_new_disease", "anam_new_pd_problem", "gastro_problem")]

# Merge
d$bdi              <- NA_real_
d$ledd_list3       <- NA_real_
d$new_disease_flag <- NA_real_
d$new_pd_problem_flag <- NA_real_
d$gi_problem_flag  <- NA_real_

# Match by record_id and event
match_idx <- match(paste(d$record_id, d$event), paste(l3_sel$record_id, l3_sel$event))
stopifnot(!anyNA(match_idx))
d$bdi               <- l3_sel$beck_scale[match_idx]
d$ledd_list3        <- l3_sel$pd_medication[match_idx]
d$new_disease_flag  <- l3_sel$anam_new_disease[match_idx]
d$new_pd_problem_flag <- l3_sel$anam_new_pd_problem[match_idx]
d$gi_problem_flag   <- l3_sel$gastro_problem[match_idx]

# Source consistency: ledd and mdsupdrs_iii must agree where both present
both_ledd <- !is.na(d$ledd) & !is.na(d$ledd_list3)
if (any(both_ledd)) {
  stopifnot(all(abs(d$ledd[both_ledd] - d$ledd_list3[both_ledd]) < 1e-6))
}
both_up3 <- !is.na(d$mdsupdrs_iii) & !is.na(l3$mdsupdrs_iii[match_idx])
if (any(both_up3)) {
  stopifnot(all(abs(d$mdsupdrs_iii[both_up3] - l3$mdsupdrs_iii[match_idx][both_up3]) < 1e-6))
}
stopifnot(all(both_ledd), all(both_up3), !anyNA(d$bdi))
log_msg("Source List3 consistency checks passed.")

# --- 3. Derived outcomes ------------------------------------------------------
# MDS-UPDRS total (Parts I-IV), preserving NA
d$updrs_total <- d$mdsupdrs_i + d$mdsupdrs_ii + d$mdsupdrs_iii + d$mdsupdrs_iv
d$updrs_i_iii <- d$mdsupdrs_i + d$mdsupdrs_ii + d$mdsupdrs_iii

# PDQ-39 Summary Index
pdq_items <- c(10, 6, 6, 4, 3, 4, 3, 3)
pdq_dom   <- as.matrix(d[, paste0("pdq39_", 1:8)])
# Verify no domain exceeds maximum
stopifnot(!anyNA(pdq_dom), all(pdq_dom >= 0),
          all(sweep(pdq_dom, 2, 4 * pdq_items, "<=")))
dom_pct <- sweep(pdq_dom, 2, 4 * pdq_items, "/") * 100
d$pdq39_si <- rowMeans(dom_pct)
# Verify raw sum matches domain sum
both_pdq <- !is.na(d$pdq39_raw_sum) & !is.na(rowSums(pdq_dom, na.rm = FALSE))
if (any(both_pdq)) {
  stopifnot(isTRUE(all.equal(rowSums(pdq_dom)[both_pdq], d$pdq39_raw_sum[both_pdq], check.attributes = FALSE)))
}

# PSQI global
d$psqi_global <- d$psqi_1 + d$psqi_2 + d$psqi_3 + d$psqi_4 + d$psqi_5 + d$psqi_6 + d$psqi_7
stopifnot(all(d$psqi_global <= 21 | is.na(d$psqi_global)))
stopifnot(all(d$pdq39_si >= 0 & d$pdq39_si <= 100 | is.na(d$pdq39_si)))

# Factors
d$group  <- factor(d$diet, levels = c(0, 1), labels = c("Control", "GFD"))
d$id     <- d$record_id
d$visitf <- factor(d$visit, levels = c(1, 2, 4, 5, 6),
                   labels = c("0", "1.5", "6", "9", "12"))
d$month  <- c(`0` = 0, `1.5` = 1.5, `6` = 6, `9` = 9, `12` = 12)[as.character(d$visitf)]

# --- 4. Endpoint catalogue ----------------------------------------------------
ep <- data.frame(
  var   = c("updrs_total", "moca", "pdq39_si", "scopa_aut_skore", "psqi_global",
            "bdi", "prefer_chuze_rychlost", "mdsupdrs_i", "mdsupdrs_ii",
            "mdsupdrs_iii", "mdsupdrs_iv", "tug_cas", "rychla_chuze_rychlost",
            "fes_score", "ledd", "pdq39_raw_sum"),
  label = c("MDS-UPDRS total (I-IV)", "MoCA", "PDQ-39 summary index",
            "SCOPA-AUT", "PSQI global", "BDI", "Gait speed preferred (m/s)",
            "MDS-UPDRS Part I", "MDS-UPDRS Part II", "MDS-UPDRS Part III",
            "MDS-UPDRS Part IV", "Timed Up and Go (s)", "Gait speed fast (m/s)",
            "FES-I", "LEDD (mg)", "PDQ-39 raw sum"),
  family = c("primary", rep("key_secondary", 6), rep("other_secondary", 7), "medication", "sensitivity"),
  stringsAsFactors = FALSE
)

ep <- rbind(ep, data.frame(var = "updrs_i_iii", label = "MDS-UPDRS Parts I to III",
                           family = "sensitivity"))

# --- 5. MMRM fitting ----------------------------------------------------------
post_visits <- c(2, 4, 5, 6)
cov_structures <- c("UN", "HCS", "HAR1", "CS")

# Each endpoint has a recorded seed for the approximate GLS degrees of freedom.
endpoint_seed <- function(v) {
  20261124L + match(v, c(ep$var, "moca_lmm", "moca_mmr"), nomatch = 100L)
}
model_attempts <- list()

fit_gls_struct <- function(form, w, struct) {
  args <- list(
    model = form, data = w, method = "REML", na.action = na.omit,
    control = glsControl(maxIter = 200, msMaxIter = 200, opt = "optim")
  )
  if (struct == "UN") {
    args$correlation <- corSymm(form = ~ vi | id)
    args$weights     <- varIdent(form = ~ 1 | visitf)
  } else if (struct == "HCS") {
    args$correlation <- corCompSymm(form = ~ vi | id)
    args$weights     <- varIdent(form = ~ 1 | visitf)
  } else if (struct == "HAR1") {
    args$correlation <- corCAR1(form = ~ month | id)
    args$weights     <- varIdent(form = ~ 1 | visitf)
  } else if (struct == "CS") {
    args$correlation <- corCompSymm(form = ~ vi | id)
  }
  do.call(gls, args)
}

mmrm_data <- function(v) {
  base <- d[d$visit == 1, c("id", v)]
  names(base)[2] <- "y0"
  post <- d[d$visit %in% post_visits, c("id", "group", "visit", "visitf", "month", v)]
  names(post)[names(post) == v] <- "y"
  post$y0 <- base$y0[match(post$id, base$id)]
  post <- post[!is.na(post$y) & !is.na(post$y0), , drop = FALSE]
  post$vi <- match(post$visit, post_visits)
  post$visitf <- factor(post$month, levels = c(1.5, 6, 9, 12))
  post <- post[order(post$id, post$visit), , drop = FALSE]
  stopifnot(nrow(post) > 0, !anyNA(post$visitf))
  post
}

mmrm_fit <- function(v) {
  w <- mmrm_data(v)
  form <- y ~ y0 * visitf + group * visitf
  for (s in cov_structures) {
    warns <- character()
    failure <- ""
    f <- tryCatch(withCallingHandlers(fit_gls_struct(form, w, s),
      warning = function(cnd) {
        warns <<- c(warns, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }), error = function(cnd) {
        failure <<- conditionMessage(cnd)
        NULL
      })
    if (!is.null(f) && any(!is.finite(coef(f)))) {
      failure <- "Nonfinite fitted coefficients"
      f <- NULL
    }
    model_attempts[[length(model_attempts) + 1L]] <<- data.frame(
      endpoint = v, covariance = s, success = !is.null(f),
      warnings = paste(warns, collapse = " | "), error = failure)
    if (length(warns)) log_msg(paste(v, s, paste(warns, collapse = " | ")))
    if (!is.null(f)) {
      return(list(fit = f, struct = s, data = w, form = form, var = v))
    }
    log_msg(paste("Covariance fit failed", v, s, failure))
  }
  stop("No covariance structure converged for endpoint ", v)
}

# --- 6. MMRM contrasts --------------------------------------------------------
mmrm_contrasts <- function(m) {
  v <- m$var
  set.seed(endpoint_seed(v))
  em <- emmeans(m$fit, ~ group | visitf, data = m$data, mode = "appx-satterthwaite")
  ct <- as.data.frame(summary(contrast(em, list("GFD - Control" = c(-1, 1))), infer = TRUE))
  adj_means <- as.data.frame(summary(em, infer = TRUE))
  joint <- as.data.frame(test(contrast(em, list("GFD - Control" = c(-1, 1))),
                              by = NULL, joint = TRUE))
  stopifnot(nrow(joint) == 1)
  list(visit = ct, adj_means = adj_means,
       joint_p = joint$p.value, joint_F = joint$F.ratio, joint_df = joint$df2)
}

# --- 7. Fit all MMRMs ---------------------------------------------------------
mm <- list()
mm_rows  <- list()
vis_rows <- list()
means_rows <- list()

for (v in ep$var) {
  m <- mmrm_fit(v)
  cc <- mmrm_contrasts(m)
  m$contrasts <- cc
  mm[[v]] <- m
  # Month 12 row (visitf level "12")
  v12 <- cc$visit[cc$visit$visitf == "12", , drop = FALSE]
  mm_rows[[v]] <- data.frame(
    var = v, structure = m$struct,
    n_id = length(unique(m$data$id)), n_obs = nrow(m$data),
    est12 = v12$estimate, lower12 = v12$lower.CL, upper12 = v12$upper.CL,
    p12 = v12$p.value, df12 = v12$df,
    joint_F = cc$joint_F, joint_p = cc$joint_p, joint_df = cc$joint_df,
    stringsAsFactors = FALSE
  )
  vis_rows[[v]] <- data.frame(
    var = v, month = as.numeric(as.character(cc$visit$visitf)),
    visit = post_visits[match(as.character(cc$visit$visitf), c("1.5", "6", "9", "12"))],
    estimate = cc$visit$estimate, lower = cc$visit$lower.CL,
    upper = cc$visit$upper.CL, p = cc$visit$p.value, df = cc$visit$df,
    stringsAsFactors = FALSE
  )
  means_rows[[v]] <- data.frame(
    var = v, group = cc$adj_means$group,
    month = as.numeric(as.character(cc$adj_means$visitf)),
    visit = post_visits[match(as.character(cc$adj_means$visitf), c("1.5", "6", "9", "12"))],
    emmean = cc$adj_means$emmean, lower = cc$adj_means$lower.CL,
    upper = cc$adj_means$upper.CL, df = cc$adj_means$df,
    stringsAsFactors = FALSE
  )
  log_msg(paste0("MMRM ", v, ": est12 = ", round(v12$estimate, 4),
                 ", p = ", round(v12$p.value, 4)))
}

mmres <- do.call(rbind, mm_rows)
vis_all <- do.call(rbind, vis_rows)
means_all <- do.call(rbind, means_rows)

# --- 8. MoCA LMM (principal MoCA analysis) ------------------------------------
# All five visits
d_moca <- d[!is.na(d$moca), , drop = FALSE]
d_moca$visitf <- factor(d_moca$visit, levels = c(1, 2, 4, 5, 6),
                          labels = c("0", "1.5", "6", "9", "12"))
set.seed(42)
moca_lmm5 <- lmer(moca ~ group * visitf + (1 | id), data = d_moca,
                  REML = TRUE, control = lmerControl(optimizer = "bobyqa"))
moca_anova5 <- anova(moca_lmm5, type = 3, ddf = "Satterthwaite")
moca_inter5 <- moca_anova5["group:visitf", ]
moca_omnibus_F  <- moca_inter5[["F value"]]
moca_omnibus_p  <- moca_inter5[["Pr(>F)"]]
moca_omnibus_dfn <- moca_inter5[["NumDF"]]
moca_omnibus_dfd <- moca_inter5[["DenDF"]]
log_msg(paste0("MoCA LMM 5-visit: F(", round(moca_omnibus_dfn, 2), ", ",
               round(moca_omnibus_dfd, 2), ") = ", round(moca_omnibus_F, 4),
               ", p = ", round(moca_omnibus_p, 6)))

# A contrast of group differences estimates the difference in changes.
em_moca <- emmeans(moca_lmm5, ~ group * visitf, lmer.df = "satterthwaite")
grid_moca <- as.data.frame(em_moca)
w_dic <- with(grid_moca,
  as.numeric(group == "GFD" & visitf == "12") -
  as.numeric(group == "Control" & visitf == "12") -
  as.numeric(group == "GFD" & visitf == "0") +
  as.numeric(group == "Control" & visitf == "0"))
ct_moca12 <- as.data.frame(summary(contrast(em_moca,
  list("Difference in changes at month 12" = w_dic), adjust = "none"), infer = TRUE))
moca_lmm_est <- ct_moca12$estimate
moca_lmm_lo <- ct_moca12$lower.CL
moca_lmm_hi <- ct_moca12$upper.CL
moca_lmm_p <- ct_moca12$p.value
moca_lmm_df <- ct_moca12$df
log_msg(paste("MoCA difference in changes at month12", moca_lmm_est, "p", moca_lmm_p))

# Three-visit sensitivity (visits 1, 2, 6)
d_moca3 <- d[d$visit %in% c(1, 2, 6) & !is.na(d$moca), , drop = FALSE]
d_moca3$visitf3 <- factor(d_moca3$visit, levels = c(1, 2, 6),
                           labels = c("0", "1.5", "12"))
set.seed(43)
moca_lmm3 <- lmer(moca ~ group * visitf3 + (1 | id), data = d_moca3,
                  REML = TRUE, control = lmerControl(optimizer = "bobyqa"))
moca_anova3 <- anova(moca_lmm3, type = 3, ddf = "Satterthwaite")
moca_inter3 <- moca_anova3["group:visitf3", ]
moca_3v_F  <- moca_inter3[["F value"]]
moca_3v_p  <- moca_inter3[["Pr(>F)"]]
moca_3v_dfn <- moca_inter3[["NumDF"]]
moca_3v_dfd <- moca_inter3[["DenDF"]]
log_msg(paste0("MoCA LMM 3-visit: F(", round(moca_3v_dfn, 2), ", ",
               round(moca_3v_dfd, 2), ") = ", round(moca_3v_F, 4),
               ", p = ", round(moca_3v_p, 6)))

# Reuse the endpoint contrasts from the original grid and seed.
mm_moca <- mm[["moca"]]
ct_moca_mmr12 <- mm_moca$contrasts$visit[
  mm_moca$contrasts$visit$visitf == "12", , drop = FALSE]
moca_mmr_est <- ct_moca_mmr12$estimate
moca_mmr_p <- ct_moca_mmr12$p.value
moca_mmr_lo <- ct_moca_mmr12$lower.CL
moca_mmr_hi <- ct_moca_mmr12$upper.CL
log_msg(paste("MoCA baseline adjusted month12 sensitivity", moca_mmr_est, "p", moca_mmr_p))

# --- 9. Multiplicity ----------------------------------------------------------
# Primary: no adjustment
mmres$p12_adj <- mmres$p12
mmres$adjustment <- "none (primary)"

# Key secondary (6): Holm
key_vars <- c("moca", "pdq39_si", "scopa_aut_skore", "psqi_global", "bdi", "prefer_chuze_rychlost")
key_idx  <- mmres$var %in% key_vars
mmres$p12_adj[key_idx]  <- p.adjust(mmres$p12[key_idx], method = "holm")
mmres$adjustment[key_idx] <- "Holm (6 key secondary)"

# Other secondary (7): BH
other_vars <- c("mdsupdrs_i", "mdsupdrs_ii", "mdsupdrs_iii", "mdsupdrs_iv",
                "tug_cas", "rychla_chuze_rychlost", "fes_score")
other_idx  <- mmres$var %in% other_vars
mmres$p12_adj[other_idx]  <- p.adjust(mmres$p12[other_idx], method = "BH")
mmres$adjustment[other_idx] <- "Benjamini-Hochberg (7 other secondary)"

# Sensitivity: no formal adjustment
sens_idx <- mmres$var %in% c("ledd", "pdq39_raw_sum", "updrs_i_iii")
mmres$p12_adj[sens_idx]  <- mmres$p12[sens_idx]
mmres$adjustment[sens_idx] <- "none (sensitivity/exploratory)"

# Post hoc family: MoCA omnibus + 5 non-MoCA key secondary MMRM month 12
posthoc_p <- c(moca_omnibus_p,
               mmres$p12[match(key_vars[-1], mmres$var)])
posthoc_labels <- c("MoCA omnibus (LMM)",
                    paste0(key_vars[-1], " MMRM month 12"))
posthoc_adj <- p.adjust(posthoc_p, method = "holm")
posthoc_tab <- data.frame(
  test = posthoc_labels, p = posthoc_p, p_adj = posthoc_adj,
  stringsAsFactors = FALSE
)
log_msg("Post hoc family (Holm, 6 tests) computed.")

# --- 10. Observed summaries ---------------------------------------------------
# Per group and visit: mean, SD, n
obs_sum <- function(v) {
  out <- list()
  for (g in c("Control", "GFD")) {
    for (vl in c(1, 2, 4, 5, 6)) {
      sub <- d[[v]][d$group == g & d$visit == vl]
      out[[paste0(g, "_", vl)]] <- data.frame(
        var = v, group = g, visit = vl,
        n = sum(!is.na(sub)), mean = mean(sub, na.rm = TRUE),
        sd = if (sum(!is.na(sub)) > 1) sd(sub, na.rm = TRUE) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}
obs_all <- do.call(rbind, lapply(ep$var, obs_sum))

# Baseline summaries retain the number of observations for every characteristic.
base <- d[d$visit == 1, , drop = FALSE]
base_vars <- c("age", "disease_duration_years", "educ_yeae", "height", "weight_kg",
               "bmi_con", "ledd", "updrs_total", "moca", "pdq39_si", "scopa_aut_skore",
               "psqi_global", "bdi", "prefer_chuze_rychlost", "tug_cas")
base_labels <- c("Age (years)", "Disease duration (years)", "Education (years)",
                 "Height (cm)", "Weight (kg)", "Body mass index (kg/m2)",
                 "LEDD (mg per day)", "MDS-UPDRS total", "MoCA", "PDQ-39 summary index",
                 "SCOPA-AUT", "PSQI", "Beck Depression Inventory", "Preferred gait speed (m/s)",
                 "Timed Up and Go (s)")
base_numeric <- do.call(rbind, lapply(seq_along(base_vars), function(i) {
  do.call(rbind, lapply(levels(d$group), function(g) {
    z <- base[[base_vars[i]]][base$group == g]
    data.frame(variable = base_vars[i], characteristic = base_labels[i], group = g,
               n = sum(!is.na(z)), mean = mean(z, na.rm = TRUE), sd = sd(z, na.rm = TRUE))
  }))
}))
fmt_ms <- function(v, g) {
  row <- base_numeric[base_numeric$variable == v & base_numeric$group == g, ]
  digits <- if (v %in% c("prefer_chuze_rychlost", "tug_cas")) 2 else 1
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), row$mean, row$sd)
}
base_tab_disp <- data.frame(Characteristic = c("Participants", base_labels),
  Control = c(as.character(n_control), vapply(base_vars, fmt_ms, "", g = "Control")),
  GFD = c(as.character(n_gfd), vapply(base_vars, fmt_ms, "", g = "GFD")))
write.csv(base_numeric, file.path(result_dir, "baseline_numeric.csv"), row.names = FALSE)

# --- 11. Clinical events (recorded, not adjudicated) --------------------------
fu <- d[d$visit != 1, , drop = FALSE]
ev_ids <- unique(fu[, c("id", "group")])
ev <- data.frame(id = ev_ids$id, group = ev_ids$group,
                 any_new_condition   = 0, any_pd_worsening = 0, any_gi = 0,
                 stringsAsFactors = FALSE)
for (i in seq_len(nrow(ev))) {
  sub <- fu[fu$id == ev$id[i], , drop = FALSE]
  ev$any_new_condition[i]  <- as.integer(any(sub$new_disease_flag == 1, na.rm = TRUE))
  ev$any_pd_worsening[i]   <- as.integer(any(sub$new_pd_problem_flag == 1, na.rm = TRUE))
  ev$any_gi[i]             <- as.integer(any(sub$gi_problem_flag == 1, na.rm = TRUE))
}
ev_sum <- data.frame(
  group = c("Control", "GFD"),
  n = c(sum(ev$group == "Control"), sum(ev$group == "GFD")),
  new_condition = c(sum(ev$any_new_condition[ev$group == "Control"]),
                    sum(ev$any_new_condition[ev$group == "GFD"])),
  pd_worsening  = c(sum(ev$any_pd_worsening[ev$group == "Control"]),
                    sum(ev$any_pd_worsening[ev$group == "GFD"])),
  gi_complaint  = c(sum(ev$any_gi[ev$group == "Control"]),
                    sum(ev$any_gi[ev$group == "GFD"])),
  stringsAsFactors = FALSE
)
ev_p <- sapply(c("any_new_condition", "any_pd_worsening", "any_gi"),
               function(v) fisher.test(table(ev$group, ev[[v]]))$p.value)
ev_sum$p_new_condition <- ev_p[1]
ev_sum$p_pd_worsening  <- ev_p[2]
ev_sum$p_gi            <- ev_p[3]
event_detail <- do.call(rbind, lapply(c("Control", "GFD"), function(g) {
  z <- fu[fu$group == g, ]
  do.call(rbind, lapply(c("new_disease_flag", "new_pd_problem_flag", "gi_problem_flag"), function(v) {
    chunks <- split(z[[v]], z$id)
    observed <- vapply(chunks, function(x) any(!is.na(x)), TRUE)
    positive <- vapply(chunks, function(x) any(x == 1, na.rm = TRUE), TRUE)
    data.frame(group = g, event = v, participants_with_data = sum(observed),
      participants_with_recorded_event = sum(positive), available_followup_rows = nrow(z),
      observed_flags = sum(!is.na(z[[v]])), missing_flags = sum(is.na(z[[v]])))
  }))
}))
stopifnot(all(event_detail$participants_with_data == rep(c(n_control, n_gfd), each = 3)))
write.csv(event_detail, file.path(result_dir, "clinical_event_denominators.csv"), row.names = FALSE)

# --- 12. Missingness summary --------------------------------------------------
miss_tab <- data.frame(
  var = ep$var,
  n_missing = sapply(ep$var, function(v) sum(is.na(d[[v]]))),
  n_total = nrow(d),
  pct_missing = round(100 * sapply(ep$var, function(v) sum(is.na(d[[v]]))) / nrow(d), 1),
  stringsAsFactors = FALSE
)

# Ceiling counts refer to distinct people within each visit, not pooled visits.
moca_ceiling <- do.call(rbind, lapply(levels(d$group), function(g) {
  do.call(rbind, lapply(c(1, 2, 4, 5, 6), function(v) {
    z <- d$moca[d$group == g & d$visit == v]
    data.frame(group = g, visit = v, n_ceiling_30 = sum(z == 30, na.rm = TRUE),
               n_total = sum(!is.na(z)))
  }))
}))

# LEDD change per group
ledd_base <- d$ledd[d$visit == 1]
ledd_12   <- d$ledd[d$visit == 6]
ledd_id   <- d$id[d$visit == 1]
ledd_12_id <- d$id[d$visit == 6]
ledd_grp  <- d$group[d$visit == 1]
ledd_change <- data.frame(
  id = ledd_id, group = ledd_grp, base = ledd_base,
  end = ledd_12[match(ledd_id, ledd_12_id)],
  stringsAsFactors = FALSE
)
ledd_change$change <- ledd_change$end - ledd_change$base
ledd_sum <- data.frame(
  group = c("Control", "GFD"),
  n = c(sum(ledd_change$group == "Control" & !is.na(ledd_change$change)),
        sum(ledd_change$group == "GFD" & !is.na(ledd_change$change))),
  mean_change = c(mean(ledd_change$change[ledd_change$group == "Control"], na.rm = TRUE),
                  mean(ledd_change$change[ledd_change$group == "GFD"], na.rm = TRUE)),
  stringsAsFactors = FALSE
)

# --- 13. Validation -----------------------------------------------------------
val <- list()
val$n_rows        <- nrow(d)
val$n_participants <- length(unique(d$record_id))
val$n_gfd         <- n_gfd
val$n_control     <- n_control
val$alloc_ok      <- TRUE
val$updrs_total_na_v6_gfd <- sum(is.na(d$updrs_total[d$visit == 6 & d$group == "GFD"]))
val$updrs_total_na_v6_ctl <- sum(is.na(d$updrs_total[d$visit == 6 & d$group == "Control"]))
val$pdq_raw_sum_match <- isTRUE(all.equal(rowSums(pdq_dom)[both_pdq],
                                           d$pdq39_raw_sum[both_pdq],
                                           check.attributes = FALSE))
val$moca_na_total <- sum(is.na(d$moca))
val$moca_ceiling_n <- sum(d$moca == 30, na.rm = TRUE)

# Check fixed effect rank, random effect singularity and optimiser messages.
X_moca <- lme4::getME(moca_lmm5, "X")
val$moca_rank <- qr(X_moca)$rank
val$moca_ncol <- ncol(X_moca)
val$moca_full_rank <- val$moca_rank == val$moca_ncol
val$moca_singular <- lme4::isSingular(moca_lmm5)
val$moca_convergence_messages <- moca_lmm5@optinfo$conv$lme4$messages
val$moca3_singular <- lme4::isSingular(moca_lmm3)
val$moca3_convergence_messages <- moca_lmm3@optinfo$conv$lme4$messages
# Build a direct design contrast independently of emmeans grid ordering.
nd <- data.frame(group = factor(c("GFD", "Control", "GFD", "Control"), levels = levels(d$group)),
                 visitf = factor(c("12", "12", "0", "0"), levels = levels(d_moca$visitf)))
Xm <- model.matrix(~ group * visitf, nd)
L <- drop(c(1, -1, -1, 1) %*% Xm)
dic_12_direct <- sum(L * lme4::fixef(moca_lmm5))
dic_12_direct_se <- sqrt(drop(L %*% as.matrix(vcov(moca_lmm5)) %*% L))
val$moca_lmm_dic12_emmeans <- moca_lmm_est
val$moca_lmm_dic12_direct <- dic_12_direct
val$moca_lmm_dic12_diff <- abs(moca_lmm_est - dic_12_direct)
val$moca_lmm_dic12_se_difference <- abs(ct_moca12$SE - dic_12_direct_se)
stopifnot(val$moca_full_rank, !val$moca_singular, !val$moca3_singular,
          is.null(val$moca_convergence_messages), is.null(val$moca3_convergence_messages),
          val$moca_lmm_dic12_diff < 1e-10, val$moca_lmm_dic12_se_difference < 1e-8,
          val$updrs_total_na_v6_gfd == 2, val$updrs_total_na_v6_ctl == 0)

# MMRM month 12 vs ANCOVA comparison for primary (complete case)
mm_primary <- mm[["updrs_total"]]
w_ancova <- mm_primary$data[mm_primary$data$visit == 6, , drop = FALSE]
if (nrow(w_ancova) > 10) {
  ancova_fit <- lm(y ~ y0 + group, data = w_ancova)
  ancova_coef <- coef(ancova_fit)["groupGFD"]
  ancova_se   <- summary(ancova_fit)$coefficients["groupGFD", 2]
  ancova_p    <- summary(ancova_fit)$coefficients["groupGFD", 4]
  val$ancova_est <- ancova_coef
  val$ancova_p   <- ancova_p
  val$mmrm_est   <- mmres$est12[mmres$var == "updrs_total"]
  val$mmrm_p     <- mmres$p12[mmres$var == "updrs_total"]
  val$mmrm_vs_ancova_diff <- abs(val$mmrm_est - val$ancova_est)
}

# Retain all assertions and model attempts, including warning text.
val$all_assertions_passed <- TRUE
writeLines(toJSON(val, auto_unbox = TRUE, pretty = TRUE, digits = NA),
           file.path(validation_dir, "clinical_validation.json"))
write.csv(do.call(rbind, model_attempts), file.path(validation_dir, "model_attempts.csv"), row.names = FALSE)
write.csv(data.frame(endpoint = ep$var, seed = vapply(ep$var, endpoint_seed, 1L),
                     df_method = "emmeans appx-satterthwaite"),
          file.path(result_dir, "mmrm_seeds.csv"), row.names = FALSE)
log_msg("Clinical numerical validation passed.")

# --- 14. Save results ---------------------------------------------------------
# Raw numeric results
write.csv(mmres, file.path(result_dir, "mmrm_results.csv"), row.names = FALSE)
write.csv(vis_all, file.path(result_dir, "mmrm_visit_contrasts.csv"), row.names = FALSE)
write.csv(means_all, file.path(result_dir, "mmrm_adj_means.csv"), row.names = FALSE)
write.csv(obs_all, file.path(result_dir, "observed_summary.csv"), row.names = FALSE)
write.csv(miss_tab, file.path(result_dir, "missingness.csv"), row.names = FALSE)
write.csv(moca_ceiling, file.path(result_dir, "moca_ceiling.csv"), row.names = FALSE)
write.csv(ledd_sum, file.path(result_dir, "ledd_change.csv"), row.names = FALSE)
write.csv(ev_sum, file.path(result_dir, "clinical_events.csv"), row.names = FALSE)
write.csv(posthoc_tab, file.path(result_dir, "posthoc_family.csv"), row.names = FALSE)

# MoCA LMM results
moca_lmm_tab <- data.frame(
  model = c("5-visit LMM omnibus", "5-visit LMM month 12 DIC",
            "3-visit LMM omnibus", "MMRM month 12 (sensitivity)"),
  estimate = c(NA, moca_lmm_est, NA, moca_mmr_est),
  lower = c(NA, moca_lmm_lo, NA, moca_mmr_lo),
  upper = c(NA, moca_lmm_hi, NA, moca_mmr_hi),
  F = c(moca_omnibus_F, NA, moca_3v_F, NA),
  dfn = c(moca_omnibus_dfn, NA, moca_3v_dfn, NA),
  dfd = c(moca_omnibus_dfd, moca_lmm_df, moca_3v_dfd, ct_moca_mmr12$df),
  p = c(moca_omnibus_p, moca_lmm_p, moca_3v_p, moca_mmr_p),
  stringsAsFactors = FALSE
)
write.csv(moca_lmm_tab, file.path(result_dir, "moca_lmm_results.csv"), row.names = FALSE)

# --- 15. Publication tables ---------------------------------------------------
# Table 1: baseline characteristics (3 columns max: Characteristic, Control, GFD)
write.csv(base_tab_disp, file.path(result_dir, "publication_table1.csv"), row.names = FALSE)

# Clinical results table (6 columns max)
pub_rows <- list()
# Primary
r <- mmres[mmres$var == "updrs_total", ]
pub_rows[[1]] <- data.frame(
  Outcome = "MDS-UPDRS total (I-IV)",
  Analysis = "MMRM month 12 (primary)",
  Estimate = round(r$est12, 4),
  CI95 = paste0("[", round(r$lower12, 3), ", ", round(r$upper12, 3), "]"),
  Pvalue = round(r$p12, 4),
  AdjPvalue = round(r$p12_adj, 4),
  stringsAsFactors = FALSE
)
# Key secondary MMRM month 12
for (v in key_vars) {
  r <- mmres[mmres$var == v, ]
  pub_rows[[length(pub_rows) + 1]] <- data.frame(
    Outcome = ep$label[ep$var == v],
    Analysis = "MMRM month 12 (key secondary)",
    Estimate = round(r$est12, 4),
    CI95 = paste0("[", round(r$lower12, 3), ", ", round(r$upper12, 3), "]"),
    Pvalue = round(r$p12, 4),
    AdjPvalue = round(r$p12_adj, 4),
    stringsAsFactors = FALSE
  )
}
# MoCA omnibus (no scalar estimate)
pub_rows[[length(pub_rows) + 1]] <- data.frame(
  Outcome = "MoCA",
  Analysis = "LMM omnibus interaction (exploratory)",
  Estimate = NA, CI95 = NA,
  Pvalue = round(moca_omnibus_p, 4),
  AdjPvalue = round(posthoc_adj[1], 4),
  stringsAsFactors = FALSE
)
# MoCA month 12 DIC (separate row)
pub_rows[[length(pub_rows) + 1]] <- data.frame(
  Outcome = "MoCA",
  Analysis = "LMM month 12 diff-in-changes (nominal)",
  Estimate = round(moca_lmm_est, 4),
  CI95 = paste0("[", round(moca_lmm_lo, 3), ", ", round(moca_lmm_hi, 3), "]"),
  Pvalue = round(moca_lmm_p, 4),
  AdjPvalue = NA,
  stringsAsFactors = FALSE
)
# Other secondary
for (v in other_vars) {
  r <- mmres[mmres$var == v, ]
  pub_rows[[length(pub_rows) + 1]] <- data.frame(
    Outcome = ep$label[ep$var == v],
    Analysis = "MMRM month 12 (other secondary)",
    Estimate = round(r$est12, 4),
    CI95 = paste0("[", round(r$lower12, 3), ", ", round(r$upper12, 3), "]"),
    Pvalue = round(r$p12, 4),
    AdjPvalue = round(r$p12_adj, 4),
    stringsAsFactors = FALSE
  )
}
pub_results <- do.call(rbind, pub_rows)
write.csv(pub_results, file.path(result_dir, "publication_clinical_results.csv"), row.names = FALSE)

# --- 16. Key results JSON -----------------------------------------------------
r <- mmres[mmres$var == "updrs_total", , drop = FALSE]
key_json <- list(
  primary = list(
    endpoint = "updrs_total",
    estimate = as.numeric(r$est12),
    ci_lower = as.numeric(r$lower12),
    ci_upper = as.numeric(r$upper12),
    p = as.numeric(r$p12),
    df = as.numeric(r$df12)
  ),
  moca_lmm_omnibus = list(
    F = as.numeric(moca_omnibus_F), dfn = as.numeric(moca_omnibus_dfn),
    dfd = as.numeric(moca_omnibus_dfd), p = as.numeric(moca_omnibus_p)
  ),
  moca_lmm_dic12 = list(
    estimate = as.numeric(moca_lmm_est), lower = as.numeric(moca_lmm_lo),
    upper = as.numeric(moca_lmm_hi), p = as.numeric(moca_lmm_p),
    df = as.numeric(moca_lmm_df)
  ),
  moca_3visit = list(
    F = as.numeric(moca_3v_F), dfn = as.numeric(moca_3v_dfn),
    dfd = as.numeric(moca_3v_dfd), p = as.numeric(moca_3v_p)
  ),
  moca_mmr_m12_sensitivity = list(
    estimate = as.numeric(moca_mmr_est), lower = as.numeric(moca_mmr_lo),
    upper = as.numeric(moca_mmr_hi), df = as.numeric(ct_moca_mmr12$df), p = as.numeric(moca_mmr_p)
  ),
  posthoc_family = posthoc_tab,
  n_participants = length(unique(d$id)), n_gfd = n_gfd, n_control = n_control,
  note = "Estimates are model-based; see CSVs for full detail."
)
writeLines(toJSON(key_json, pretty = TRUE, auto_unbox = TRUE, digits = NA),
           file.path(result_dir, "clinical_key_results.json"))

# --- 17. Save fitted objects (private) ----------------------------------------
for (v in ep$var) {
  saveRDS(mm[[v]], file.path(model_dir, paste0("mmrm_", v, ".rds")))
}
saveRDS(moca_lmm5, file.path(model_dir, "moca_lmm_5visit.rds"))
saveRDS(moca_lmm3, file.path(model_dir, "moca_lmm_3visit.rds"))

# Residuals (private)
resid_tab <- do.call(rbind, lapply(ep$var, function(v) {
  m <- mm[[v]]
  data.frame(var = v, id = m$data$id, visit = m$data$visit,
             residual = residuals(m$fit), stringsAsFactors = FALSE)
}))
write.csv(resid_tab, file.path(model_dir, "mmrm_residuals.csv"), row.names = FALSE)

log_msg("Clinical models complete. All outputs saved.")

# 18. Explicit sample sizes and publication hypotheses
mmres$n_control <- vapply(ep$var, function(v) length(unique(mm[[v]]$data$id[mm[[v]]$data$group == "Control"])), 1L)
mmres$n_gfd <- vapply(ep$var, function(v) length(unique(mm[[v]]$data$id[mm[[v]]$data$group == "GFD"])), 1L)
mmres$n12_control <- vapply(ep$var, function(v) sum(mm[[v]]$data$group == "Control" & mm[[v]]$data$visit == 6), 1L)
mmres$n12_gfd <- vapply(ep$var, function(v) sum(mm[[v]]$data$group == "GFD" & mm[[v]]$data$visit == 6), 1L)
mmres$df_method <- "emmeans approximate Satterthwaite"
mmres$family <- ep$family[match(mmres$var, ep$var)]
write.csv(mmres, file.path(result_dir, "mmrm_results.csv"), row.names = FALSE)
moca_lmm_tab$n_participants <- c(length(unique(d_moca$id)), length(unique(d_moca$id)),
                                  length(unique(d_moca3$id)), length(unique(mm_moca$data$id)))
moca_lmm_tab$n_observations <- c(nrow(d_moca), nrow(d_moca), nrow(d_moca3), nrow(mm_moca$data))
write.csv(moca_lmm_tab, file.path(result_dir, "moca_lmm_results.csv"), row.names = FALSE)
write.csv(data.frame(model = c("MoCA five visits", "MoCA three visits"),
  random_intercept_variance = c(as.numeric(VarCorr(moca_lmm5)$id), as.numeric(VarCorr(moca_lmm3)$id)),
  residual_variance = c(sigma(moca_lmm5)^2, sigma(moca_lmm3)^2),
  singular = c(isSingular(moca_lmm5), isSingular(moca_lmm3))),
  file.path(result_dir, "moca_variance_components.csv"), row.names = FALSE)

# The main table shows one explicitly post hoc secondary correction family.
# The previous six MMRM tests remain separately available in mmrm_results.csv.
main_pub <- pub_results[c(1, 8, 9, 2, 3:7), ]
main_pub$Analysis <- c("Adjusted month 12 primary contrast", "Five visit interaction",
  "Month 12 difference in changes", "Baseline adjusted sensitivity", rep("Adjusted month 12", 5))
main_pub$AdjPvalue <- c(NA, posthoc_adj[1], NA, NA, posthoc_adj[-1])
main_pub$AdjPvalue <- ifelse(is.na(main_pub$AdjPvalue), "", sprintf("%.3f", main_pub$AdjPvalue))
main_pub$Estimate <- ifelse(is.na(main_pub$Estimate), "", sprintf("%.2f", as.numeric(main_pub$Estimate)))
main_pub$CI95[is.na(main_pub$CI95)] <- ""
main_pub$Pvalue <- sprintf("%.4f", as.numeric(main_pub$Pvalue))
names(main_pub) <- c("Outcome", "Analysis", "Estimate", "95% CI", "P value", "Holm P value")
write.csv(main_pub, file.path(result_dir, "publication_main_results.csv"), row.names = FALSE, na = "")
write.csv(data.frame(input = c("analysis_long.csv", "source_List3.csv", "tregs_input.csv"),
  md5 = unname(tools::md5sum(file.path(input_dir, c("analysis_long.csv", "source_List3.csv", "tregs_input.csv"))))),
  file.path(validation_dir, "run_input_checksums.csv"), row.names = FALSE)

# --- 19. Additional publication summaries -------------------------------------
# The stage summary does not resolve differences from screening eligibility.
hy_rows <- vapply(c("Control", "GFD"), function(g) {
  z <- d$stupnice_hy[d$visit == 1 & d$group == g]
  stopifnot(!anyNA(z))
  sprintf("%.1f (%.1f to %.1f)", median(z), quantile(z, .25), quantile(z, .75))
}, "")
base_tab_disp <- rbind(base_tab_disp[1:3, ],
  data.frame(Characteristic = "Hoehn and Yahr stage, median (IQR)",
             Control = hy_rows[["Control"]], GFD = hy_rows[["GFD"]]),
  base_tab_disp[4:nrow(base_tab_disp), ])
write.csv(base_tab_disp, file.path(result_dir, "publication_table1.csv"), row.names = FALSE)

observed_publication <- function(variables) {
  out <- lapply(variables, function(v) {
    do.call(rbind, lapply(c("Control", "GFD"), function(g) {
      z <- obs_all[obs_all$var == v & obs_all$group == g, ]
      z <- z[match(c(1, 2, 4, 5, 6), z$visit), ]
      digits <- if (grepl("rychlost", v) || v == "tug_cas") 2 else 1
      cells <- sprintf(paste0("%.", digits, "f (%.", digits, "f)\nn = %d"), z$mean, z$sd, z$n)
      data.frame(Outcome = paste(ep$label[ep$var == v], g, sep = "\n"),
        Baseline = cells[1], Month1.5 = cells[2], Month6 = cells[3], Month9 = cells[4], Month12 = cells[5],
        check.names = FALSE)
    }))
  })
  do.call(rbind, out)
}
write.csv(observed_publication(c("updrs_total", key_vars)),
          file.path(result_dir, "publication_observed_key.csv"), row.names = FALSE)
write.csv(observed_publication(setdiff(ep$var, c("updrs_total", key_vars))),
          file.path(result_dir, "publication_observed_other.csv"), row.names = FALSE)

r <- mmres[match(other_vars, mmres$var), ]
other_display <- data.frame(Outcome = ep$label[match(r$var, ep$var)],
  N12 = paste(r$n12_control, r$n12_gfd, sep = " / "),
  Estimate = sprintf("%.3f", r$est12), CI95 = sprintf("%.3f to %.3f", r$lower12, r$upper12),
  Pvalue = sprintf("%.4f", r$p12), BH7 = sprintf("%.4f", r$p12_adj))
write.csv(other_display, file.path(result_dir, "publication_other_secondary.csv"), row.names = FALSE)

r <- mmres[match(key_vars, mmres$var), ]
mmrm_sensitivity_display <- data.frame(Outcome = ep$label[match(r$var, ep$var)],
  Estimate = sprintf("%.3f", r$est12), CI95 = sprintf("%.3f to %.3f", r$lower12, r$upper12),
  Pvalue = sprintf("%.4f", r$p12), Holm6 = sprintf("%.4f", r$p12_adj))
write.csv(mmrm_sensitivity_display, file.path(result_dir, "publication_sensitivity_family.csv"), row.names = FALSE)

anc_ci <- confint(ancova_fit, "groupGFD")
write.csv(data.frame(endpoint = "updrs_total", model = "Complete case month12 ANCOVA",
  n = nobs(ancova_fit), estimate = unname(coef(ancova_fit)["groupGFD"]),
  lower = anc_ci[1], upper = anc_ci[2], df = df.residual(ancova_fit),
  p = summary(ancova_fit)$coefficients["groupGFD", "Pr(>|t|)"]),
  file.path(result_dir, "sensitivity_primary_ancova.csv"), row.names = FALSE)
log_msg("Publication summaries completed")
# END CLINICAL_MODELS

module <- "immune_models.R"

# BEGIN IMMUNE_MODELS
# immune_models.R — Treg immune analysis for GFREEPARK
# Sourced after clinical_models.R; uses project_root, input_dir, result_dir, model_dir, d, log_msg

log_msg("Starting immune models module")

# ── 1. Load and validate Treg input ──────────────────────────────────────────
tregs <- read.csv(file.path(input_dir, "tregs_input.csv"))
tregs$group <- factor(ifelse(tregs$group == "STD", "Control", tregs$group),
                      levels = c("Control", "GFD"))
tregs$record_id <- toupper(tregs$record_id)
stopifnot(nrow(tregs) == 57, !anyDuplicated(tregs$record_id),
          all(complete.cases(tregs)),
          all(tregs$baseline > 0), all(tregs$month12 > 0),
          all(tregs$baseline < 100), all(tregs$month12 < 100))

# Verify both clinical visits before matching values by participant ID.
d_base <- d[d$visit == 1, , drop = FALSE]
d_end <- d[d$visit == 6, , drop = FALSE]
d_base$id <- toupper(d_base$id)
d_end$id <- toupper(d_end$id)
stopifnot(!anyDuplicated(d_base$id), !anyDuplicated(d_end$id),
          setequal(tregs$record_id, d_base$id),
          setequal(tregs$record_id, d_end$id))
d_base <- d_base[match(tregs$record_id, d_base$id), , drop = FALSE]
d_end <- d_end[match(tregs$record_id, d_end$id), , drop = FALSE]
stopifnot(all(d_base$group == tregs$group), all(d_end$group == tregs$group))

# ── 2. Derived variables ─────────────────────────────────────────────────────
tregs$log_base   <- log(tregs$baseline)
tregs$log_end    <- log(tregs$month12)
tregs$log_change <- tregs$log_end - tregs$log_base
tregs$raw_change <- tregs$month12 - tregs$baseline
tregs$logit_base <- qlogis(tregs$baseline / 100)
tregs$logit_end  <- qlogis(tregs$month12 / 100)

# ── 3. Helper functions ──────────────────────────────────────────────────────
hc3_vcov <- function(model) {
  x  <- model.matrix(model)
  br <- solve(crossprod(x))
  se <- residuals(model) / (1 - hatvalues(model))
  br %*% crossprod(x, x * se^2) %*% br
}

extract_coeff <- function(model, term, model_name, robust = FALSE, exponential = FALSE) {
  v  <- if (robust) hc3_vcov(model) else vcov(model)
  est <- unname(coef(model)[term])
  s   <- sqrt(v[term, term])
  df  <- df.residual(model)
  ci  <- est + c(-1, 1) * qt(0.975, df) * s
  data.frame(model = model_name, n = nobs(model), term = term,
             estimate = est, se = s, df = df,
             lower = ci[1], upper = ci[2],
             p = 2 * pt(-abs(est / s), df),
             exp_estimate = if (exponential) exp(est) else NA_real_,
             exp_lower    = if (exponential) exp(ci[1]) else NA_real_,
             exp_upper    = if (exponential) exp(ci[2]) else NA_real_)
}

welch_test <- function(x, g, name) {
  fit <- t.test(x[g == "GFD"], x[g == "Control"])
  data.frame(model = name,
             estimate = unname(diff(rev(fit$estimate))),
             lower = fit$conf.int[1], upper = fit$conf.int[2],
             df = unname(fit$parameter), p = fit$p.value)
}

# ── 4. Descriptive statistics ────────────────────────────────────────────────
descriptive <- do.call(rbind, lapply(levels(tregs$group), function(g) {
  dd <- tregs[tregs$group == g, ]
  do.call(rbind, lapply(c("baseline", "month12", "raw_change", "log_change"), function(v) {
    x <- dd[[v]]
    data.frame(group = g, variable = v, n = length(x),
               mean = mean(x), sd = sd(x), median = median(x),
               q25 = unname(quantile(x, 0.25)), q75 = unname(quantile(x, 0.75)),
               min = min(x), max = max(x))
  }))
}))
write.csv(descriptive, file.path(result_dir, "tregs_descriptive.csv"), row.names = FALSE)

# ── 5. Main ANCOVA (log scale, no group-by-baseline interaction) ────────────
log_model   <- lm(log_end   ~ log_base   + group, data = tregs)
raw_model   <- lm(month12   ~ baseline   + group, data = tregs)
logit_model <- lm(logit_end ~ logit_base + group, data = tregs)

estimates <- rbind(
  extract_coeff(log_model,   "groupGFD", "log_ANCOVA",          exponential = TRUE),
  extract_coeff(log_model,   "groupGFD", "log_ANCOVA_HC3",      robust = TRUE, exponential = TRUE),
  extract_coeff(raw_model,   "groupGFD", "raw_ANCOVA"),
  extract_coeff(raw_model,   "groupGFD", "raw_ANCOVA_HC3",      robust = TRUE),
  extract_coeff(logit_model, "groupGFD", "logit_ANCOVA",        exponential = TRUE),
  extract_coeff(logit_model, "groupGFD", "logit_ANCOVA_HC3",    robust = TRUE, exponential = TRUE)
)
write.csv(estimates, file.path(result_dir, "tregs_ancova.csv"), row.names = FALSE)

# ── 6. Paired difference (equivalent to time × group interaction) ───────────
log_change_model  <- lm(log_change  ~ group, data = tregs)
raw_change_model  <- lm(raw_change  ~ group, data = tregs)

interaction <- rbind(
  extract_coeff(log_change_model,  "groupGFD", "log_change_paired",      exponential = TRUE),
  extract_coeff(raw_change_model,  "groupGFD", "raw_change_paired"),
  extract_coeff(log_change_model,  "groupGFD", "log_change_paired_HC3",  robust = TRUE, exponential = TRUE)
)
write.csv(interaction, file.path(result_dir, "tregs_interaction.csv"), row.names = FALSE)

write.csv(rbind(
  welch_test(tregs$log_change,  tregs$group, "log_change_Welch"),
  welch_test(tregs$raw_change,  tregs$group, "raw_change_Welch")
), file.path(result_dir, "tregs_welch.csv"), row.names = FALSE)

# ── 7. Repeated-measures ANOVA verification ─────────────────────────────────
long_rm <- rbind(
  data.frame(id = tregs$record_id, group = tregs$group, visit = "V1", y = tregs$log_base),
  data.frame(id = tregs$record_id, group = tregs$group, visit = "V6", y = tregs$log_end)
)
long_rm$visit <- factor(long_rm$visit)
matched_aov  <- aov(y ~ group * visit + Error(id / visit), data = long_rm)
matched_p    <- summary(matched_aov)[[2]][[1]]["group:visit", "Pr(>F)"]
paired_p     <- interaction$p[1]
rm_check_ok  <- isTRUE(all.equal(matched_p, paired_p, tolerance = 1e-10))
log_msg(sprintf("RM ANOVA check: group:visit p=%.10f, paired log-change p=%.10f, equal=%s",
                matched_p, paired_p, rm_check_ok))
stopifnot(rm_check_ok)

capture.output(summary(matched_aov), file = file.path(model_dir, "repeated_measures_ANOVA.txt"))
unmatched_lm <- lm(y ~ group * visit, data = long_rm)
capture.output(anova(unmatched_lm), file = file.path(model_dir, "unmatched_ANOVA_diagnostic.txt"))

# ── 8. Stratified bootstrap CI ───────────────────────────────────────────────
boot_seed <- 20240101
set.seed(boot_seed)
n_boot <- 5000
grp_idx <- split(seq_len(nrow(tregs)), tregs$group)
boot_est <- replicate(n_boot, {
  ix <- unlist(lapply(grp_idx, function(z) sample(z, length(z), replace = TRUE)))
  unname(coef(lm(log_end ~ log_base + group, data = tregs[ix, ]))["groupGFD"])
})
stopifnot(all(is.finite(boot_est)))
boot_ci <- data.frame(
  replicates = n_boot, seed = boot_seed,
  point_estimate = exp(unname(coef(log_model)["groupGFD"])),
  ci_lower = exp(unname(quantile(boot_est, 0.025))),
  ci_upper = exp(unname(quantile(boot_est, 0.975)))
)
write.csv(boot_ci, file.path(result_dir, "tregs_bootstrap.csv"), row.names = FALSE)

# ── 9. Influence diagnostics (private: individual; public: aggregate) ───────
influence <- do.call(rbind, lapply(seq_len(nrow(tregs)), function(i) {
  fit_loo <- lm(log_end ~ log_base + group, data = tregs[-i, ])
  x <- extract_coeff(fit_loo, "groupGFD", "log_ANCOVA_LOO", robust = TRUE, exponential = TRUE)
  x$omitted_index <- i
  x
}))
influence$record_id <- tregs$record_id
write.csv(influence, file.path(model_dir, "tregs_influence_private.csv"), row.names = FALSE)

influence_pub <- data.frame(
  n_observations   = nrow(tregs),
  max_cooks_d      = max(cooks.distance(log_model)),
  max_abs_dffits   = max(abs(dffits(log_model))),
  loo_gmr_min      = min(influence$exp_estimate),
  loo_gmr_max      = max(influence$exp_estimate),
  loo_ci_lower_min = min(influence$exp_lower),
  loo_ci_upper_max = max(influence$exp_upper)
)
write.csv(influence_pub, file.path(result_dir, "tregs_influence_summary.csv"), row.names = FALSE)

# ── 10. Model diagnostics ────────────────────────────────────────────────────
diag_tbl <- data.frame(
  model = c("log_ANCOVA", "raw_ANCOVA", "logit_ANCOVA"),
  shapiro_p = sapply(list(log_model, raw_model, logit_model),
                     function(m) shapiro.test(residuals(m))$p.value),
  max_cooks = sapply(list(log_model, raw_model, logit_model),
                     function(m) max(cooks.distance(m))),
  max_leverage = sapply(list(log_model, raw_model, logit_model),
                        function(m) max(hatvalues(m)))
)
write.csv(diag_tbl, file.path(result_dir, "model_diagnostics.csv"), row.names = FALSE)

corr_grp <- data.frame(
  group = levels(tregs$group),
  log_baseline_followup_r = sapply(levels(tregs$group), function(g)
    with(tregs[tregs$group == g, ], cor(log_base, log_end)))
)
write.csv(corr_grp, file.path(result_dir, "tregs_correlation.csv"), row.names = FALSE)

# ── 11. Clinical associations with Treg change ──────────────────────────────
association_models <- list()
assoc_list <- lapply(c("moca", "mdsupdrs_iii", "pdq39_si"), function(v) {
  assoc_data <- data.frame(group = tregs$group, log_base = tregs$log_base,
                          log_change = tregs$log_change,
                          outcome_base = d_base[[v]], outcome_end = d_end[[v]])
  stopifnot(all(complete.cases(assoc_data)), nrow(assoc_data) == 57)
  fit_a <- lm(outcome_end ~ outcome_base + group + log_base + log_change,
              data = assoc_data)
  stopifnot(fit_a$rank == ncol(model.matrix(fit_a)))
  association_models[[v]] <<- fit_a
  extract_coeff(fit_a, "log_change", v, robust = TRUE)
})
association <- do.call(rbind, assoc_list)
association$estimate_per_doubling <- association$estimate * log(2)
association$lower_per_doubling    <- association$lower * log(2)
association$upper_per_doubling    <- association$upper * log(2)
association$p_BH3 <- p.adjust(association$p, method = "BH")
write.csv(association, file.path(result_dir, "tregs_clinical_associations.csv"), row.names = FALSE)

# ── 12. Merge into key_results.json ─────────────────────────────────────────
clinical_key <- jsonlite::fromJSON(file.path(result_dir, "clinical_key_results.json"))

immune_key <- list(
  exploratory_treg_gmr = list(
    estimate = unname(estimates$exp_estimate[1]),
    ci_lower = unname(estimates$exp_lower[1]),
    ci_upper = unname(estimates$exp_upper[1]),
    p_conventional = unname(estimates$p[1]),
    p_hc3 = unname(estimates$p[2]),
    model = "log(month12) ~ log(baseline) + group",
    n_participants = 57, n_control = 27, n_gfd = 30,
    df = df.residual(log_model), adjustment = "Unadjusted exploratory"
  ),
  paired_log_change = list(
    ratio_of_geometric_changes = unname(interaction$exp_estimate[1]),
    log_difference = unname(interaction$estimate[1]),
    ci_lower = unname(interaction$exp_lower[1]),
    ci_upper = unname(interaction$exp_upper[1]),
    p = unname(interaction$p[1]),
    df = unname(interaction$df[1])
  ),
  bootstrap_ci = list(
    lower = unname(boot_ci$ci_lower[1]),
    upper = unname(boot_ci$ci_upper[1]),
    replicates = n_boot,
    seed = boot_seed
  ),
  clinical_associations = list(
    moca = list(est_per_doubling = unname(association$estimate_per_doubling[1]),
                p = unname(association$p[1]), p_BH3 = unname(association$p_BH3[1])),
    mdsupdrs_iii = list(est_per_doubling = unname(association$estimate_per_doubling[2]),
                        p = unname(association$p[2]), p_BH3 = unname(association$p_BH3[2])),
    pdq39_si = list(est_per_doubling = unname(association$estimate_per_doubling[3]),
                    p = unname(association$p[3]), p_BH3 = unname(association$p_BH3[3]))
  ),
  rm_anova_verification = list(passed = rm_check_ok,
                               matched_p = matched_p, paired_p = paired_p)
)

key_results <- list(clinical = clinical_key, immune = immune_key)
writeLines(jsonlite::toJSON(key_results, auto_unbox = TRUE, digits = NA, pretty = TRUE),
           file.path(result_dir, "key_results.json"))

# Keep individual diagnostics and fitted models within the private directory.
immune_models <- list(log_ANCOVA = log_model, raw_ANCOVA = raw_model,
                     logit_ANCOVA = logit_model, log_change = log_change_model,
                     raw_change = raw_change_model, associations = association_models)
saveRDS(immune_models, file.path(model_dir, "immune_models.rds"))
write.csv(data.frame(record_id = tregs$record_id, fitted = fitted(log_model),
                    residual = residuals(log_model), cooks_d = cooks.distance(log_model),
                    leverage = hatvalues(log_model)),
          file.path(model_dir, "tregs_residuals_private.csv"), row.names = FALSE)

# Check the HC3 implementation against the installed sandwich implementation.
hc3_max_difference <- max(abs(hc3_vcov(log_model) - sandwich::vcovHC(log_model, type = "HC3")))
stopifnot(hc3_max_difference < 1e-10,
          all(vapply(immune_models[1:5], function(f) f$rank == ncol(model.matrix(f)), TRUE)))
validation <- list(n_participants = nrow(tregs), n_control = sum(tregs$group == "Control"),
  n_gfd = sum(tregs$group == "GFD"), paired_ids_and_allocation_match = TRUE,
  rm_anova_equivalence = rm_check_ok, hc3_max_difference = hc3_max_difference,
  all_bootstrap_finite = all(is.finite(boot_est)), n_bootstrap = n_boot,
  bootstrap_seed = boot_seed, all_assertions_passed = TRUE)
writeLines(jsonlite::toJSON(validation, auto_unbox = TRUE, digits = NA, pretty = TRUE),
           file.path(validation_dir, "immune_validation.json"))

# Label every displayed effect on its actual measurement scale.
effect_type <- c("Geometric mean ratio", "Geometric mean ratio",
                 "Percentage point difference", "Percentage point difference",
                 "Odds ratio of measured proportion", "Odds ratio of measured proportion")
pub_est <- ifelse(is.na(estimates$exp_estimate), estimates$estimate, estimates$exp_estimate)
pub_lo <- ifelse(is.na(estimates$exp_lower), estimates$lower, estimates$exp_lower)
pub_hi <- ifelse(is.na(estimates$exp_upper), estimates$upper, estimates$exp_upper)
publication_immune <- data.frame(Analysis = estimates$model, Effect = effect_type,
  Estimate = sprintf("%.3f", pub_est), CI95 = sprintf("%.3f to %.3f", pub_lo, pub_hi),
  Pvalue = sprintf("%.4f", estimates$p), Adjustment = "Unadjusted exploratory")
write.csv(publication_immune, file.path(result_dir, "publication_immune_results.csv"), row.names = FALSE)
publication_association <- data.frame(Outcome = c("MoCA", "MDS-UPDRS Part III", "PDQ-39 summary index"),
  N = association$n, Estimate = sprintf("%.3f", association$estimate_per_doubling),
  CI95 = sprintf("%.3f to %.3f", association$lower_per_doubling, association$upper_per_doubling),
  Pvalue = sprintf("%.4f", association$p), BH3 = sprintf("%.4f", association$p_BH3))
write.csv(publication_association, file.path(result_dir, "publication_immune_associations.csv"), row.names = FALSE)
log_msg("Immune models module complete")
# END IMMUNE_MODELS

module <- "make_figures.R"

# BEGIN MAKE_FIGURES
# Publication figures derived from the executed clinical and immune models.
# The original Qwen module is retained in the private work folder.
log_msg("Starting figure generation")
fig_dir <- file.path(project_root, "03_Figures")
dir.create(fig_dir, showWarnings = FALSE)
cols <- c(Control = "#0072B2", GFD = "#D55E00")
shapes <- c(Control = 16, GFD = 17)
months <- c(0, 1.5, 6, 9, 12)

# Render the same drawing to vector PDF and 300 dpi PNG.
render_figure <- function(name, draw, width, height) {
  for (extension in c("pdf", "png")) {
    output <- file.path(fig_dir, paste0(name, ".", extension))
    if (extension == "pdf") pdf(output, width = width, height = height,
                                family = "Helvetica", useDingbats = FALSE)
    else png(output, width = width, height = height, units = "in", res = 300,
             type = if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo", bg = "white")
    par(font.main = 1, font.lab = 1)
    tryCatch(draw(), finally = dev.off())
    stopifnot(file.exists(output), file.info(output)$size > 1000)
  }
  log_msg(paste("Saved figure", name))
}

# Reuse the verified aggregate counts and do not count missing outcomes.
trajectory_data <- function(endpoint) {
  x <- obs_all[obs_all$var == endpoint, , drop = FALSE]
  x$month <- months[match(x$visit, c(1, 2, 4, 5, 6))]
  x$half_ci <- qt(.975, x$n - 1) * x$sd / sqrt(x$n)
  x$lower <- x$mean - x$half_ci
  x$upper <- x$mean + x$half_ci
  x <- x[order(x$group, x$month), ]
  stopifnot(nrow(x) == 10, all(is.finite(x$lower)), all(x$n > 1))
  x
}
obs_updrs <- trajectory_data("updrs_total")
obs_moca <- trajectory_data("moca")

plot_trajectory <- function(x, title, ylab, ylim) {
  stopifnot(all(x$lower >= ylim[1]), all(x$upper <= ylim[2]))
  par(mar = c(7.0, 4.5, 3.0, 1.1), mgp = c(2.7, .8, 0), las = 1)
  plot(NA, xlim = c(-.5, 12.5), ylim = ylim, xlab = "", ylab = ylab,
       main = title, xaxt = "n", bty = "l", cex.main = 1.05)
  axis(1, at = months, labels = months)
  mtext("Month", 1, line = 2.0)
  abline(h = axTicks(2), col = "#EAEAEA", lwd = .6)
  for (g in names(cols)) {
    z <- x[x$group == g, ]
    lines(z$month, z$mean, col = cols[g], lwd = 1.5)
    arrows(z$month, z$lower, z$month, z$upper, angle = 90,
           code = 3, length = .04, col = cols[g], lwd = 1.2)
    points(z$month, z$mean, pch = shapes[g], col = cols[g], cex = .9)
    mtext(z$n, side = 1, at = z$month,
          line = if (g == "Control") 3.7 else 4.9, col = cols[g], cex = .7)
  }
  mtext("Number observed  Control / GFD", 1, line = 5.9, cex = .65)
  legend("bottomright", names(cols), col = cols, pch = shapes, lty = 1,
         bty = "n", cex = .82)
}

draw_clinical <- function() {
  par(mfrow = c(1, 2), oma = c(0, 0, 1, 0))
  plot_trajectory(obs_updrs, "a  MDS-UPDRS total", "Points", c(0, 60))
  plot_trajectory(obs_moca, "b  MoCA", "Points", c(20, 30))
  mtext("Observed means and pointwise 95% confidence intervals", 3,
        outer = TRUE, line = -.1, cex = .8)
}
render_figure("Figure1_clinical_trajectories", draw_clinical, 10, 5.4)

# Each point pairs two measurements from the same participant.
# The effect panel compares three uncertainty estimates for the same log ANCOVA.
draw_immune <- function() {
  par(mfrow = c(1, 2), oma = c(0, 0, .8, 0), mgp = c(2.7, .8, 0), las = 1)
  par(mar = c(4.6, 4.6, 3.0, 1.1))
  plot(NA, xlim = c(0, 8), ylim = c(0, 8), asp = 1,
       xlab = "FOXP3+ at baseline (%)", ylab = "FOXP3+ at month 12 (%)",
       main = "a  Paired measurements", bty = "l", cex.main = 1.05)
  abline(0, 1, lty = 2, col = "#999999")
  for (g in names(cols)) {
    z <- tregs[tregs$group == g, ]
    points(z$baseline, z$month12, col = cols[g], pch = shapes[g], cex = .85)
  }
  legend("topleft", c("Control (n = 27)", "GFD (n = 30)"),
         col = cols, pch = shapes, bty = "n", cex = .78)
  par(mar = c(4.6, 6.2, 3.0, 1.1))
  main_est <- estimates[estimates$model == "log_ANCOVA", ]
  robust_est <- estimates[estimates$model == "log_ANCOVA_HC3", ]
  lower <- c(main_est$exp_lower, robust_est$exp_lower, boot_ci$ci_lower)
  upper <- c(main_est$exp_upper, robust_est$exp_upper, boot_ci$ci_upper)
  ratio <- rep(main_est$exp_estimate, 3)
  plot(NA, xlim = c(.8, 2.15), ylim = c(.3, 3.8), log = "x", xaxt = "n", yaxt = "n",
       xlab = "Geometric mean ratio (GFD / Control)", ylab = "",
       main = "b  Adjusted month 12 contrast", bty = "n", cex.main = 1.05)
  axis(1, at = c(.8, 1, 1.25, 1.5, 2), labels = c("0.8", "1", "1.25", "1.5", "2"))
  axis(2, at = 3:1, labels = c("Conventional", "HC3", "Bootstrap"), tick = FALSE, cex.axis = .8)
  abline(v = 1, col = "#999999", lty = 2)
  segments(lower, 3:1, upper, 3:1, lwd = 1.6)
  segments(lower, 3:1 - .08, lower, 3:1 + .08, lwd = 1.3)
  segments(upper, 3:1 - .08, upper, 3:1 + .08, lwd = 1.3)
  points(ratio, 3:1, pch = 15, cex = 1.0)
  text(rep(1.45, 3), 3:1 + .28,
       sprintf("%.2f (%.2f to %.2f)", ratio, lower, upper), cex = .72)
  mtext("FOXP3+ cells among CD3+CD4+ cells", 3, outer = TRUE, line = -.1, cex = .8)
}
render_figure("Figure2_treg_immune", draw_immune, 10, 4.9)

# No row names, patient identifiers or automatic point labels are drawn.
draw_diagnostics <- function() {
  par(mfrow = c(3, 2), mar = c(4.2, 4.3, 2.8, 1.0), mgp = c(2.6, .7, 0), las = 1)
  fits <- list(
    list(name = "MDS-UPDRS MMRM", x = fitted(mm[["updrs_total"]]$fit),
         r = residuals(mm[["updrs_total"]]$fit, type = "normalized")),
    list(name = "MoCA random intercept model", x = fitted(moca_lmm5),
         r = residuals(moca_lmm5) / sigma(moca_lmm5)),
    list(name = "FOXP3 log ANCOVA", x = fitted(log_model), r = rstandard(log_model)))
  for (i in seq_along(fits)) {
    z <- fits[[i]]
    plot(z$x, z$r, xlab = "Fitted value", ylab = "Scaled residual",
         main = paste(letters[2*i-1], z$name), pch = 16,
         col = adjustcolor("#0072B2", alpha.f = .55), cex = .65, cex.main = .85)
    abline(h = 0, lty = 2, col = "#777777")
    qqnorm(z$r, main = paste(letters[2*i], z$name), xlab = "Normal quantile",
           ylab = "Scaled residual", pch = 16, col = "#0072B2", cex = .65, cex.main = .85)
    qqline(z$r, col = "#777777")
  }
}
render_figure("Supplement1_residual_diagnostics", draw_diagnostics, 8.5, 10)

fig_meta <- list(
  list(filename = "Figure1_clinical_trajectories", title = "Observed clinical trajectories",
       sample_sizes = list(updrs_total = obs_updrs[, c("group", "month", "n")],
                           moca = obs_moca[, c("group", "month", "n")]),
       caption = paste("a MDS-UPDRS total Parts I to IV. b MoCA. Points show observed group means",
         "and bars show pointwise 95% t confidence intervals. The number observed appears beneath each visit",
         "in blue for Control and orange for GFD. The displayed MoCA range is 20 to 30 points",
         "within the instrument range of 0 to 30. All intervals are shown without clipping.",
         "These summaries describe observed scores and do not show adjusted treatment contrasts.")),
  list(filename = "Figure2_treg_immune", title = "FOXP3 percentages and adjusted group contrast",
       sample_sizes = list(Control = 27, GFD = 30),
       caption = paste("a Each point pairs baseline and month 12 percentages for one participant.",
         "The dashed diagonal indicates an unchanged percentage. The parent population is CD3+CD4+ cells.",
         "b Adjusted geometric mean ratio for GFD compared with Control from the regression of log month 12",
         "percentage on log baseline percentage and group. Bars show 95% confidence intervals using",
         "conventional and HC3 standard errors with 54 degrees of freedom, and a stratified percentile",
         "bootstrap with 5000 resamples. The ratio axis is logarithmic. The dashed vertical line indicates",
         "a ratio of one. All comparisons are exploratory.")),
  list(filename = "Supplement1_residual_diagnostics", title = "Model residual diagnostics",
       sample_sizes = list(primary_observations = nrow(mm[["updrs_total"]]$data),
                           moca_observations = nobs(moca_lmm5), immune_participants = nrow(tregs)),
       caption = paste("Residual and normal quantile plots for the primary MMRM, the MoCA random intercept",
         "model and the log ANCOVA for FOXP3 percentages. The MMRM uses normalised residuals, the MoCA",
         "model uses conditional residuals divided by the residual standard deviation, and the ANCOVA",
         "uses internally standardised residuals. These plots assess distributional assumptions without",
         "excluding influential observations.")))
writeLines(jsonlite::toJSON(fig_meta, auto_unbox = TRUE, digits = NA, pretty = TRUE),
           file.path(fig_dir, "figure_metadata.json"))
log_msg("Figure generation complete")
# END MAKE_FIGURES

}, warning = function(w) {
  msg <- paste(module, conditionMessage(w))
  run_warnings <<- c(run_warnings, msg)
  log_msg(paste("Warning", msg))
})
writeLines(run_warnings, file.path(validation_dir, "run_warnings.txt"))
writeLines(capture.output(print(sessionInfo())), si_path)

# Baseline table and flow use separate result paths to preserve both summaries.
out_dir <- file.path(project_root, "02_Analysis", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# BEGIN TABLE_GTSUMMARY
build_baseline_table <- function(baseline, output_dir, sections, labels) {
  stopifnot(is.data.frame(baseline), is.character(output_dir), is.list(sections),
            is.list(labels), is.factor(baseline$group),
            identical(levels(baseline$group), c("Control", "GFD")),
            !anyNA(baseline$group), all(table(baseline$group) > 0L))
  variables <- unlist(sections, use.names = FALSE)
  stopifnot(length(variables) > 0L, !anyDuplicated(variables),
            all(variables %in% names(baseline)),
            all(variables %in% names(labels)),
            all(vapply(baseline[variables], is.numeric, logical(1))))
  has_missing <- anyNA(baseline[variables])

  # Match quantile(type = 7) in baseline_numeric.csv. gtsummary uses type 2
  # for {p25} and {p75}. This formula environment contains no participant data.
  stat_env <- new.env(parent = asNamespace("stats"))
  evalq({
    q1_type7 <- function(x) unname(stats::quantile(x, 0.25, na.rm = TRUE, type = 7))
    q3_type7 <- function(x) unname(stats::quantile(x, 0.75, na.rm = TRUE, type = 7))
  }, envir = stat_env)
  count_format <- gtsummary::label_style_number(
    digits = 0, big.mark = ",", decimal.mark = "."
  )

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  tbls <- lapply(names(sections), function(sec) {
    vars <- sections[[sec]]
    dec <- ifelse(vars %in% c("prefer_chuze_rychlost", "tug_cas", "foxp3_baseline"), 2, 1)
    stat <- lapply(vars, function(v) {
      value <- if (v == "stupnice_hy") "{median} [{q1_type7}, {q3_type7}]" else "{mean} ± {sd}"
      stats::as.formula(call("~", as.name(v), value), env = stat_env)
    })
    digits <- setNames(lapply(dec, function(d) {
      list(gtsummary::label_style_number(digits = d, big.mark = ",", decimal.mark = "."),
           N_nonmiss = count_format, N_miss = count_format)
    }), vars)
    gtsummary::tbl_summary(baseline, by = "group", include = tidyselect::all_of(vars),
      type = setNames(as.list(rep("continuous", length(vars))), vars),
      label = labels[vars], statistic = stat, digits = digits,
      missing = "ifany", missing_text = "Available / missing, n",
      missing_stat = "{N_nonmiss} / {N_miss}") |>
      gtsummary::add_overall(last = FALSE)
  })
  names(tbls) <- names(sections)
  stacked <- gtsummary::tbl_stack(tbls, group_header = names(sections))
  note <- paste(
    "Values are mean ± SD, except Hoehn and Yahr stage, reported as median [Q1, Q3].",
    if (has_missing) paste(
      "Summaries use available observations.",
      "Available and missing counts are shown for characteristics with missing values."
    ) else "All reported characteristics have complete data.",
    "SD, standard deviation. Q1 and Q3, first and third quartiles.",
    "LEDD, levodopa equivalent daily dose.",
    "MDS-UPDRS, Movement Disorder Society Unified Parkinson’s Disease Rating Scale (total of Parts I to IV).",
    "MoCA, Montreal Cognitive Assessment. PDQ-39, Parkinson’s Disease Questionnaire (39 items).",
    "SCOPA-AUT, Scales for Outcomes in Parkinson’s Disease (Autonomic Dysfunction).",
    "PSQI, Pittsburgh Sleep Quality Index. FOXP3, forkhead box P3. CD, cluster of differentiation.",
    "Participant sex was omitted due to unresolved conflicting records."
  )
  stacked <- stacked |>
    gtsummary::modify_header(label = "Characteristic", stat_0 = "Total, N = {N}",
      stat_1 = "Control, n = {n}", stat_2 = "Gluten-free diet, n = {n}") |>
    gtsummary::remove_footnote_header(columns = gtsummary::all_stat_cols()) |>
    gtsummary::modify_source_note(note, text_interpret = "none")
  d <- stacked$table_body
  d <- d[, c("groupname_col", "variable", "row_type", "label",
             "stat_0", "stat_1", "stat_2")]
  utils::write.csv(d, file.path(output_dir, "table1_baseline_gtsummary.csv"), row.names = FALSE)
  # Store the aggregate display object without nested participant level input data.
  aggregate_table <- stacked
  aggregate_table$tbls <- NULL
  aggregate_table$inputs <- NULL
  saveRDS(aggregate_table, file.path(output_dir, "table1_baseline_gtsummary.rds"))
  # Keep the same note available to manuscript exporters that use the CSV.
  writeLines(note, file.path(output_dir, "table1_baseline_gtsummary_note.txt"), useBytes = TRUE)
  gtsummary::as_gt(stacked) |>
    gt::cols_width(label ~ gt::pct(46), tidyselect::starts_with("stat_") ~ gt::pct(18)) |>
    gt::tab_options(table.font.names = "Arial", table.font.size = "10pt",
                    table.width = gt::px(900),
                    row_group.font.weight = "normal", row_group.background.color = "#EDEDED",
                    source_notes.font.size = "9pt") |>
    gt::as_raw_html() |>
    writeLines(file.path(output_dir, "table1_baseline_gtsummary.html"))
  invisible(stacked)
}
# END TABLE_GTSUMMARY

# BEGIN FLOW_RENDERER
render_flow <- function(boxes, segments, output_dir) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = segments,
                          ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          color = "#333333", linewidth = 0.45) +
    ggplot2::geom_rect(data = boxes,
                       ggplot2::aes(xmin = x - w / 2, xmax = x + w / 2,
                           ymin = y - h / 2, ymax = y + h / 2,
                           fill = fill),
                       color = "#333333", linewidth = 0.45) +
    ggplot2::geom_text(data = boxes,
                       ggplot2::aes(x = x, y = y, label = label),
                       size = 3.2, lineheight = 1.05,
                       family = "Helvetica", fontface = "plain") +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(xlim = c(0, 10), ylim = c(0, 12), clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA),
                   plot.margin = ggplot2::margin(5, 5, 5, 5, "mm"))
  png_path <- file.path(output_dir, "figure1_consort_flow.png")
  ggplot2::ggsave(png_path, plot = p, width = 7, height = 7.3, dpi = 400)
  pdf_path <- file.path(output_dir, "figure1_consort_flow.pdf")
  ggplot2::ggsave(pdf_path, plot = p, width = 7, height = 7.3,
                  device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
  invisible(p)
}
# END FLOW_RENDERER

# BEGIN FIGURE_CONSORT
# Aggregate counts are computed from the same clinical data used for Table 1.
# This diagram does not infer a randomised denominator from the analysis cohort.
build_participant_flow <- function(flow, model_counts, output_dir) {
  groups <- c("Control", "GFD")
  n <- setNames(vapply(groups, function(g) flow$participants[flow$group == g & flow$visit == 1], 0L), groups)
  get_count <- function(g, visit, variable) {
    z <- flow[flow$group == g & flow$visit == visit, variable]
    stopifnot(length(z) == 1L, !is.na(z))
    z
  }
  b <- function(id, x, y, w, h, label, fill = "#FFFFFF") {
    data.frame(id, x, y, w, h, label, fill, stringsAsFactors = FALSE)
  }
  boxes <- rbind(
    b("screen", 5, 11.45, 6.6, .8,
      "Screening and randomisation\nCounts not available in source records", "#F2F2F2"),
    b("cohort", 5, 10.15, 6.6, .8,
      sprintf("Analysis cohort\nN = %d", sum(n))))
  for (j in seq_along(groups)) {
    g <- groups[j]
    x <- c(2.6, 7.4)[j]
    m <- model_counts[model_counts$group == g, ]
    stopifnot(nrow(m) == 1L, m$primary_model_participants == n[[g]])
    arm <- sprintf("%s\nn = %d",
                   if (g == "GFD") "Gluten free diet" else "Control diet", n[[g]])
    visits <- paste("Recorded clinical visits",
      paste(sprintf("%s months, n = %d", c("1.5", "6", "9", "12"),
        vapply(c(2L, 4L, 5L, 6L), function(v) get_count(g, v, "participants"), 0L)), collapse = "\n"), sep = "\n")
    model <- sprintf("Primary longitudinal model\nn = %d\n%d postbaseline observations",
                     m$primary_model_participants, m$primary_model_observations)
    end <- sprintf("Month 12 outcomes\nComplete MDS-UPDRS total, n = %d\nMoCA and paired FOXP3, n = %d",
                   get_count(g, 6L, "updrs_total"), get_count(g, 6L, "moca"))
    missing <- get_count(g, 6L, "updrs_iv_missing")
    if (missing > 0) end <- paste(end, sprintf("Missing Part IV, n = %d", missing), sep = "\n")
    boxes <- rbind(boxes, b(paste0(g, "_arm"), x, 8.85, 4.4, .8, arm),
                   b(paste0(g, "_visits"), x, 6.8, 4.4, 2.25, visits),
                   b(paste0(g, "_end"), x, 4.0, 4.4, 2.5, end),
                   b(paste0(g, "_model"), x, 1.55, 4.4, 1.15, model))
  }
  seg <- function(x, y, xend, yend) data.frame(x, y, xend, yend)
  segments <- rbind(seg(5, 11.05, 5, 10.55), seg(5, 9.75, 5, 9.4),
                    seg(2.6, 9.4, 7.4, 9.4))
  for (x in c(2.6, 7.4)) segments <- rbind(segments,
    seg(x, 9.4, x, 9.25), seg(x, 8.45, x, 7.925),
    seg(x, 5.675, x, 5.25), seg(x, 2.75, x, 2.125))
  write.csv(boxes, file.path(output_dir, "participant_flow_boxes.csv"), row.names = FALSE)
  write.csv(segments, file.path(output_dir, "participant_flow_segments.csv"), row.names = FALSE)
  figure_dir <- file.path(dirname(dirname(output_dir)), "03_Figures")
  render_flow(boxes, segments, figure_dir)
}
# END FIGURE_CONSORT

# BEGIN BASELINE_AND_FLOW
raw <- read.csv(file.path(input_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 285L, !anyNA(raw$longitudinal_eligible))
d <- raw[raw$longitudinal_eligible == 1, , drop = FALSE]
stopifnot(nrow(d) == 284L, length(unique(d$record_id)) == 57L,
          !anyDuplicated(d[c("record_id", "visit")]))
alloc <- table(d$record_id, d$diet)
stopifnot(all(rowSums(alloc > 0) == 1L), identical(colnames(alloc), c("0", "1")))
d$group <- factor(d$diet, levels = c(0, 1), labels = c("Control", "GFD"))
l3 <- read.csv(file.path(input_dir, "source_List3.csv"), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(l3[c("record_id", "event")]))
idx <- match(paste(d$record_id, d$event), paste(l3$record_id, l3$event))
stopifnot(!anyNA(idx), all(abs(d$ledd - l3$pd_medication[idx]) < 1e-6))
d$bdi <- l3$beck_scale[idx]
d$updrs_total <- d$mdsupdrs_i + d$mdsupdrs_ii + d$mdsupdrs_iii + d$mdsupdrs_iv
pdq <- as.matrix(d[paste0("pdq39_", 1:8)])
pdq_max <- 4 * c(10, 6, 6, 4, 3, 4, 3, 3)
stopifnot(!anyNA(pdq), all(pdq >= 0), all(sweep(pdq, 2, pdq_max, "<=")),
          all(abs(rowSums(pdq) - d$pdq39_raw_sum) < 1e-8))
d$pdq39_si <- rowMeans(sweep(pdq, 2, pdq_max, "/") * 100)
d$psqi_global <- rowSums(d[paste0("psqi_", 1:7)], na.rm = FALSE)
baseline <- d[d$visit == 1L, , drop = FALSE]
stopifnot(nrow(baseline) == 57L, !anyDuplicated(baseline$record_id),
          identical(as.integer(table(baseline$group)), c(27L, 30L)))
immune <- read.csv(file.path(input_dir, "tregs_input.csv"), stringsAsFactors = FALSE)
immune$group <- ifelse(immune$group == "STD", "Control", immune$group)
stopifnot(nrow(immune) == 57L, !anyDuplicated(toupper(immune$record_id)),
          setequal(toupper(immune$record_id), toupper(baseline$record_id)))
ii <- match(toupper(baseline$record_id), toupper(immune$record_id))
stopifnot(all(as.character(baseline$group) == immune$group[ii]),
          all(complete.cases(immune[c("baseline", "month12")])) )
baseline$foxp3_baseline <- immune$baseline[ii]

# Only aggregate outputs are written. Identifiers remain in the source files.
variables <- c("age", "educ_yeae", "height", "weight_kg", "bmi_con",
 "disease_duration_years", "stupnice_hy", "ledd", "updrs_total",
 "mdsupdrs_i", "mdsupdrs_ii", "mdsupdrs_iii", "mdsupdrs_iv", "moca",
 "pdq39_si", "scopa_aut_skore", "psqi_global", "bdi",
 "prefer_chuze_rychlost", "tug_cas", "foxp3_baseline")
numeric_summary <- do.call(rbind, lapply(variables, function(v) {
 do.call(rbind, lapply(c("Total", levels(baseline$group)), function(g) {
  z <- baseline[[v]][if (g == "Total") rep(TRUE, nrow(baseline)) else baseline$group == g]
  qq <- quantile(z, c(.25, .5, .75), na.rm = TRUE, names = FALSE, type = 7)
  data.frame(variable = v, group = g, n = sum(!is.na(z)), missing = sum(is.na(z)),
             mean = mean(z, na.rm = TRUE), sd = sd(z, na.rm = TRUE),
             q25 = qq[1], median = qq[2], q75 = qq[3])
 }))
}))
write.csv(numeric_summary, file.path(out_dir, "baseline_numeric.csv"), row.names = FALSE)
flow <- do.call(rbind, lapply(levels(d$group), function(g) {
 do.call(rbind, lapply(c(1L, 2L, 4L, 5L, 6L), function(v) {
  z <- d[d$group == g & d$visit == v, , drop = FALSE]
  data.frame(group = g, visit = v, month = c(`1`=0, `2`=1.5, `4`=6, `5`=9, `6`=12)[as.character(v)],
             participants = nrow(z), updrs_total = sum(!is.na(z$updrs_total)),
             moca = sum(!is.na(z$moca)), updrs_iv_missing = sum(is.na(z$mdsupdrs_iv)))
 }))
}))
write.csv(flow, file.path(out_dir, "participant_flow_counts.csv"), row.names = FALSE)
model_counts <- do.call(rbind, lapply(levels(d$group), function(g) {
 z <- d[d$group == g & d$visit != 1L & !is.na(d$updrs_total), ]
 data.frame(group = g, primary_model_participants = length(unique(z$record_id)),
            primary_model_observations = nrow(z))
}))
stopifnot(sum(model_counts$primary_model_observations) == 225L,
          sum(model_counts$primary_model_participants) == 57L)
write.csv(model_counts, file.path(out_dir, "primary_model_counts.csv"), row.names = FALSE)
sections <- list(
 "Demographic and anthropometric characteristics" = c("age", "educ_yeae", "height", "weight_kg", "bmi_con"),
 "Disease characteristics and treatment" = c("disease_duration_years", "stupnice_hy", "ledd"),
 "Motor and daily living assessments" = c("updrs_total", "mdsupdrs_i", "mdsupdrs_ii", "mdsupdrs_iii", "mdsupdrs_iv"),
 "Cognition and other clinical assessments" = c("moca", "pdq39_si", "scopa_aut_skore", "psqi_global", "bdi"),
 "Mobility" = c("prefer_chuze_rychlost", "tug_cas"),
 "Immunology" = "foxp3_baseline")
labels <- list(age = "Age, years", educ_yeae = "Education, years", height = "Height, cm",
 weight_kg = "Weight, kg", bmi_con = "Body mass index, kg/m²",
 disease_duration_years = "Disease duration, years", stupnice_hy = "Hoehn and Yahr stage",
 ledd = "LEDD, mg per day", updrs_total = "MDS-UPDRS total, points",
 mdsupdrs_i = "MDS-UPDRS Part I, points", mdsupdrs_ii = "MDS-UPDRS Part II, points",
 mdsupdrs_iii = "MDS-UPDRS Part III, points", mdsupdrs_iv = "MDS-UPDRS Part IV, points",
 moca = "MoCA, points", pdq39_si = "PDQ-39 summary index, points",
 scopa_aut_skore = "SCOPA-AUT, points", psqi_global = "PSQI global, points",
 bdi = "Beck Depression Inventory, points", prefer_chuze_rychlost = "Preferred gait speed, m/s",
 tug_cas = "Timed Up and Go, s", foxp3_baseline = "FOXP3+ cells among CD3+CD4+ cells, %")
tbl <- build_baseline_table(baseline[, c("group", variables)], out_dir, sections, labels)
build_participant_flow(flow, model_counts, out_dir)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"))
cat("Baseline and participant flow completed. All data checks passed.\n")
# END BASELINE_AND_FLOW

log_msg("GFREEPARK main manuscript analysis completed")
