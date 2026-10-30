#!/usr/bin/env Rscript
# =============================================================================
# GFREEPARK | Complete analysis for manuscript and supplement v0.6
# Repository edition: 2026-10-30
# =============================================================================
# Self-contained script with configurable input and output directories.
# Models, contrasts, missing-data rules and random seeds match the accompanying documents.
# Input: analysis_long.csv and source_List3.csv (private, not distributed).
# Output: a NEW local directory; participant-level outputs must remain private.
#
# Run from the repository root:
#   Rscript R/GFREEPARK_analysis.R --data-dir=/path/to/private/data
#   Rscript R/GFREEPARK_analysis.R --data-dir=/path/to/private/data --output-dir=/path/to/new/run
#   Rscript R/GFREEPARK_analysis.R --help
#
# Contents (RStudio sections)
#   00 Configuration, dependencies and input checks
#   01 Baseline, ANCOVA, sensitivity, metabolome and CRF summaries
#   02 Longitudinal MMRM, slopes, LEDD, cognition and responders
#   03 Post hoc LEDD models and interactions (complete 40-test family)
#   04 TUG subgroup influence diagnostics
#   05 Figures 1-7 and supplementary figures S1-S7
#   05.6 Recomputed numeric values for LuaLaTeX
#   06 Session information and output manifest
#
# This reproduces an author draft, including explicitly unresolved author queries.
# It is not a new analysis plan or evidence of scientific release.
# =============================================================================

# 00 Configuration and validation ---------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("GFREEPARK v0.6 analysis\n",
    "Rscript R/GFREEPARK_analysis.R --data-dir=DIR [--output-dir=NEW_DIR] [--skip-figures]\n",
    "Private input files: analysis_long.csv and source_List3.csv.\n",
    "The output directory must not already exist.\n",
    sep = ""
  )
  quit(status = 0)
}
known <- grepl("^--(data-dir|output-dir)=", args) | args == "--skip-figures"
if (any(!known)) stop("Unknown argument(s): ", paste(args[!known], collapse = ", "))
get_arg <- function(name, default) {
  prefix <- paste0("--", name, "=")
  found <- args[startsWith(args, prefix)]
  if (length(found) > 1L) stop("Duplicate option: ", name)
  if (length(found)) substring(found, nchar(prefix) + 1L) else default
}
input_dir <- normalizePath(get_arg("data-dir", Sys.getenv("GFREEPARK_DATA_DIR", "data")), mustWork = TRUE)
run_dir <- get_arg("output-dir", file.path("output", format(Sys.time(), "%Y%m%d-%H%M%S")))
make_figures <- !"--skip-figures" %in% args
required_packages <- c(
  "dplyr", "tidyr", "nlme", "lme4", "lmerTest", "emmeans",
  "mice", "jsonlite", "sandwich", "lmtest"
)
if (make_figures) required_packages <- c(required_packages, "ggplot2", "patchwork", "ragg", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
inputs <- file.path(input_dir, c("analysis_long.csv", "source_List3.csv"))
if (!all(file.exists(inputs))) stop("Missing private input file(s): ", paste(basename(inputs[!file.exists(inputs)]), collapse = ", "))
if (make_figures && !capabilities("cairo")) stop("Figure generation requires R with Cairo support.")
if (file.exists(run_dir)) stop("Output already exists; choose a new --output-dir.")
dir.create(run_dir, recursive = TRUE)
run_dir <- normalizePath(run_dir, mustWork = TRUE)
ancova_dir <- file.path(run_dir, "01_ancova_metabolome")
longitudinal_dir <- file.path(run_dir, "02_longitudinal")
exploratory_dir <- file.path(run_dir, "03_exploratory")
figure_dir <- file.path(run_dir, "figures")
qa_dir <- file.path(run_dir, "qa")
for (path in c(ancova_dir, longitudinal_dir, exploratory_dir, figure_dir, qa_dir)) dir.create(path)
# Plot labels retain the supplied v0.6 design. Arial is used when available;
# the generic sans family provides a portable fallback on Linux.
plot_font <- if (requireNamespace("systemfonts", quietly = TRUE) &&
  "Arial" %in% systemfonts::system_fonts()$family) {
  "Arial"
} else {
  "sans"
}
options(dplyr.summarise.inform = FALSE, warn = 1)
message("GFREEPARK v0.6 | Analysis started. Local outputs: ", run_dir)

# 01 Baseline, ANCOVA, sensitivity, metabolome and CRF summaries --------------
local({
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(lme4)
    library(lmerTest)
    library(emmeans)
    library(sandwich)
    library(lmtest)
    library(jsonlite)
  })
  options(dplyr.summarise.inform = FALSE, warn = 1)
  emm_options(lmer.df = "satterthwaite")
  set.seed(20261025)

  src_dir <- input_dir
  out <- ancova_dir
  qa <- qa_dir
  wcsv <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE, na = "")
  # log2 for positive NMR intensities only; non-positive values (2 at baseline) set to missing
  safe_log2 <- function(x) {
    x[!is.na(x) & x <= 0] <- NA
    log2(x)
  }

  # ---------------------------------------------------------------------------
  # 1 Data
  # ---------------------------------------------------------------------------
  raw <- read.csv(file.path(src_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
  d <- raw %>% filter(longitudinal_eligible == 1)
  stopifnot(
    nrow(d) == 284, n_distinct(d$record_id) == 57,
    !any(duplicated(d[, c("record_id", "visit")]))
  )

  l3 <- read.csv(file.path(src_dir, "source_List3.csv"), stringsAsFactors = FALSE)
  l3 <- l3[!duplicated(l3[, c("record_id", "event")]), ]
  d <- d %>% left_join(
    l3 %>% select(record_id, event,
      bdi = beck_scale,
      ledd_list3 = pd_medication,
      updrs3_list3 = mdsupdrs_iii,
      new_disease_flag = anam_new_disease,
      new_pd_problem_flag = anam_new_pd_problem,
      gi_problem_flag = gastro_problem
    ),
    by = c("record_id", "event")
  )
  # Cross-sheet consistency (identical source system export)
  stopifnot(
    all(d$ledd == d$ledd_list3), all(d$mdsupdrs_iii == d$updrs3_list3),
    sum(is.na(d$bdi)) == 0
  )

  # PDQ-39: stored domain raw sums (standard domain order); items per domain
  pdq_items <- c(10, 6, 6, 4, 3, 4, 3, 3)
  pdq_dom <- as.matrix(d[, paste0("pdq39_", 1:8)])
  stopifnot(all(sweep(pdq_dom, 2, 4 * pdq_items, "<="))) # no domain exceeds its maximum
  stopifnot(isTRUE(all.equal(rowSums(pdq_dom), d$pdq39_raw_sum, check.attributes = FALSE)))

  d <- d %>% mutate(
    group = factor(ifelse(diet == 1, "GFD", "Control"), levels = c("Control", "GFD")),
    id = record_id,
    visitf = factor(visit, levels = c(1, 2, 4, 5, 6)),
    updrs_total = mdsupdrs_i + mdsupdrs_ii + mdsupdrs_iii + mdsupdrs_iv,
    updrs_i_iii = mdsupdrs_i + mdsupdrs_ii + mdsupdrs_iii,
    pdq39_si = rowMeans(sweep(pdq_dom, 2, 4 * pdq_items, "/") * 100),
    psqi_global = psqi_1 + psqi_2 + psqi_3 + psqi_4 + psqi_5 + psqi_6 + psqi_7,
    # Sex: code 0 reported as female, consistent with the authors' MDS 2026
    # abstract (11 women GFD, 14 women control). Excel header says 0 = male.
    # Author query AQ-01. Sex-adjusted contrasts are invariant to this choice.
    female = as.integer(sex == 0)
  )
  stopifnot(all(d$psqi_global <= 21), all(d$pdq39_si >= 0 & d$pdq39_si <= 100))

  visit_lab <- c(
    `1` = "Baseline", `2` = "1.5 months", `4` = "6 months",
    `5` = "9 months", `6` = "12 months"
  )

  # ---------------------------------------------------------------------------
  # 2 Endpoint catalogue
  # ---------------------------------------------------------------------------
  ep <- tribble(
    ~var, ~label, ~family, ~unit, ~better, ~digits,
    "updrs_total", "MDS-UPDRS total score (Parts I–IV)", "primary", "points", "lower", 1,
    "moca", "MoCA", "key_secondary", "points", "higher", 1,
    "pdq39_si", "PDQ-39 summary index", "key_secondary", "points", "lower", 1,
    "scopa_aut_skore", "SCOPA-AUT", "key_secondary", "points", "lower", 1,
    "psqi_global", "PSQI global score", "key_secondary", "points", "lower", 1,
    "bdi", "Beck Depression Inventory", "key_secondary", "points", "lower", 1,
    "prefer_chuze_rychlost", "Gait speed, preferred pace", "key_secondary", "m/s", "higher", 2,
    "mdsupdrs_i", "MDS-UPDRS Part I", "other_secondary", "points", "lower", 1,
    "mdsupdrs_ii", "MDS-UPDRS Part II", "other_secondary", "points", "lower", 1,
    "mdsupdrs_iii", "MDS-UPDRS Part III", "other_secondary", "points", "lower", 1,
    "mdsupdrs_iv", "MDS-UPDRS Part IV", "other_secondary", "points", "lower", 1,
    "tug_cas", "Timed Up and Go", "other_secondary", "s", "lower", 2,
    "rychla_chuze_rychlost", "Gait speed, fast pace", "other_secondary", "m/s", "higher", 2,
    "fes_score", "Short FES-I", "other_secondary", "points", "lower", 1,
    "ledd", "Levodopa equivalent daily dose", "medication", "mg/day", "none", 0,
    # exploratory gait (GAITRite), preferred and fast pace
    "prefer_chuze_kadence", "Cadence, preferred", "gait", "steps/min", "none", 1,
    "prefer_chuze_trvani_krok", "Step time, preferred", "gait", "s", "none", 3,
    "prefer_chuze_delka_krok", "Step length, preferred", "gait", "cm", "none", 1,
    "prefer_chuze_sire_baze", "Base of support, preferred", "gait", "cm", "none", 1,
    "prefer_chuze_opora", "Support phase, preferred", "gait", "%", "none", 1,
    "prefer_chuze_var_trvani", "Step time variability, preferred", "gait", "", "none", 3,
    "prefer_chuze_var_delka", "Step length variability, preferred", "gait", "", "none", 2,
    "rychla_chuze_kadence", "Cadence, fast", "gait", "steps/min", "none", 1,
    "rychla_chuze_trvani_krok", "Step time, fast", "gait", "s", "none", 3,
    "rychla_chuze_delka_krok", "Step length, fast", "gait", "cm", "none", 1,
    "rychla_chuze_sire_baze", "Base of support, fast", "gait", "cm", "none", 1,
    "rychla_chuze_opora", "Support phase, fast", "gait", "%", "none", 1,
    "rychla_chuze_var_trvani", "Step time variability, fast", "gait", "", "none", 3,
    "rychla_chuze_var_delka", "Step length variability, fast", "gait", "", "none", 2,
    "tug_kroky_num", "Timed Up and Go, number of steps", "gait", "steps", "none", 1,
    # exploratory body composition and laboratory
    "weight_kg", "Body weight", "body", "kg", "none", 1,
    "bmi_con", "Body mass index", "body", "kg/m²", "none", 1,
    "sval", "Skeletal muscle mass (BIA)", "body", "kg", "none", 1,
    "tuk", "Fat mass (BIA)", "body", "kg", "none", 1,
    "voda", "Total body water (BIA)", "body", "L", "none", 1,
    "pbf", "Body fat percentage (BIA)", "body", "%", "none", 1,
    "whr", "Waist-to-hip ratio", "body", "", "none", 2,
    "bmr", "Basal metabolic rate (BIA)", "body", "kcal/day", "none", 0,
    "celkov_cholesterol", "Total cholesterol", "lab", "mmol/L", "none", 2,
    "ldl_cholesterol", "LDL cholesterol", "lab", "mmol/L", "none", 2,
    "hdl_cholesterol", "HDL cholesterol", "lab", "mmol/L", "none", 2,
    "triacylglycerol", "Triglycerides", "lab", "mmol/L", "none", 2,
    "glykemie", "Fasting glucose", "lab", "mmol/L", "none", 2,
    "hba1c", "HbA1c", "lab", "mmol/mol", "none", 1,
    "crp", "C-reactive protein", "lab", "mg/L", "none", 1,
    "albumin", "Albumin", "lab", "g/L", "none", 1,
    "celkov_bk", "Total protein", "lab", "g/L", "none", 1,
    "prealbumin", "Prealbumin", "lab", "g/L", "none", 2,
    "wbc", "Leukocytes", "lab", "×10⁹/L", "none", 2,
    "rbc", "Erythrocytes", "lab", "×10¹²/L", "none", 2,
    "hemoglobin", "Haemoglobin", "lab", "g/L", "none", 1,
    "hct", "Haematocrit", "lab", "ratio", "none", 3,
    "erytro_fl", "Mean corpuscular volume", "lab", "fL", "none", 1,
    "trombocyty", "Platelets", "lab", "×10⁹/L", "none", 0
  )
  stopifnot(all(ep$var %in% names(d)))

  metab <- c(
    "formate", "adenine", "histamine", "tryptophan", "phenylalanine", "tyrosine",
    "glucose", "mannose", "ascorbate", "lactose", "threonine", "lactate",
    "glycerol", "glycine", "dimethyl_sulfone", "ornithine", "lysine",
    "dimethylglycine", "asparagine", "dimethylamine", "citrate", "glutamine",
    "acetate", "alanine", "v_3_hydroxyisovalerate", "v_3_hydroxybutyrate",
    "v_3_me_2_oxovalerate", "isoleucine", "valine", "leucine",
    "v_2_oxoisocaproate", "v_2_hydroxybutyrate"
  )
  metab_lab <- c(
    formate = "Formate", adenine = "Adenine", histamine = "Histamine",
    tryptophan = "Tryptophan", phenylalanine = "Phenylalanine", tyrosine = "Tyrosine",
    glucose = "Glucose", mannose = "Mannose", ascorbate = "Ascorbate", lactose = "Lactose",
    threonine = "Threonine", lactate = "Lactate", glycerol = "Glycerol", glycine = "Glycine",
    dimethyl_sulfone = "Dimethyl sulfone", ornithine = "Ornithine", lysine = "Lysine",
    dimethylglycine = "Dimethylglycine", asparagine = "Asparagine",
    dimethylamine = "Dimethylamine", citrate = "Citrate", glutamine = "Glutamine",
    acetate = "Acetate", alanine = "Alanine",
    v_3_hydroxyisovalerate = "3-Hydroxyisovalerate", v_3_hydroxybutyrate = "3-Hydroxybutyrate",
    v_3_me_2_oxovalerate = "3-Methyl-2-oxovalerate", isoleucine = "Isoleucine",
    valine = "Valine", leucine = "Leucine", v_2_oxoisocaproate = "2-Oxoisocaproate",
    v_2_hydroxybutyrate = "2-Hydroxybutyrate"
  )
  stopifnot(length(metab) == 32, all(metab %in% names(d)))

  # Wide V1/V6 helper
  wide16 <- function(v, dat = d) {
    dat %>%
      filter(visit %in% c(1, 6)) %>%
      select(id, group, visit, y = all_of(v), age, female, disease_duration_years) %>%
      pivot_wider(names_from = visit, values_from = y, names_prefix = "y") %>%
      rename(y1 = y1, y6 = y6)
  }
  base_cov <- d %>%
    filter(visit == 1) %>%
    select(id, ledd1 = ledd, hy1 = stupnice_hy, total1 = updrs_total)
  ledd6 <- d %>%
    filter(visit == 6) %>%
    select(id, ledd6 = ledd)

  # ---------------------------------------------------------------------------
  # 3 Baseline characteristics (Table 1)
  # ---------------------------------------------------------------------------
  b <- d %>% filter(visit == 1)
  mean_sd <- function(x, k = 1) sprintf(paste0("%.", k, "f ± %.", k, "f"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
  med_iqr <- function(x, k = 1) {
    q <- quantile(x, c(.5, .25, .75), na.rm = TRUE, type = 7)
    sprintf(paste0("%.", k, "f [%.", k, "f, %.", k, "f]"), q[1], q[2], q[3])
  }
  n_pct <- function(x) sprintf("%d (%.1f)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
  t1_rows <- list(
    list("Age, years", "age", "mean", 1),
    list("Female sex, n (%)", "female", "npct", 0),
    list("Disease duration, years", "disease_duration_years", "mean", 1),
    list("Education, years", "educ_yeae", "mean", 1),
    list("Body mass index, kg/m²", "bmi_con", "mean", 1),
    list("Hoehn and Yahr stage 1, n (%)", "hy_1", "npct", 0),
    list("Hoehn and Yahr stage 2, n (%)", "hy_2", "npct", 0),
    list("Hoehn and Yahr stage 3, n (%)", "hy_3", "npct", 0),
    list("Levodopa equivalent daily dose, mg/day", "ledd", "mean", 0),
    list("MDS-UPDRS total score (Parts I–IV)", "updrs_total", "mean", 1),
    list("MDS-UPDRS Part I", "mdsupdrs_i", "mean", 1),
    list("MDS-UPDRS Part II", "mdsupdrs_ii", "mean", 1),
    list("MDS-UPDRS Part III", "mdsupdrs_iii", "mean", 1),
    list("MDS-UPDRS Part IV", "mdsupdrs_iv", "median", 1),
    list("MoCA", "moca", "mean", 1),
    list("PDQ-39 summary index", "pdq39_si", "mean", 1),
    list("SCOPA-AUT", "scopa_aut_skore", "mean", 1),
    list("PSQI global score", "psqi_global", "mean", 1),
    list("Beck Depression Inventory", "bdi", "median", 1),
    list("Short FES-I", "fes_score", "mean", 1),
    list("Timed Up and Go, s", "tug_cas", "mean", 2),
    list("Gait speed, preferred pace, m/s", "prefer_chuze_rychlost", "mean", 2),
    list("Gait speed, fast pace, m/s", "rychla_chuze_rychlost", "mean", 2),
    list("C-reactive protein, mg/L", "crp", "median", 1),
    list("Albumin, g/L", "albumin", "mean", 1),
    list("LDL cholesterol, mmol/L", "ldl_cholesterol", "mean", 2),
    list("HbA1c, mmol/mol", "hba1c", "mean", 1)
  )
  b <- b %>% mutate(
    hy_1 = as.integer(stupnice_hy == 1), hy_2 = as.integer(stupnice_hy == 2),
    hy_3 = as.integer(stupnice_hy == 3)
  )
  fmt_cell <- function(x, type, k) {
    switch(type,
      mean = mean_sd(x, k),
      median = med_iqr(x, k),
      npct = n_pct(x)
    )
  }
  t1 <- bind_rows(lapply(t1_rows, function(r) {
    xa <- b[[r[[2]]]]
    xg <- b[[r[[2]]]][b$group == "GFD"]
    xc <- b[[r[[2]]]][b$group == "Control"]
    tibble(
      characteristic = r[[1]], variable = r[[2]], summary = r[[3]],
      gfd = fmt_cell(xg, r[[3]], r[[4]]), control = fmt_cell(xc, r[[3]], r[[4]]),
      overall = fmt_cell(xa, r[[3]], r[[4]]),
      n_missing = sum(is.na(xa))
    )
  }))
  wcsv(t1, "T1_baseline.csv")

  # ---------------------------------------------------------------------------
  # 4 ANCOVA engine (V6 ~ group + V1), Krannich module 06
  # ---------------------------------------------------------------------------
  rancova_p <- function(change, base, group) { # Krannich: rank-based ANCOVA
    e <- lm(rank(change) ~ rank(base))$residuals
    summary(aov(e ~ group))[[1]][["Pr(>F)"]][1]
  }
  ancova_one <- function(v, transform = c("none", "log2"), extra = NULL, dat = d) {
    transform <- match.arg(transform)
    w <- wide16(v, dat)
    if (transform == "log2") w <- w %>% mutate(y1 = safe_log2(y1), y6 = safe_log2(y6))
    w <- w %>% filter(!is.na(y1), !is.na(y6))
    if (!is.null(extra)) w <- w %>% left_join(extra, by = "id")
    f <- lm(y6 ~ group + y1, data = w)
    cf <- summary(f)$coefficients["groupGFD", ]
    ci <- confint(f)["groupGFD", ]
    vc <- sandwich::vcovHC(f, type = "HC3")
    hc <- lmtest::coeftest(f, vcov. = vc)["groupGFD", ]
    hc_ci <- cf[1] + c(-1, 1) * qt(0.975, f$df.residual) * hc[2]
    ch <- w$y6 - w$y1
    wt <- t.test(ch[w$group == "GFD"], ch[w$group == "Control"])
    sd_pool <- sqrt(((sum(w$group == "GFD") - 1) * var(w$y1[w$group == "GFD"]) +
      (sum(w$group == "Control") - 1) * var(w$y1[w$group == "Control"])) /
      (nrow(w) - 2))
    grp <- function(g, x) x[w$group == g]
    tibble(
      var = v, transform = transform, n = nrow(w),
      n_gfd = sum(w$group == "GFD"), n_control = sum(w$group == "Control"),
      gfd_base_mean = mean(grp("GFD", w$y1)), gfd_base_sd = sd(grp("GFD", w$y1)),
      gfd_v6_mean = mean(grp("GFD", w$y6)), gfd_v6_sd = sd(grp("GFD", w$y6)),
      gfd_change_mean = mean(grp("GFD", ch)), gfd_change_sd = sd(grp("GFD", ch)),
      con_base_mean = mean(grp("Control", w$y1)), con_base_sd = sd(grp("Control", w$y1)),
      con_v6_mean = mean(grp("Control", w$y6)), con_v6_sd = sd(grp("Control", w$y6)),
      con_change_mean = mean(grp("Control", ch)), con_change_sd = sd(grp("Control", ch)),
      estimate = unname(cf[1]), se = unname(cf[2]), lower = unname(ci[1]), upper = unname(ci[2]),
      p = unname(cf[4]),
      hc3_lower = hc_ci[1], hc3_upper = hc_ci[2], hc3_p = unname(hc[4]),
      welch_diff = unname(wt$estimate[1] - wt$estimate[2]),
      welch_lower = wt$conf.int[1], welch_upper = wt$conf.int[2], welch_p = wt$p.value,
      rank_ancova_p = rancova_p(ch, w$y1, w$group),
      sd_pooled_baseline = sd_pool, smd = unname(cf[1]) / sd_pool,
      smd_lower = unname(ci[1]) / sd_pool, smd_upper = unname(ci[2]) / sd_pool,
      shapiro_p = shapiro.test(residuals(f))$p.value,
      max_cook = max(cooks.distance(f))
    )
  }

  # ---------------------------------------------------------------------------
  # 5 Primary and secondary endpoints
  # ---------------------------------------------------------------------------
  res <- bind_rows(lapply(ep$var, ancova_one)) %>% left_join(ep, by = "var")
  res <- res %>%
    group_by(family) %>%
    mutate(
      p_adj = case_when(
        family == "primary" ~ p,
        family == "key_secondary" ~ p.adjust(p, "holm"),
        family == "medication" ~ p,
        TRUE ~ p.adjust(p, "BH")
      ),
      adjustment = case_when(
        family == "primary" ~ "none (single primary endpoint)",
        family == "key_secondary" ~ "Holm",
        family == "medication" ~ "none",
        TRUE ~ "Benjamini-Hochberg"
      )
    ) %>%
    ungroup()
  # Direction-harmonised standardised effect: positive = favours GFD
  res <- res %>% mutate(
    sgn = case_when(better == "lower" ~ -1, better == "higher" ~ 1, TRUE ~ NA_real_),
    smd_fav = smd * sgn,
    smd_fav_lower = pmin(smd_lower * sgn, smd_upper * sgn),
    smd_fav_upper = pmax(smd_lower * sgn, smd_upper * sgn)
  )
  wcsv(res, "T2_endpoints_ANCOVA_all.csv")

  # ---------------------------------------------------------------------------
  # 6 Linear mixed models, Krannich module 08
  #   post-baseline visits, baseline value as covariate, random intercept
  # ---------------------------------------------------------------------------
  lmm_one <- function(v) {
    base <- d %>%
      filter(visit == 1) %>%
      select(id, y1 = all_of(v))
    w <- d %>%
      filter(visit != 1) %>%
      select(id, group, visitf, y = all_of(v)) %>%
      left_join(base, by = "id") %>%
      filter(!is.na(y), !is.na(y1)) %>%
      droplevels()
    f <- lmer(y ~ y1 + group * visitf + (1 | id), data = w, REML = TRUE)
    em <- emmeans(f, ~ group | visitf)
    ct <- summary(contrast(em, method = list("GFD - Control" = c(-1, 1))), infer = TRUE)
    ct <- as.data.frame(ct)
    an <- anova(f)
    ov <- as.data.frame(summary(contrast(emmeans(f, ~group), method = list("GFD - Control" = c(-1, 1))), infer = TRUE))
    tibble(
      var = v, n_obs = nrow(w), n_id = n_distinct(w$id),
      singular = isSingular(f),
      converged = is.null(f@optinfo$conv$lme4$messages),
      visit = as.character(ct$visitf), estimate = ct$estimate,
      lower = ct$lower.CL, upper = ct$upper.CL, p = ct$p.value,
      p_interaction = an["group:visitf", "Pr(>F)"],
      overall_estimate = ov$estimate, overall_lower = ov$lower.CL,
      overall_upper = ov$upper.CL, overall_p = ov$p.value
    )
  }
  lmm_vars <- ep$var[ep$family %in% c("primary", "key_secondary", "other_secondary", "medication")]
  lmm <- bind_rows(lapply(lmm_vars, lmm_one)) %>% left_join(ep %>% select(var, label), by = "var")
  wcsv(lmm, "T_LMM_contrasts.csv")

  # Observed means by visit (figures)
  obs <- d %>%
    select(id, group, visit, all_of(lmm_vars)) %>%
    pivot_longer(all_of(lmm_vars), names_to = "var", values_to = "y") %>%
    filter(!is.na(y)) %>%
    group_by(var, group, visit) %>%
    summarise(
      n = n(), mean = mean(y), sd = sd(y),
      lower = mean - qt(.975, n - 1) * sd / sqrt(n),
      upper = mean + qt(.975, n - 1) * sd / sqrt(n)
    ) %>%
    ungroup()
  wcsv(obs, "T_observed_means_by_visit.csv")

  # ---------------------------------------------------------------------------
  # 7 Primary endpoint: sensitivity analyses
  # ---------------------------------------------------------------------------
  w <- wide16("updrs_total") %>%
    left_join(base_cov, by = "id") %>%
    left_join(ledd6, by = "id") %>%
    mutate(ledd_change = ledd6 - ledd1)
  wc <- w %>% filter(!is.na(y1), !is.na(y6))
  grab <- function(f, label, n = nobs(f)) {
    cf <- summary(f)$coefficients["groupGFD", ]
    ci <- confint(f)["groupGFD", ]
    tibble(analysis = label, n = n, estimate = cf[1], lower = ci[1], upper = ci[2], p = cf[4])
  }
  prim <- res %>% filter(var == "updrs_total")
  sens <- bind_rows(
    tibble(
      analysis = "Primary analysis: ANCOVA, baseline-adjusted", n = prim$n,
      estimate = prim$estimate, lower = prim$lower, upper = prim$upper, p = prim$p
    ),
    tibble(
      analysis = "Heteroscedasticity-robust standard errors (HC3)", n = prim$n,
      estimate = prim$estimate, lower = prim$hc3_lower, upper = prim$hc3_upper, p = prim$hc3_p
    ),
    grab(
      lm(y6 ~ group + y1 + age + female + disease_duration_years, data = wc),
      "Additionally adjusted for age, sex and disease duration"
    ),
    grab(
      lm(y6 ~ group + y1 + ledd1 + ledd_change, data = wc),
      "Additionally adjusted for baseline LEDD and LEDD change (post-randomisation)"
    ),
    tibble(
      analysis = "Rank-based ANCOVA (change score)", n = prim$n, estimate = NA, lower = NA,
      upper = NA, p = prim$rank_ancova_p
    ),
    tibble(
      analysis = "Unadjusted change from baseline (Welch t test)", n = prim$n,
      estimate = prim$welch_diff, lower = prim$welch_lower, upper = prim$welch_upper, p = prim$welch_p
    )
  )
  lp <- lmm %>% filter(var == "updrs_total", visit == "6")
  sens <- bind_rows(sens, tibble(
    analysis = "Linear mixed model, all post-baseline visits (12-month contrast)",
    n = lp$n_id, estimate = lp$estimate, lower = lp$lower, upper = lp$upper, p = lp$p
  ))
  r13 <- res %>% filter(var == "mdsupdrs_iii")
  p13 <- ancova_one("updrs_i_iii")
  sens <- bind_rows(sens, tibble(
    analysis = "MDS-UPDRS Parts I–III sum (all participants)",
    n = p13$n, estimate = p13$estimate, lower = p13$lower,
    upper = p13$upper, p = p13$p
  ))

  # Multiple imputation of the two missing 12-month Part IV values (Krannich module 16)
  mi_ok <- requireNamespace("mice", quietly = TRUE)
  if (mi_ok) {
    suppressPackageStartupMessages(library(mice))
    wi <- d %>%
      filter(visit %in% c(1, 6)) %>%
      select(id, group, visit, mdsupdrs_i, mdsupdrs_ii, mdsupdrs_iii, mdsupdrs_iv) %>%
      pivot_wider(names_from = visit, values_from = c(mdsupdrs_i, mdsupdrs_ii, mdsupdrs_iii, mdsupdrs_iv))
    imp_dat <- wi %>%
      select(-id) %>%
      mutate(group = factor(group))
    imp <- mice(imp_dat, m = 50, method = "pmm", seed = 20261025, printFlag = FALSE)
    fits <- with(imp, lm(I(mdsupdrs_i_6 + mdsupdrs_ii_6 + mdsupdrs_iii_6 + mdsupdrs_iv_6) ~ group +
      I(mdsupdrs_i_1 + mdsupdrs_ii_1 + mdsupdrs_iii_1 + mdsupdrs_iv_1)))
    pl <- summary(pool(fits), conf.int = TRUE)
    pr <- pl[pl$term == "groupGFD", ]
    sens <- bind_rows(sens, tibble(
      analysis = "Multiple imputation of missing Part IV (m = 50, predictive mean matching)",
      n = nrow(wi), estimate = pr$estimate, lower = pr$`2.5 %`,
      upper = pr$`97.5 %`, p = pr$p.value
    ))
  }
  # Leave-one-out stability
  loo <- sapply(seq_len(nrow(wc)), function(i) {
    f <- lm(y6 ~ group + y1, data = wc[-i, ])
    c(coef(f)["groupGFD"], summary(f)$coefficients["groupGFD", 4])
  })
  sens <- bind_rows(sens, tibble(
    analysis = "Leave-one-out range of the ANCOVA estimate",
    n = prim$n - 1, estimate = NA, lower = min(loo[1, ]), upper = max(loo[1, ]),
    p = NA, note = sprintf("p range %.3f–%.3f", min(loo[2, ]), max(loo[2, ]))
  ))
  wcsv(sens, "T3_primary_sensitivity.csv")

  # Missing primary endpoint: who
  miss_prim <- w %>%
    filter(is.na(y1) | is.na(y6)) %>%
    select(id, group, y1, y6)
  wcsv(miss_prim, "QA_missing_primary.csv")

  # ---------------------------------------------------------------------------
  # 8 Subgroups for the primary endpoint (exploratory)
  # ---------------------------------------------------------------------------
  sg_dat <- wc %>% mutate(
    age_grp = ifelse(age < 65, "<65 years", "≥65 years"),
    sex_grp = ifelse(female == 1, "Female", "Male"),
    dur_grp = ifelse(disease_duration_years <= 5, "≤5 years", ">5 years"),
    ledd_grp = ifelse(ledd1 < median(ledd1), "Below median", "Median or above"),
    base_grp = ifelse(y1 < median(y1), "Below median", "Median or above")
  )
  # Hoehn and Yahr stage not used as subgroup: stage 3 in one participant per group
  sg_def <- list(
    age_grp = "Age", sex_grp = "Sex", dur_grp = "Disease duration",
    ledd_grp = "Baseline LEDD", base_grp = "Baseline MDS-UPDRS total"
  )
  sg <- bind_rows(lapply(names(sg_def), function(s) {
    x <- sg_dat
    x$sg <- factor(x[[s]])
    pint <- anova(lm(y6 ~ y1 + group + sg, data = x), lm(y6 ~ y1 + group * sg, data = x))$`Pr(>F)`[2]
    bind_rows(lapply(levels(x$sg), function(l) {
      xs <- x[x$sg == l, ]
      f <- lm(y6 ~ group + y1, data = xs)
      ci <- confint(f)["groupGFD", ]
      tibble(
        subgroup = sg_def[[s]], level = l, n_gfd = sum(xs$group == "GFD"),
        n_control = sum(xs$group == "Control"), estimate = coef(f)["groupGFD"],
        lower = ci[1], upper = ci[2], p_interaction = pint
      )
    }))
  }))
  wcsv(sg, "T_subgroups_primary.csv")

  # ---------------------------------------------------------------------------
  # 9 Medication (LEDD) course
  # ---------------------------------------------------------------------------
  lc <- w %>% mutate(dir = case_when(ledd_change > 0 ~ "increased", ledd_change < 0 ~ "decreased", TRUE ~ "unchanged"))
  ledd_sum <- lc %>%
    group_by(group) %>%
    summarise(
      n = n(), increased = sum(dir == "increased"), unchanged = sum(dir == "unchanged"),
      decreased = sum(dir == "decreased"), mean_change = mean(ledd_change),
      sd_change = sd(ledd_change), median_change = median(ledd_change),
      q1 = quantile(ledd_change, .25), q3 = quantile(ledd_change, .75)
    )
  ledd_fisher <- fisher.test(table(lc$group, lc$dir == "increased"))$p.value
  wcsv(ledd_sum %>% mutate(fisher_p_increase = ledd_fisher), "T_LEDD_course.csv")

  # ---------------------------------------------------------------------------
  # 10 NMR metabolome (exploratory): baseline-adjusted log2 ANCOVA
  # ---------------------------------------------------------------------------
  met <- bind_rows(lapply(metab, ancova_one, transform = "log2")) %>%
    mutate(
      label = metab_lab[var], ratio = 2^estimate, ratio_lower = 2^lower, ratio_upper = 2^upper,
      q_BH = p.adjust(p, "BH")
    )
  # Cross-sectional 12-month and baseline comparisons (to separate comparison types)
  xs <- bind_rows(lapply(metab, function(v) {
    w <- wide16(v) %>% mutate(l1 = safe_log2(y1), l6 = safe_log2(y6))
    t6 <- t.test(l6 ~ group, data = w)
    t1 <- t.test(l1 ~ group, data = w)
    tibble(
      var = v, v6_log2_diff = unname(t6$estimate[2] - t6$estimate[1]), v6_p = t6$p.value,
      v1_log2_diff = unname(t1$estimate[2] - t1$estimate[1]), v1_p = t1$p.value
    )
  })) %>% mutate(v6_q_BH = p.adjust(v6_p, "BH"), v1_q_BH = p.adjust(v1_p, "BH"))
  met <- met %>% left_join(xs, by = "var")
  wcsv(met, "T4_metabolome_log2_ANCOVA.csv")
  # Raw-scale sensitivity for metabolites with non-positive values
  met_raw <- bind_rows(lapply(c("ascorbate", "adenine"), ancova_one)) %>% mutate(label = metab_lab[var])
  wcsv(met_raw, "QA_metabolome_raw_scale.csv")
  met_long <- d %>%
    filter(visit %in% c(1, 6)) %>%
    select(id, group, visit, all_of(metab)) %>%
    pivot_longer(all_of(metab), names_to = "var", values_to = "y")
  wcsv(met_long %>% filter(var == "formate"), "T_formate_individual.csv")

  # Disease-duration interaction (continuous) for metabolites, as reported in the MDS 2026 abstract
  met_int <- bind_rows(lapply(metab, function(v) {
    w <- wide16(v) %>%
      mutate(y1 = safe_log2(y1), y6 = safe_log2(y6)) %>%
      filter(!is.na(y1), !is.na(y6))
    f <- lm(y6 ~ y1 + group * disease_duration_years, data = w)
    tibble(var = v, p_interaction = summary(f)$coefficients["groupGFD:disease_duration_years", 4])
  })) %>% mutate(q_BH = p.adjust(p_interaction, "BH"), label = metab_lab[var])
  wcsv(met_int, "T_metabolome_duration_interaction.csv")

  # ---------------------------------------------------------------------------
  # 11 Recorded clinical events (CRF fields; descriptive)
  # ---------------------------------------------------------------------------
  fu <- d %>% filter(visit != 1)
  ev <- fu %>%
    group_by(id, group) %>%
    summarise(
      any_new_condition = as.integer(any(new_disease_flag == 1, na.rm = TRUE)),
      any_pd_worsening = as.integer(any(new_pd_problem_flag == 1, na.rm = TRUE)),
      any_gi_complaint = as.integer(any(gi_problem_flag == 1, na.rm = TRUE))
    ) %>%
    ungroup()
  ev_sum <- ev %>%
    group_by(group) %>%
    summarise(
      n = n(), new_condition = sum(any_new_condition), pd_worsening = sum(any_pd_worsening),
      gi_complaint = sum(any_gi_complaint)
    )
  ev_p <- sapply(
    c("any_new_condition", "any_pd_worsening", "any_gi_complaint"),
    function(v) fisher.test(table(ev$group, ev[[v]]))$p.value
  )
  gi_base <- d %>%
    filter(visit == 1) %>%
    group_by(group) %>%
    summarise(gi_baseline = sum(gi_problem_flag == 1, na.rm = TRUE))
  wcsv(
    ev_sum %>% left_join(gi_base, by = "group") %>%
      mutate(p_new_condition = ev_p[1], p_pd_worsening = ev_p[2], p_gi = ev_p[3]),
    "T_clinical_events.csv"
  )

  # ---------------------------------------------------------------------------
  # 12 Missingness by visit and group (primary and key secondary)
  # ---------------------------------------------------------------------------
  grid <- expand.grid(id = unique(d$id), visit = c(1, 2, 4, 5, 6), stringsAsFactors = FALSE) %>%
    left_join(d %>% distinct(id, group), by = "id") %>%
    left_join(d %>% select(id, visit, all_of(lmm_vars)), by = c("id", "visit"))
  miss <- grid %>%
    pivot_longer(all_of(lmm_vars), names_to = "var", values_to = "y") %>%
    group_by(var, group, visit) %>%
    summarise(expected = n(), available = sum(!is.na(y)), missing = sum(is.na(y)))
  wcsv(miss, "T_missingness.csv")

  # ---------------------------------------------------------------------------
  # 13 Key numbers for the manuscript build
  # ---------------------------------------------------------------------------
  pick <- function(v) as.list(res[res$var == v, ])
  key <- list(
    generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    n_total = n_distinct(d$id), n_gfd = n_distinct(d$id[d$group == "GFD"]),
    n_control = n_distinct(d$id[d$group == "Control"]),
    n_obs = nrow(d), primary = pick("updrs_total"),
    primary_lmm = as.list(lp), parts_i_iii = as.list(p13),
    sensitivity = sens, ledd = ledd_sum, ledd_fisher = ledd_fisher,
    events = ev_sum, events_p = as.list(ev_p),
    metab_min_q = min(met$q_BH), metab_n_p05 = sum(met$p < 0.05),
    metab_v6_n_p05 = sum(met$v6_p < 0.05), metab_v6_n_q05 = sum(met$v6_q_BH < 0.05),
    metab_int_n_p05 = sum(met_int$p_interaction < 0.05), metab_int_min_q = min(met_int$q_BH),
    formate = as.list(met[met$var == "formate", ]),
    mi_available = mi_ok
  )
  write_json(key, file.path(out, "key_numbers.json"), auto_unbox = TRUE, digits = 10, pretty = TRUE, na = "null")
  saveRDS(list(res = res, lmm = lmm, sens = sens, sg = sg, met = met), file.path(out, "results_main_publication.rds"))
  writeLines(capture.output(sessionInfo()), file.path(qa, "session_ancova.txt"))
  cat(
    "Analysis finished:", nrow(res), "ANCOVA endpoints,", nrow(met), "metabolites,",
    nrow(lmm), "LMM contrasts\n"
  )
})

# 02 Longitudinal MMRM, slopes, LEDD, cognition and responders ----------------
local({
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(nlme)
    library(lme4)
    library(lmerTest)
    library(emmeans)
    library(mice)
    library(jsonlite)
  })
  options(dplyr.summarise.inform = FALSE, warn = 1)
  emm_options(lmer.df = "satterthwaite")
  set.seed(20261026)

  src_dir <- input_dir
  ancova_results <- ancova_dir
  out <- longitudinal_dir
  qa <- qa_dir
  wcsv <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE, na = "")

  # ---------------------------------------------------------------------------
  # 1 Data (shared scoring and eligibility rules)
  # ---------------------------------------------------------------------------
  raw <- read.csv(file.path(src_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
  d <- raw %>% filter(longitudinal_eligible == 1)
  stopifnot(nrow(d) == 284, n_distinct(d$record_id) == 57, !any(duplicated(d[, c("record_id", "visit")])))
  l3 <- read.csv(file.path(src_dir, "source_List3.csv"), stringsAsFactors = FALSE)
  l3 <- l3[!duplicated(l3[, c("record_id", "event")]), ]
  d <- d %>% left_join(l3 %>% select(record_id, event, bdi = beck_scale), by = c("record_id", "event"))
  stopifnot(sum(is.na(d$bdi)) == 0)

  pdq_items <- c(10, 6, 6, 4, 3, 4, 3, 3)
  pdq_dom <- as.matrix(d[, paste0("pdq39_", 1:8)])
  month_map <- c(`1` = 0, `2` = 1.5, `4` = 6, `5` = 9, `6` = 12) # author query AQ5
  d <- d %>% mutate(
    group = factor(ifelse(diet == 1, "GFD", "Control"), levels = c("Control", "GFD")),
    id = factor(record_id), visitf = factor(visit, levels = c(1, 2, 4, 5, 6)),
    month = unname(month_map[as.character(visit)]),
    updrs_total = mdsupdrs_i + mdsupdrs_ii + mdsupdrs_iii + mdsupdrs_iv,
    updrs_i_iii = mdsupdrs_i + mdsupdrs_ii + mdsupdrs_iii,
    pdq39_si = rowMeans(sweep(pdq_dom, 2, 4 * pdq_items, "/") * 100),
    psqi_global = psqi_1 + psqi_2 + psqi_3 + psqi_4 + psqi_5 + psqi_6 + psqi_7,
    female = as.integer(sex == 0)
  ) # AQ4
  base_ledd <- d %>%
    filter(visit == 1) %>%
    select(id, ledd0 = ledd)
  d <- d %>%
    left_join(base_ledd, by = "id") %>%
    mutate(ledd0_100 = ledd0 / 100, dledd_100 = (ledd - ledd0) / 100)

  ep <- read.csv(file.path(ancova_results, "T2_endpoints_ANCOVA_all.csv"), stringsAsFactors = FALSE) %>%
    select(var, label, family, unit, better, digits,
      anc_est = estimate, anc_lower = lower, anc_upper = upper,
      anc_p = p, anc_n = n
    )
  stopifnot(all(ep$var %in% names(d)))
  clin <- ep$var[ep$family %in% c("primary", "key_secondary", "other_secondary", "medication")]
  post_visits <- c(2, 4, 5, 6)

  # ---------------------------------------------------------------------------
  # 2 MMRM engine: post-baseline visits, baseline value as covariate
  #   y_it = b0 + b1*y_i0 + visit_t + b1t*y_i0*visit_t + group + group*visit_t + e_it
  #   e_i ~ N(0, Sigma), Sigma unstructured (pre-specified fallbacks below), REML,
  #   Satterthwaite-type degrees of freedom (emmeans 'appx-satterthwaite').
  # ---------------------------------------------------------------------------
  structures <- c("UN", "HCS", "HAR1", "CS")
  mmrm_data <- function(v, covs = NULL) {
    base <- d %>%
      filter(visit == 1) %>%
      select(id, y0 = all_of(v))
    d %>%
      filter(visit %in% post_visits) %>%
      select(id, group, visit, visitf, month,
        y = all_of(v), age, female, disease_duration_years,
        educ_yeae, ledd0_100, dledd_100
      ) %>%
      left_join(base, by = "id") %>%
      filter(!is.na(y), !is.na(y0)) %>%
      mutate(visitf = droplevels(visitf), vi = match(visit, post_visits)) %>%
      arrange(id, visit) %>%
      as.data.frame()
  }
  fit_gls <- function(form, w, struct) {
    args <- list(
      model = form, data = w, method = "REML", na.action = na.omit,
      control = glsControl(maxIter = 200, msMaxIter = 200, opt = "optim")
    )
    if (struct == "UN") {
      args$correlation <- corSymm(form = ~ vi | id)
      args$weights <- varIdent(form = ~ 1 | visitf)
    }
    if (struct == "HCS") {
      args$correlation <- corCompSymm(form = ~ vi | id)
      args$weights <- varIdent(form = ~ 1 | visitf)
    }
    if (struct == "HAR1") {
      args$correlation <- corCAR1(form = ~ month | id)
      args$weights <- varIdent(form = ~ 1 | visitf)
    }
    if (struct == "CS") {
      args$correlation <- corCompSymm(form = ~ vi | id)
    }
    do.call(gls, args)
  }
  mmrm_fit <- function(v, covs = NULL, struct = NULL, bxv = TRUE, drop_id = NULL) {
    w <- mmrm_data(v)
    if (!is.null(drop_id)) w <- w[w$id != drop_id, ]
    rhs <- c(if (bxv) "y0 * visitf" else "y0", "group * visitf", covs)
    form <- as.formula(paste("y ~", paste(rhs, collapse = " + ")))
    tried <- if (is.null(struct)) structures else struct
    for (s in tried) {
      f <- tryCatch(fit_gls(form, w, s), error = function(e) NULL)
      if (!is.null(f)) {
        return(list(fit = f, struct = s, data = w, form = form))
      }
    }
    stop("No covariance structure converged for ", v)
  }
  mmrm_contrasts <- function(m) {
    suppressMessages({
      em <- emmeans(m$fit, ~ group | visitf, data = m$data, mode = "appx-satterthwaite")
      ct <- as.data.frame(summary(contrast(em, list("GFD - Control" = c(-1, 1))), infer = TRUE))
      avg <- as.data.frame(summary(contrast(
        emmeans(m$fit, ~group, data = m$data, mode = "appx-satterthwaite"),
        list("GFD - Control" = c(-1, 1))
      ), infer = TRUE))
      joint <- as.data.frame(test(contrast(em, list("GFD - Control" = c(-1, 1))), by = NULL, joint = TRUE))
      stopifnot(nrow(joint) == 1)
      list(visit = ct, avg = avg, joint_p = joint$p.value, joint_F = joint$F.ratio, adj_means = as.data.frame(summary(em, infer = TRUE)))
    })
  }

  mm <- list()
  mm_rows <- list()
  vis_rows <- list()
  means_rows <- list()
  for (v in ep$var) {
    m <- mmrm_fit(v)
    cc <- mmrm_contrasts(m)
    mm[[v]] <- m
    v6 <- cc$visit %>% filter(visitf == "6")
    mm_rows[[v]] <- tibble(
      var = v, structure = m$struct, n_id = n_distinct(m$data$id), n_obs = nrow(m$data),
      n_gfd = n_distinct(m$data$id[m$data$group == "GFD"]),
      n_control = n_distinct(m$data$id[m$data$group == "Control"]),
      est12 = v6$estimate, lower12 = v6$lower.CL, upper12 = v6$upper.CL, p12 = v6$p.value,
      df12 = v6$df, avg_est = cc$avg$estimate, avg_lower = cc$avg$lower.CL,
      avg_upper = cc$avg$upper.CL, avg_p = cc$avg$p.value, joint_F = cc$joint_F,
      joint_p = cc$joint_p, aic = AIC(m$fit)
    )
    vis_rows[[v]] <- cc$visit %>% transmute(
      var = v, visit = as.integer(as.character(visitf)), estimate,
      lower = lower.CL, upper = upper.CL, p = p.value
    )
    means_rows[[v]] <- cc$adj_means %>% transmute(
      var = v, group, visit = as.integer(as.character(visitf)),
      emmean, lower = lower.CL, upper = upper.CL
    )
  }
  mmres <- bind_rows(mm_rows) %>%
    left_join(ep, by = "var") %>%
    group_by(family) %>%
    mutate(
      p12_adj = case_when(
        family %in% c("primary", "medication") ~ p12,
        family == "key_secondary" ~ p.adjust(p12, "holm"),
        TRUE ~ p.adjust(p12, "BH")
      ),
      adjustment = case_when(
        family == "primary" ~ "none (single primary endpoint)",
        family == "key_secondary" ~ "Holm", family == "medication" ~ "none",
        TRUE ~ "Benjamini-Hochberg"
      )
    ) %>%
    ungroup()
  # observed baseline / 12-month summaries for tables
  obs_sum <- bind_rows(lapply(ep$var, function(v) {
    w <- d %>%
      filter(visit %in% c(1, 6)) %>%
      select(id, group, visit, y = all_of(v)) %>%
      pivot_wider(names_from = visit, values_from = y, names_prefix = "v")
    bind_rows(lapply(c("GFD", "Control"), function(g) {
      x <- w[w$group == g, ]
      tibble(
        var = v, group = g, base_n = sum(!is.na(x$v1)), base_mean = mean(x$v1, na.rm = TRUE),
        base_sd = sd(x$v1, na.rm = TRUE), v6_n = sum(!is.na(x$v6)), v6_mean = mean(x$v6, na.rm = TRUE),
        v6_sd = sd(x$v6, na.rm = TRUE)
      )
    }))
  }))
  pd_ <- function(x, g) {
    x %>%
      filter(group == g) %>%
      select(-group) %>%
      rename_with(~ paste0(tolower(substr(g, 1, 3)), "_", .x), -var)
  }
  mmres <- mmres %>%
    left_join(pd_(obs_sum, "GFD"), by = "var") %>%
    left_join(pd_(obs_sum, "Control"), by = "var")
  # standardised effects (pooled baseline SD), oriented so that positive favours GFD
  mmres <- mmres %>% mutate(
    sd_pool = sqrt(((gfd_base_n - 1) * gfd_base_sd^2 + (con_base_n - 1) * con_base_sd^2) / (gfd_base_n + con_base_n - 2)),
    sgn = case_when(better == "lower" ~ -1, better == "higher" ~ 1, TRUE ~ NA_real_),
    smd_fav = est12 / sd_pool * sgn,
    smd_fav_lower = pmin(lower12 * sgn, upper12 * sgn) / sd_pool,
    smd_fav_upper = pmax(lower12 * sgn, upper12 * sgn) / sd_pool
  )
  wcsv(mmres, "MMRM_summary.csv")
  wcsv(bind_rows(vis_rows), "MMRM_visit_contrasts.csv")
  wcsv(bind_rows(means_rows), "MMRM_adjusted_means.csv")

  # QA: in participants with all four post-baseline visits, an unstructured MMRM with baseline x visit
  # reproduces the per-visit ANCOVA exactly (GLS with identical regressors equals OLS)
  chk <- bind_rows(lapply(c("updrs_total", "mdsupdrs_iii", "moca", "pdq39_si"), function(v) {
    w <- mmrm_data(v)
    keep <- names(which(table(w$id) == 4))
    w <- droplevels(w[w$id %in% keep, ])
    f <- fit_gls(y ~ y0 * visitf + group * visitf, w, "UN")
    ct <- suppressMessages(as.data.frame(contrast(
      emmeans(f, ~ group | visitf, data = w, mode = "df.error"),
      list(d = c(-1, 1))
    )))
    a <- coef(lm(y ~ group + y0, data = w[w$visit == 6, ]))["groupGFD"]
    tibble(var = v, n = length(keep), mmrm12 = ct$estimate[ct$visitf == "6"], ancova12 = unname(a))
  })) %>% mutate(abs_diff = abs(mmrm12 - ancova12))
  wcsv(chk, "QA_MMRM_vs_ANCOVA_complete_cases.csv")
  stopifnot(max(chk$abs_diff) < 1e-4)

  # ---------------------------------------------------------------------------
  # 3 Rate of change: constrained random-slope model on all five visits
  #   y_it = b0 + b1*month + b2*month*GFD + u_0i + u_1i*month + e_it  (baseline means constrained equal)
  # ---------------------------------------------------------------------------
  slope_fit <- function(v) {
    w <- d %>%
      select(id, group, month, y = all_of(v)) %>%
      filter(!is.na(y)) %>%
      mutate(gfd = as.integer(group == "GFD")) %>%
      as.data.frame()
    specs <- list(
      c("correlated intercept and slope", "y ~ month + month:gfd + (1 + month | id)"),
      c("uncorrelated intercept and slope", "y ~ month + month:gfd + (1 | id) + (0 + month | id)"),
      c("random intercept", "y ~ month + month:gfd + (1 | id)")
    )
    for (s in specs) {
      f <- suppressMessages(suppressWarnings(lmer(as.formula(s[2]), data = w, REML = TRUE)))
      msgs <- f@optinfo$conv$lme4$messages
      if (!isSingular(f) && is.null(msgs)) break
    }
    cf <- summary(f)$coefficients
    b <- cf["month:gfd", ]
    bc <- cf["month", ]
    vc <- vcov(f)
    se_g <- sqrt(vc["month", "month"] + vc["month:gfd", "month:gfd"] + 2 * vc["month", "month:gfd"])
    tibble(
      var = v, re_structure = s[1], n_id = n_distinct(w$id), n_obs = nrow(w),
      slope_control = 12 * bc["Estimate"], slope_control_lower = 12 * (bc["Estimate"] - 1.96 * bc["Std. Error"]),
      slope_control_upper = 12 * (bc["Estimate"] + 1.96 * bc["Std. Error"]),
      slope_gfd = 12 * (bc["Estimate"] + b["Estimate"]),
      slope_gfd_lower = 12 * (bc["Estimate"] + b["Estimate"] - 1.96 * se_g),
      slope_gfd_upper = 12 * (bc["Estimate"] + b["Estimate"] + 1.96 * se_g),
      slope_diff = 12 * b["Estimate"], df = b["df"],
      slope_diff_lower = 12 * (b["Estimate"] - qt(.975, b["df"]) * b["Std. Error"]),
      slope_diff_upper = 12 * (b["Estimate"] + qt(.975, b["df"]) * b["Std. Error"]),
      slope_p = b["Pr(>|t|)"], intercept = cf["(Intercept)", "Estimate"], singular = isSingular(f)
    )
  }
  slopes <- bind_rows(lapply(clin, slope_fit)) %>% left_join(ep %>% select(var, label, family, unit, better, digits), by = "var")
  wcsv(slopes, "slopes_per_year.csv")

  # ---------------------------------------------------------------------------
  # 4 Primary endpoint: sensitivity analyses
  # ---------------------------------------------------------------------------
  P <- mmres %>% filter(var == "updrs_total")

  row12 <- function(m, label) {
    ct <- mmrm_contrasts(m)$visit %>% filter(visitf == "6")
    tibble(
      analysis = label, structure = m$struct, n = n_distinct(m$data$id), estimate = ct$estimate,
      lower = ct$lower.CL, upper = ct$upper.CL, p = ct$p.value, aic = AIC(m$fit)
    )
  }
  sens <- list(row12(mm[["updrs_total"]], "Primary analysis: MMRM, unstructured covariance"))
  str_cmp <- list()
  for (s in c("HCS", "HAR1", "CS")) {
    m <- tryCatch(mmrm_fit("updrs_total", struct = s), error = function(e) NULL)
    if (!is.null(m)) {
      lab <- c(
        HCS = "MMRM, heterogeneous compound symmetry", HAR1 = "MMRM, heterogeneous continuous-time AR(1)",
        CS = "MMRM, compound symmetry"
      )[s]
      sens[[length(sens) + 1]] <- row12(m, lab)
    }
  }
  sens[[length(sens) + 1]] <- row12(mmrm_fit("updrs_total", bxv = FALSE), "MMRM without baseline × visit interaction")
  sens[[length(sens) + 1]] <- row12(
    mmrm_fit("updrs_total", covs = c("age", "female", "disease_duration_years")),
    "MMRM additionally adjusted for age, sex and disease duration"
  )
  sens[[length(sens) + 1]] <- row12(
    mmrm_fit("updrs_total", covs = c("ledd0_100", "dledd_100")),
    "MMRM conditional on baseline LEDD and time-varying LEDD change"
  )
  sens[[length(sens) + 1]] <- row12(mmrm_fit("updrs_i_iii"), "MMRM of MDS-UPDRS Parts I–III sum")
  sens[[length(sens) + 1]] <- tibble(
    analysis = "Complete-case ANCOVA at 12 months (ANCOVA sensitivity analysis)",
    structure = "–", n = P$anc_n, estimate = P$anc_est, lower = P$anc_lower,
    upper = P$anc_upper, p = P$anc_p, aic = NA
  )
  sl <- slopes %>% filter(var == "updrs_total")
  sens[[length(sens) + 1]] <- tibble(
    analysis = "Random-slope model, difference in change over 12 months",
    structure = sl$re_structure, n = sl$n_id, estimate = sl$slope_diff,
    lower = sl$slope_diff_lower, upper = sl$slope_diff_upper, p = sl$slope_p, aic = NA
  )
  # delta-adjusted multiple imputation (MNAR) for the two missing 12-month Part IV values
  wi <- d %>%
    filter(visit %in% c(1, 6)) %>%
    select(id, group, visit, mdsupdrs_i, mdsupdrs_ii, mdsupdrs_iii, mdsupdrs_iv) %>%
    pivot_wider(names_from = visit, values_from = c(mdsupdrs_i, mdsupdrs_ii, mdsupdrs_iii, mdsupdrs_iv))
  miss_iv <- is.na(wi$mdsupdrs_iv_6)
  imp <- mice(wi %>% select(-id) %>% mutate(group = factor(group)), m = 50, method = "pmm", seed = 20261026, printFlag = FALSE)
  for (delta in c(0, 5, 10)) {
    ests <- lapply(seq_len(50), function(k) {
      x <- complete(imp, k)
      x$mdsupdrs_iv_6[miss_iv] <- x$mdsupdrs_iv_6[miss_iv] + delta
      x$t1 <- x$mdsupdrs_i_1 + x$mdsupdrs_ii_1 + x$mdsupdrs_iii_1 + x$mdsupdrs_iv_1
      x$t6 <- x$mdsupdrs_i_6 + x$mdsupdrs_ii_6 + x$mdsupdrs_iii_6 + x$mdsupdrs_iv_6
      lm(t6 ~ group + t1, data = x)
    })
    pr <- summary(pool(as.mira(ests)), conf.int = TRUE)
    pr <- pr[pr$term == "groupGFD", ]
    sens[[length(sens) + 1]] <- tibble(
      analysis = if (delta == 0) {
        "Multiple imputation of missing Part IV (MAR, m = 50)"
      } else {
        sprintf("Delta-adjusted imputation: missing GFD values +%d points (MNAR)", delta)
      },
      structure = "–", n = nrow(wi), estimate = pr$estimate, lower = pr$`2.5 %`, upper = pr$`97.5 %`, p = pr$p.value, aic = NA
    )
  }
  # leave-one-participant-out on the primary MMRM
  loo <- sapply(levels(droplevels(mm[["updrs_total"]]$data$id)), function(i) {
    m <- mmrm_fit("updrs_total", struct = mm[["updrs_total"]]$struct, drop_id = i)
    ct <- mmrm_contrasts(m)$visit %>% filter(visitf == "6")
    c(ct$estimate, ct$p.value)
  })
  sens[[length(sens) + 1]] <- tibble(
    analysis = "Leave-one-participant-out range (MMRM)", structure = mm[["updrs_total"]]$struct,
    n = 56, estimate = NA, lower = min(loo[1, ]), upper = max(loo[1, ]), p = NA, aic = NA,
    note = sprintf("p range %.3f–%.3f", min(loo[2, ]), max(loo[2, ]))
  )
  sens <- bind_rows(sens)
  wcsv(sens, "primary_sensitivity.csv")
  res_p <- residuals(mm[["updrs_total"]]$fit, type = "normalized")
  wcsv(tibble(
    fitted = fitted(mm[["updrs_total"]]$fit), resid_norm = as.numeric(res_p),
    group = mm[["updrs_total"]]$data$group, visit = mm[["updrs_total"]]$data$visit
  ), "primary_residuals.csv")
  full_id <- names(which(table(mm[["updrs_total"]]$data$id) == 4))[1]
  cs_un <- getVarCov(mm[["updrs_total"]]$fit, individual = full_id)
  cs_un <- matrix(as.numeric(cs_un), nrow = 4, dimnames = list(NULL, c("1.5 m", "6 m", "9 m", "12 m")))
  wcsv(data.frame(visit = c("1.5 m", "6 m", "9 m", "12 m"), cov2cor(cs_un), check.names = FALSE), "primary_UN_correlations.csv")

  # ---------------------------------------------------------------------------
  # 5 LEDD: course and time-varying association with motor outcomes (conditional, not causal)
  # ---------------------------------------------------------------------------
  ledd_rows <- list()
  for (v in c("mdsupdrs_iii", "updrs_total", "prefer_chuze_rychlost", "tug_cas")) {
    m <- mmrm_fit(v, covs = c("ledd0_100", "dledd_100"))
    ct <- mmrm_contrasts(m)$visit %>% filter(visitf == "6")
    tt <- summary(m$fit)$tTable["dledd_100", ]
    dfr <- m$fit$dims$N - m$fit$dims$p
    base <- mmres %>% filter(var == v)
    ledd_rows[[v]] <- tibble(
      var = v, structure = m$struct, n = n_distinct(m$data$id),
      coef_per100 = tt["Value"], coef_lower = tt["Value"] - qt(.975, dfr) * tt["Std.Error"],
      coef_upper = tt["Value"] + qt(.975, dfr) * tt["Std.Error"], coef_p = tt["p-value"],
      cond12 = ct$estimate, cond12_lower = ct$lower.CL, cond12_upper = ct$upper.CL, cond12_p = ct$p.value,
      uncond12 = base$est12, uncond12_lower = base$lower12, uncond12_upper = base$upper12, uncond12_p = base$p12
    )
  }
  ledd_cond <- bind_rows(ledd_rows) %>% left_join(ep %>% select(var, label, unit, digits), by = "var")
  wcsv(ledd_cond, "LEDD_conditional.csv")
  ledd_vis <- d %>%
    group_by(id, group) %>%
    arrange(visit) %>%
    summarise(
      any_increase = as.integer(any(ledd > first(ledd))), change12 = ledd[visit == 6] - ledd[visit == 1],
      first_increase_month = ifelse(any(ledd > first(ledd)), min(month[ledd > first(ledd)]), NA)
    )
  ledd_sum <- ledd_vis %>%
    group_by(group) %>%
    summarise(
      n = n(), any_increase = sum(any_increase), increase12 = sum(change12 > 0), decrease12 = sum(change12 < 0),
      unchanged12 = sum(change12 == 0), mean_change12 = mean(change12), sd_change12 = sd(change12),
      median_first_increase = median(first_increase_month, na.rm = TRUE)
    ) %>%
    mutate(
      fisher_any = fisher.test(table(ledd_vis$group, ledd_vis$any_increase))$p.value,
      fisher_12 = fisher.test(table(ledd_vis$group, ledd_vis$change12 > 0))$p.value
    )
  wcsv(ledd_sum, "LEDD_course.csv")
  wcsv(ledd_vis %>% left_join(d %>% filter(visit %in% c(1, 6)) %>% select(id, visit, mdsupdrs_iii) %>%
    pivot_wider(names_from = visit, values_from = mdsupdrs_iii, names_prefix = "u3_") %>%
    mutate(u3_change12 = u3_6 - u3_1), by = "id"), "LEDD_motor_individual.csv")

  # ---------------------------------------------------------------------------
  # 6 Cognition: ceiling, practice effect and education
  # ---------------------------------------------------------------------------
  moca_ceiling <- d %>%
    group_by(group, visit, month) %>%
    summarise(n = n(), at30 = sum(moca == 30), at29plus = sum(moca >= 29), mean = mean(moca), sd = sd(moca))
  wcsv(moca_ceiling, "MoCA_ceiling.csv")
  moca_edu <- row12(mmrm_fit("moca", covs = "educ_yeae"), "MoCA MMRM additionally adjusted for years of education")
  mw <- d %>%
    filter(visit %in% c(1, 2, 6)) %>%
    select(id, group, visit, moca) %>%
    pivot_wider(names_from = visit, values_from = moca, names_prefix = "m")
  pr15 <- mw %>%
    group_by(group) %>%
    summarise(
      change15 = mean(m2 - m1), sd15 = sd(m2 - m1), change12 = mean(m6 - m1),
      sd12 = sd(m6 - m1), n = n()
    )
  welch_moca <- t.test((mw$m6 - mw$m1)[mw$group == "GFD"], (mw$m6 - mw$m1)[mw$group == "Control"])
  practice <- t.test(mw$m2 - mw$m1) # both groups together, baseline to 1.5 months
  moca_extra <- list(
    education = moca_edu, change = pr15, welch_change_p = welch_moca$p.value,
    welch_change_diff = unname(welch_moca$estimate[1] - welch_moca$estimate[2]),
    practice_mean = unname(practice$estimate), practice_lower = practice$conf.int[1],
    practice_upper = practice$conf.int[2], practice_p = practice$p.value
  )
  wcsv(bind_rows(moca_edu), "MoCA_education_sensitivity.csv")

  # ---------------------------------------------------------------------------
  # 7 Responder analysis at 12 months (post hoc, exploratory)
  #   MDS-UPDRS III: improvement <= -3.25 (=> >= 4 points), worsening >= +4.63 (=> >= 5 points)  [Horvath 2015]
  #   PDQ-39 SI:     improvement <= -4.72, worsening >= +4.22                                      [Horvath 2017]
  # ---------------------------------------------------------------------------
  wilson <- function(x, n, z = qnorm(.975)) {
    p <- x / n
    den <- 1 + z^2 / n
    c(
      (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den,
      (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den
    )
  }
  newcombe <- function(x1, n1, x2, n2) { # Newcombe (1998) method 10, hybrid score
    p1 <- x1 / n1
    p2 <- x2 / n2
    w1 <- wilson(x1, n1)
    w2 <- wilson(x2, n2)
    dd <- p1 - p2
    c(dd, dd - sqrt((p1 - w1[1])^2 + (w2[2] - p2)^2), dd + sqrt((w1[2] - p1)^2 + (p2 - w2[1])^2))
  }
  resp_rows <- list()
  resp_ind <- list()
  for (rr in list(
    list(v = "mdsupdrs_iii", imp = -3.25, wor = 4.63, src = "Horvath 2015"),
    list(v = "pdq39_si", imp = -4.72, wor = 4.22, src = "Horvath 2017")
  )) {
    w <- d %>%
      filter(visit %in% c(1, 6)) %>%
      select(id, group, visit, y = all_of(rr$v)) %>%
      pivot_wider(names_from = visit, values_from = y, names_prefix = "v") %>%
      mutate(change = v6 - v1) %>%
      filter(!is.na(change)) %>%
      mutate(cat = case_when(change <= rr$imp ~ "improved", change >= rr$wor ~ "worsened", TRUE ~ "no relevant change"))
    resp_ind[[rr$v]] <- w %>% mutate(var = rr$v)
    for (k in c("improved", "worsened")) {
      x1 <- sum(w$cat[w$group == "GFD"] == k)
      n1 <- sum(w$group == "GFD")
      x2 <- sum(w$cat[w$group == "Control"] == k)
      n2 <- sum(w$group == "Control")
      nc <- newcombe(x1, n1, x2, n2)
      lg <- glm(I(cat == k) ~ group + v1, data = w, family = binomial)
      or <- exp(c(coef(lg)["groupGFD"], suppressMessages(confint.default(lg)["groupGFD", ])))
      resp_rows[[paste(rr$v, k)]] <- tibble(
        var = rr$v, category = k, threshold = ifelse(k == "improved", rr$imp, rr$wor),
        source = rr$src, x_gfd = x1, n_gfd = n1, x_control = x2, n_control = n2, rd = nc[1], rd_lower = nc[2], rd_upper = nc[3],
        fisher_p = fisher.test(matrix(c(x1, n1 - x1, x2, n2 - x2), 2))$p.value, or_adj = or[1], or_lower = or[2], or_upper = or[3],
        or_p = summary(lg)$coefficients["groupGFD", 4]
      )
    }
  }
  wcsv(bind_rows(resp_rows), "responders.csv")
  wcsv(bind_rows(resp_ind), "responders_individual.csv")

  # ---------------------------------------------------------------------------
  # 8 Observed means (figures) and key numbers
  # ---------------------------------------------------------------------------
  obs <- d %>%
    select(id, group, visit, month, all_of(clin)) %>%
    pivot_longer(all_of(clin), names_to = "var", values_to = "y") %>%
    filter(!is.na(y)) %>%
    group_by(var, group, visit, month) %>%
    summarise(
      n = n(), mean = mean(y), sd = sd(y), lower = mean - qt(.975, n - 1) * sd / sqrt(n),
      upper = mean + qt(.975, n - 1) * sd / sqrt(n)
    )
  wcsv(obs, "observed_means_by_visit.csv")

  pick <- function(df, v) as.list(df[df$var == v, ])
  key <- list(
    generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), n_total = 57,
    primary = pick(mmres, "updrs_total"), primary_slope = pick(slopes, "updrs_total"),
    sensitivity = sens, structure_primary = mm[["updrs_total"]]$struct,
    moca = moca_extra, ledd = ledd_sum, ledd_conditional = ledd_cond,
    responders = bind_rows(resp_rows),
    loo_est_range = range(loo[1, ]), loo_p_range = range(loo[2, ])
  )
  write_json(key, file.path(out, "key_numbers.json"), auto_unbox = TRUE, digits = 10, pretty = TRUE, na = "null")
  saveRDS(list(mmres = mmres, slopes = slopes, sens = sens, ledd = ledd_cond), file.path(out, "results.rds"))
  writeLines(capture.output(sessionInfo()), file.path(qa, "session_longitudinal.txt"))
  cat(
    "Longitudinal analysis finished:", nrow(mmres), "MMRM endpoints;", nrow(slopes), "slope models; primary structure",
    mm[["updrs_total"]]$struct, "\n"
  )
  print(table(mmres$structure))
})

# 03 Post hoc LEDD models and interactions - full 40-test family --------------
local({
  suppressPackageStartupMessages({
    library(nlme)
    library(emmeans)
    library(sandwich)
    library(ggplot2)
  })
  options(warn = 1)
  set.seed(20261027)
  wc <- function(x, f) write.csv(x, file.path(exploratory_dir, f), row.names = FALSE, na = "")
  raw <- read.csv(file.path(input_dir, "analysis_long.csv"), stringsAsFactors = FALSE)
  d <- raw[raw$longitudinal_eligible == 1, ]
  stopifnot(
    nrow(raw) == 285, nrow(d) == 284, length(unique(d$record_id)) == 57,
    !anyDuplicated(d[, c("record_id", "visit")])
  )
  b <- d[d$visit == 1, ]
  b <- b[order(b$record_id), ]
  end <- d[d$visit == 6, ]
  end <- end[match(b$record_id, end$record_id), ]
  stopifnot(identical(b$record_id, end$record_id), all(b$diet == end$diet))
  vars <- c("moca", "mdsupdrs_iii", "tug_cas", "prefer_chuze_rychlost", "rychla_chuze_delka_krok")
  labs <- c("MoCA", "MDS-UPDRS III", "TUG-Dauer", "Gehgeschwindigkeit, bevorzugt", "Schrittlänge, schnell")
  units <- c("Punkte", "Punkte", "s*", "m/s*", "cm*")
  meta <- data.frame(var = vars, label = labs, unit = units, better = c(1, -1, -1, 1, 1))
  wc(meta, "00_endpoints.csv")
  post <- d[d$visit %in% c(2, 4, 5, 6), ]
  post$id <- factor(post$record_id)
  post$group <- factor(ifelse(post$diet == 1, "GFD", "STD"), levels = c("STD", "GFD"))
  post$visitf <- factor(post$visit, levels = c(2, 4, 5, 6))
  post$vi <- match(post$visit, c(2, 4, 5, 6))
  post$ledd0 <- b$ledd[match(post$record_id, b$record_id)] / 100
  post$dledd <- post$ledd / 100 - post$ledd0
  post <- post[order(post$id, post$vi), ]
  base_group <- ifelse(b$diet == 1, "GFD", "STD")
  desc <- do.call(rbind, lapply(c("All", "<=5 years", ">5 years", "MoCA<26", "MoCA>=26"), function(s) {
    keep <- switch(s,
      "All" = rep(TRUE, nrow(b)),
      "<=5 years" = b$disease_duration_years <= 5,
      ">5 years" = b$disease_duration_years > 5,
      "MoCA<26" = b$moca < 26,
      "MoCA>=26" = b$moca >= 26
    )
    do.call(rbind, lapply(c("STD", "GFD"), function(g) {
      k <- keep & base_group == g
      data.frame(
        stratum = s, group = g, n = sum(k), age = mean(b$age[k]), duration = mean(b$disease_duration_years[k]),
        ledd0 = mean(b$ledd[k]), delta_ledd = mean(end$ledd[k] - b$ledd[k]), moca0 = mean(b$moca[k]),
        moca6 = mean(end$moca[k]), moca30_v6 = sum(end$moca[k] == 30)
      )
    }))
  }))
  wc(desc, "01_population.csv")
  mmrows <- list()
  diagrows <- list()
  fits <- list()
  warnlog <- character()
  mmd <- list()
  for (v in vars) {
    w <- post
    w$y <- w[[v]]
    w$y0 <- b[[v]][match(w$record_id, b$record_id)]
    w <- w[complete.cases(w[, c("y", "y0", "ledd0", "dledd")]), ]
    for (a in c("A", "B")) {
      key <- paste(v, a, sep = "__")
      cat("MMRM", key, "\n")
      form <- as.formula(paste("y ~ y0 * visitf + group * visitf + ledd0", if (a == "B") "+ dledd" else ""))
      fit <- tryCatch(
        withCallingHandlers(
          gls(form,
            data = w, method = "REML", correlation = corSymm(form = ~ vi | id),
            weights = varIdent(form = ~ 1 | visitf), na.action = na.fail,
            control = glsControl(maxIter = 200, msMaxIter = 200, opt = "optim")
          ),
          warning = function(e) {
            warnlog <<- c(warnlog, paste(key, conditionMessage(e)))
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) {
          warnlog <<- c(warnlog, paste(key, "FAILED", conditionMessage(e)))
          NULL
        }
      )
      if (is.null(fit)) stop("Failed planned model: ", key)
      # Keep a self-contained formula for the model refits used by emmeans.
      fit$call$model <- formula(fit)
      fits[[key]] <- fit
      e <- emmeans(fit, ~ group | visitf, data = w, mode = "appx-satterthwaite")
      cv <- as.data.frame(summary(contrast(e, list(GFD_minus_STD = c(-1, 1))), infer = TRUE))
      ca <- as.data.frame(summary(contrast(
        emmeans(fit, ~group, data = w, mode = "appx-satterthwaite"),
        list(GFD_minus_STD = c(-1, 1))
      ), infer = TRUE))
      z <- rbind(
        data.frame(target = "V6", cv[cv$visitf == "6", c("estimate", "SE", "df", "lower.CL", "upper.CL", "p.value")]),
        data.frame(target = "mean_visits", ca[, c("estimate", "SE", "df", "lower.CL", "upper.CL", "p.value")])
      )
      names(z) <- c("target", "estimate", "se", "df", "lower", "upper", "p")
      mmrows[[key]] <- cbind(data.frame(var = v, variant = a, n = length(unique(w$id)), observations = nrow(w)), z)
      cm <- corMatrix(fit$modelStruct$corStruct)[[1]]
      diagrows[[key]] <- data.frame(
        var = v, variant = a, n = nrow(w), aic = AIC(fit),
        min_correlation_eigen = min(eigen(cm, symmetric = TRUE)$values),
        max_abs_normalized_resid = max(abs(residuals(fit, type = "normalized")))
      )
      mmd[[key]] <- data.frame(
        var = v, variant = a, id = w$id, fitted = as.numeric(fitted(fit)),
        resid = as.numeric(residuals(fit, type = "normalized"))
      )
    }
  }
  mm <- do.call(rbind, mmrows)
  rownames(mm) <- NULL
  wc(do.call(rbind, diagrows), "02_mmrm_diagnostics.csv")
  wc(do.call(rbind, mmd), "02_mmrm_residuals.csv")
  contrast_hc3 <- function(f, cvec) {
    cv <- vcovHC(f, type = "HC3")
    est <- sum(cvec * coef(f))
    se <- sqrt(drop(t(cvec) %*% cv %*% cvec))
    df <- df.residual(f)
    data.frame(
      estimate = est, se = se, df = df, lower = est - qt(.975, df) * se, upper = est + qt(.975, df) * se,
      p = 2 * pt(-abs(est / se), df)
    )
  }
  get_diff <- function(f, w, early = NULL, y0z = NULL) {
    n <- w[rep(1, 2), ]
    n$group <- factor(c("STD", "GFD"), levels = c("STD", "GFD"))
    if (!is.null(early)) n$early <- early
    if (!is.null(y0z)) n$y0z <- y0z
    x <- model.matrix(delete.response(terms(f)), n, contrasts.arg = f$contrasts)
    contrast_hc3(f, x[2, ] - x[1, ])
  }
  ir <- list()
  sr <- list()
  rob <- list()
  lo <- list()
  qa <- list()
  an_diag <- list()
  mmn <- list()
  for (v in vars) {
    w <- data.frame(
      id = b$record_id, group = factor(base_group, levels = c("STD", "GFD")), y = end[[v]], y0 = b[[v]],
      early = as.numeric(b$disease_duration_years <= 5), ledd0 = b$ledd / 100, dledd = (end$ledd - b$ledd) / 100
    )
    w <- w[complete.cases(w), ]
    ctr <- mean(w$y0)
    scl <- sd(w$y0)
    w$y0z <- (w$y0 - ctr) / scl
    for (a in c("A", "B")) {
      add <- if (a == "B") "+ dledd" else ""
      for (mod in c("early", "baseline_severity")) {
        rhs <- if (mod == "early") "y0z + group * early + ledd0" else "group * y0z + ledd0"
        f <- lm(as.formula(paste("y ~", rhs, add)), data = w)
        key <- paste(v, a, mod, sep = "__")
        nm <- if (mod == "early") "groupGFD:early" else "groupGFD:y0z"
        vec <- rep(0, length(coef(f)))
        names(vec) <- names(coef(f))
        vec[nm] <- 1
        ir[[key]] <- cbind(data.frame(var = v, variant = a, moderator = mod, n = nrow(w), baseline_mean = ctr, baseline_sd = scl), contrast_hc3(f, vec))
        vals <- if (mod == "early") c(0, 1) else quantile(w$y0, c(.25, .75), names = FALSE)
        for (i in seq_along(vals)) {
          if (mod == "early") z <- get_diff(f, w, early = vals[i]) else z <- get_diff(f, w, y0z = (vals[i] - ctr) / scl)
          ns <- if (mod == "early") table(factor(w$group[w$early == vals[i]], levels = c("STD", "GFD"))) else c(NA, NA)
          sr[[paste(key, i)]] <- cbind(data.frame(
            var = v, variant = a, moderator = mod, at = vals[i],
            n_std = as.integer(ns[1]), n_gfd = as.integer(ns[2])
          ), z[, setdiff(names(z), "p")])
        }
        an_diag[[key]] <- data.frame(
          var = v, variant = a, moderator = mod, n = nrow(w), max_hat = max(hatvalues(f)),
          max_cook = max(cooks.distance(f)), rank = f$rank, terms = length(coef(f)), condition_number = kappa(model.matrix(f))
        )
      }
      f <- lm(as.formula(paste("y ~ y0z + group + ledd0", add)), data = w)
      z <- get_diff(f, w)
      key <- paste(v, a, sep = "__")
      rob[[key]] <- cbind(data.frame(var = v, variant = a, n = nrow(w)), z[, setdiff(names(z), "p")])
      # Independent HC3 matrix calculation, separate from sandwich implementation.
      X <- model.matrix(f)
      ii <- solve(crossprod(X))
      be <- drop(ii %*% crossprod(X, w$y))
      names(be) <- colnames(X)
      u <- w$y - drop(X %*% be)
      h <- rowSums((X %*% ii) * X)
      cv <- ii %*% crossprod(X, X * (u / (1 - h))^2) %*% ii
      qa[[key]] <- data.frame(
        var = v, variant = a, coefficient_difference = abs(be["groupGFD"] - z$estimate),
        hc3_se_difference = abs(sqrt(cv["groupGFD", "groupGFD"]) - z$se)
      )
      for (i in seq_len(nrow(w))) {
        f1 <- lm(formula(f), data = w[-i, ])
        z1 <- get_diff(f1, w[-i, ])
        lo[[paste(key, i)]] <- cbind(data.frame(var = v, variant = a, omitted = w$id[i]), z1[, setdiff(names(z1), "p")])
      }
      mmn[[key]] <- data.frame(
        var = v, variant = a, n = nrow(w), n_std = sum(w$group == "STD"), n_gfd = sum(w$group == "GFD"),
        y0_min_std = min(w$y0[w$group == "STD"]), y0_max_std = max(w$y0[w$group == "STD"]),
        y0_min_gfd = min(w$y0[w$group == "GFD"]), y0_max_gfd = max(w$y0[w$group == "GFD"])
      )
    }
  }
  inter <- do.call(rbind, ir)
  rownames(inter) <- NULL
  allp <- c(mm$p, inter$p)
  stopifnot(length(allp) == 40, all(is.finite(allp)))
  adj <- p.adjust(allp, "BH")
  hol <- p.adjust(allp, "holm")
  mm$q_BH40 <- adj[seq_len(nrow(mm))]
  mm$p_Holm40 <- hol[seq_len(nrow(mm))]
  inter$q_BH40 <- adj[nrow(mm) + seq_len(nrow(inter))]
  inter$p_Holm40 <- hol[nrow(mm) + seq_len(nrow(inter))]
  wc(mm, "03_new_MMRM_all.csv")
  wc(inter, "04_interactions_all.csv")
  wc(do.call(rbind, sr), "05_stratum_estimates_nominal_CI.csv")
  wc(do.call(rbind, rob), "06_HC3_robustness.csv")
  wc(do.call(rbind, lo), "07_leave_one_out.csv")
  wc(do.call(rbind, qa), "08_independent_HC3_check.csv")
  wc(do.call(rbind, an_diag), "09_ANCOVA_diagnostics.csv")
  wc(do.call(rbind, mmn), "10_support_ranges.csv")
  stopifnot(max(do.call(rbind, qa)$coefficient_difference) < 1e-8, max(do.call(rbind, qa)$hc3_se_difference) < 1e-8)
  resp <- data.frame(group = base_group, improved = (end$mdsupdrs_iii - b$mdsupdrs_iii) <= -4)
  wc(as.data.frame(table(resp$group, resp$improved)), "11_motor_responders_check.csv")
  stopifnot(sum(resp$improved[resp$group == "GFD"]) == 8, sum(resp$improved[resp$group == "STD"]) == 6)
  old <- read.csv(file.path(longitudinal_dir, "MMRM_summary.csv"))
  old <- old[match(vars, old$var), ]
  wc(old, "12_unconditional_MMRM_five_endpoints.csv")
  saveRDS(list(mmrm = fits, meta = meta), file.path(exploratory_dir, "fitted_models.rds"))
  writeLines(capture.output(sessionInfo()), file.path(qa_dir, "session_exploratory.txt"))
  writeLines(if (length(warnlog)) warnlog else "No model warnings", file.path(qa_dir, "model_warnings.txt"))
  cat("\nALL NEW OVERALL CONTRASTS\n")
  print(mm[, c("var", "variant", "target", "estimate", "lower", "upper", "p", "q_BH40")], row.names = FALSE)
  cat("\nALL INTERACTIONS\n")
  print(inter[, c("var", "variant", "moderator", "estimate", "p", "q_BH40")], row.names = FALSE)
})

# 04 TUG subgroup influence diagnostics ---------------------------------------
local({
  # Post hoc targeted influence diagnostics for
  # the TUG duration subgroup estimate. No additional significance tests/cutoffs.
  suppressPackageStartupMessages(library(sandwich))
  d <- read.csv(file.path(input_dir, "analysis_long.csv"))
  d <- d[d$longitudinal_eligible == 1, ]
  b <- d[d$visit == 1, ]
  e <- d[d$visit == 6, ]
  e <- e[match(b$record_id, e$record_id), ]
  w <- data.frame(
    id = b$record_id, group = factor(ifelse(b$diet == 1, "GFD", "STD"), levels = c("STD", "GFD")),
    y = e$tug_cas, y0 = b$tug_cas, early = as.numeric(b$disease_duration_years <= 5),
    ledd0 = b$ledd / 100, dledd = (e$ledd - b$ledd) / 100
  )
  w <- w[complete.cases(w), ]
  w$y0z <- (w$y0 - mean(w$y0)) / sd(w$y0)
  fitfun <- function(w) {
    f <- lm(y ~ y0z + group * early + ledd0 + dledd, data = w)
    vec <- as.numeric(names(coef(f)) == "groupGFD")
    est <- sum(vec * coef(f))
    se <- sqrt(drop(t(vec) %*% vcovHC(f, type = "HC3") %*% vec))
    ci <- est + c(-1, 1) * qt(.975, df.residual(f)) * se
    data.frame(estimate_gt5 = est, lower = ci[1], upper = ci[2], interaction = coef(f)["groupGFD:early"])
  }
  ans <- do.call(rbind, lapply(seq_len(nrow(w)), function(i) cbind(omitted = w$id[i], fitfun(w[-i, ]))))
  write.csv(ans, file.path(exploratory_dir, "13_TUG_subgroup_influence.csv"), row.names = FALSE)
  desc <- do.call(rbind, lapply(split(w, list(w$group, w$early)), function(x) {
    data.frame(
      group = x$group[1], early = x$early[1], n = nrow(x),
      base_mean = mean(x$y0), v6_mean = mean(x$y), change_mean = mean(x$y - x$y0), change_median = median(x$y - x$y0)
    )
  }))
  write.csv(desc, file.path(exploratory_dir, "14_TUG_subgroup_observed.csv"), row.names = FALSE)
  fit <- lm(y ~ y0z + group * early + ledd0 + dledd, data = w)
  dd <- data.frame(id = w$id, cook = cooks.distance(fit), hat = hatvalues(fit), studentized = rstudent(fit))
  write.csv(dd, file.path(exploratory_dir, "15_TUG_subgroup_case_diagnostics.csv"), row.names = FALSE)
  message("TUG influence diagnostics complete.")
})

# 05.1 Participant flow - Figure 1 --------------------------------------------
local({
  if (make_figures) {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(ggplot2)
      library(patchwork)
      library(ragg)
    })
    res_dir <- ancova_dir
    fig_dir <- figure_dir
    rd <- function(f) read.csv(file.path(res_dir, f), stringsAsFactors = FALSE, encoding = "UTF-8")
    col_grp <- c(Control = "#eb6834", GFD = "#2a78d6")
    shp_grp <- c(Control = 17, GFD = 16)
    lab_grp <- c(Control = "Control diet", GFD = "Gluten-free diet")
    ink <- "#0b0b0b"
    ink2 <- "#52514e"
    grid_col <- "#e6e5e1"
    base_family <- plot_font

    theme_pub <- function(size = 9) {
      theme_minimal(base_size = size, base_family = base_family) +
        theme(
          text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          axis.title = element_text(colour = ink),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
          axis.line.x = element_line(colour = ink2, linewidth = 0.3),
          axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
          legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(colour = ink),
          plot.tag = element_text(face = "bold", size = size + 2),
          plot.title = element_text(face = "bold", size = size + 1),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA)
        )
    }
    save_fig <- function(p, name, w, h) {
      agg_png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h, units = "mm", res = 600, background = "white")
      print(p)
      invisible(dev.off())
      cairo_pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w / 25.4, height = h / 25.4, family = base_family)
      print(p)
      invisible(dev.off())
    }
    fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
    visit_x <- c(`1` = 0, `2` = 1.5, `4` = 6, `5` = 9, `6` = 12)

    res <- rd("T2_endpoints_ANCOVA_all.csv")
    obs <- rd("T_observed_means_by_visit.csv") %>% mutate(month = visit_x[as.character(visit)])
    prim <- res %>% filter(var == "updrs_total")

    ev <- rd("T_clinical_events.csv")
    mp <- rd("QA_missing_primary.csv")
    n_g <- prim$n_gfd
    n_c <- prim$n_control
    vis <- rd("T_missingness.csv") %>%
      filter(var == "moca") %>%
      select(group, visit, available)
    va <- function(g, v) vis$available[vis$group == g & vis$visit == v]
    stopifnot(va("GFD", 6) == 30, va("Control", 6) == 27)
    fu_txt <- function(g, tot) {
      sprintf(
        "Follow-up visits attended\n1.5 months %d/%d · 6 months %d/%d\n9 months %d/%d · 12 months %d/%d",
        va(g, 2), tot, va(g, 4), tot, va(g, 5), tot, va(g, 6), tot
      )
    }
    box <- function(x, y, w, h, label, fill = "white", bold = FALSE) {
      list(
        annotate("rect",
          xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
          fill = fill, colour = ink2, linewidth = 0.35
        ),
        annotate("text",
          x = x, y = y, label = label, size = 2.75, family = base_family,
          colour = ink, lineheight = 1.05, fontface = ifelse(bold, "bold", "plain")
        )
      )
    }
    arrow_v <- function(x, y1, y2) {
      annotate("segment",
        x = x, xend = x, y = y1, yend = y2, colour = ink2,
        linewidth = 0.35, arrow = arrow(length = unit(1.5, "mm"), type = "closed")
      )
    }
    f1 <- ggplot() +
      xlim(0, 100) +
      ylim(0, 100) +
      theme_void() +
      theme(plot.background = element_rect(fill = "white", colour = NA)) +
      box(50, 93, 70, 10, "Patients with Parkinson's disease with records in the trial database\n(n = 58)") +
      arrow_v(50, 88, 79.5) +
      box(82, 81, 33, 11, "Not in final dataset (n = 1)\nbaseline and 1.5-month records only,\nreason and allocation unconfirmed", fill = "#f6f5f2") +
      annotate("segment", x = 50, xend = 65.5, y = 81, yend = 81, colour = ink2, linewidth = 0.35) +
      box(50, 70, 56, 9, "Final trial dataset with baseline and 12-month visit\n(n = 57)", bold = TRUE) +
      annotate("segment", x = 50, xend = 50, y = 65.5, yend = 60, colour = ink2, linewidth = 0.35) +
      annotate("segment", x = 25, xend = 75, y = 60, yend = 60, colour = ink2, linewidth = 0.35) +
      arrow_v(25, 60, 55.5) +
      arrow_v(75, 60, 55.5) +
      box(25, 50, 40, 10, "Gluten-free diet\n(n = 30)", fill = "#eaf2fc", bold = TRUE) +
      box(75, 50, 40, 10, "Control diet (habitual, gluten-containing)\n(n = 27)", fill = "#fdeee7", bold = TRUE) +
      arrow_v(25, 45, 38.5) +
      arrow_v(75, 45, 38.5) +
      box(25, 32, 40, 12, fu_txt("GFD", 30), fill = "white") +
      box(75, 32, 40, 12, fu_txt("Control", 27), fill = "white") +
      arrow_v(25, 26, 19.5) +
      arrow_v(75, 26, 19.5) +
      box(25, 12, 40, 14, sprintf("Mixed-model analysis (n = 30)\nall follow-up visits, Part IV missing\nat 12 months in %d (complete case n = %d)", 30 - n_g, n_g), fill = "white") +
      box(75, 12, 40, 14, sprintf("Mixed-model analysis (n = %d)\nall follow-up visits", n_c), fill = "white")
    save_fig(f1, "Figure_1", 170, 125)
  }
})

# 05.2 Longitudinal figures - 2 to 5, S1, S4 and S5 ---------------------------
local({
  if (make_figures) {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(ggplot2)
      library(patchwork)
      library(ragg)
    })
    res_dir <- longitudinal_dir
    fig_dir <- figure_dir
    rd <- function(f) read.csv(file.path(res_dir, f), stringsAsFactors = FALSE, encoding = "UTF-8")
    col_grp <- c(Control = "#eb6834", GFD = "#2a78d6") # validated adjacent pair (slots 1/2)
    shp_grp <- c(Control = 17, GFD = 16)
    lty_grp <- c(Control = "22", GFD = "solid")
    lab_grp <- c(Control = "Control diet", GFD = "Gluten-free diet")
    ink <- "#0b0b0b"
    ink2 <- "#52514e"
    grid_col <- "#e6e5e1"
    navy <- "#203E50"
    theme_pub <- function(size = 8.5) {
      theme_minimal(base_size = size, base_family = plot_font) +
        theme(
          text = element_text(colour = ink), axis.text = element_text(colour = ink2),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
          axis.line.x = element_line(colour = ink2, linewidth = 0.3), axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
          legend.position = "top", legend.title = element_blank(),
          plot.tag = element_text(face = "bold", size = size + 2),
          plot.title = element_text(face = "bold", size = size + 0.5, colour = navy),
          plot.subtitle = element_text(size = size - 0.5, colour = ink2),
          strip.text = element_text(face = "bold", colour = navy, hjust = 0),
          plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA)
        )
    }
    save_fig <- function(p, name, w, h) {
      agg_png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h, units = "mm", res = 600, background = "white")
      print(p)
      invisible(dev.off())
      cairo_pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w / 25.4, height = h / 25.4, family = plot_font)
      print(p)
      invisible(dev.off())
    }
    fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "p < 0.001", sprintf("p = %s", ifelse(p < 0.1, sprintf("%.3f", p), sprintf("%.2f", p)))))
    f1 <- function(x, k = 1) gsub("-", "−", formatC(x, format = "f", digits = k))
    month_x <- c(`1` = 0, `2` = 1.5, `4` = 6, `5` = 9, `6` = 12)
    scale_month <- scale_x_continuous(breaks = c(0, 1.5, 6, 9, 12), labels = c("0", "1.5", "6", "9", "12"))
    grp_scales <- list(
      scale_colour_manual(values = col_grp, labels = lab_grp), scale_shape_manual(values = shp_grp, labels = lab_grp),
      scale_linetype_manual(values = lty_grp, labels = lab_grp)
    )

    mm <- rd("MMRM_summary.csv")
    am <- rd("MMRM_adjusted_means.csv")
    vc <- rd("MMRM_visit_contrasts.csv")
    obs <- rd("observed_means_by_visit.csv")
    sl <- rd("slopes_per_year.csv")

    P <- mm[mm$var == "updrs_total", ]
    a2 <- am %>%
      filter(var == "updrs_total") %>%
      mutate(month = month_x[as.character(visit)])
    b0 <- obs %>% filter(var == "updrs_total", visit == 1)
    base_all <- weighted.mean(b0$mean, b0$n)
    pdg <- position_dodge(width = 0.8)
    f2a <- ggplot(a2, aes(month, emmean, colour = group, shape = group, linetype = group)) +
      annotate("point", x = 0, y = base_all, shape = 18, size = 3, colour = ink2) +
      annotate("text", x = 0, y = base_all - 1.2, label = "baseline\n(all)", hjust = 0.5, vjust = 1, size = 2.3, colour = ink2, lineheight = 0.9) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.5, position = pdg, linetype = 1) +
      geom_line(linewidth = 0.6, position = pdg) +
      geom_point(size = 2.2, position = pdg, stroke = 0) +
      grp_scales +
      scale_x_continuous(breaks = c(0, 1.5, 6, 9, 12), labels = c("0", "1.5", "6", "9", "12"), expand = expansion(add = c(1.3, 0.6))) +
      labs(x = "Months since randomisation", y = "MDS-UPDRS total score\nadjusted mean (95% CI)", tag = "A") +
      theme_pub()
    c2 <- vc %>%
      filter(var == "updrs_total") %>%
      mutate(month = month_x[as.character(visit)])
    f2b <- ggplot(c2, aes(month, estimate)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = P$avg_lower, ymax = P$avg_upper, fill = "#eaf2fc", alpha = 0.8) +
      geom_hline(yintercept = 0, colour = ink2, linewidth = 0.35) +
      geom_hline(yintercept = P$avg_est, colour = col_grp[["GFD"]], linewidth = 0.35, linetype = "22") +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.6, colour = col_grp[["GFD"]]) +
      geom_point(size = 2.4, shape = 15, colour = col_grp[["GFD"]]) +
      annotate("text",
        x = 13.1, y = c2$estimate[c2$visit == 6], hjust = 0, size = 2.5, colour = ink,
        label = sprintf("%s\n(%s to %s)\n%s", f1(P$est12), f1(P$lower12), f1(P$upper12), fmt_p(P$p12)), lineheight = 0.95
      ) +
      annotate("text",
        x = 15.9, y = P$avg_lower, vjust = 1.4, hjust = 1, size = 2.3, colour = col_grp[["GFD"]],
        label = sprintf("average over follow-up %s (%s to %s)", f1(P$avg_est), f1(P$avg_lower), f1(P$avg_upper))
      ) +
      scale_x_continuous(breaks = c(1.5, 6, 9, 12), labels = c("1.5", "6", "9", "12"), limits = c(0.5, 16)) +
      annotate("text",
        x = 0.6, y = c(-Inf, Inf), vjust = c(-0.6, 1.6), hjust = 0, size = 2.3, colour = ink2,
        label = c("favours gluten-free diet", "favours control diet")
      ) +
      labs(x = "Months since randomisation", y = "Difference GFD − control, points (95% CI)", tag = "B") +
      theme_pub()
    save_fig(f2a + f2b + plot_layout(widths = c(1.15, 1)), "Figure_2", 175, 82)


    # Figure 3 - observed course and linear slopes
    cv <- c(
      updrs_total = "MDS-UPDRS total score", mdsupdrs_iii = "MDS-UPDRS Part III", moca = "MoCA",
      pdq39_si = "PDQ-39 summary index", prefer_chuze_rychlost = "Gait speed, preferred pace (m/s)",
      tug_cas = "Timed Up and Go (s)"
    )
    o3 <- obs %>%
      filter(var %in% names(cv)) %>%
      mutate(panel = factor(cv[var], levels = cv))
    s3 <- sl %>% filter(var %in% names(cv))
    lines3 <- bind_rows(lapply(seq_len(nrow(s3)), function(i) {
      r <- s3[i, ]
      tibble(var = r$var, month = c(0, 12), Control = r$intercept + c(0, r$slope_control), GFD = r$intercept + c(0, r$slope_gfd))
    })) %>%
      pivot_longer(c(Control, GFD), names_to = "group", values_to = "fit") %>%
      mutate(panel = factor(cv[var], levels = cv))
    dig <- c(updrs_total = 1, mdsupdrs_iii = 1, moca = 2, pdq39_si = 1, prefer_chuze_rychlost = 3, tug_cas = 2)
    ann3 <- s3 %>% mutate(
      panel = factor(cv[var], levels = cv),
      lab = sprintf(
        "Δ per year %s (%s to %s), %s", mapply(f1, slope_diff, dig[var]), mapply(f1, slope_diff_lower, dig[var]),
        mapply(f1, slope_diff_upper, dig[var]), fmt_p(slope_p)
      )
    )
    f3 <- ggplot(o3, aes(month, mean, colour = group, shape = group)) +
      geom_line(data = lines3, aes(month, fit, colour = group, linetype = group), inherit.aes = FALSE, linewidth = 0.7) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.35, position = position_dodge(0.8), alpha = 0.7) +
      geom_point(size = 1.7, position = position_dodge(0.8), stroke = 0) +
      geom_text(data = ann3, aes(x = 0.6, y = Inf, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 2.25, colour = ink) +
      facet_wrap(~panel, scales = "free_y", ncol = 2) +
      grp_scales +
      scale_month +
      scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
      labs(x = "Months since randomisation", y = "Observed mean (95% CI) and model-based linear course") +
      theme_pub(8)
    save_fig(f3, "Figure_3", 170, 175)

    # Figure 4 - medication and motor outcome
    obs <- rd("observed_means_by_visit.csv")
    o4 <- obs %>% filter(var == "ledd")
    f4a <- ggplot(o4, aes(month, mean, colour = group, shape = group, linetype = group)) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.45, position = position_dodge(0.8), linetype = 1) +
      geom_line(linewidth = 0.6, position = position_dodge(0.8)) +
      geom_point(size = 2, position = position_dodge(0.8), stroke = 0) +
      grp_scales +
      scale_month +
      labs(x = "Months since randomisation", y = "LEDD, mg/day, mean (95% CI)", tag = "A") +
      theme_pub()
    ind <- rd("LEDD_motor_individual.csv") %>% mutate(group = factor(group, levels = c("Control", "GFD")))
    lc <- rd("LEDD_conditional.csv")
    l3 <- lc[lc$var == "mdsupdrs_iii", ]
    set.seed(4)
    f4b <- ggplot(ind, aes(change12, u3_change12, colour = group, shape = group)) +
      geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3) +
      geom_jitter(width = 8, height = 0.25, size = 1.8, alpha = 0.75, stroke = 0) +
      scale_colour_manual(values = col_grp, guide = "none") +
      scale_shape_manual(values = shp_grp, guide = "none") +
      labs(caption = sprintf(
        "Association with LEDD change in the MMRM\n%s points per +100 mg/day LEDD\n(95%% CI %s to %s), %s",
        f1(l3$coef_per100, 2), f1(l3$coef_lower, 2), f1(l3$coef_upper, 2), fmt_p(l3$coef_p)
      )) +
      theme(plot.caption = element_text(size = 6.5, hjust = 1)) +
      labs(x = "Change in LEDD, baseline to 12 months, mg/day", y = "Change in MDS-UPDRS Part III, points", tag = "B") +
      theme_pub()
    c4s <- lc %>%
      filter(var %in% c("updrs_total", "mdsupdrs_iii")) %>%
      mutate(label = ifelse(var == "updrs_total", "MDS-UPDRS total score", "MDS-UPDRS Part III"))
    c4 <- bind_rows(
      c4s %>% transmute(label, type = "Treatment policy (primary framework)", est = uncond12, lo = uncond12_lower, hi = uncond12_upper),
      c4s %>% transmute(label, type = "Conditional on time-varying LEDD", est = cond12, lo = cond12_lower, hi = cond12_upper)
    ) %>%
      mutate(
        type = factor(type, levels = c("Treatment policy (primary framework)", "Conditional on time-varying LEDD")),
        label = factor(label, levels = c("MDS-UPDRS Part III", "MDS-UPDRS total score"))
      )
    f4c <- ggplot(c4, aes(est, label, colour = type, shape = type)) +
      geom_vline(xintercept = 0, colour = ink2, linewidth = 0.35) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.6, position = position_dodge(0.55), orientation = "y") +
      geom_point(size = 2.3, position = position_dodge(0.55)) +
      scale_colour_manual(values = c(navy, "#8a8a85")) +
      scale_shape_manual(values = c(15, 0)) +
      labs(x = "12-month difference GFD − control, points (95% CI)", y = NULL, tag = "C") +
      theme_pub() +
      theme(
        legend.position = "bottom", legend.direction = "vertical", panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3)
      )
    save_fig(wrap_elements(full = f4a + f4b) / f4c + plot_layout(heights = c(1.25, 0.75)), "Figure_4", 172, 140)


    # ---------------------------------------------------------------------------
    # Figure 5 – responder analysis (post hoc)
    # ---------------------------------------------------------------------------
    ri <- rd("responders_individual.csv") %>% mutate(group = factor(group, levels = c("Control", "GFD")))
    rr <- rd("responders.csv")
    ecdf_panel <- function(v, imp, wor, xlab, tag) {
      x <- ri %>% filter(var == v)
      ggplot(x, aes(change, colour = group, linetype = group)) +
        annotate("rect", xmin = -Inf, xmax = imp, ymin = -Inf, ymax = Inf, fill = "#eaf2fc", alpha = 0.7) +
        annotate("rect", xmin = wor, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#fdeee7", alpha = 0.7) +
        stat_ecdf(geom = "step", linewidth = 0.7) +
        geom_vline(xintercept = c(imp, wor), colour = ink2, linewidth = 0.3, linetype = "22") +
        annotate("text", x = imp, y = 0.97, label = sprintf("improved\n≤ %s", f1(imp, 2)), hjust = 1.05, vjust = 1, size = 2.3, colour = ink2) +
        annotate("text", x = wor, y = 0.03, label = sprintf("worsened\n≥ +%s", f1(wor, 2)), hjust = -0.05, vjust = 0, size = 2.3, colour = ink2) +
        scale_colour_manual(values = col_grp, labels = lab_grp) +
        scale_linetype_manual(values = lty_grp, labels = lab_grp) +
        scale_y_continuous(labels = scales::percent) +
        labs(x = xlab, y = "Cumulative proportion of participants", tag = tag) +
        theme_pub()
    }
    f5a <- ecdf_panel("mdsupdrs_iii", -3.25, 4.63, "Change in MDS-UPDRS Part III at 12 months, points", "A")
    f5b <- ecdf_panel("pdq39_si", -4.72, 4.22, "Change in PDQ-39 SI at 12 months, points", "B")
    cat5 <- ri %>%
      count(var, group, cat) %>%
      group_by(var, group) %>%
      mutate(p = n / sum(n), N = sum(n)) %>%
      ungroup() %>%
      mutate(
        cat = factor(cat, levels = c("worsened", "no relevant change", "improved")),
        var = factor(c(mdsupdrs_iii = "MDS-UPDRS Part III", pdq39_si = "PDQ-39 summary index")[var],
          levels = c("MDS-UPDRS Part III", "PDQ-39 summary index")
        ),
        grp = factor(lab_grp[as.character(group)], levels = rev(lab_grp))
      )
    f5c <- ggplot(cat5, aes(p, grp, fill = cat)) +
      geom_col(width = 0.62, colour = "white", linewidth = 0.5) +
      geom_text(aes(label = ifelse(p >= 0.07, sprintf("%d/%d", n, N), "")), position = position_stack(vjust = 0.5), size = 2.4, colour = ink) +
      facet_wrap(~var, ncol = 2) +
      scale_fill_manual(
        values = c(worsened = "#f6c4ad", `no relevant change` = "#ecebe7", improved = "#a9cbf2"),
        breaks = c("improved", "no relevant change", "worsened")
      ) +
      scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
      labs(x = "Participants at 12 months", y = NULL, tag = "C") +
      theme_pub() +
      theme(
        panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3),
        panel.spacing = unit(1.4, "lines")
      )
    save_fig(wrap_elements(full = f5a + f5b + plot_layout(guides = "collect") & theme(legend.position = "top")) / f5c + plot_layout(heights = c(1.3, 0.7)), "Figure_5", 172, 140)

    # ---------------------------------------------------------------------------
    # Supplementary Figure S1 – standardised 12-month MMRM differences, all clinical endpoints
    # ---------------------------------------------------------------------------
    fam_lab <- c(
      primary = "Primary endpoint", key_secondary = "Key secondary endpoints (registered)",
      other_secondary = "Other secondary endpoints"
    )
    fp <- mm %>%
      filter(family %in% names(fam_lab)) %>%
      mutate(family = factor(family, levels = names(fam_lab))) %>%
      arrange(family) %>%
      mutate(label = ifelse(var == "updrs_total", "MDS-UPDRS total (Parts I–IV)", label))
    gap <- cumsum(c(0, diff(as.integer(fp$family)) != 0))
    fp$y <- nrow(fp) - seq_len(nrow(fp)) + 1 - gap * 0.8 + max(gap) * 0.8
    hdr <- fp %>%
      group_by(family) %>%
      summarise(y = max(y) + 0.75)
    fp$eff <- mapply(
      function(e, l, u, k, un) sprintf("%s (%s to %s)%s", f1(e, k), f1(l, k), f1(u, k), ifelse(un == "points", "", paste0(" ", un))),
      fp$est12, fp$lower12, fp$upper12, fp$digits, fp$unit
    )
    fs1 <- ggplot(fp, aes(y = y)) +
      annotate("rect", xmin = 0, xmax = 1.25, ymin = -Inf, ymax = Inf, fill = "#eaf2fc", alpha = 0.45) +
      geom_vline(xintercept = 0, colour = ink2, linewidth = 0.35) +
      geom_errorbar(aes(xmin = smd_fav_lower, xmax = smd_fav_upper), width = 0, linewidth = 0.55, colour = col_grp[["GFD"]], orientation = "y") +
      geom_point(aes(x = smd_fav, size = family == "primary"), shape = 15, colour = col_grp[["GFD"]]) +
      scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 3.2), guide = "none") +
      geom_text(aes(x = -3.15, label = label), hjust = 0, size = 2.6, colour = ink) +
      geom_text(aes(x = -1.22, label = n_id), size = 2.6, colour = ink) +
      geom_text(aes(x = 1.38, label = eff), hjust = 0, size = 2.6, colour = ink) +
      geom_text(aes(x = 3.75, label = sub("p = |p ", "", fmt_p(p12))), hjust = 1, size = 2.6, colour = ink) +
      geom_text(data = hdr, aes(x = -3.15, y = y, label = fam_lab[as.character(family)]), hjust = 0, size = 2.7, fontface = "bold", colour = navy) +
      annotate("text",
        x = c(-3.15, -1.22, 1.38, 3.75), y = max(hdr$y) + 1.25, label = c("Endpoint", "n", "Difference at 12 months (95% CI)", "p"),
        hjust = c(0, 0.5, 0, 1), size = 2.7, fontface = "bold", colour = ink
      ) +
      annotate("text", x = c(-0.62, 0.62), y = min(fp$y) - 1.25, label = c("Favours control", "Favours gluten-free diet"), size = 2.5, colour = ink2) +
      scale_x_continuous(limits = c(-3.15, 3.8), breaks = c(-1, -0.5, 0, 0.5, 1)) +
      coord_cartesian(clip = "off") +
      labs(x = "Standardised MMRM difference at 12 months (95% CI)", y = NULL) +
      theme_pub() +
      theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
    save_fig(fs1, "Figure_S1", 185, 118)

    # Supplementary Figure S4 – residual diagnostics of the primary MMRM
    rs <- rd("primary_residuals.csv") %>% mutate(group = factor(group, levels = c("Control", "GFD")))
    qq <- qqnorm(rs$resid_norm, plot.it = FALSE)
    rs$theo <- qq$x
    s4a <- ggplot(rs, aes(theo, resid_norm)) +
      geom_abline(colour = ink2, linewidth = 0.3) +
      geom_point(aes(colour = group, shape = group), size = 1.6, stroke = 0) +
      grp_scales[1:2] +
      labs(x = "Theoretical quantiles", y = "Normalised residuals", tag = "A") +
      theme_pub(8)
    s4b <- ggplot(rs, aes(fitted, resid_norm)) +
      geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
      geom_point(aes(colour = group, shape = group), size = 1.6, stroke = 0) +
      grp_scales[1:2] +
      labs(x = "Fitted MDS-UPDRS total score", y = "Normalised residuals", tag = "B") +
      theme_pub(8)
    s4c <- ggplot(rs, aes(factor(month_x[as.character(visit)], levels = c("1.5", "6", "9", "12")), resid_norm, fill = group)) +
      geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
      geom_boxplot(width = 0.6, outlier.size = 0.8, linewidth = 0.3) +
      scale_fill_manual(values = c(Control = "#f6c4ad", GFD = "#a9cbf2"), labels = lab_grp) +
      labs(x = "Months", y = "Normalised residuals", tag = "C") +
      theme_pub(8)
    save_fig(s4a + s4b + s4c + plot_layout(guides = "collect") & theme(legend.position = "top"), "Figure_S4", 180, 70)

    # Supplementary Figure S5 – MoCA score distribution by visit (ceiling)
    mc <- read.csv(file.path(input_dir, "analysis_long.csv")) %>%
      filter(longitudinal_eligible == 1) %>%
      mutate(
        group = ifelse(diet == 1, "GFD", "Control"),
        month = month_x[as.character(visit)],
        band = cut(moca, c(-Inf, 25, 26, 27, 28, 29, 30), labels = c("≤25", "26", "27", "28", "29", "30"))
      )
    mcs <- mc %>%
      count(group, month, band) %>%
      group_by(group, month) %>%
      mutate(p = n / sum(n)) %>%
      ungroup() %>%
      mutate(group = factor(lab_grp[group], levels = lab_grp))
    fs5 <- ggplot(mcs, aes(factor(month, levels = c(0, 1.5, 6, 9, 12)), p, fill = band)) +
      geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
      facet_wrap(~group) +
      scale_fill_manual(
        values = c("≤25" = "#d9d8d3", "26" = "#cde2fb", "27" = "#9ec5f4", "28" = "#6da7ec", "29" = "#2a78d6", "30" = "#104281"),
        name = "MoCA score"
      ) +
      scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
      labs(x = "Months since randomisation", y = "Participants") +
      theme_pub(8) +
      theme(legend.title = element_text(size = 8))
    save_fig(fs5, "Figure_S5", 170, 75)
  }
})

# 05.3 Metabolome - Figure 6 --------------------------------------------------
local({
  if (make_figures) {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(ggplot2)
      library(patchwork)
      library(ragg)
    })
    res_dir <- ancova_dir
    fig_dir <- figure_dir
    rd <- function(f) read.csv(file.path(res_dir, f), stringsAsFactors = FALSE, encoding = "UTF-8")
    col_grp <- c(Control = "#eb6834", GFD = "#2a78d6")
    shp_grp <- c(Control = 17, GFD = 16)
    lab_grp <- c(Control = "Control diet", GFD = "Gluten-free diet")
    ink <- "#0b0b0b"
    ink2 <- "#52514e"
    grid_col <- "#e6e5e1"
    base_family <- plot_font

    theme_pub <- function(size = 9) {
      theme_minimal(base_size = size, base_family = base_family) +
        theme(
          text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          axis.title = element_text(colour = ink),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
          axis.line.x = element_line(colour = ink2, linewidth = 0.3),
          axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
          legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(colour = ink),
          plot.tag = element_text(face = "bold", size = size + 2),
          plot.title = element_text(face = "bold", size = size + 1),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA)
        )
    }
    save_fig <- function(p, name, w, h) {
      agg_png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h, units = "mm", res = 600, background = "white")
      print(p)
      invisible(dev.off())
      cairo_pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w / 25.4, height = h / 25.4, family = base_family)
      print(p)
      invisible(dev.off())
    }
    fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
    visit_x <- c(`1` = 0, `2` = 1.5, `4` = 6, `5` = 9, `6` = 12)

    res <- rd("T2_endpoints_ANCOVA_all.csv")
    obs <- rd("T_observed_means_by_visit.csv") %>% mutate(month = visit_x[as.character(visit)])
    prim <- res %>% filter(var == "updrs_total")

    met <- rd("T4_metabolome_log2_ANCOVA.csv")
    top <- met %>%
      arrange(p) %>%
      slice(1:5)
    f5a <- ggplot(met, aes(estimate, -log10(p))) +
      geom_hline(yintercept = -log10(0.05), colour = ink2, linewidth = 0.3, linetype = "22") +
      geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3) +
      geom_point(size = 2, colour = col_grp[["GFD"]], alpha = 0.85, stroke = 0) +
      geom_text(
        data = top, aes(label = label), size = 2.5, family = base_family, colour = ink,
        vjust = -0.8, check_overlap = TRUE
      ) +
      annotate("text",
        x = min(met$estimate), y = -log10(0.05), label = "p = 0.05 (unadjusted)", hjust = 0, vjust = -0.5,
        size = 2.4, family = base_family, colour = ink2
      ) +
      scale_y_continuous(limits = c(0, 2), expand = expansion(mult = c(0, 0.05))) +
      labs(
        x = expression("Baseline-adjusted log"[2] * " ratio, GFD vs control, 12 months"),
        y = expression("-log"[10] * "(p)"), tag = "A"
      ) +
      theme_pub()
    fo <- rd("T_formate_individual.csv") %>%
      filter(y > 0) %>%
      mutate(month = ifelse(visit == 1, 0, 12), group = factor(group, levels = c("Control", "GFD")))
    gm <- fo %>%
      group_by(group, month) %>%
      summarise(g = exp(mean(log(y))), .groups = "drop")
    fx <- met %>% filter(var == "formate")
    lab5 <- sprintf(
      "Baseline p %s\n12 months cross-sectional p %s\n12 months baseline-adjusted p = %s",
      ifelse(fx$v1_p < 0.001, "< 0.001", paste("=", fmt_p(fx$v1_p))),
      ifelse(fx$v6_p < 0.001, "< 0.001", paste("=", fmt_p(fx$v6_p))), fmt_p(fx$p)
    )
    f5b <- ggplot(fo, aes(month, y / 1000, group = id, colour = group)) +
      geom_line(alpha = 0.25, linewidth = 0.3) +
      geom_line(data = gm, aes(month, g / 1000, group = group, colour = group, linetype = group), inherit.aes = FALSE, linewidth = 1) +
      geom_point(data = gm, aes(month, g / 1000, colour = group, shape = group), inherit.aes = FALSE, size = 2.6) +
      scale_colour_manual(values = col_grp, labels = lab_grp) +
      scale_shape_manual(values = shp_grp, labels = lab_grp) +
      scale_linetype_manual(values = c(Control = "22", GFD = "solid"), labels = lab_grp) +
      scale_y_log10() +
      scale_x_continuous(breaks = c(0, 12), labels = c("Baseline", "12 months"), expand = expansion(add = 1.5)) +
      annotate("text", x = 6, y = max(fo$y) / 1000 * 1.05, label = lab5, size = 2.4, family = base_family, colour = ink, lineheight = 1.05, vjust = 1) +
      labs(x = NULL, y = "Formate, normalised NMR intensity (×10³, log scale)", tag = "B") +
      theme_pub()
    f5 <- f5a + f5b + plot_layout(widths = c(1.2, 1))
    save_fig(f5, "Figure_6", 180, 88)
  }
})

# 05.4 ANCOVA subgroups and observed course - Figures S2 and S3 ---------------
local({
  if (make_figures) {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(ggplot2)
      library(patchwork)
      library(ragg)
    })
    res_dir <- ancova_dir
    fig_dir <- figure_dir
    rd <- function(f) read.csv(file.path(res_dir, f), stringsAsFactors = FALSE, encoding = "UTF-8")
    col_grp <- c(Control = "#eb6834", GFD = "#2a78d6")
    shp_grp <- c(Control = 17, GFD = 16)
    lab_grp <- c(Control = "Control diet", GFD = "Gluten-free diet")
    ink <- "#0b0b0b"
    ink2 <- "#52514e"
    grid_col <- "#e6e5e1"
    base_family <- plot_font

    theme_pub <- function(size = 9) {
      theme_minimal(base_size = size, base_family = base_family) +
        theme(
          text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          axis.title = element_text(colour = ink),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
          axis.line.x = element_line(colour = ink2, linewidth = 0.3),
          axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
          legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(colour = ink),
          plot.tag = element_text(face = "bold", size = size + 2),
          plot.title = element_text(face = "bold", size = size + 1),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA)
        )
    }
    save_fig <- function(p, name, w, h) {
      agg_png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h, units = "mm", res = 600, background = "white")
      print(p)
      invisible(dev.off())
      cairo_pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w / 25.4, height = h / 25.4, family = base_family)
      print(p)
      invisible(dev.off())
    }
    fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
    visit_x <- c(`1` = 0, `2` = 1.5, `4` = 6, `5` = 9, `6` = 12)

    res <- rd("T2_endpoints_ANCOVA_all.csv")
    obs <- rd("T_observed_means_by_visit.csv") %>% mutate(month = visit_x[as.character(visit)])
    prim <- res %>% filter(var == "updrs_total")

    n_g <- prim$n_gfd
    n_c <- prim$n_control
    sg <- rd("T_subgroups_primary.csv")
    lv_order <- c("<65 years", "≥65 years", "Female", "Male", "≤5 years", ">5 years", "Below median", "Median or above")
    sg <- sg %>%
      mutate(subgroup = factor(subgroup, levels = unique(subgroup))) %>%
      arrange(subgroup, match(level, lv_order))
    sg$y <- NA
    yy <- 0
    rows <- list()
    hdr4 <- list()
    for (s in rev(levels(sg$subgroup))) {
      idx <- which(sg$subgroup == s)
      for (i in rev(idx)) {
        yy <- yy + 1
        sg$y[i] <- yy
      }
      yy <- yy + 1
      hdr4[[s]] <- yy
      yy <- yy + 0.4
    }
    hdr4 <- tibble(subgroup = names(hdr4), y = unlist(hdr4)) %>%
      left_join(sg %>% distinct(subgroup = as.character(subgroup), p_interaction), by = "subgroup")
    sg <- sg %>% mutate(
      nn = sprintf("%d / %d", n_gfd, n_control),
      eff = sprintf("%.1f (%.1f to %.1f)", estimate, lower, upper)
    )
    allrow <- tibble(
      y = yy + 0.8, estimate = prim$estimate, lower = prim$lower, upper = prim$upper,
      nn = sprintf("%d / %d", n_g, n_c), eff = sprintf("%.1f (%.1f to %.1f)", prim$estimate, prim$lower, prim$upper)
    )
    f4 <- ggplot(sg, aes(y = y)) +
      geom_vline(xintercept = 0, colour = ink2, linewidth = 0.35) +
      geom_errorbar(aes(xmin = pmax(lower, -25), xmax = pmin(upper, 25)), width = 0, orientation = "y", linewidth = 0.55, colour = col_grp[["GFD"]]) +
      geom_point(aes(x = estimate), shape = 15, size = 2, colour = col_grp[["GFD"]]) +
      geom_errorbar(data = allrow, aes(xmin = lower, xmax = upper), width = 0, orientation = "y", linewidth = 0.7, colour = ink) +
      geom_point(data = allrow, aes(x = estimate), shape = 18, size = 3.4, colour = ink) +
      geom_text(aes(x = -62, label = paste0("   ", level)), hjust = 0, size = 2.65, family = base_family, colour = ink) +
      geom_text(data = hdr4, aes(x = -62, y = y, label = subgroup), hjust = 0, size = 2.7, fontface = "bold", family = base_family, colour = ink) +
      geom_text(data = hdr4, aes(x = 66, y = y, label = fmt_p(p_interaction)), hjust = 1, size = 2.65, family = base_family, colour = ink) +
      geom_text(aes(x = -34, label = nn), size = 2.65, family = base_family, colour = ink) +
      geom_text(aes(x = 26, label = eff), hjust = 0, size = 2.65, family = base_family, colour = ink) +
      geom_text(data = allrow, aes(x = -62, label = "All participants"), hjust = 0, size = 2.7, fontface = "bold", family = base_family, colour = ink) +
      geom_text(data = allrow, aes(x = -34, label = nn), size = 2.65, family = base_family, colour = ink) +
      geom_text(data = allrow, aes(x = 26, label = eff), hjust = 0, size = 2.65, family = base_family, colour = ink) +
      annotate("text",
        x = c(-62, -34, 26, 66), y = allrow$y + 1.3,
        label = c("Subgroup", "n (GFD / control)", "Difference (95% CI)", "p interaction"),
        hjust = c(0, 0.5, 0, 1), size = 2.7, fontface = "bold", family = base_family, colour = ink
      ) +
      annotate("text",
        x = c(-12, 12), y = 0, label = c("Favours gluten-free diet", "Favours control"),
        size = 2.6, family = base_family, colour = ink2
      ) +
      scale_x_continuous(limits = c(-62, 66), breaks = c(-20, -10, 0, 10, 20)) +
      coord_cartesian(clip = "off") +
      labs(x = "Baseline-adjusted difference in MDS-UPDRS total score at 12 months, points", y = NULL) +
      theme_pub() +
      theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
    save_fig(f4, "Figure_S2", 180, 100)

    sv <- c(
      moca = "MoCA", pdq39_si = "PDQ-39 summary index", scopa_aut_skore = "SCOPA-AUT",
      psqi_global = "PSQI global score", bdi = "Beck Depression Inventory",
      prefer_chuze_rychlost = "Gait speed, preferred pace (m/s)", mdsupdrs_iii = "MDS-UPDRS Part III",
      tug_cas = "Timed Up and Go (s)", ledd = "LEDD (mg/day)"
    )
    os <- obs %>%
      filter(var %in% names(sv)) %>%
      mutate(panel = factor(sv[var], levels = sv))
    fs1 <- ggplot(os, aes(month, mean, colour = group, shape = group, linetype = group)) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.45, position = position_dodge(0.9), linetype = 1) +
      geom_line(linewidth = 0.5, position = position_dodge(0.9)) +
      geom_point(size = 1.8, position = position_dodge(0.9), stroke = 0) +
      facet_wrap(~panel, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = col_grp, labels = lab_grp) +
      scale_shape_manual(values = shp_grp, labels = lab_grp) +
      scale_linetype_manual(values = c(Control = "22", GFD = "solid"), labels = lab_grp) +
      scale_x_continuous(breaks = c(0, 1.5, 6, 9, 12), labels = c("0", "1.5", "6", "9", "12")) +
      labs(x = "Months since randomisation", y = "Mean (95% CI)") +
      theme_pub(8) +
      theme(strip.text = element_text(face = "bold", colour = ink, hjust = 0))
    save_fig(fs1, "Figure_S3", 180, 150)
  }
})

# 05.5 Post hoc figures - Figure 7, S6 and S7 ---------------------------------
local({
  if (make_figures) {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(ggplot2)
      library(patchwork)
      library(ragg)
    })
    read <- function(n) read.csv(file.path(exploratory_dir, n), stringsAsFactors = FALSE)
    meta <- read("00_endpoints.csv")
    meta$label <- c(
      "MoCA / points", "MDS-UPDRS Part III / points", "Timed Up and Go / s",
      "Gait speed, preferred pace / m/s*", "Step length, fast pace / cm*"
    )
    sub <- read("05_stratum_estimates_nominal_CI.csv")
    sub <- sub[sub$variant == "B" & sub$moderator == "early", ]
    sub$label <- factor(meta$label[match(sub$var, meta$var)], levels = meta$label)
    sub$stratum <- ifelse(sub$at == 1, "Duration ≤5 years", "Duration >5 years")
    sub$stratum <- factor(sub$stratum, levels = c("Duration >5 years", "Duration ≤5 years"))
    sub$nlabel <- paste0("GFD ", sub$n_gfd, "; control ", sub$n_std)
    theme0 <- theme_minimal(base_size = 10) + theme(
      panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
      axis.title.y = element_blank(), plot.margin = margin(7, 12, 7, 7)
    )
    g <- ggplot(sub, aes(estimate, stratum)) +
      geom_vline(xintercept = 0, color = "grey65", linetype = 2) +
      geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = .15, color = "#087E86", linewidth = .6) +
      geom_point(color = "#087E86", size = 2) +
      facet_wrap(~label, ncol = 1, scales = "free_x") +
      theme0 +
      labs(x = "GFD minus control (nominal 95% CI)")
    ggsave(file.path(figure_dir, "Figure_7.pdf"), g, width = 7, height = 6.1, device = grDevices::cairo_pdf)
    mm <- read("03_new_MMRM_all.csv")
    old <- read("12_unconditional_MMRM_five_endpoints.csv")
    z <- mm[mm$target == "V6", ]
    f <- rbind(
      data.frame(var = old$var, model = "MMRM without LEDD", estimate = old$est12, lower = old$lower12, upper = old$upper12),
      data.frame(var = z$var, model = ifelse(z$variant == "A", "Model A, baseline LEDD", "Model B, plus LEDD change"), estimate = z$estimate, lower = z$lower, upper = z$upper)
    )
    f$label <- factor(meta$label[match(f$var, meta$var)], levels = meta$label)
    f$model <- factor(f$model, levels = c("Model B, plus LEDD change", "Model A, baseline LEDD", "MMRM without LEDD"))
    g2 <- ggplot(f, aes(estimate, model, color = model)) +
      geom_vline(xintercept = 0, color = "grey65", linetype = 2) +
      geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = .15, linewidth = .6) +
      geom_point(size = 2) +
      facet_wrap(~label, ncol = 1, scales = "free_x") +
      theme0 +
      theme(legend.position = "none") +
      scale_color_manual(values = c("#087E86", "#33647C", "#7B8490")) +
      labs(x = "GFD minus control at V6 (nominal 95% CI)")
    ggsave(file.path(figure_dir, "Figure_S6.pdf"), g2, width = 7, height = 6.6, device = grDevices::cairo_pdf)

    # Figure S7 - residual diagnostics of LEDD models
    dr <- read("02_mmrm_residuals.csv")
    dr <- dr[dr$variant == "B", ]
    dr$label <- factor(meta$label[match(dr$var, meta$var)], levels = meta$label)
    g3 <- ggplot(dr, aes(fitted, resid)) +
      geom_hline(yintercept = 0, color = "grey65") +
      geom_point(size = 1, alpha = .5, color = "#203E50") +
      facet_wrap(~label, scales = "free_x", ncol = 2) +
      theme_minimal(base_size = 10) +
      labs(x = "Fitted value", y = "Normalised residual")
    ggsave(file.path(figure_dir, "Figure_S7.pdf"), g3, width = 7, height = 5.1, device = grDevices::cairo_pdf)
  }
})

# 05.6 Recomputed values used in manuscript and supplement v0.6 ----------------
# Formatting retains the published precision; full-precision values are recorded
# as TeX comments for traceability to the numerical analysis.
local({
  conditional <- read.csv(file.path(longitudinal_dir, "LEDD_conditional.csv"))
  cognition <- read.csv(file.path(longitudinal_dir, "MoCA_education_sensitivity.csv"))
  macro_lines <- c(
    "% Generated by R/GFREEPARK_analysis.R for manuscript/supplement v0.6.",
    "% Numerical source: LEDD_conditional.csv and MoCA_education_sensitivity.csv.",
    "% Do not edit numeric values here by hand; regenerate from the analysis outputs."
  )
  add_macro <- function(name, value, digits) {
    stopifnot(length(value) == 1L, is.finite(value))
    display <- gsub("-", "−", formatC(value, format = "f", digits = digits))
    c(
      sprintf("%% %s full precision %.15g", name, value),
      paste0("\\newcommand{\\", name, "}{", display, "}")
    )
  }
  endpoints <- c(
    updrs_total = "Total", mdsupdrs_iii = "Motor",
    prefer_chuze_rychlost = "Gait", tug_cas = "Tug"
  )
  for (v in names(endpoints)) {
    row <- conditional[conditional$var == v, ]
    stopifnot(nrow(row) == 1L)
    fields <- c(Est = "cond12", Lower = "cond12_lower", Upper = "cond12_upper", P = "cond12_p")
    for (suffix in names(fields)) {
      field <- fields[[suffix]]
      macro_lines <- c(macro_lines, add_macro(
        paste0("GFLedd", endpoints[[v]], suffix),
        row[[field]], if (field == "cond12_p") 3L else 2L
      ))
    }
  }
  stopifnot(nrow(cognition) == 1L)
  fields <- c(Est = "estimate", Lower = "lower", Upper = "upper", P = "p")
  for (suffix in names(fields)) {
    field <- fields[[suffix]]
    macro_lines <- c(macro_lines, add_macro(
      paste0("GFMoCAEducation", suffix),
      cognition[[field]], if (field == "p") 3L else 2L
    ))
  }
  latex_dir <- file.path(run_dir, "latex")
  dir.create(latex_dir, showWarnings = FALSE)
  writeLines(macro_lines, file.path(latex_dir, "numeric_results.tex"), useBytes = TRUE)
})

# 06 Reproducibility record ----------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(qa_dir, "sessionInfo.txt"))
package_versions <- data.frame(
  package = required_packages,
  version = vapply(required_packages, function(p) as.character(packageVersion(p)), character(1))
)
write.csv(package_versions, file.path(qa_dir, "package_versions.csv"), row.names = FALSE)
input_hashes <- data.frame(file = basename(inputs), md5 = unname(tools::md5sum(inputs)))
write.csv(input_hashes, file.path(qa_dir, "input_md5.csv"), row.names = FALSE)
if (make_figures) {
  expected_figures <- paste0("Figure_", c(1:7, paste0("S", 1:7)), ".pdf")
  stopifnot(all(file.exists(file.path(figure_dir, expected_figures))))
}
files <- list.files(run_dir, recursive = TRUE, full.names = TRUE)
manifest <- data.frame(
  file = substring(files, nchar(run_dir) + 2L),
  bytes = file.info(files)$size, md5 = unname(tools::md5sum(files))
)
write.csv(manifest, file.path(qa_dir, "output_manifest.csv"), row.names = FALSE)
message("Completed. All analysis outputs are local: ", run_dir)
message("Recomputed figures and numeric_results.tex are ready for review; source documents were not overwritten.")
