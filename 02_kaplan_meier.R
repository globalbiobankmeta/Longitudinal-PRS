#!/usr/bin/env Rscript
# ==============================================================================
# 02_kaplan_meier.R - Kaplan-Meier survival analysis
# ==============================================================================
# Purpose:
#   - Load fitted models from 01_fit_models.R
#   - Perform log-rank tests for PRS quantiles
#   - Calculate survival percentiles (median, 25th, 75th, custom)
#   - Calculate RMST (Restricted Mean Survival Time)
#   - Log-rank trend test across ordered quantiles
#   - Pairwise log-rank comparisons with multiple testing correction
#   - Incidence rates (events per 1000 person-years)
#   - Create risk tables
#   - Stratified analyses (by sex, age groups, etc.)
#
# Inputs:
#   - fitted_models.rds (from 01_fit_models.R)
#   - data_processed.rds (from 01_fit_models.R)
#
# Outputs:
#   - prefix_logrank_tests.csv
#   - prefix_percentile_survival.csv (customizable percentiles)
#   - prefix_rmst.csv
#   - prefix_logrank_trend.csv
#   - prefix_pairwise_comparisons.csv
#   - prefix_incidence_rates.csv
#   - prefix_risk_table.csv
#   - prefix_stratified_results.csv (if stratification used)
#
# Author: Ying Wang
# ==============================================================================

# ==============================================================================
# PACKAGE MANAGEMENT
# ==============================================================================

# Dependency policy: CHECK, do not install. Silent runtime installation fails in
# biobanks without internet access and lets sites drift to different package
# versions, which is exactly what a multi-site consortium must avoid. Set
# PRS_ALLOW_INSTALL=1 to opt into installation for interactive/dev use.
.PRS_MIN_VERSIONS <- c(optparse="1.7.0", data.table="1.14.0", survival="3.5",
                       riskRegression="2023.03.22", ggplot2="3.4.0", survminer="0.4.9",
                       rms="6.0", pec="2022.05.04", boot="1.3", scales="1.2.0",
                       RColorBrewer="1.1", rlang="1.0.0", gridExtra="2.3", ggpubr="0.6.0",
                       timeROC="0.4", survAUC="1.1", prodlim="2019.11.13", splines="0")
load_package <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) {
    if (identical(Sys.getenv("PRS_ALLOW_INSTALL"), "1")) {
      cat("Installing missing package (PRS_ALLOW_INSTALL=1):", pkg, "\n")
      install.packages(pkg, repos = "https://cloud.r-project.org/", quiet = TRUE)
    } else {
      stop("Required package not installed: ", pkg,
           "\n  Install it, then re-run:\n    install.packages(\"", pkg, "\")",
           "\n  (or set PRS_ALLOW_INSTALL=1 to allow automatic installation)")
    }
  }
  minv <- .PRS_MIN_VERSIONS[[pkg]]
  if (!is.null(minv) && nzchar(minv) && minv != "0") {
    have <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
    if (!is.na(have) && utils::compareVersion(have, minv) < 0)
      stop("Package '", pkg, "' is version ", have, " but >= ", minv,
           " is required for reproducible consortium results.",
           "\n  Update it:  install.packages(\"", pkg, "\")")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

required_packages <- c("optparse", "data.table", "survival", "splines", "ggplot2", "survminer",
                       "scales", "RColorBrewer")  # Cairo omitted (optional; grDevices fallback in save_km)
invisible(lapply(required_packages, load_package))

# Shared helpers (scheme_horizon_gate & co., identical in stage 06). Sourced before this
# script's own helpers, so any local definition below takes precedence.
.this_dir <- local({
  env_dir <- Sys.getenv("PRS_SCRIPT_DIR", unset = "")
  if (nzchar(env_dir)) normalizePath(env_dir, winslash = "/", mustWork = TRUE) else {
    fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (!length(fa)) normalizePath(getwd(), winslash = "/", mustWork = TRUE)
    else dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", fa[[1]]), fixed = TRUE), winslash = "/", mustWork = TRUE))
  }
})
.utils <- file.path(.this_dir, "prs_risk_utils.R")
if (!file.exists(.utils)) stop("Required helper not found: ", .utils, "\n  prs_risk_utils.R must sit beside this script.")
source(.utils)

# Disclosure helper (identical to prs_risk_utils::suppress_small_cells; inlined
# because this script does not source that file). Suppresses a row when ANY count
# column is a small non-zero integer (1..threshold-1), NA-ing counts + estimates.
suppress_small_cells <- function(x, count_cols, threshold = 10L, estimate_cols = character()) {
  count_cols    <- intersect(count_cols, names(x))
  estimate_cols <- intersect(estimate_cols, names(x))
  if (!length(count_cols)) { x[, minimum_cell_count_pass := TRUE]; return(x[]) }
  small <- Reduce(`|`, lapply(count_cols, function(cc) {
    v <- suppressWarnings(as.numeric(x[[cc]])); is.finite(v) & v > 0 & v < threshold
  }))
  small[is.na(small)] <- FALSE
  x[, minimum_cell_count_pass := !small]
  if (any(small)) for (cc in unique(c(count_cols, estimate_cols))) x[small, (cc) := NA]
  x[]
}

# TRUE where v is a count that may not be published (1..thr-1). 0 / NA / >= thr pass.
is_small_count <- function(v, thr) { v <- suppressWarnings(as.numeric(v)); is.finite(v) & v > 0 & v < thr }

# Disclosure Rule G inputs: per group (and per horizon h) the group size N and the
# CUMULATIVE events D(h) = #events with time <= h (h = Inf -> total events). reason is
# "group_n" / "group_events" for a failing group, NA otherwise; cell_fail flags a horizon
# at which ANY group of the scheme fails (Rule P: the groups partition the cohort).
gate_groups <- function(data, time_col, status_col, group_col, thr, horizons = Inf) {
  grp <- as.character(data[[group_col]]); ok <- !is.na(grp)
  tt <- data[[time_col]][ok]; ev <- data[[status_col]][ok] == 1; grp <- grp[ok]
  g <- rbindlist(lapply(horizons, function(h)
    data.table(group = grp, e = ev & tt <= h)[, .(N = .N, D = sum(e, na.rm = TRUE)), by = group][, horizon := h]))
  g[, reason := fifelse(is_small_count(N, thr), "group_n",
                fifelse(is_small_count(D, thr), "group_events", NA_character_))]
  g[, cell_fail := any(!is.na(reason)), by = horizon][]
}

# Disclosure Rules G + P: blank blank_cols on every row of a failing partition cell
# (horizon). hcol = result column holding the horizon (NULL -> one cell, gate's first
# horizon). Rows already failing (minimum_cell_count_pass FALSE from suppress_small_cells)
# are kept failing and, with propagate = TRUE, fail their whole cell too, because the
# other groups plus a published total would otherwise recover the blanked cell.
apply_rule_gp <- function(res, gate, blank_cols, hcol = NULL, propagate = TRUE) {
  if (!nrow(res)) return(res)
  res[, hkey__ := if (is.null(hcol)) gate$horizon[1] else as.numeric(get(hcol))]
  res[, gkey__ := as.character(group)]
  prev_pass <- if ("minimum_cell_count_pass" %in% names(res)) res$minimum_cell_count_pass %in% TRUE else rep(TRUE, nrow(res))
  prev_reason <- if ("suppression_reason" %in% names(res)) res$suppression_reason else rep(NA_character_, nrow(res))
  res[, `:=`(g_reason__ = NA_character_, g_cf__ = FALSE)]
  res[gate, on = .(hkey__ = horizon, gkey__ = group), g_reason__ := i.reason]
  cf <- unique(gate[, .(horizon, cell_fail)])
  res[cf, on = .(hkey__ = horizon), g_cf__ := i.cell_fail]
  res[, prev_fail__ := !prev_pass]
  if (propagate) res[, g_cf__ := g_cf__ | any(prev_fail__), by = hkey__]
  res[, suppression_reason := fifelse(!is.na(prev_reason), prev_reason,
                              fifelse(!is.na(g_reason__), g_reason__,
                              fifelse(prev_fail__, "small_cell",
                              fifelse(g_cf__, "partition", NA_character_))))]
  res[, minimum_cell_count_pass := prev_pass & !g_cf__ & is.na(g_reason__)]
  for (cc in intersect(blank_cols, names(res))) res[minimum_cell_count_pass == FALSE, (cc) := NA]
  res[, c("hkey__", "gkey__", "g_reason__", "g_cf__", "prev_fail__") := NULL]
  res[]
}

# ==============================================================================
# COMMAND-LINE ARGUMENTS
# ==============================================================================

option_list <- list(
  # Input files
  make_option("--models_file", type="character", default=NULL,
              help="Path to fitted_models.rds from 01_fit_models.R [REQUIRED]"),
  make_option("--data_file", type="character", default=NULL,
              help="Path to data_processed.rds from 01_fit_models.R [REQUIRED]"),
  
  # Analysis options
  make_option("--quantiles", type="character", default="all",
              help="Which quantiles to analyze: 'all', 'Q5', 'Q10', 'extreme_1', etc. Comma-separated [default: all]"),
  make_option("--risk_table_times", type="character", default=NULL,
              help="Times for risk table (comma-separated, e.g., '5,10,15') [default: auto]"),
  
  # NEW: Percentile survival options
  make_option("--survival_percentiles", type="character", default="25,50,75",
              help="Percentiles for survival time estimation (comma-separated, e.g., '10,25,50,75,90') [default: 25,50,75]"),
  
  # NEW: RMST options
  make_option("--calculate_rmst", action="store_true", default=FALSE,
              help="Calculate Restricted Mean Survival Time [default: FALSE]"),
  make_option("--rmst_tau", type="character", default=NULL,
              help="Comma-separated time horizon(s) for RMST (e.g., '10,15,20'). If NULL, uses max follow-up [default: NULL]"),
  make_option("--rmst_bootstrap", action="store_true", default=FALSE,
              help="Use bootstrap to estimate RMST standard errors (slower) [default: FALSE]"),
  make_option("--rmst_n_boot", type="integer", default=200,
              help="Number of bootstrap samples for RMST SE [default: 200]"),
  
  # NEW: Trend test
  make_option("--trend_test", action="store_true", default=FALSE,
              help="Perform log-rank trend test for ordered quantiles [default: FALSE]"),
  
  # NEW: Pairwise comparisons
  make_option("--pairwise_comparisons", action="store_true", default=FALSE,
              help="Perform pairwise log-rank tests between all quantile groups [default: FALSE]"),
  make_option("--pairwise_method", type="character", default="holm",
              help="Multiple testing correction method: 'bonferroni', 'holm', 'BH', 'BY', 'none' [default: holm]"),
  
  # NEW: Incidence rates
  make_option("--incidence_rates", action="store_true", default=FALSE,
              help="Calculate incidence rates (events per 1000 person-years) [default: FALSE]"),
  
  # Stratification
  make_option("--stratify_by", type="character", default=NULL,
              help="Variable for stratified analyses (e.g., 'sex', 'age_strata') [default: NULL]"),
  
  # Output
  make_option("--score_role", type="character", default="all",
              help=paste("Which PRS drives the displays: 'all' (default), or a comma-separated",
                         "subset of onset,outcome,progression,progression_adj. The legacy behaviour was the",
                         "primary score only, which is the ONSET PRS.")),
  make_option("--min_cell_count", type="integer", default=10,
              help="Disclosure threshold T: smallest publishable non-zero count (counts 1..T-1 are suppressed or made non-derivable; rules G/P/D/I, see the guide section 8) [default: 10]"),
  make_option("--role_quantiles", type="character", default="all",
              help=paste("Grouping schemes emitted per role, e.g. 'Q5,Q10,extreme_5' [default: all =",
                         "every quantile and extreme-tail scheme of stage 01]. Each scheme is cut on",
                         "the role's own score and named <role>_<scheme>.")),
  make_option("--outdir", type="character", default="output",
              help="Output directory [default: output]"),
  make_option("--prefix", type="character", default="",
              help="Prefix for output files [default: auto]"),
  make_option("--verbose", action="store_true", default=TRUE,
              help="Print detailed output [default: TRUE]"),
  
  # KM plot
  make_option("--generate_plots", action="store_true", default=FALSE,
              help="Generate KM plots [default: FALSE]"),
  make_option("--plot_formats", type="character", default="png",
              help="Comma-separated formats to save (pdf,png) [default: png]"),
  make_option("--plot_width", type="double", default=7,
              help="Plot width in inches [default: 7]"),
  make_option("--plot_height", type="double", default=5,
              help="Plot height in inches [default: 5]"),
  make_option("--left_trunc_col", type="character", default=NULL,
              help="Optional column for delayed entry (left truncation). If provided, uses Surv(entry, time, status)"),
  make_option("--break_time_by", type="double", default=NA,
              help="Time axis major break spacing (same units as TIME) [default: auto]"),
  make_option("--min_at_risk_prop", type="double", default=0.05,
              help="Stop plotting once any stratum has < this proportion at risk [default: 0.05]"),
  make_option("--min_at_risk_n", type="integer", default=10,
              help="Stop plotting once any stratum has fewer than this many at risk [default: 10]"),
  make_option("--palette", type="character", default="Dark2",
              help="ggplot2 palette name or comma-separated hex colors [default: Dark2]"),
  make_option("--title_suffix", type="character", default="",
              help="Optional suffix appended to plot titles [default: empty]"),
  make_option("--show_conf_int", action="store_true", default=TRUE,
              help="Show 95% CI bands [default: TRUE]"),
  make_option("--show_pval", action="store_true", default=TRUE,
              help="Annotate log-rank p-value [default: TRUE]")
)

opt <- parse_args(OptionParser(
  option_list=option_list,
  description="\nPerform Kaplan-Meier survival analysis from fitted models.",
  epilogue="
Examples:
  # Basic analysis
  Rscript 02_kaplan_meier.R --models_file output/fitted_models.rds \\
    --data_file output/data_processed.rds \\
    --survival_percentiles '10,25,50,75,90' \\
    --calculate_rmst --rmst_tau '10,15' \\
    --trend_test --pairwise_comparisons \\
    --incidence_rates

  # With plots and all metrics
  Rscript 02_kaplan_meier.R --models_file output/fitted_models.rds \\
    --data_file output/data_processed.rds \\
    --generate_plots --survival_percentiles '25,50,75' \\
    --calculate_rmst --trend_test --pairwise_comparisons --incidence_rates

  # With stratification
  Rscript 02_kaplan_meier.R --models_file output/fitted_models.rds \\
    --data_file output/data_processed.rds --stratify_by sex \\
    --survival_percentiles '25,50,75' --calculate_rmst
"
))

# Validate
if (is.null(opt$models_file)) stop("--models_file is required")
if (is.null(opt$data_file)) stop("--data_file is required")
if (!file.exists(opt$models_file)) stop("Models file not found: ", opt$models_file)
if (!file.exists(opt$data_file)) stop("Data file not found: ", opt$data_file)

dir.create(opt$outdir, recursive=TRUE, showWarnings=FALSE)

cat("==============================================================================\n")
cat("ENHANCED KAPLAN-MEIER SURVIVAL ANALYSIS\n")
cat("==============================================================================\n")
cat("Start time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================================\n\n")

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("LOADING DATA\n")
cat("----------------------------------------------------------------------\n")

results <- readRDS(opt$models_file)
DT <- readRDS(opt$data_file)

cat("✓ Loaded fitted models\n")
cat("✓ Loaded processed data (N=", nrow(DT), ")\n\n", sep="")

metadata <- results$metadata

# ------------------------------------------------------------------------------
# Which PRS drives the displays?
# ------------------------------------------------------------------------------
# metadata$quantiles is built from the PRIMARY score, which is the ONSET PRS as
# the driver supplies it — so by default every KM curve here described the onset
# score, not the outcome or progression score the manuscript is about.
# quantiles_by_role (written by 01) carries the same schemes for all three roles;
# its keys are prefixed with the role so the existing "PRS_<key>" column lookup
# resolves to the PRS_<role>_<scheme> columns without further changes.
select_role_quantiles <- function(metadata, score_role, role_quantiles) {
  qb <- metadata$quantiles_by_role
  if (is.null(qb) || !length(qb)) {
    cat("  Note: no per-role quantiles in metadata (older 01 output); using the primary score.\n")
    return(metadata$quantiles)
  }
  roles <- if (identical(score_role, "all")) names(qb)
           else intersect(trimws(strsplit(score_role, ",")[[1]]), names(qb))
  if (!length(roles))
    stop("--score_role '", score_role, "' matched no role. Available: ",
         paste(names(qb), collapse = ", "))
  keep_q <- if (identical(role_quantiles, "all")) NULL
            else trimws(strsplit(role_quantiles, ",")[[1]])
  out <- list()
  # Every scheme, extreme tails included, is cut on each displayed role's own score and keyed
  # <role>_<scheme>. (Up to rc5 the extreme tails were taken from metadata$quantiles, i.e.
  # cut on the onset score whatever role was displayed, under role-less names.)
  for (r in roles) {
    rl  <- qb[[r]]
    sel <- if (is.null(keep_q)) names(rl) else intersect(names(rl), keep_q)
    for (k in sel) out[[paste0(r, "_", k)]] <- rl[[k]]
  }
  # Stage-01 output older than the per-role extreme tails: keep its onset-based extremes,
  # under names that say so.
  legacy <- metadata$quantiles
  want_ext <- if (is.null(keep_q)) TRUE else any(grepl("^extreme_", keep_q))
  if (want_ext && "onset" %in% roles && !any(grepl("_extreme_", names(out))) && !is.null(legacy)) {
    lx <- grep("^extreme_", names(legacy), value = TRUE)
    if (!is.null(keep_q)) lx <- intersect(lx, keep_q)
    if (length(lx)) cat("  Note: stage-01 output has no per-role extreme tails; the extreme tails shown",
                        "(", paste(lx, collapse = ", "), ") are cut on the ONSET score. Rerun stage 01.\n")
    for (k in lx) out[[k]] <- legacy[[k]]
  }
  cat("  Score roles displayed:", paste(roles, collapse = ", "),
      "| stratifications:", length(out), "\n")
  out
}
quantile_list <- select_role_quantiles(metadata, opt$score_role, opt$role_quantiles)

timeCol <- "TIME"
statusCol <- "PHENO"

# Construct prefix
if (nchar(opt$prefix) > 0) {
  prefix <- paste0(opt$prefix, "_")
} else {
  base_prefix_parts <- c()
  if (!is.null(metadata$options$cohort) && metadata$options$cohort != "") {
    base_prefix_parts <- c(base_prefix_parts, metadata$options$cohort)
  }
  if (!is.null(metadata$options$ancestry) && metadata$options$ancestry != "") {
    base_prefix_parts <- c(base_prefix_parts, metadata$options$ancestry)
  }
  if (!is.null(metadata$options$pheno_name) && metadata$options$pheno_name != "") {
    base_prefix_parts <- c(base_prefix_parts, metadata$options$pheno_name)
  }
  if (length(base_prefix_parts) > 0) {
    base_prefix <- paste(base_prefix_parts, collapse="_")
    prefix <- paste0(base_prefix, "_02_kaplan_meier_")
  } else {
    prefix <- "02_kaplan_meier_"
  }
}
cat("Output prefix:", prefix, "\n\n")

log_file <- file.path(opt$outdir, paste0(prefix, "log.txt"))
log_con <- file(log_file, open="wt")
sink(log_con, type="output", split=opt$verbose)
sink(log_con, type="message")

# Parse options
survival_percentiles <- as.numeric(trimws(strsplit(opt$survival_percentiles, ",")[[1]]))
if (!is.null(opt$rmst_tau)) {
  rmst_tau <- as.numeric(trimws(strsplit(opt$rmst_tau, ",")[[1]]))
  # --rmst_tau is the CANDIDATE set. RMST is only interpretable at horizons with
  # adequate follow-up, so intersect with the stage-01 supported horizons
  # (eval_time_points, with the usual fallbacks) before integrating. The
  # per-group support rule inside calculate_rmst() is the second gate.
  ts <- metadata$time_support
  supported <- NULL
  if (!is.null(ts)) {
    supported <- ts$eval_time_points
    if (is.null(supported) || !length(supported)) supported <- ts$requested_valid_time_points
    if (is.null(supported) || !length(supported)) supported <- ts$t_pass_auto
  }
  if (!is.null(supported) && length(supported)) {
    keep <- rmst_tau[rmst_tau <= max(supported, na.rm=TRUE)]
    dropped <- setdiff(rmst_tau, keep)
    if (length(dropped))
      cat("  RMST: tau", paste(dropped, collapse=", "),
          "exceed the stage-01 supported horizons (max", round(max(supported,na.rm=TRUE),2), "); dropped.\n")
    rmst_tau <- keep
  }
  if (!length(rmst_tau)) { cat("  RMST: no requested tau within supported horizons; disabling RMST.\n")
                           rmst_tau <- NULL; opt$calculate_rmst <- FALSE }
} else {
  rmst_tau <- NULL
}

cat("Configuration:\n")
cat("  N observations:", format(nrow(DT), big.mark=","), "\n")
cat("  N events:", format(sum(DT[[statusCol]]), big.mark=","), 
    sprintf(" (%.1f%%)\n", 100*mean(DT[[statusCol]])))
cat("  Median follow-up:", sprintf("%.2f years\n", median(DT[[timeCol]])))
cat("  Available quantiles:", paste(names(quantile_list), collapse=", "), "\n")
cat("  Survival percentiles:", paste(survival_percentiles, collapse=", "), "\n")
cat("  Calculate RMST:", opt$calculate_rmst, "\n")
if (opt$calculate_rmst) {
  if (is.null(rmst_tau)) {
    cat("  RMST tau: max follow-up\n")
  } else {
    cat("  RMST tau:", paste(rmst_tau, collapse=", "), "\n")
  }
  cat("  RMST bootstrap:", opt$rmst_bootstrap, "\n")
  if (opt$rmst_bootstrap) {
    cat("  RMST n_boot:", opt$rmst_n_boot, "\n")
  }
}
cat("  Trend test:", opt$trend_test, "\n")
cat("  Pairwise comparisons:", opt$pairwise_comparisons, "\n")
if (opt$pairwise_comparisons) {
  cat("  P-value adjustment:", opt$pairwise_method, "\n")
}
cat("  Incidence rates:", opt$incidence_rates, "\n")
cat("  Generate plots:", opt$generate_plots, "\n")
if (opt$generate_plots) {
  cat("  Plot formats:", opt$plot_formats, "\n")
}
cat("\n")

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

perform_logrank_test <- function(data, time_col, status_col, group_col) {
  formula_str <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
  survdiff_obj <- survdiff(as.formula(formula_str), data=data)
  
  chisq <- survdiff_obj$chisq
  df <- length(survdiff_obj$n) - 1
  p_value <- pchisq(chisq, df, lower.tail=FALSE)
  
  return(list(
    chisq = chisq,
    df = df,
    p_value = p_value,
    n_groups = length(survdiff_obj$n),
    n_per_group = survdiff_obj$n,
    events_per_group = survdiff_obj$obs
  ))
}

# NEW: Calculate percentile survival times
calculate_percentile_survival <- function(data, time_col, status_col, group_col, percentiles = c(25, 50, 75),
                                          min_cell_count = 10L) {
  formula_str <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
  fit <- survfit(as.formula(formula_str), data=data)
  
  # quantile.survfit(probs = p) already returns the time at which the EVENT-time
  # distribution reaches p, i.e. where survival falls to 1 - p. Converting to
  # (100 - p)/100 first therefore asked for the COMPLEMENT: the requested 25th
  # percentile was returned as the 75th and vice versa (the median, p = 0.5, was
  # unaffected, which is why this went unnoticed). Verified against an
  # exponential with a closed-form answer: for rate 0.1 the true 25th percentile
  # is 2.877, which probs = 0.25 returns and probs = 0.75 reports as 13.825.
  survival_probs <- percentiles / 100
  
  results_list <- list()
  
  # Extract strata information
  if (is.null(fit$strata)) {
    # Single group
    group_names <- "Overall"
    n_groups <- 1
  } else {
    group_names <- names(fit$strata)
    n_groups <- length(fit$strata)
  }
  
  for (i in seq_along(percentiles)) {
    perc <- percentiles[i]
    surv_prob <- survival_probs[i]
    
    # Use quantile method from survfit
    quant_times <- quantile(fit, probs = surv_prob, conf.int = TRUE)
    
    if (is.null(fit$strata)) {
      # Single group
      result <- data.table(
        group = "Overall",
        percentile = perc,
        time = as.numeric(quant_times$quantile),
        lcl = as.numeric(quant_times$lower),
        ucl = as.numeric(quant_times$upper)
      )
    } else {
      # Multiple groups
      result <- data.table(
        group = gsub("^.*=", "", group_names),
        percentile = perc,
        time = as.numeric(quant_times$quantile),
        lcl = as.numeric(quant_times$lower),
        ucl = as.numeric(quant_times$upper)
      )
    }
    
    results_list[[i]] <- result
  }
  
  out <- rbindlist(results_list)
  # Disclosure Rule G (group N and TOTAL group events, percentiles are not tied to a
  # horizon) + Rule P (one partition cell per scheme: any failing group blanks all).
  gate <- gate_groups(data, time_col, status_col, group_col, min_cell_count)
  out <- apply_rule_gp(out, gate, blank_cols = c("time", "lcl", "ucl"))
  # A published percentile time t also says "the group had D_g(t) events by t"
  # (e.g. the 25th percentile of a 30-person group ~ 7 events), so Rule G applies at
  # each published time (estimate and CI bounds) too; Rule P per percentile.
  timing_fail <- time_events_fail(out, data, time_col, status_col, group_col, min_cell_count)
  if (any(timing_fail)) {
    bad_p <- unique(out$percentile[timing_fail])
    out[percentile %in% bad_p, `:=`(time = NA_real_, lcl = NA_real_, ucl = NA_real_,
                                    minimum_cell_count_pass = FALSE,
                                    suppression_reason = fifelse(is.na(suppression_reason), "time_events", suppression_reason))]
  }
  out[]
}

# TRUE for rows whose published time / lcl / ucl falls where the group's cumulative
# events D_g(t) are 1..T-1 (Rule G at the reported time).
time_events_fail <- function(res, data, time_col, status_col, group_col, thr, cols = c("time", "lcl", "ucl")) {
  gg <- as.character(data[[group_col]]); tt <- data[[time_col]]; ev <- data[[status_col]] == 1
  vapply(seq_len(nrow(res)), function(i) {
    g <- as.character(res$group[i])
    ts <- unlist(res[i, intersect(cols, names(res)), with = FALSE]); ts <- ts[is.finite(ts)]
    any(vapply(ts, function(t) is_small_count(sum(ev & gg == g & tt <= t, na.rm = TRUE), thr), logical(1)))
  }, logical(1))
}

# NEW: Calculate RMST manually from KM curve
calculate_rmst_from_curve <- function(times, surv, tau) {
  # Area under the survival curve up to tau. A Kaplan-Meier curve is a STEP
  # function: S is constant on [t_i, t_{i+1}) at the value it takes at t_i. The
  # correct area is therefore the rectangle sum sum(diff(t) * S_at_interval_start),
  # NOT the trapezoid sum(diff(t) * (s_i + s_{i+1})/2), which cuts the corner off
  # every step and biases RMST downward. The rectangle form reproduces
  # summary(survfit, rmean = tau)$table[["rmean"]] exactly.

  # Restrict to times <= tau; prepend time 0 with survival 1
  idx <- times <= tau
  t <- c(0, times[idx])
  s <- c(1, surv[idx])

  # Extend to tau, carrying the last survival probability forward
  if (tail(t, 1) < tau) {
    t <- c(t, tau)
    s <- c(s, tail(s, 1))
  }

  # Step (rectangle) integral: value carried from the START of each interval
  rmst <- sum(diff(t) * head(s, -1))

  return(rmst)
}

# NEW: Calculate RMST with bootstrap SE
# Stable per-stratification RNG seed (a function of the name only).
scheme_seed <- function(name) {
  v <- utf8ToInt(name)
  as.integer((20261130 + sum(v * seq_along(v))) %% 2147483647L)
}

calculate_rmst <- function(data, time_col, status_col, group_col, tau = NULL, n_boot = 200,
                           reference_label = NULL, min_at_risk = 10L, min_cell_count = 10L) {
  # Disclosure: the at-risk support floor is a reliability floor, so it is max(10, T).
  min_at_risk <- as.integer(max(min_at_risk, min_cell_count))
  # If tau is NULL, use maximum follow-up time
  if (is.null(tau)) {
    tau <- max(data[[time_col]], na.rm = TRUE)
  }

  # SUPPORT-FILTER tau. RMST integrates S(t) to tau, so tau must be reached with
  # adequate data in EVERY compared group — otherwise a group with 12y of
  # follow-up would carry its last estimate flat out to 35y and the restricted
  # means would not be comparable. Drop any tau exceeding the minimum
  # group-specific maximum follow-up, or where any group has < min_at_risk still
  # at risk at tau.
  gsplit <- split(data[[time_col]], data[[group_col]])
  gsplit <- gsplit[lengths(gsplit) > 0]
  min_group_maxfu <- if (length(gsplit)) min(vapply(gsplit, max, numeric(1), na.rm = TRUE)) else Inf
  at_risk_ok <- function(tt) all(vapply(gsplit, function(x) sum(x >= tt), integer(1)) >= min_at_risk)
  tau_all <- tau
  tau <- Filter(function(tt) tt <= min_group_maxfu && at_risk_ok(tt), tau_all)
  dropped <- setdiff(tau_all, tau)
  if (length(dropped))
    cat(sprintf("  RMST: dropped tau %s (beyond min group follow-up %.2f or < %d at risk in a group).\n",
                paste(dropped, collapse=", "), min_group_maxfu, min_at_risk))
  if (!length(tau)) {
    cat("  RMST: no tau has adequate follow-up in all groups; skipping.\n")
    return(data.table())
  }

  results_list <- list()
  formula_str <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
  fit <- survfit(as.formula(formula_str), data=data)

  # Bootstrap replicates, drawn ONCE and evaluated at every tau: boot_all[b, group, tau].
  # (Each tau used to draw its own n_boot resamples, i.e. one survfit per replicate
  # per tau; the estimator is unchanged, the cost is divided by the number of taus.)
  # Groups are keyed by LABEL, not position: a replicate can miss a small group
  # (extreme tails), which must not shift later groups into the wrong column.
  boot_all <- NULL
  if (n_boot > 0 && !is.null(fit$strata) && length(fit$strata) > 1) {
    glab <- gsub("^.*=", "", names(fit$strata))
    boot_all <- array(NA_real_, dim = c(n_boot, length(glab), length(tau)),
                      dimnames = list(NULL, glab, as.character(tau)))
    # Each replicate = the same resample as before (sample(1:n, replace=TRUE)), expressed as
    # integer case weights on a 3-column copy: the Kaplan-Meier estimate with frequency weights
    # equals the one on duplicated rows, without copying the full data per replicate.
    d0 <- as.data.frame(data)[, c(time_col, status_col, group_col)]
    n0 <- nrow(d0)
    tryCatch({
      for (b in 1:n_boot) {
        d0$.bw <- tabulate(sample(1:n0, replace = TRUE), n0)
        boot_fit <- survfit(as.formula(formula_str), data = d0[d0$.bw > 0, ], weights = .bw, conf.type = "none")
        if (is.null(boot_fit$strata)) next
        b_names  <- gsub("^.*=", "", names(boot_fit$strata))
        b_cumsum <- c(0, cumsum(boot_fit$strata))
        for (i in seq_along(b_names)) {
          col <- match(b_names[i], glab)
          if (is.na(col)) next                      # group not in the original fit
          idx_start <- b_cumsum[i] + 1
          idx_end   <- b_cumsum[i + 1]
          if (idx_end < idx_start) next
          times_i <- boot_fit$time[idx_start:idx_end]
          surv_i  <- boot_fit$surv[idx_start:idx_end]
          for (k in seq_along(tau)) boot_all[b, col, k] <- calculate_rmst_from_curve(times_i, surv_i, tau[k])
        }
      }
    }, error = function(e) {
      # If the bootstrap fails, SEs stay NA (as before)
      boot_all <<- NULL
    })
  }

  for (t in tau) {
    boot_rmst_keep <- NULL   # reset per tau: never reuse a previous tau's matrix

    # Calculate RMST for each group
    if (is.null(fit$strata)) {
      # Single group
      rmst_val <- calculate_rmst_from_curve(fit$time, fit$surv, t)
      result <- data.table(
        group = "Overall",
        tau = t,
        rmst = rmst_val,
        rmst_se = NA_real_  # SE calculation requires bootstrap
      )
    } else {
      # Multiple groups
      strata_names <- names(fit$strata)
      group_results <- list()
      
      # Calculate cumulative indices for each stratum
      cumsum_strata <- c(0, cumsum(fit$strata))
      
      for (i in seq_along(strata_names)) {
        idx_start <- cumsum_strata[i] + 1
        idx_end <- cumsum_strata[i + 1]
        
        times_i <- fit$time[idx_start:idx_end]
        surv_i <- fit$surv[idx_start:idx_end]
        
        rmst_val <- calculate_rmst_from_curve(times_i, surv_i, t)
        
        group_results[[i]] <- data.table(
          group = gsub("^.*=", "", strata_names[i]),
          tau = t,
          rmst = rmst_val,
          rmst_se = NA_real_
        )
      }
      result <- rbindlist(group_results)
    }
    
    # Bootstrap SE from this tau's slice of the shared replicates (columns in the
    # order of result$group).
    if (nrow(result) > 1 && !is.null(boot_all)) {
      boot_rmst <- matrix(boot_all[, , match(t, tau)], nrow = n_boot,
                          dimnames = list(NULL, dimnames(boot_all)[[2]]))
      boot_rmst <- boot_rmst[, match(as.character(result$group), colnames(boot_rmst)), drop = FALSE]
      colnames(boot_rmst) <- as.character(result$group)
      result[, rmst_se := apply(boot_rmst, 2, sd, na.rm = TRUE)]
      # Keep the replicate-level matrix so the DIFFERENCE can be formed within
      # each replicate below (paired), rather than combining two marginal SEs.
      boot_rmst_keep <- boot_rmst
    }
    
    # Add confidence intervals
    result[, rmst_lcl := rmst - 1.96 * rmst_se]
    result[, rmst_ucl := rmst + 1.96 * rmst_se]
    
    # Calculate RMST differences if reference group exists
    if (nrow(result) > 1) {
      # Resolve the reference BY LABEL. It was row 1, which silently assumes the
      # reference group sorts first; with per-role quantiles and extreme-tail
      # schemes ("Middle" as reference) that assumption does not hold.
      ref_row <- if (!is.null(reference_label) &&
                     !is.na(match(as.character(reference_label), as.character(result$group))))
                   match(as.character(reference_label), as.character(result$group)) else 1L
      ref_rmst <- result[ref_row, rmst]
      ref_se   <- result[ref_row, rmst_se]

      result[, rmst_diff := rmst - ref_rmst]

      # PAIRED bootstrap difference: form group - reference INSIDE each replicate,
      # then take the SE/CI/p from that distribution. sqrt(se^2 + ref_se^2) assumed
      # the two estimates were independent, but they come from the same resampled
      # data and are correlated.
      if (exists("boot_rmst_keep") && !is.null(boot_rmst_keep) &&
          ncol(boot_rmst_keep) == nrow(result)) {
        boot_diff <- sweep(boot_rmst_keep, 1, boot_rmst_keep[, ref_row], "-")
        d_se <- apply(boot_diff, 2, sd, na.rm = TRUE)
        d_lo <- apply(boot_diff, 2, function(z) as.numeric(stats::quantile(z, 0.025, na.rm = TRUE)))
        d_hi <- apply(boot_diff, 2, function(z) as.numeric(stats::quantile(z, 0.975, na.rm = TRUE)))
        result[, rmst_diff_se  := d_se]
        result[, rmst_diff_lcl := d_lo]
        result[, rmst_diff_ucl := d_hi]
        result[, rmst_diff_pval := 2 * pnorm(-abs(rmst_diff / rmst_diff_se))]
        result[ref_row, `:=`(rmst_diff_se = NA_real_, rmst_diff_lcl = NA_real_,
                             rmst_diff_ucl = NA_real_, rmst_diff_pval = NA_real_)]
      } else if (!is.na(ref_se)) {
        result[, rmst_diff_se := sqrt(rmst_se^2 + ref_se^2)]
        result[, rmst_diff_lcl := rmst_diff - 1.96 * rmst_diff_se]
        result[, rmst_diff_ucl := rmst_diff + 1.96 * rmst_diff_se]
        result[, rmst_diff_pval := 2 * pnorm(-abs(rmst_diff / rmst_diff_se))]
      } else {
        result[, rmst_diff_se := NA_real_]
        result[, rmst_diff_lcl := NA_real_]
        result[, rmst_diff_ucl := NA_real_]
        result[, rmst_diff_pval := NA_real_]
      }
    }
    
    results_list[[length(results_list) + 1]] <- result
  }
  
  out <- rbindlist(results_list, fill = TRUE)
  # Disclosure Rule G (group N and events by tau) + Rule P per tau: if any group fails
  # at tau, every group's RMST and every rmst_diff row (each involves the reference too)
  # at that tau is blanked.
  gate <- gate_groups(data, time_col, status_col, group_col, min_cell_count, horizons = unique(out$tau))
  apply_rule_gp(out, gate, hcol = "tau",
                blank_cols = c("rmst", "rmst_se", "rmst_lcl", "rmst_ucl", "rmst_diff", "rmst_diff_se",
                               "rmst_diff_lcl", "rmst_diff_ucl", "rmst_diff_pval"))
}

# NEW: Log-rank trend test
perform_trend_test <- function(data, time_col, status_col, group_col) {
  # Assumes group_col is ordered (e.g., Q1, Q2, Q3, Q4, Q5)
  # Assign scores to groups
  groups <- sort(unique(data[[group_col]]))
  scores <- seq_along(groups)
  
  # Create score variable
  data_temp <- copy(data)
  data_temp[, score := match(get(group_col), groups)]
  
  # Perform trend test using survdiff with rho=1 (or rho=0 for log-rank)
  # Actually, for trend test, we use the score as a continuous variable
  formula_str <- sprintf("Surv(%s, %s) ~ score", time_col, status_col)
  
  # Use Cox model to get trend test
  cox_fit <- coxph(as.formula(formula_str), data=data_temp)
  
  # Extract results
  coef <- summary(cox_fit)$coefficients["score", "coef"]
  se <- summary(cox_fit)$coefficients["score", "se(coef)"]
  z <- summary(cox_fit)$coefficients["score", "z"]
  p_value <- summary(cox_fit)$coefficients["score", "Pr(>|z|)"]
  
  # Also perform survdiff for comparison
  formula_str2 <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
  survdiff_obj <- survdiff(as.formula(formula_str2), data=data, rho=0)
  
  # Score test for trend
  obs <- survdiff_obj$obs
  exp <- survdiff_obj$exp
  var_matrix <- survdiff_obj$var
  
  # Linear trend statistic
  trend_stat <- sum(scores * (obs - exp))^2 / sum(scores^2 * diag(var_matrix))
  trend_p <- pchisq(trend_stat, df=1, lower.tail=FALSE)
  
  return(list(
    n_groups = length(groups),
    groups = paste(groups, collapse=", "),
    trend_chisq = trend_stat,
    trend_p = trend_p,
    cox_coef = coef,
    cox_se = se,
    cox_z = z,
    cox_p = p_value
  ))
}

# NEW: Pairwise log-rank comparisons
perform_pairwise_comparisons <- function(data, time_col, status_col, group_col, method = "holm",
                                         min_cell_count = 10L) {
  groups <- sort(unique(data[[group_col]]))
  n_groups <- length(groups)
  
  if (n_groups < 2) {
    return(NULL)
  }
  
  # Generate all pairwise combinations
  pairs <- combn(groups, 2, simplify = FALSE)
  
  results_list <- list()
  
  for (pair in pairs) {
    group1 <- pair[1]
    group2 <- pair[2]
    
    # Subset data
    subset_data <- data[get(group_col) %in% c(group1, group2)]
    
    # Perform log-rank test
    formula_str <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
    survdiff_obj <- survdiff(as.formula(formula_str), data=subset_data)
    
    chisq <- survdiff_obj$chisq
    p_value <- pchisq(chisq, df=1, lower.tail=FALSE)
    
    result <- data.table(
      group1 = group1,
      group2 = group2,
      n1 = survdiff_obj$n[1],
      n2 = survdiff_obj$n[2],
      events1 = survdiff_obj$obs[1],
      events2 = survdiff_obj$obs[2],
      chisq = chisq,
      p_value = p_value
    )
    
    results_list[[length(results_list) + 1]] <- result
  }
  
  results <- rbindlist(results_list)
  
  # Apply multiple testing correction
  if (method != "none") {
    results[, p_adjusted := p.adjust(p_value, method = method)]
  } else {
    results[, p_adjusted := p_value]
  }
  
  # Disclosure: n1/n2/events1/events2 are raw group counts -> suppress_small_cells with
  # chisq/p as estimates, then Rule G (group N, total events) + Rule P per scheme: if any
  # group of the scheme fails, blank counts and statistics of ALL its pairwise rows
  # (published n/events of the other groups would recover the failing group's).
  cnt <- c("n1", "n2", "events1", "events2"); est <- c("chisq", "p_value", "p_adjusted")
  suppress_small_cells(results, count_cols = cnt, threshold = min_cell_count, estimate_cols = est)
  gate <- gate_groups(data, time_col, status_col, group_col, min_cell_count)
  rsn <- gate[!is.na(reason), reason]
  results[, suppression_reason := fifelse(minimum_cell_count_pass, NA_character_, "small_cell")]
  if (any(gate$cell_fail) || any(!results$minimum_cell_count_pass)) {
    for (cc in c(cnt, est)) results[, (cc) := NA]
    results[, suppression_reason := fifelse(!is.na(suppression_reason), suppression_reason,
                                    fifelse(as.character(group1) %in% gate[!is.na(reason), group] |
                                            as.character(group2) %in% gate[!is.na(reason), group],
                                            rsn[1], "partition"))]
    results[, minimum_cell_count_pass := FALSE]
  }
  return(results)
}

# NEW: Calculate incidence rates
calculate_incidence_rates <- function(data, time_col, status_col, group_col, reference_label = NULL,
                                      min_cell_count = 10L) {
  # Calculate person-years and events by group
  data_temp <- copy(data)
  
  results <- data_temp[, .(
    n = .N,
    events = sum(get(status_col)),
    person_years = sum(get(time_col)),
    mean_follow_up = mean(get(time_col))
  ), by = group_col]
  
  setnames(results, group_col, "group")
  
  # Calculate incidence rate per 1000 person-years
  results[, incidence_rate := (events / person_years) * 1000]
  
  # Calculate 95% CI using Poisson approximation
  results[, ir_lcl := (qchisq(0.025, 2*events) / (2*person_years)) * 1000]
  results[, ir_ucl := (qchisq(0.975, 2*(events+1)) / (2*person_years)) * 1000]
  
  # Rate ratios vs the scheme's REFERENCE group, resolved by label as in
  # calculate_rmst() (quantile objects carry $reference: "Q1" / "Middle"). It was row
  # 1, i.e. whichever group data.table's by= met first in the data.
  if (nrow(results) > 1) {
    ref_row <- if (!is.null(reference_label) &&
                   !is.na(match(as.character(reference_label), as.character(results$group))))
                 match(as.character(reference_label), as.character(results$group)) else 1L
    ref_rate <- results[ref_row, incidence_rate]
    ref_events <- results[ref_row, events]
    results[, rate_ratio := incidence_rate / ref_rate]
    
    # Calculate RR confidence intervals using log transformation
    results[, rr_lcl := exp(log(rate_ratio) - 1.96 * sqrt(1/events + 1/ref_events))]
    results[, rr_ucl := exp(log(rate_ratio) + 1.96 * sqrt(1/events + 1/ref_events))]
  }
  
  # Disclosure: suppress small n / events (and their derived rates, which would
  # back-reveal the count from person-years), then Rule G + Rule P per scheme: the RR CI
  # width 1/events + 1/ref_events lets a suppressed reference's events be solved from any
  # published row, and group counts sum to the cohort total, so all-or-none.
  suppress_small_cells(results, count_cols = c("n", "events"), threshold = min_cell_count)
  results[, suppression_reason := fifelse(minimum_cell_count_pass, NA_character_, "small_cell")]
  gate <- gate_groups(data, time_col, status_col, group_col, min_cell_count)
  apply_rule_gp(results, gate,
                blank_cols = c("n", "events", "person_years", "mean_follow_up", "incidence_rate",
                               "ir_lcl", "ir_ucl", "rate_ratio", "rr_lcl", "rr_ucl"))
}

create_risk_table <- function(data, time_col, status_col, group_col, times, min_cell_count = 10L) {
  formula_str <- sprintf("Surv(%s, %s) ~ %s", time_col, status_col, group_col)
  fit <- survfit(as.formula(formula_str), data=data)

  risk_summary <- summary(fit, times=times)

  # Label rows FROM the summary (BBJ bug): summary(survfit, times=) returns rows
  # stratum-major and omits times beyond a stratum's follow-up, so the old
  # rep(strata, times=) / rep(times, each=) labels attached rows to the wrong group/time.
  strata_lab <- if (is.null(risk_summary$strata)) rep("Overall", length(risk_summary$time))
                else sub("^.*?=", "", as.character(risk_summary$strata))
  result <- data.table(
    group = strata_lab,
    time = risk_summary$time,
    n_risk = risk_summary$n.risk,
    n_event = risk_summary$n.event,
    n_censor = risk_summary$n.censor,
    surv = risk_summary$surv,
    surv_lower = risk_summary$lower,
    surv_upper = risk_summary$upper
  )
  # Cumulative events by t: summary(, times=) n.event counts events in the interval
  # since the previous requested time, so D_g(t) = cumsum within stratum. Group N = fit$n.
  result[, cum_events := cumsum(n_event), by = group]
  grp_n <- if (is.null(fit$strata)) setNames(fit$n, "Overall")
           else setNames(fit$n, sub("^.*?=", "", names(fit$strata)))
  # Keep the group x time grid stable: a stratum with no follow-up left at t has no row
  # in the summary; add it back (estimates NA, n_risk 0) so consumers see every cell.
  grid <- CJ(group = names(grp_n), time = sort(unique(times)), sorted = FALSE)
  result <- result[grid, on = .(group, time)]
  result[is.na(n_risk), n_risk := 0]
  result[, n_group := as.numeric(grp_n[group])]
  result[is.na(cum_events), cum_events := {
    tt <- data[[time_col]]; ev <- data[[status_col]] == 1; gg <- as.character(data[[group_col]])
    mapply(function(g, t) sum(ev & gg == g & tt <= t, na.rm = TRUE), group, time)
  }]
  # The per-interval n_event / n_censor (counts between consecutive requested times)
  # are not published: they are routinely 1..T-1 and add nothing beyond cum_events.
  result[, c("n_event", "n_censor") := NULL]
  setcolorder(result, c("group", "time", "n_group", "n_risk", "cum_events"))
  cnt <- c("n_group", "n_risk", "cum_events")
  est <- c("surv", "surv_lower", "surv_upper")
  # Rule G inputs, taken before any blanking.
  gate <- result[, .(group, horizon = time, N = n_group, D = cum_events)]
  gate[, reason := fifelse(is_small_count(N, min_cell_count), "group_n",
                   fifelse(is_small_count(D, min_cell_count), "group_events", NA_character_))]
  gate[, cell_fail := any(!is.na(reason)), by = horizon]
  # Disclosure Rule G (N_g, cumulative D_g(t)) + Rule P per time: if any group fails at
  # t, all groups' counts and estimates at t are blanked (the groups partition the
  # cohort, whose totals are published elsewhere).
  apply_rule_gp(result, gate, blank_cols = c(cnt, est), hcol = "time")
  # Counts on passing rows: a small n_risk is blanked on its own (estimates kept: they
  # passed Rule G), and Rule D — within a group, n_risk and cum_events are published
  # only if they differ from the previously PUBLISHED value by 0 or >= T, so no
  # interval count (events, or events + censored) of 1..T-1 can be recovered by
  # differencing consecutive times.
  result[is_small_count(n_risk, min_cell_count), n_risk := NA]
  setorder(result, group, time)
  # Seeds: n_risk starts from the published group N (N - n_risk(t1) = people leaving
  # before t1); cum_events starts from 0 (already gated by Rule G).
  rule_d <- function(v, last = NA_real_) {
    for (i in seq_along(v)) if (!is.na(v[i])) {
      if (!is.na(last) && is_small_count(abs(v[i] - last), min_cell_count)) v[i] <- NA else last <- v[i]
    }
    v }
  result[, `:=`(n_risk = rule_d(n_risk, suppressWarnings(max(n_group, na.rm = TRUE))),
                cum_events = rule_d(cum_events, 0)), by = group]
  return(result)
}

# Build a Surv object, supporting optional left truncation
make_surv <- function(data, time_col, status_col, entry_col=NULL) {
  if (!is.null(entry_col) && entry_col %in% names(data)) {
    Surv(time=data[[entry_col]], time2=data[[time_col]], event=data[[status_col]])
  } else {
    Surv(time=data[[time_col]], event=data[[status_col]])
  }
}

# Determine a sensible truncation time where groups are still well represented
compute_trunc_time <- function(fit, min_prop=0.05, min_n=10) {
  # fit is a survfit object (by groups)
  ss <- summary(fit)
  # n.risk comes concatenated across strata; we compute per-time min proportion & count
  # Retrieve group sizes
  strata_sizes <- as.numeric(sapply(strsplit(names(fit$strata), "="), function(x) tail(x, 1)))
  # Above fails; safer: get sizes directly from summary table if available
  if (!is.null(fit$n)) strata_sizes <- fit$n
  # Build a data.frame with time, strata index, n.risk
  # 'ss$strata' repeats names; map them to an index
  strata_names <- names(fit$strata)
  if (is.null(strata_names)) {
    # Single stratum
    prop_ok <- (ss$n.risk / max(ss$n.risk)) >= min_prop & ss$n.risk >= min_n
    return(max(ss$time[prop_ok], na.rm=TRUE))
  }
  strata_index <- match(ss$strata, strata_names)
  max_n_per_stratum <- tapply(ss$n.risk, strata_index, max, na.rm=TRUE)
  # For each row, compute proportion within its stratum
  prop <- mapply(function(nr, si) nr / max_n_per_stratum[si], ss$n.risk, strata_index)
  # Find the last time where **all** strata meet thresholds
  ok <- prop >= min_prop & ss$n.risk >= min_n
  # times are per row; need the largest time such that all strata have ok at or before time
  # Conservative: take min across strata of their last ok time, then overall max of those mins
  last_ok_by_stratum <- tapply(ss$time[ok], strata_index[ok], function(v) if (length(v)) max(v) else 0)
  trunc_time <- min(unlist(last_ok_by_stratum), na.rm=TRUE)
  if (!is.finite(trunc_time)) trunc_time <- max(ss$time, na.rm=TRUE)
  trunc_time
}

# Parse palette option
get_palette <- function(pal_str, k) {
  if (grepl("#", pal_str)) {
    cols <- trimws(strsplit(pal_str, ",")[[1]])
    if (length(cols) < k) cols <- rep(cols, length.out=k)
    return(cols[1:k])
  } else {
    return(scales::hue_pal()(k)) # fallback
  }
}

plot_km_with_risktable <- function(data, time_col, status_col, group_col,
                                   entry_col = NULL, title = "", breaks_by = NULL,
                                   conf_int = TRUE, pval = FALSE, palette = "Dark2",
                                   trunc_prop = 0.05, trunc_n = 10, min_cell_count = 10L) {
  
  stopifnot(time_col %in% names(data), status_col %in% names(data), group_col %in% names(data))
  if (!is.null(entry_col) && !entry_col %in% names(data)) entry_col <- NULL
  
  # Build a minimal data.frame with fixed names used in the literal formula
  df <- data.frame(
    TIME   = data[[time_col]],
    STATUS = as.integer(data[[status_col]]),   # force 0/1
    GROUP  = factor(data[[group_col]])
  )
  if (!is.null(entry_col)) df$ENTRY <- data[[entry_col]]
  df <- df[!is.na(df$GROUP), , drop = FALSE]
  
  # ---- FIT KM with a *literal* formula (no variables, no as.formula) ----
  fit_km <- function(df) {
    if (!is.null(entry_col)) survival::survfit(Surv(ENTRY, TIME, STATUS) ~ GROUP, data = df)
    else                     survival::survfit(Surv(TIME, STATUS) ~ GROUP, data = df)
  }

  # Robust truncation time
  compute_trunc_time <- function(fit, min_prop = 0.05, min_n = 10) {
    ss <- summary(fit)
    if (is.null(fit$strata)) {
      n0 <- max(ss$n.risk, na.rm = TRUE)
      ok <- (ss$n.risk >= min_n) & (ss$n.risk / n0 >= min_prop)
      return(if (any(ok)) max(ss$time[ok], na.rm = TRUE) else 0)
    }
    strata_names <- names(fit$strata)
    idx <- as.integer(factor(ss$strata, levels = strata_names))
    n0_per <- as.numeric(fit$n)
    prop <- ss$n.risk / n0_per[idx]
    ok <- (ss$n.risk >= min_n) & (prop >= min_prop)
    # Disclosure Rule F: a stratum with NO qualifying time gives 0 (plot skipped). The
    # old code fell back to max(time) (whole range) or ignored that stratum.
    last_ok <- vapply(seq_along(strata_names), function(k) {
      v <- ss$time[ok & idx == k]; if (length(v)) max(v) else 0 }, numeric(1))
    min(last_ok)
  }

  # Disclosure Rule F: drop every group failing Rule G (N_g or events by the last
  # plotted time t_cut); t_cut is the last time every plotted group still has
  # n_at_risk >= trunc_n (>= T at the call sites). Iterate because dropping a group can
  # move t_cut. Fewer than 2 passing groups -> no figure (NULL).
  thr <- min_cell_count; t_cut <- Inf; converged <- FALSE; any_dropped <- FALSE
  for (iter in 1:10) {
    gg <- as.character(df$GROUP); ev <- df$STATUS == 1
    g <- data.table(group = gg, e = ev & df$TIME <= t_cut)[, .(N = .N, D = sum(e)), by = group]
    bad <- g[is_small_count(N, thr) | is_small_count(D, thr), group]
    if (length(bad)) {
      any_dropped <- TRUE
      cat("    Rule F: omitting group(s) failing Rule G from the figure:", paste(bad, collapse = ", "), "\n")
      df <- df[!(as.character(df$GROUP) %in% bad), , drop = FALSE]
    }
    df$GROUP <- droplevels(df$GROUP)
    if (nlevels(df$GROUP) < 2) { cat("    Rule F: < 2 groups pass Rule G; figure skipped.\n"); return(NULL) }
    fit <- fit_km(df)
    t_new <- compute_trunc_time(fit, min_prop = trunc_prop, min_n = trunc_n)
    if (!is.finite(t_new) || t_new <= 0) { cat("    Rule F: no time with every group at risk >= ", trunc_n,
                                                "; figure skipped.\n", sep = ""); return(NULL) }
    if (!length(bad) && identical(t_new, t_cut)) { converged <- TRUE; break }
    t_cut <- t_new
  }
  if (!converged) { cat("    Rule F: group gate did not stabilise; figure skipped.\n"); return(NULL) }

  # Numbers-at-risk table only if every displayed cell is 0 or >= T at the break times.
  bt <- if (!is.null(breaks_by) && is.finite(breaks_by) && breaks_by > 0) seq(0, t_cut, by = breaks_by)
        else pretty(c(0, t_cut))
  bt <- bt[bt <= t_cut]
  nr <- summary(fit, times = bt, extend = TRUE)$n.risk
  # If a group was omitted, the displayed groups' at-risk numbers plus the published
  # cohort N would recover the omitted group's (possibly small) N: drop the table too.
  show_rt <- !any(is_small_count(nr, thr)) && !any_dropped
  if (!show_rt) cat("    Rule F: numbers-at-risk table dropped (",
                    if (any_dropped) "a group was omitted" else paste0("a displayed cell is 1..", thr - 1), ").\n", sep = "")

  # Log-rank p for the groups actually displayed (and the plotted subset), not the
  # whole-cohort test (stratified figures used to show the cohort p).
  pval_text <- NULL
  if (isTRUE(pval)) {
    sd_obj <- tryCatch(survival::survdiff(Surv(TIME, STATUS) ~ GROUP, data = df), error = function(e) NULL)
    if (!is.null(sd_obj)) {
      p <- pchisq(sd_obj$chisq, length(sd_obj$n) - 1, lower.tail = FALSE)
      if (is.finite(p)) pval_text <- paste0("Log-rank p = ", format.pval(p, digits = 3))
    }
  }

  # Palette
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) stop("Please install RColorBrewer")
  K <- if (is.null(fit$strata)) 1L else length(fit$strata)
  pal_cols <- if (grepl("#", palette)) {
    cols <- trimws(strsplit(palette, ",")[[1]]); rep(cols, length.out = K)
  } else if (palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    # Get max colors available for this palette
    max_colors <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
    
    if (K <= max_colors) {
      # If we need fewer colors than available, request them directly
      RColorBrewer::brewer.pal(max(3, K), palette)
    } else {
      # If we need more colors than available, use colorRampPalette to interpolate
      base_colors <- RColorBrewer::brewer.pal(max_colors, palette)
      colorRampPalette(base_colors)(K)
    }
  } else {
    scales::hue_pal()(K)
  }
  
  # ---- PLOT (pass the same df so the risk table code has data) ----
  gp <- survminer::ggsurvplot(
    fit,
    data = df,
    conf.int = conf_int,
    risk.table = show_rt,
    risk.table.height = 0.22,
    break.time.by = breaks_by,
    xlim = c(0, t_cut),
    palette = pal_cols,
    censor = TRUE,
    legend.title = group_col,          # show original name
    legend.labs = levels(df$GROUP),
    ggtheme = ggplot2::theme_minimal(base_size = 12)
  )
  
  gp$plot <- gp$plot +
    ggplot2::labs(title = title, x = time_col, y = "Survival probability") +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "right")
  
  if (!is.null(pval_text)) {
    gp$plot <- gp$plot +
      ggplot2::annotate("text", x = t_cut * 0.6, y = 0.05, label = pval_text, hjust = 0)
  }
  
  gp
}

save_km <- function(gp, outbase, width=7, height=8.5, formats=c("png")) {
  # One figure (KM curves + risk table). Cairo preferred, grDevices fallback so
  # headless machines still produce figures; never aborts.
  have_cairo <- requireNamespace("Cairo", quietly = TRUE)
  for (fmt in formats) {
    if (!fmt %in% c("png","pdf")) next
    outfile <- paste0(outbase, ".", fmt)
    ok <- FALSE
    if (have_cairo) ok <- tryCatch({
      if (fmt == "pdf") Cairo::CairoPDF(outfile, width=width, height=height)
      else              Cairo::CairoPNG(outfile, width=width, height=height, units="in", dpi=300)
      print(gp); grDevices::dev.off(); TRUE
    }, error = function(e) { try(grDevices::dev.off(), silent=TRUE); FALSE })
    if (!ok) tryCatch({
      if (fmt == "pdf") grDevices::pdf(outfile, width=width, height=height)
      else              grDevices::png(outfile, width=width, height=height, units="in", res=300)
      print(gp); grDevices::dev.off()
      if (!have_cairo) message("Cairo unavailable; wrote ", basename(outfile), " via grDevices fallback")
    }, error = function(e) warning("Could not save KM plot ", basename(outfile), ": ", conditionMessage(e)))
  }
}


# ==============================================================================
# QUANTILE SELECTION
# ==============================================================================

cat("QUANTILE SELECTION\n")
cat("----------------------------------------------------------------------\n")

if (opt$quantiles == "all") {
  quantiles_to_analyze <- names(quantile_list)
} else {
  quantiles_to_analyze <- trimws(strsplit(opt$quantiles, ",")[[1]])
  
  invalid <- setdiff(quantiles_to_analyze, names(quantile_list))
  if (length(invalid) > 0) {
    stop("Invalid quantiles: ", paste(invalid, collapse=", "), "\n",
         "Available: ", paste(names(quantile_list), collapse=", "))
  }
}

cat("Analyzing:\n")
for (q in quantiles_to_analyze) {
  q_obj <- quantile_list[[q]]
  if (grepl("(^|_)extreme_", q)) {
    cat("  -", q, "(", q_obj$n_groups, "groups)\n")
  } else {
    cat("  -", q, "(", q_obj$n_quantiles, "quantiles)\n")
  }
}
cat("\n")

# ==============================================================================
# TIME PARAMETERS
# ==============================================================================

max_time <- max(DT[[timeCol]])
if (is.na(opt$break_time_by)) {
  # Choose a sensible default based on the data
  time_breaks <- pretty(c(0, max_time), n = 5)
  opt$break_time_by <- time_breaks[2]
} else {
  time_breaks <- pretty(c(0, max_time), n = 5)
}

if (!is.null(opt$risk_table_times)) {
  risk_times <- as.numeric(trimws(strsplit(opt$risk_table_times, ",")[[1]]))
} else {
  # Robust horizon selection. Raw max(time) is fragile: a few outlier long censoring
  # times push the horizons past the informative follow-up, so the KM risk table can
  # come back mostly/entirely NA (e.g. a short prospective run capped at 20/40/60y by
  # pretty()). Cap at the 90th-percentile follow-up so outliers cannot extend the grid,
  # and PREFER the requested evaluation grid (the driver passes --time-points via
  # --rmst_tau) so the risk table uses the SAME horizons as discrimination/calibration.
  robust_max <- suppressWarnings(as.numeric(stats::quantile(DT[[timeCol]], 0.90, na.rm = TRUE)))
  if (!is.finite(robust_max) || robust_max <= 0) robust_max <- max_time
  grid <- NULL
  if (!is.null(opt$rmst_tau) && nzchar(opt$rmst_tau))
    grid <- suppressWarnings(as.numeric(trimws(strsplit(opt$rmst_tau, ",")[[1]])))
  if (is.null(grid) || !any(is.finite(grid))) grid <- time_breaks   # fall back to pretty() breaks
  risk_times <- sort(unique(grid[is.finite(grid) & grid > 0 & grid <= robust_max]))
  if (!length(risk_times)) {                       # data shorter than the whole grid
    pb <- pretty(c(0, robust_max), n = 5); risk_times <- pb[pb > 0 & pb <= robust_max]
  }
  if (!length(risk_times)) risk_times <- robust_max
  cat(sprintf("  (risk-table horizons: robust 90th-pct follow-up cap = %.1f; using %s)\n",
              robust_max, paste(risk_times, collapse=", ")))
}

cat("TIME PARAMETERS\n")
cat("----------------------------------------------------------------------\n")
cat("  Max time:", max_time, "\n")
cat("  Risk table times:", paste(risk_times, collapse=", "), "\n\n")

# ==============================================================================
# MAIN ANALYSIS
# ==============================================================================

cat("==============================================================================\n")
cat("KAPLAN-MEIER ANALYSIS\n")
cat("==============================================================================\n\n")

all_logrank <- list()
all_percentile_surv <- list()
all_rmst <- list()
all_trend_tests <- list()
all_pairwise <- list()
all_incidence_rates <- list()
all_risk_tables <- list()

for (q_name in quantiles_to_analyze) {
  cat("Analyzing:", q_name, "\n")
  cat("----------------------------------------------------------------------\n")
  
  if (grepl("^extreme_", q_name)) {
    quant_col <- paste0("PRS_", q_name)
  } else {
    quant_col <- paste0("PRS_", q_name)
  }
  
  if (!quant_col %in% names(DT)) {
    cat("  ⚠ Column not found. Skipping.\n\n")
    next
  }
  
  # Log-rank test
  cat("  Performing log-rank test...\n")
  logrank <- perform_logrank_test(DT, timeCol, statusCol, quant_col)
  
  logrank_dt <- data.table(
    quantile = q_name,
    chisq = logrank$chisq,
    df = logrank$df,
    p_value = logrank$p_value,
    n_groups = logrank$n_groups
  )
  
  all_logrank[[q_name]] <- logrank_dt
  
  cat("    χ²=", sprintf("%.3f", logrank$chisq), 
      ", df=", logrank$df,
      ", p=", format.pval(logrank$p_value, digits=3), "\n", sep="")
  
  # Percentile survival
  cat("  Calculating percentile survival times...\n")
  percentile_surv <- calculate_percentile_survival(DT, timeCol, statusCol, quant_col, 
                                                   percentiles = survival_percentiles,
                                                   min_cell_count = opt$min_cell_count)
  percentile_surv[, quantile := q_name]
  all_percentile_surv[[q_name]] <- percentile_surv
  
  print(percentile_surv[, .(group, percentile, time, lcl, ucl)])
  
  # RMST
  if (opt$calculate_rmst) {
    cat("  Calculating RMST...\n")
    n_boot <- if (opt$rmst_bootstrap) opt$rmst_n_boot else 0
    # Reference resolved by LABEL: quantile objects carry $reference ("Q1" for
    # standard schemes, "Middle" for extreme-tail schemes), which is not always
    # the first row of the RMST table.
    qo <- quantile_list[[q_name]]
    ref_lab <- if (!is.null(qo) && !is.null(qo$reference)) as.character(qo$reference) else NULL
    # Seed from the stratification's name, so its bootstrap CIs are reproducible and
    # do not depend on which other stratifications run before it.
    set.seed(scheme_seed(q_name))
    rmst_result <- calculate_rmst(DT, timeCol, statusCol, quant_col, tau = rmst_tau, n_boot = n_boot,
                                  reference_label = ref_lab, min_cell_count = opt$min_cell_count)
    # calculate_rmst() returns an EMPTY data.table when no tau has adequate follow-up in
    # every group (e.g. a 1% tail group with < 10 at risk, common when N is small). Guard
    # the store/print: printing rmst_result[, .(group, ...)] on the columnless table would
    # crash the whole stage with "object 'group' not found". The reason was already logged.
    if (nrow(rmst_result) > 0 && "group" %in% names(rmst_result)) {
      rmst_result[, quantile := q_name]
      all_rmst[[q_name]] <- rmst_result
      print(rmst_result[, .(group, tau, rmst, rmst_lcl, rmst_ucl)])
      if ("rmst_diff" %in% names(rmst_result)) {
        cat("  RMST differences vs reference:\n")
        print(rmst_result[, .(group, tau, rmst_diff, rmst_diff_lcl, rmst_diff_ucl, rmst_diff_pval)])
      }
    }
  }
  
  # Trend test
  if (opt$trend_test) {
    cat("  Performing trend test...\n")
    trend_result <- perform_trend_test(DT, timeCol, statusCol, quant_col)
    trend_dt <- data.table(
      quantile = q_name,
      n_groups = trend_result$n_groups,
      groups = trend_result$groups,
      trend_chisq = trend_result$trend_chisq,
      trend_p = trend_result$trend_p,
      cox_coef = trend_result$cox_coef,
      cox_se = trend_result$cox_se,
      cox_z = trend_result$cox_z,
      cox_p = trend_result$cox_p
    )
    all_trend_tests[[q_name]] <- trend_dt
    
    cat("    Trend χ²=", sprintf("%.3f", trend_result$trend_chisq),
        ", p=", format.pval(trend_result$trend_p, digits=3), "\n", sep="")
  }
  
  # Pairwise comparisons
  if (opt$pairwise_comparisons) {
    cat("  Performing pairwise comparisons...\n")
    pairwise_result <- perform_pairwise_comparisons(DT, timeCol, statusCol, quant_col, 
                                                    method = opt$pairwise_method,
                                                    min_cell_count = opt$min_cell_count)
    if (!is.null(pairwise_result)) {
      pairwise_result[, quantile := q_name]
      all_pairwise[[q_name]] <- pairwise_result
      
      # Print significant comparisons
      sig_pairs <- pairwise_result[!is.na(p_adjusted) & p_adjusted < 0.05]
      if (nrow(sig_pairs) > 0) {
        cat("    Significant pairs (adjusted p < 0.05):\n")
        for (i in 1:nrow(sig_pairs)) {
          cat("      ", sig_pairs[i, group1], " vs ", sig_pairs[i, group2], 
              ": p=", format.pval(sig_pairs[i, p_adjusted], digits=3), "\n", sep="")
        }
      } else {
        cat("    No significant pairwise differences after correction\n")
      }
    }
  }
  
  # Incidence rates
  if (opt$incidence_rates) {
    cat("  Calculating incidence rates...\n")
    qo <- quantile_list[[q_name]]
    ref_lab <- if (!is.null(qo) && !is.null(qo$reference)) as.character(qo$reference) else NULL
    incidence_result <- calculate_incidence_rates(DT, timeCol, statusCol, quant_col, reference_label = ref_lab,
                                                  min_cell_count = opt$min_cell_count)
    incidence_result[, quantile := q_name]
    all_incidence_rates[[q_name]] <- incidence_result
    
    print(incidence_result[, .(group, n, events, person_years, incidence_rate, ir_lcl, ir_ucl)])
    if ("rate_ratio" %in% names(incidence_result)) {
      cat("  Rate ratios vs reference:\n")
      print(incidence_result[, .(group, rate_ratio, rr_lcl, rr_ucl)])
    }
  }
  
  # Risk table
  cat("  Creating risk table...\n")
  risk_table <- create_risk_table(DT, timeCol, statusCol, quant_col, risk_times, min_cell_count = opt$min_cell_count)
  risk_table[, quantile := q_name]
  all_risk_tables[[q_name]] <- risk_table
  
  cat("\n")
}

# Combine and save
# fill=TRUE throughout: with per-role stratifications a sparse role x quantile
# combination can yield a narrower table, and an un-filled rbindlist aborts the
# entire stage rather than reporting that one stratum.
logrank_combined <- rbindlist(all_logrank, fill=TRUE)
percentile_surv_combined <- rbindlist(all_percentile_surv, fill=TRUE)
risk_table_combined <- rbindlist(all_risk_tables, fill=TRUE)

# ------------------------------------------------------------------------------
# Disclosure across horizons and nested schemes (scheme_horizon_gate, prs_risk_utils.R;
# identical decisions in stage 06). A scheme is published at a horizon only if every
# interval since its previous published horizon, for every group and every band between
# nested groups on the same score (Bottom5% inside Bottom10% ...), has 0 or >= T events,
# censorings and risk-set exits. Whole-follow-up totals (log-rank, pairwise, incidence
# rates) use horizon Inf; percentile times are checked against the published horizons.
# ------------------------------------------------------------------------------
scheme_gate <- build_scheme_gate(DT, quantiles_to_analyze, metadata, risk_times, opt$min_cell_count, timeCol, statusCol)   # decided here; 05/06 reuse it
if (!is.null(scheme_gate)) {
  fwrite(scheme_gate, file.path(opt$outdir, paste0(prefix, "scheme_horizon_gate.csv")))
  risk_table_combined <- apply_scheme_gate(risk_table_combined, scheme_gate, risk_table_combined$quantile, risk_table_combined$time,
                                           c("n_risk", "cum_events", "surv", "surv_lower", "surv_upper"))
  logrank_combined <- apply_scheme_gate(logrank_combined, scheme_gate, logrank_combined$quantile, Inf, c("chisq", "df", "p_value"))
  if (nrow(percentile_surv_combined)) {
    pfail <- vapply(seq_len(nrow(percentile_surv_combined)), function(i) {
      r <- percentile_surv_combined[i]; mcol <- paste0("PRS_", r$quantile)
      mem <- !is.na(DT[[mcol]]) & as.character(DT[[mcol]]) == as.character(r$group)
      !all(vapply(c(r$time, r$lcl, r$ucl), function(tt) time_point_ok(DT[[timeCol]], DT[[statusCol]], mem, tt, scheme_gate, r$quantile, opt$min_cell_count), logical(1)))
    }, logical(1))
    if (any(pfail)) {   # rule P: the whole percentile of that scheme
      bad_keys <- unique(percentile_surv_combined[pfail, paste(quantile, percentile)])
      bi <- which(percentile_surv_combined[, paste(quantile, percentile)] %in% bad_keys)
      percentile_surv_combined[bi, `:=`(time = NA_real_, lcl = NA_real_, ucl = NA_real_, minimum_cell_count_pass = FALSE,
                                        suppression_reason = fifelse(is.na(suppression_reason), "time_vs_horizons", suppression_reason))]
    }
  }
}

fwrite(logrank_combined, file.path(opt$outdir, paste0(prefix, "logrank_tests.csv")))
fwrite(percentile_surv_combined, file.path(opt$outdir, paste0(prefix, "percentile_survival.csv")))
fwrite(risk_table_combined, file.path(opt$outdir, paste0(prefix, "risk_table.csv")))

cat("✓ Saved main results\n")

# Save optional results
if (length(all_rmst) > 0) {
  rmst_combined <- rbindlist(all_rmst, fill=TRUE)
  rmst_combined <- apply_scheme_gate(rmst_combined, scheme_gate, rmst_combined$quantile, rmst_combined$tau,
                                     c("rmst", "rmst_se", "rmst_lcl", "rmst_ucl", "rmst_diff", "rmst_diff_se",
                                       "rmst_diff_lcl", "rmst_diff_ucl", "rmst_diff_pval"))
  fwrite(rmst_combined, file.path(opt$outdir, paste0(prefix, "rmst.csv")))
  cat("✓ Saved RMST results\n")
}

if (length(all_trend_tests) > 0) {
  trend_combined <- rbindlist(all_trend_tests, fill=TRUE)
  trend_combined <- apply_scheme_gate(trend_combined, scheme_gate, trend_combined$quantile, Inf,
                                      setdiff(names(trend_combined), c("quantile", "minimum_cell_count_pass", "suppression_reason")))
  fwrite(trend_combined, file.path(opt$outdir, paste0(prefix, "logrank_trend.csv")))
  cat("✓ Saved trend test results\n")
}

if (length(all_pairwise) > 0) {
  pairwise_combined <- rbindlist(all_pairwise, fill=TRUE)
  pairwise_combined <- apply_scheme_gate(pairwise_combined, scheme_gate, pairwise_combined$quantile, Inf,
                                         setdiff(names(pairwise_combined), c("quantile", "group1", "group2", "minimum_cell_count_pass", "suppression_reason")))
  fwrite(pairwise_combined, file.path(opt$outdir, paste0(prefix, "pairwise_comparisons.csv")))
  cat("✓ Saved pairwise comparison results\n")
}

if (length(all_incidence_rates) > 0) {
  incidence_combined <- rbindlist(all_incidence_rates, fill=TRUE)
  incidence_combined <- apply_scheme_gate(incidence_combined, scheme_gate, incidence_combined$quantile, Inf,
                                          setdiff(names(incidence_combined), c("quantile", "group", "minimum_cell_count_pass", "suppression_reason")))
  # Disclosure: small-cell suppression (n, events) and Rules G/P are applied per scheme
  # inside calculate_incidence_rates(), where the partition is known.
  fwrite(incidence_combined, file.path(opt$outdir, paste0(prefix, "incidence_rates.csv")))
  cat("✓ Saved incidence rate results\n")
}

cat("\n")

# ==============================================================================
# STRATIFIED ANALYSES
# ==============================================================================

if (!is.null(opt$stratify_by)) {
  cat("==============================================================================\n")
  cat("STRATIFIED ANALYSES\n")
  cat("==============================================================================\n\n")
  
  strata_vars <- trimws(strsplit(opt$stratify_by, ",")[[1]])
  strata_vars <- intersect(strata_vars, names(DT))
  
  if (length(strata_vars) == 0) {
    cat("No valid stratification variables.\n\n")
  } else {
    cat("Stratifying by:", paste(strata_vars, collapse=", "), "\n\n")
    
    all_stratified <- list()
    
    for (strata_var in strata_vars) {
      cat("Variable:", strata_var, "\n")
      
      strata_levels <- unique(DT[[strata_var]])
      strata_levels <- strata_levels[!is.na(strata_levels)]
      
      if (length(strata_levels) < 2 || length(strata_levels) > 5) {
        cat("  ⚠ Skipping (", length(strata_levels), " levels)\n\n", sep="")
        next
      }
      
      for (q_name in quantiles_to_analyze) {
        quant_col <- ifelse(grepl("^extreme_", q_name), 
                            paste0("PRS_", q_name), 
                            paste0("PRS_", q_name))
        
        if (!quant_col %in% names(DT)) next
        
        published_levels <- c()
        for (level in strata_levels) {
          subset_data <- DT[get(strata_var) == level]
          
          # Reliability gate; the events floor is also a disclosure floor -> max(10, T).
          if (nrow(subset_data) < 50 || sum(subset_data[[statusCol]]) < max(10, opt$min_cell_count)) {
            cat("  ", level, " ", q_name, ": insufficient data\n", sep="")
            next
          }
          
          logrank_strata <- perform_logrank_test(subset_data, timeCol, statusCol, quant_col)
          percentile_strata <- calculate_percentile_survival(subset_data, timeCol, statusCol, quant_col,
                                                             percentiles = survival_percentiles,
                                                             min_cell_count = opt$min_cell_count)
          
          cat("  ", level, " ", q_name, ": χ²=", sprintf("%.2f", logrank_strata$chisq),
              ", p=", format.pval(logrank_strata$p_value, digits=3), "\n", sep="")
          
          # Save stratified results
          strat_result <- data.table(
            strata_var = strata_var,
            strata_level = as.character(level),
            quantile = q_name,
            group = percentile_strata$group,
            percentile = percentile_strata$percentile,
            survival_time = percentile_strata$time,
            survival_lcl = percentile_strata$lcl,
            survival_ucl = percentile_strata$ucl,
            logrank_chisq = logrank_strata$chisq,
            logrank_df = logrank_strata$df,
            logrank_p = logrank_strata$p_value
          )
          # Disclosure Rule G (per PRS group within this stratum level: N and total
          # events) + Rule P per (strata_var, level, quantile): any failing group blanks
          # every group's counts, survival times and the level's log-rank statistics.
          sg <- gate_groups(subset_data, timeCol, statusCol, quant_col, opt$min_cell_count)
          strat_result[sg, on = "group", `:=`(n = i.N, events = i.D)]
          strat_result <- apply_rule_gp(strat_result, sg,
                                        blank_cols = c("n", "events", "survival_time", "survival_lcl",
                                                       "survival_ucl", "logrank_chisq", "logrank_df", "logrank_p"))
          if (all(strat_result$minimum_cell_count_pass)) published_levels <- c(published_levels, as.character(level))
          # Carry the percentile-time check (time_events) from calculate_percentile_survival:
          # those times are already NA there; flag the rows consistently (n/events stay).
          tf <- !(percentile_strata$minimum_cell_count_pass %in% TRUE) & strat_result$minimum_cell_count_pass
          if (any(tf)) strat_result[tf, `:=`(minimum_cell_count_pass = FALSE,
                                             suppression_reason = percentile_strata$suppression_reason[tf])]
          
          all_stratified[[paste(strata_var, level, q_name, sep="_")]] <- strat_result
        }
        # Disclosure Rule P across stratum levels: published per-level group counts plus
        # cohort group counts (incidence/pairwise tables) recover the complement (skipped
        # or suppressed levels, NA stratum). If that complement has any group with a small
        # N or event count, blank the n/events columns of every level of this scheme.
        if (length(published_levels)) {
          comp <- DT[!(as.character(get(strata_var)) %in% published_levels)]
          cg <- if (nrow(comp)) gate_groups(comp, timeCol, statusCol, quant_col, opt$min_cell_count) else NULL
          if (!is.null(cg) && any(cg$cell_fail)) {
            for (lv in published_levels) {
              k <- paste(strata_var, lv, q_name, sep="_")
              all_stratified[[k]][, `:=`(n = NA, events = NA, suppression_reason = "complement_counts")]
            }
          }
        }
      }
      cat("\n")
    }
    
    if (length(all_stratified) > 0) {
      stratified_combined <- rbindlist(all_stratified, fill=TRUE)
      # Disclosure: Rules G/P were applied per (strata_var, level, quantile) above (the old
      # suppress_small_cells call here checked columns that did not exist, a no-op).
      fwrite(stratified_combined, file.path(opt$outdir, paste0(prefix, "stratified_results.csv")))
      cat("✓ Saved stratified results\n\n")
    }
  }
}

cat("==============================================================================\n")
cat("EXTRACTING KM CURVE DATA\n")
cat("==============================================================================\n\n")

# Extract and save KM curve data for all quantiles
all_km_data <- list()

for (q_name in quantiles_to_analyze) {
  quant_col <- paste0("PRS_", q_name)
  if (!quant_col %in% names(DT)) next
  
  cat("Extracting KM data for", q_name, "...\n")
  
  # Fit KM model
  formula_str <- sprintf("Surv(%s, %s) ~ %s", timeCol, statusCol, quant_col)
  km_fit <- survfit(as.formula(formula_str), data=DT)
  
  # Extract survival curve data
  km_summary <- summary(km_fit)
  
  # Create data table with all curve information
  n_strata <- length(km_fit$strata)
  
  if (n_strata > 0) {
    # Multiple strata
    strata_names <- names(km_fit$strata)
    strata_sizes <- km_fit$strata
    
    km_data <- data.table(
      quantile = q_name,
      stratum = rep(strata_names, strata_sizes),
      time = km_summary$time,
      n_risk = km_summary$n.risk,
      n_event = km_summary$n.event,
      n_censor = km_summary$n.censor,
      surv = km_summary$surv,
      surv_lower = km_summary$lower,
      surv_upper = km_summary$upper,
      cumulative_events = cumsum(km_summary$n.event)
    )
  } else {
    # Single stratum
    km_data <- data.table(
      quantile = q_name,
      stratum = "Overall",
      time = km_summary$time,
      n_risk = km_summary$n.risk,
      n_event = km_summary$n.event,
      n_censor = km_summary$n.censor,
      surv = km_summary$surv,
      surv_lower = km_summary$lower,
      surv_upper = km_summary$upper,
      cumulative_events = cumsum(km_summary$n.event)
    )
  }
  
  all_km_data[[q_name]] <- km_data
  
  # Save individual quantile KM data
  fwrite(km_data, file.path(opt$outdir, paste0(prefix, "km_curve_data_", q_name, ".csv")))
  cat("  ✓ Saved KM curve data for", q_name, "\n")
}

# Combine all KM data
if (length(all_km_data) > 0) {
  km_combined <- rbindlist(all_km_data, fill=TRUE)
  fwrite(km_combined, file.path(opt$outdir, paste0(prefix, "km_curve_data_all.csv")))
  cat("✓ Saved combined KM curve data\n\n")
}

cat("==============================================================================\n")
cat("PLOTTING KM CURVES\n")
cat("==============================================================================\n\n")

if (!opt$generate_plots) {
  cat("Plotting disabled (use --generate_plots to enable)\n")
  cat("KM curve data saved to CSV files\n\n")
} else {
  cat("Generating KM plots...\n\n")
  
  plot_formats <- trimws(strsplit(opt$plot_formats, ",")[[1]])
  if (length(plot_formats) == 0) plot_formats <- c("png")
  
  for (q_name in quantiles_to_analyze) {
    quant_col <- paste0("PRS_", q_name)
    if (!quant_col %in% names(DT)) next
    
    cat("Plotting", q_name, "...\n")
    
    # Log-rank p is computed inside plot_km_with_risktable() on the displayed groups.
    main_title <- paste0("KM by ", quant_col,
                         ifelse(nchar(opt$title_suffix)>0, paste0(" — ", opt$title_suffix), ""))
    
    gp <- plot_km_with_risktable(
      data = DT,
      time_col = timeCol,
      status_col = statusCol,
      group_col = quant_col,
      entry_col = opt$left_trunc_col,
      title = main_title,
      breaks_by = opt$break_time_by,
      conf_int = opt$show_conf_int,
      pval = opt$show_pval,
      palette = opt$palette,
      trunc_prop = opt$min_at_risk_prop,
      # Disclosure Rule F: truncation floor is at least T.
      trunc_n = max(opt$min_at_risk_n, opt$min_cell_count),
      min_cell_count = opt$min_cell_count
    )
    if (is.null(gp)) { cat("  Skipped KM plot for", q_name, "(disclosure Rule F)\n"); next }
    
    outbase <- file.path(opt$outdir, paste0(prefix, "km_", q_name))
    save_km(gp, outbase, width=opt$plot_width, height=opt$plot_height, formats=plot_formats)
    
    cat("✓ Saved KM plots for", q_name, "→", outbase, ".{", paste(plot_formats, collapse=","), "}\n")
  }
  
  cat("\n")
  
  # Stratified plots
  if (!is.null(opt$stratify_by) && exists("strata_vars") && length(strata_vars) > 0) {
    for (strata_var in strata_vars) {
      for (q_name in quantiles_to_analyze) {
        quant_col <- paste0("PRS_", q_name)
        if (!quant_col %in% names(DT)) next
        for (level in unique(DT[[strata_var]])) {
          subset_data <- DT[get(strata_var) == level]
          # Disclosure: the old >= 5 events floor -> T (Rule G per group is applied inside).
          if (nrow(subset_data) < 50 || sum(subset_data[[statusCol]]) < opt$min_cell_count) next
          # p-value now comes from the stratum's own log-rank test (inside the plot
          # function); it used to show the whole-cohort p.
          
          title2 <- paste0("KM by ", quant_col, " — ", strata_var, "=", level,
                           ifelse(nchar(opt$title_suffix)>0, paste0(" — ", opt$title_suffix), ""))
          
          gp <- plot_km_with_risktable(
            data = subset_data,
            time_col = timeCol,
            status_col = statusCol,
            group_col = quant_col,
            entry_col = opt$left_trunc_col,
            title = title2,
            breaks_by = opt$break_time_by,
            conf_int = opt$show_conf_int,
            pval = opt$show_pval,
            palette = opt$palette,
            trunc_prop = opt$min_at_risk_prop,
            trunc_n = max(opt$min_at_risk_n, opt$min_cell_count),
            min_cell_count = opt$min_cell_count
          )
          if (is.null(gp)) { cat("  Skipped stratified KM:", strata_var, "=", level, "—", q_name, "(Rule F)\n"); next }
          
          outbase <- file.path(opt$outdir, paste0(prefix, "km_", q_name, "_", strata_var, "_", level))
          save_km(gp, outbase, width=opt$plot_width, height=opt$plot_height, formats=plot_formats)
          cat("  ✓ Saved stratified KM:", strata_var, "=", level, "—", q_name, "\n")
        }
      }
    }
  }
}


# ==============================================================================
# SUMMARY
# ==============================================================================

cat("==============================================================================\n")
cat("SUMMARY\n")
cat("==============================================================================\n\n")

cat("✓ Analysis completed!\n\n")

cat("Results for", length(quantiles_to_analyze), "quantile(s):\n")
for (q in quantiles_to_analyze) {
  logrank_res <- logrank_combined[quantile == q]
  cat("  -", q, ": p=", format.pval(logrank_res$p_value, digits=3), "\n", sep="")
}

cat("\nOutput files:\n")
cat("  - Log-rank tests\n")
cat("  - Percentile survival times (", paste(survival_percentiles, collapse=", "), "th percentiles)\n")
if (opt$calculate_rmst) {
  cat("  - RMST (Restricted Mean Survival Time)\n")
}
if (opt$trend_test) {
  cat("  - Log-rank trend test\n")
}
if (opt$pairwise_comparisons) {
  cat("  - Pairwise comparisons (", opt$pairwise_method, " adjustment)\n", sep="")
}
if (opt$incidence_rates) {
  cat("  - Incidence rates (per 1000 person-years)\n")
}
cat("  - Risk tables\n")
cat("  - KM curve data (CSV)\n")
if (opt$generate_plots) {
  cat("  - KM plots (", paste(plot_formats, collapse=", "), ")\n", sep="")
} else {
  cat("  - KM plots: SKIPPED (use --generate_plots to enable)\n")
}
if (!is.null(opt$stratify_by)) cat("  - Stratified results\n")

cat("\n")
cat("==============================================================================\n")
cat("End time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================================\n")

sink(type="message")
sink(type="output")
close(log_con)

cat("\nLog:", log_file, "\n")