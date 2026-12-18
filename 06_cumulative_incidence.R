#!/usr/bin/env Rscript
# ==============================================================================
# 06_cumulative_incidence.R - Cumulative incidence analysis
# ==============================================================================
# Purpose:
#   - Calculate cumulative incidence curves by PRS strata
#   - Compute absolute risk differences between strata
#   - Statistical testing (log-rank across PRS strata)
#   - Risk advancement period (RAP)
#   - Population attributable fraction (PAF)         [clinical utility]
#   - Bootstrap confidence intervals                 [opt-in]
#   - Number needed to screen (NNS)                 [clinical utility]
#   - Decision curves (net benefit), one per model   [clinical utility]
#   - Paired net-benefit differences + bootstrap SE  [clinical utility]
#   - Max observed cumulative risk                    [clinical utility]
#   [clinical utility] = --enable_clinical_utility, which the driver passes by default
#   (--no-clinical-utility turns it off).
#   - Use pre-vetted time points passing G-hat/events/at-risk guards saved by 01*R
#
# ------------------------------------------------------------------------------
# IMPORTANT — THIS IS NOT A COMPETING-RISKS ANALYSIS
# ------------------------------------------------------------------------------
# Despite the file name, this script treats the outcome as a SINGLE event type:
#   - sanitize_surv_data() collapses status to binary (PHENO != 0), so any
#     multi-cause coding is lost;
#   - "cumulative incidence" here is 1 - KM, not a cause-specific CIF, and it
#     therefore ignores competing events (including death);
#   - the stratum comparison is therefore a LOG-RANK test on those 1-KM curves,
#     not Gray's test (which cmprsk::cuminc previously mislabelled it as).
#
# With a single event type and independent censoring this is the correct
# quantity. If competing risks matter for your outcome — in particular if death
# is common before the event of interest — 1 - KM OVERSTATES absolute risk and a
# genuine cause-specific / Fine-Gray module is required instead.
# ------------------------------------------------------------------------------
#
# Inputs:
#   - fitted_models.rds (from 01_fit_models.R)
#   - data_processed.rds (from 01_fit_models.R)
#   - requested_timepoints_ghat.csv (optional; from 01*R)
#
# Author: Ying Wang; updated to consume saved G-hat–passing time points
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

required_packages <- c("optparse", "data.table", "survival", "ggplot2",
                       "boot", "scales", "rlang")  # Cairo omitted (optional; see prs_risk_utils.R)
invisible(lapply(required_packages, load_package))

# Defined before first use. Previously this appeared two lines AFTER its first
# call site and worked only because rlang happens to export the same operator.
`%||%` <- function(a, b) if (is.null(a)) b else a

# Shared risk-prediction helper, located next to this script.
# Prefer PRS_SCRIPT_DIR (exported by the driver) so we never parse --file, whose spaces
# some macOS/OneDrive setups encode as ~+~ (which breaks normalizePath()). Fall back to
# --file (with ~+~ decoded), then to getwd().
resolve_script_dir <- function() {
  env_dir <- Sys.getenv("PRS_SCRIPT_DIR", unset = "")
  if (nzchar(env_dir)) return(normalizePath(env_dir, winslash = "/", mustWork = TRUE))
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (!length(file_arg)) return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  script_path <- sub("^--file=", "", file_arg[[1]])
  script_path <- gsub("~+~", " ", script_path, fixed = TRUE)   # decode OneDrive-style space encoding
  dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
}
.this_dir <- resolve_script_dir()
.utils <- file.path(.this_dir, "prs_risk_utils.R")
if (!file.exists(.utils)) stop("Required helper not found: ", .utils,
                               "\n  Resolved script directory: ", .this_dir,
                               "\n  prs_risk_utils.R must sit beside this script.")
source(.utils)

# save_plot_cairo() is provided by prs_risk_utils.R (sourced above) with a
# headless grDevices fallback.

# ==============================================================================
# CLI
# ==============================================================================
option_list <- list(
  make_option("--models_file", type="character",
              help="Path to fitted_models.rds from 01_fit_models.R [REQUIRED]"),
  make_option("--data_file", type="character", default=NULL,
              help="Path to data_processed.rds [default: auto-detect beside models_file]"),
  make_option("--score_role", type="character", default="all",
              help=paste("Which PRS drives the risk strata: 'all' (default), or a comma-separated",
                         "subset of onset,outcome,progression,progression_adj. Legacy behaviour was the primary",
                         "(ONSET) score only.")),
  make_option("--role_quantiles", type="character", default="all",
              help=paste("Grouping schemes emitted per role, e.g. 'Q5,Q10,extreme_5' [default: all];",
                         "each is cut on the role's own score (<role>_<scheme>). Must match stage 02.")),
  make_option("--enable_clinical_utility", action="store_true", default=FALSE,
              help=paste("Emit the clinical-utility outputs: net_benefit, clinical_utility_metrics,",
                         "population_attributable_fraction, nns_*, lifetime_risks. These are",
                         "APPARENT (fit and evaluated in the same sample) and, for PAF/NNS, assume",
                         "an intervention that is not defined here. Descriptive risk outputs",
                         "(absolute_risks, ci_curves, risk_table, risk_differences, median_times,",
                         "risk_advancement_period) are always written. [default: FALSE]")),
  make_option("--risk_model", type="character", default=NULL,
              help=paste("Model used for decision curves / predicted risk. Accepts a manuscript id",
                         "(M0-M7, or M3a/M4a/M5a/M7a with the adjusted progression PRS; resolved via metadata$model_map) or a raw fitted-model name.",
                         "Default is the manuscript primary comparison model (M5) when available,",
                         "otherwise 'minimal'. NOTE: 'minimal' carries only the PRIMARY PRS, which",
                         "is the onset score - rarely what you want here.")),
  make_option("--outdir", type="character", default=NULL,
              help="Output directory [default: same as models_file]"),
  make_option("--prefix", type="character", default="",
              help="Prefix for output files [default: inferred from models_file/metadata]"),
  
  # Time points behavior. default=FALSE so the driver's --use_supported_times flag
  # (emitted only when --use-supported-times=1) fully controls it: setting 0 in the
  # driver now actually disables supported-time selection here. Stages 03/05 match.
  make_option("--use_supported_times", action="store_true", default=FALSE,
              help="Use time points saved by 01*R (requested_timepoints_ghat.csv or metadata aliases). The driver passes this when --use-supported-times=1 (its default)."),
  make_option("--time_points", type="character", default="5,10,15,20",
              help="Fallback comma-separated time points (years) if no saved times are found"),
  make_option("--max_time", type="numeric", default=NA_real_,
              help="Max follow-up to display; default: 95th percentile of TIME"),
  
  # Analysis settings
  make_option("--reference_quantile", type="character", default="Q1",
              help="Reference stratum label for risk differences (e.g., Q1)"),
  make_option("--high_risk_threshold", type="numeric", default=0.20,
              help="Threshold for defining high risk (decision curves)"),
  
  # Bootstrap
  make_option("--bootstrap_risk_differences", action="store_true", default=FALSE,
              help=paste("Bootstrap CIs for between-stratum risk differences. OFF by default: it",
                         "resamples survfit per role x quantile x group x horizon and dominates",
                         "runtime. Point estimates are always produced. [default: FALSE]")),
  make_option("--min_cell_count", type="integer", default=10,
              help=paste("Disclosure threshold T: group statistics are published only when group N,",
                         "events, at-risk counts and the counts between published horizons (and between",
                         "nested groups) are 0 or >= T; minimum_cell_count_pass / suppression_reason",
                         "record the outcome. [default: 10]")),
  make_option("--n_bootstrap", type="integer", default=1000,
              help="Bootstrap iterations for CIs"),
  make_option("--bootstrap_seed", type="integer", default=123,
              help="Seed for bootstrap"),
  
  # RAP thresholds
  make_option("--rap_thresholds", type="character", default="0.30,0.50,0.70",
              help="Comma-separated risk levels for RAP (proportions or percents)"),
  
  # Decision curves
  make_option("--decision_curves_all_times", action="store_true", default=FALSE,
              help="Generate decision curves for all time horizons (default: the longest supported horizon only)"),
  make_option("--utility_models", type="character", default="M0,M2,M5",
              help=paste("Models whose decision curves are reported next to --risk_model (manuscript ids",
                         "or fitted names; ids not fitted in this run are skipped) [default: M0,M2,M5]")),
  make_option("--nb_pairs", type="character", default="M5:M2,M2:M0",
              help=paste("Paired net-benefit differences A:B (NB of A minus NB of B, same people, same",
                         "horizon and threshold), written to delta_net_benefit.csv. '' disables",
                         "[default: M5:M2,M2:M0]")),
  make_option("--nb_thresholds", type="character", default="0.05,0.10,0.15,0.20,0.30",
              help="Risk thresholds for delta_net_benefit.csv [default: 0.05,0.10,0.15,0.20,0.30]"),
  make_option("--nb_priority_times", type="character", default="10,5",
              help=paste("Horizons whose key decision-curve thresholds are admitted first when rows of",
                         "different horizons conflict (nested groups, Rule D) [default: 10,5]")),
  make_option("--nb_bootstrap", type="integer", default=200,
              help=paste("Bootstrap resamples for the standard error of each net-benefit difference",
                         "(people resampled, predictions held fixed; 0 = point estimates only) [default: 200]")),
  
  # Plots
  make_option("--generate_plots", action="store_true", default=FALSE,
              help="Generate plots (PNG)"),
  make_option("--plot_formats", type="character", default="png",
              help="Comma-separated formats to save (pdf,png) [default: png]"),
  make_option("--figure_width", type="numeric", default=10,
              help="Figure width (in)"),
  make_option("--figure_height", type="numeric", default=8,
              help="Figure height (in)"),
  make_option("--dpi", type="numeric", default=300,
              help="Figure resolution (DPI)"),
  
  make_option("--verbose", action="store_true", default=TRUE,
              help="Print detailed output")
)

opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$models_file)) stop("--models_file is required")
# The operating point must be one of the decision-curve thresholds (1% grid) so that it is gated
# with them; an off-grid value is rounded.
if (abs(opt$high_risk_threshold - round(opt$high_risk_threshold, 2)) > 1e-9) {
  cat("Note: --high_risk_threshold", opt$high_risk_threshold, "rounded to the 1% grid:", round(opt$high_risk_threshold, 2), "\n")
  opt$high_risk_threshold <- round(opt$high_risk_threshold, 2)
}

# ==============================================================================
# SETUP & LOAD
# ==============================================================================
cat("==============================================================================\n")
cat("ENHANCED CUMULATIVE INCIDENCE ANALYSIS\n")
cat("==============================================================================\n")
cat("Start time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================================\n\n")

if (!file.exists(opt$models_file)) stop("Models file not found: ", opt$models_file)
results <- readRDS(opt$models_file)
cat("✓ Loaded fitted models\n")

fitted_models <- results$models
metadata      <- results$metadata
# See 02_kaplan_meier.R for the rationale: metadata$quantiles is the PRIMARY
# (onset) score only; quantiles_by_role carries all three, keyed so the existing
# "PRS_<key>" lookup resolves to the PRS_<role>_<scheme> columns.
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

# data file
if (is.null(opt$data_file)) {
  models_dir <- dirname(opt$models_file)
  base <- basename(opt$models_file)
  data_file <- file.path(models_dir, sub("fitted_models", "data_processed", base))
} else {
  data_file <- opt$data_file
}
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
DT <- readRDS(data_file)
cat("✓ Loaded processed data (N=", nrow(DT), ")\n\n", sep="")

# columns
.n_clin_excl <- suppressWarnings(as.numeric(metadata$model_structure$n_core) - as.numeric(metadata$model_structure$n_clinical))
if (!length(.n_clin_excl)) .n_clin_excl <- NA_real_
timeCol   <- metadata$columns$time %||% "TIME"
statusCol <- metadata$columns$status %||% "PHENO"

# outdir/prefix
if (is.null(opt$outdir)) opt$outdir <- dirname(opt$models_file)
dir.create(opt$outdir, recursive=TRUE, showWarnings=FALSE)

if (nchar(opt$prefix) > 0) {
  prefix <- paste0(opt$prefix, "_")
} else {
  parts <- c()
  if (!is.null(metadata$options$cohort)     && metadata$options$cohort    != "") parts <- c(parts, metadata$options$cohort)
  if (!is.null(metadata$options$ancestry)   && metadata$options$ancestry  != "") parts <- c(parts, metadata$options$ancestry)
  if (!is.null(metadata$options$pheno_name) && metadata$options$pheno_name!= "") parts <- c(parts, metadata$options$pheno_name)
  prefix <- if (length(parts)>0) paste0(paste(parts, collapse="_"), "_06_cumulative_incidence_") else "06_cumulative_incidence_"
}
cat("Output prefix:", prefix, "\n")
cat("Generate plots:", opt$generate_plots, "\n\n")

# Logging
log_file <- file.path(opt$outdir, paste0(prefix, "log.txt"))
log_con  <- file(log_file, open="wt")
sink(log_con, type="output", split=opt$verbose)
sink(log_con, type="message")
cat("Log file:", log_file, "\n\n")

# ==============================================================================
# TIME POINTS: LOAD SAVED G-HAT–PASSING TIMES FROM 01*R (preferred)
# ==============================================================================
# Sources we try, in order:
# 1) requested_timepoints_ghat.csv (if present)
# 2) metadata$uno_supported_times / metadata$time_points_supported / metadata$time_support$t_pass
# 3) CLI --time_points fallback

read_saved_requested_times <- function(models_file) {
  dd <- dirname(models_file)
  # Try to detect the base prefix used in 01*R (replace "fitted_models.rds")
  base <- basename(models_file)
  file_stub <- sub("fitted_models\\.rds$", "", base)
  # Common filename
  cand <- c(
    file.path(dd, paste0(file_stub, "requested_timepoints_ghat.csv")),
    file.path(dd, "requested_timepoints_ghat.csv")
  )
  cand <- cand[file.exists(cand)]
  if (!length(cand)) return(NULL)
  out <- tryCatch(fread(cand[1]), error=function(e) NULL)
  if (is.null(out)) return(NULL)
  # Expect columns: time_years, pass (logical/0-1). If no pass column, assume all pass.
  if (!"time_years" %in% names(out)) {
    # try "time" or first col
    if ("time" %in% names(out)) setnames(out, "time", "time_years")
    else setnames(out, names(out)[1], "time_years")
  }
  if (!"pass" %in% names(out)) out[, pass := TRUE]
  out[pass == TRUE & is.finite(time_years), sort(unique(time_years))]
}

find_supported_times_from_metadata <- function(res, DT) {
  cand <- list()
  if (!is.null(res$metadata$uno_supported_times)) cand[[length(cand)+1]] <- res$metadata$uno_supported_times
  if (!is.null(res$metadata$time_points_supported)) cand[[length(cand)+1]] <- res$metadata$time_points_supported
  if (!is.null(res$metadata$time_support) && !is.null(res$metadata$time_support$t_pass))
    cand[[length(cand)+1]] <- res$metadata$time_support$t_pass
  if (!is.null(res$stats) && length(res$stats)) {
    per_model <- unique(unlist(lapply(res$stats, function(x) {
      if (!is.null(x$uno_supported_times)) return(x$uno_supported_times)
      if (!is.null(x$time_points_supported)) return(x$time_points_supported)
      NULL
    })))
    if (length(per_model)) cand[[length(cand)+1]] <- per_model
  }
  if (!length(cand)) return(NULL)
  merged <- unique(sort(na.omit(as.numeric(unlist(cand)))))
  if (!length(merged)) return(NULL)
  merged <- merged[merged > 0 & merged <= max(DT[[timeCol]], na.rm=TRUE)]
  if (!length(merged)) return(NULL)
  merged
}

if (isTRUE(opt$use_supported_times)) {
  saved_times <- read_saved_requested_times(opt$models_file)
  if (is.null(saved_times)) saved_times <- find_supported_times_from_metadata(results, DT)
} else saved_times <- NULL

if (!is.null(saved_times) && length(saved_times) > 0) {
  time_points <- saved_times
  cat("Using saved time points passing guards:", paste(time_points, collapse=", "), "years\n\n")
} else {
  # Fallback to CLI
  tp <- as.numeric(trimws(strsplit(opt$time_points, ",")[[1]]))
  time_points <- tp[is.finite(tp) & tp > 0]
  if (!length(time_points)) stop("No valid time points available (neither saved nor CLI).")
  cat("Using user-specified time points (--time_points):", paste(time_points, collapse=", "), "years\n\n")
}

# Max time
if (!is.finite(opt$max_time) || is.na(opt$max_time)) {
  opt$max_time <- as.numeric(stats::quantile(DT[[timeCol]], 0.95, na.rm=TRUE))
}
cat("Max follow-up for display:", round(opt$max_time,2), "years\n\n")

# RAP thresholds parse (accept 0.3 or 30)
parse_rap_thresholds <- function(s) {
  raw <- as.numeric(trimws(strsplit(s, ",")[[1]]))
  raw <- raw[is.finite(raw) & raw > 0]
  if (!length(raw)) return(c(0.3, 0.5, 0.7))
  out <- ifelse(raw > 1, raw/100, raw)
  pmin(pmax(out, 1e-6), 0.999)
}
rap_thresholds <- parse_rap_thresholds(opt$rap_thresholds)

cat("Analysis settings:\n")
cat("  Time points:", paste(time_points, collapse=", "), "years\n")
cat("  Reference label:", opt$reference_quantile, "\n")
cat("  Bootstrap iterations:", opt$n_bootstrap, "\n")
cat("  RAP thresholds:", paste(sprintf("%.0f%%", rap_thresholds*100), collapse=", "), "\n")
cat("  Decision curves all times:", opt$decision_curves_all_times, "\n\n")

set.seed(opt$bootstrap_seed)

# ==============================================================================
# HELPERS
# ==============================================================================
# DISCLOSURE CONTROL (spec Rules G/P/D/F). T = opt$min_cell_count is the smallest
# publishable non-zero count: counts 1..T-1 are suppressed, 0 is allowed.
# TRUE where v is a count that may not be published (1..thr-1). 0 / NA / >= thr pass.
is_small_count <- function(v, thr) { v <- suppressWarnings(as.numeric(v)); is.finite(v) & v > 0 & v < thr }

# Disclosure Rule G: reason a group fails (NA = passes) given its size N and its
# cumulative events D (by the horizon, or total for non-horizon statistics). The
# complement N - D (survivors / non-events) is gated too (Rule G.3).
.group_gate_reason <- function(N, D, thr) {
  if (is_small_count(N, thr)) return("group_n")
  if (is_small_count(D, thr) || is_small_count(N - D, thr)) return("group_events")
  NA_character_
}

# Per-stratum size and event times from the analysed data (every factor level,
# including levels too small for get_strata_survival() to fit a curve).
.strata_counts <- function(DT, strata_col, time_col, status_col) {
  g  <- DT[[strata_col]]; if (!is.factor(g)) g <- factor(g)
  tt <- as.numeric(DT[[time_col]]); ev <- as.integer(!is.na(DT[[status_col]]) & DT[[status_col]] != 0)
  ok <- !is.na(g)
  list(levels = levels(g),
       N      = vapply(levels(g), function(s) sum(ok & g == s), numeric(1)),
       # D_g(t): events with time <= t (cumulative), counted directly from the data
       D_at   = function(s, t) sum(ok & g == s & ev == 1L & is.finite(tt) & tt <= t),
       # R_g(t): people still under follow-up at t (time >= t) — the published n_risk, the
       # same definition as stage 02 and scheme_horizon_gate().
       R_at   = function(s, t) sum(ok & g == s & is.finite(tt) & tt >= t))
}

# Order strata for "highest" selection: numeric for Qk labels (lexical sort put
# "Q9" after "Q10"), otherwise the factor-level order from stage 01.
.ordered_levels <- function(lv) {
  if (length(lv) && all(grepl("^Q[0-9]+$", lv))) lv[order(as.integer(sub("^Q", "", lv)))] else lv
}

resolve_strata_column <- function(DT, quantile_list, key) {
  cand <- NULL
  if (!is.null(quantile_list) && length(quantile_list) > 0 && key %in% names(quantile_list)) {
    val <- quantile_list[[key]]
    if (is.character(val) && length(val)==1) cand <- val
  }
  hits <- character(0)
  if (!is.null(cand) && cand %in% names(DT)) hits <- c(hits, cand)
  patterns <- unique(c(
    paste0("^", key, "$"),
    paste0("^", toupper(key), "$"),
    paste0("^PRS_", key, "$"),
    paste0("^PRS_", toupper(key), "$"),
    paste0("^", key, "_group$"),
    paste0("^PRS_", key, "_group$"),
    paste0("^PRS_", key, "_QUANT$"),
    paste0("^", sub("^quantile_", "PRS_", key), "$"),
    paste0("^", sub("^quantile_", "PRS_", key), "_group$")
  ))
  for (p in patterns) hits <- unique(c(hits, grep(p, names(DT), value=TRUE)))
  if (!length(hits)) {
    likely <- names(DT)[sapply(DT, function(x) is.factor(x) || is.character(x))]
    likely <- grep("PRS|Q[0-9]+|quantile|extreme|group", likely, value=TRUE, ignore.case=TRUE)
    likely <- likely[sapply(likely, function(cn) length(unique(DT[[cn]]))>=2)]
    hits <- unique(c(hits, likely))
  }
  if (!length(hits)) return(NA_character_)
  hits_key <- hits[grepl(key, hits, ignore.case=TRUE)]
  if (length(hits_key)>0) return(hits_key[1])
  hits[1]
}

sanitize_surv_data <- function(DT, strata_col, time_col = "TIME", status_col = "PHENO") {
  stopifnot(strata_col %in% names(DT), time_col %in% names(DT), status_col %in% names(DT))
  D <- data.table::copy(DT[, .SD, .SDcols = c(strata_col, time_col, status_col)])
  setnames(D, c(strata_col, time_col, status_col), c("STRATA","TIME","PHENO"))
  if (!is.numeric(D$PHENO)) D[, PHENO := as.integer(PHENO)]
  D[is.na(PHENO), PHENO := 0L]
  D[, PHENO := as.integer(PHENO != 0)]
  D <- D[!is.na(STRATA) & !is.na(TIME)]
  if (!is.factor(D$STRATA)) D[, STRATA := factor(STRATA)]
  D[]
}

get_strata_survival <- function(DT, strata_col, time_col="TIME", status_col="PHENO") {
  if (!is.factor(DT[[strata_col]])) DT[[strata_col]] <- factor(DT[[strata_col]])
  lv <- levels(DT[[strata_col]])
  out <- vector("list", length(lv))
  for (i in seq_along(lv)) {
    st <- lv[i]
    df <- DT[get(strata_col)==st]
    if (nrow(df) < 2) next
    fit <- survfit(Surv(get(time_col), get(status_col)) ~ 1, data=df)
    out[[i]] <- data.table(
      stratum = st,
      time = fit$time,
      surv = fit$surv,
      surv_lower = fit$lower,
      surv_upper = fit$upper,
      n_risk = fit$n.risk,
      n_event = fit$n.event
    )
  }
  rbindlist(out, fill=TRUE)
}

# FIXED-HORIZON LOOKUP ON A STEP FUNCTION.
# A Kaplan-Meier curve is a step function: S is constant on [t_i, t_{i+1}). The
# value at horizon tp is therefore the estimate at the LAST event time <= tp.
# The previous nearest-neighbour match, which.min(abs(sd$time - tp)), could
# return an estimate from AFTER the horizon -- ask for 5 years, get the 5.1-year
# risk -- silently inflating every published absolute risk. findInterval() gives
# the correct left-continuous lookup, and a horizon beyond the last observed
# event time returns NA rather than the carried-forward final value, matching the
# extrapolate=FALSE semantics in prs_risk_utils.R.
.km_at_horizon <- function(sd, tp) {
  if (nrow(sd) == 0) return(NULL)
  tmax <- max(sd$time, na.rm = TRUE)
  if (is.finite(tp) && tp > tmax)
    return(list(ci = NA_real_, cil = NA_real_, ciu = NA_real_,
                n_risk = NA_integer_, supported = FALSE))
  idx <- findInterval(tp, sd$time)
  if (idx == 0L)      # before the first event time: S = 1, risk = 0
    return(list(ci = 0, cil = 0, ciu = 0,
                n_risk = sd$n_risk[1], supported = TRUE))
  list(ci      = 1 - sd$surv[idx],
       cil     = 1 - sd$surv_upper[idx],
       ciu     = 1 - sd$surv_lower[idx],
       n_risk  = sd$n_risk[idx],
       supported = TRUE)
}

# Cumulative events D_g(t) from the stratum's survfit curve (sum of n.event at
# times <= t). Cross-checked against direct counting in calculate_absolute_risks().
.curve_events_by <- function(sd, t) if (nrow(sd)) sum(sd$n_event[sd$time <= t]) else 0

calculate_absolute_risks <- function(surv_data, time_points, min_cell_count = 10L, counts = NULL) {
  res <- list(); n_unsupported <- 0L
  strata <- if (!is.null(counts)) counts$levels else unique(surv_data$stratum)
  for (tp in time_points) {
    rows <- list()
    for (st in strata) {
      sd <- surv_data[stratum == st]
      v  <- .km_at_horizon(sd, tp)
      if (is.null(v)) v <- list(ci = NA_real_, cil = NA_real_, ciu = NA_real_,
                                n_risk = NA_integer_, supported = FALSE)   # no curve (N < 2)
      if (!isTRUE(v$supported)) n_unsupported <- n_unsupported + 1L
      # Disclosure Rule G: group size N and cumulative events D_g(t) (and N - D).
      Ng <- if (!is.null(counts)) counts$N[[st]] else if (nrow(sd)) sd$n_risk[1] else 0
      Dg <- .curve_events_by(sd, tp)
      if (!is.null(counts)) {
        Dd <- counts$D_at(st, tp)
        if (Dd != Dg) cat(sprintf("    Note: %s @ %g: survfit events %d != direct count %d; gating on the larger.\n",
                                  st, tp, as.integer(Dg), as.integer(Dd)))
        Dg <- max(Dg, Dd)
      }
      # Published n_risk = people with follow-up >= tp (stage-02 / gate definition), not the
      # survfit at-risk count at the last event time before tp, which can differ by a few people.
      if (!is.null(counts) && isTRUE(v$supported)) v$n_risk <- counts$R_at(st, tp)
      reason <- .group_gate_reason(Ng, Dg, min_cell_count)
      # Keep the existing at-risk gate: n_risk at the horizon must be >= T.
      if (is.na(reason) && isTRUE(v$supported) && !(is.finite(v$n_risk) && v$n_risk >= min_cell_count))
        reason <- "n_risk"
      if (is.na(reason) && !isTRUE(v$supported)) reason <- "unsupported"   # NA risk; not a count failure
      rows[[length(rows)+1]] <- data.table(stratum = st, time = tp, ci = v$ci, ci_lower = v$cil,
                                           ci_upper = v$ciu, n_risk = v$n_risk, supported = v$supported,
                                           suppression_reason = reason)
    }
    hz <- rbindlist(rows, fill=TRUE)
    # Disclosure Rule P: strata of one scheme partition the cohort, so a single
    # failing stratum (group_n / group_events / n_risk) blanks ALL strata at this
    # horizon. An unsupported horizon (risk already NA, n_risk ~ 0) does not trigger it.
    if (any(hz$suppression_reason %in% c("group_n","group_events","n_risk")))
      hz[is.na(suppression_reason) | suppression_reason == "unsupported", suppression_reason := "partition"]
    hz[, minimum_cell_count_pass := is.na(suppression_reason)]
    # Suppress the count itself on failing rows: printing n_risk = 7 would
    # disclose exactly what the threshold is meant to hide.
    hz[minimum_cell_count_pass == FALSE, `:=`(ci = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                                              n_risk = NA_integer_)]
    res[[length(res)+1]] <- hz
  }
  out <- rbindlist(res, fill=TRUE)
  setcolorder(out, c(setdiff(names(out), "suppression_reason"), "suppression_reason"))
  if (n_unsupported > 0)
    cat(sprintf("  ⚠ %d stratum/horizon combination(s) exceed observed follow-up; risk is NA (not 0).\n",
                n_unsupported))
  n_suppressed <- sum(out$suppression_reason %in% c("group_n","group_events","n_risk","partition"))
  if (n_suppressed > 0)
    cat(sprintf("  ⚠ %d stratum/horizon combination(s) suppressed (Rule G/P, T = %d) for disclosure control.\n",
                n_suppressed, min_cell_count))
  out
}

calculate_risk_differences <- function(absolute_risks, ref_label) {
  if (nrow(absolute_risks)==0) return(data.table())
  # Horizons beyond observed follow-up now carry ci = NA (see .km_at_horizon).
  # Drop them before differencing so an unsupported horizon is reported as absent
  # rather than silently becoming an NA "difference" that looks like a result.
  # Disclosure Rules G/P are inherited: suppressed strata carry ci = NA in
  # absolute_risks and are dropped here (existing drop convention); a suppressed
  # or unsupported REFERENCE leaves no reference row at that horizon, so the merge
  # below drops every difference at that horizon.
  n_drop <- sum(!is.finite(absolute_risks$ci))
  if (n_drop > 0) {
    cat(sprintf("    %d unsupported stratum/horizon row(s) excluded from risk differences.\n", n_drop))
    absolute_risks <- absolute_risks[is.finite(ci)]
    if (nrow(absolute_risks)==0) return(data.table())
  }
  ref <- absolute_risks[stratum==ref_label]
  if (nrow(ref)==0) return(data.table())
  setnames(ref, c("ci","ci_lower","ci_upper"), c("ref_ci","ref_ci_lower","ref_ci_upper"))
  res <- merge(absolute_risks, ref[, .(time, ref_ci, ref_ci_lower, ref_ci_upper)], by="time", allow.cartesian=TRUE)
  res <- res[stratum != ref_label]
  # These bounds subtract two MARGINAL KM confidence limits — they are conservative
  # marginal bounds, NOT a paired 95% CI for the risk difference (which ignores the
  # covariance of the two group estimates). Named accordingly; a valid paired CI
  # comes only from --bootstrap_risk_differences.
  res[, `:=`(
    risk_diff = ci - ref_ci,
    risk_diff_marginal_lower = ci_lower - ref_ci_upper,
    risk_diff_marginal_upper = ci_upper - ref_ci_lower
  )]
  res
}

calculate_nns <- function(risk_differences) {
  if (nrow(risk_differences)==0) return(data.table())
  nd <- copy(risk_differences)
  nd <- nd[is.finite(risk_diff) & risk_diff > 0]
  if (nrow(nd)==0) return(data.table())
  nd[, nns := ceiling(1 / risk_diff)]
  nd[, nns_lower := ifelse(is.finite(risk_diff_marginal_upper) & risk_diff_marginal_upper>0, ceiling(1/risk_diff_marginal_upper), NA)]
  nd[, nns_upper := ifelse(is.finite(risk_diff_marginal_lower) & risk_diff_marginal_lower>0, ceiling(1/risk_diff_marginal_lower), NA)]
  nd[, .(stratum, time, risk_diff, nns, nns_lower, nns_upper)]
}

# STRATUM COMPARISON — LOG-RANK, NOT GRAY'S TEST.
# Gray's test compares cumulative INCIDENCE functions across competing causes.
# This pipeline models a single event type (sanitize_surv_data() collapses status
# to binary and death is not a competing event), so feeding it to cmprsk::cuminc
# produced a test that was neither labelled nor interpretable as advertised.
# survdiff() is the correct comparison of these 1-KM curves across PRS strata.
perform_logrank_test <- function(D, strata_col="STRATA", time_col="TIME", status_col="PHENO") {
  tryCatch({
    d <- data.frame(TIME_ = as.numeric(D[[time_col]]),
                    EV_   = as.integer(D[[status_col]] != 0),
                    G_    = factor(D[[strata_col]]))
    d <- d[is.finite(d$TIME_) & !is.na(d$G_), ]
    if (nlevels(droplevels(d$G_)) < 2) return(NULL)
    sd_ <- survival::survdiff(survival::Surv(TIME_, EV_) ~ G_, data = d)
    df_ <- length(sd_$n) - 1L
    tt <- data.table(
      comparison = "overall",
      test       = "log-rank (survdiff) on 1-KM curves across strata",
      statistic  = as.numeric(sd_$chisq),
      df         = df_,
      pvalue     = stats::pchisq(as.numeric(sd_$chisq), df = df_, lower.tail = FALSE),
      n_groups   = length(sd_$n)
    )
    list(tests = tt, pvalue_overall = tt$pvalue)
  }, error = function(e) {
    cat("  Log-rank stratum comparison failed:", e$message, "\n"); NULL
  })
}

bootstrap_risk_difference_safe <- function(data, indices, time_point,
                                           stratum_high, stratum_ref,
                                           time_col="TIME", status_col="PHENO", strata_col="STRATA") {
  d <- data[indices, ]
  dh <- d[get(strata_col)==stratum_high]
  dr <- d[get(strata_col)==stratum_ref]
  if (nrow(dh) < 2 || nrow(dr) < 2) return(NA_real_)
  out <- tryCatch({
    fh <- survfit(Surv(get(time_col), get(status_col)) ~ 1, data=dh)
    fr <- survfit(Surv(get(time_col), get(status_col)) ~ 1, data=dr)
    sh <- summary(fh, times=time_point, extend=TRUE)
    sr <- summary(fr, times=time_point, extend=TRUE)
    (1 - sh$surv) - (1 - sr$surv)
  }, error=function(e) NA_real_)
  out
}

calculate_rap <- function(surv_curves, stratum_high, stratum_ref, risk_level, min_cell_count = NA_real_) {
  r  <- surv_curves[stratum==stratum_ref]
  h  <- surv_curves[stratum==stratum_high]
  if (nrow(r)==0 || nrow(h)==0) return(data.table(
    risk_level=risk_level, stratum_high=stratum_high, stratum_ref=stratum_ref,
    time_high=NA_real_, time_ref=NA_real_, rap_years=NA_real_))
  r[, ci := 1 - surv]; h[, ci := 1 - surv]
  # Disclosure Rule G/F: use only times at which BOTH curves still have
  # n_risk >= T (n_risk is non-increasing, so this is a common prefix).
  if (is.finite(min_cell_count)) {
    tcut <- suppressWarnings(min(max(r$time[r$n_risk >= min_cell_count]),
                                 max(h$time[h$n_risk >= min_cell_count])))
    r <- r[time <= tcut]; h <- h[time <= tcut]
  }
  tr <- r[ci >= risk_level]
  th <- h[ci >= risk_level]
  time_ref  <- if (nrow(tr)==0) NA_real_ else min(tr$time)
  time_high <- if (nrow(th)==0) NA_real_ else min(th$time)
  data.table(
    risk_level=risk_level, stratum_high=stratum_high, stratum_ref=stratum_ref,
    time_high=time_high, time_ref=time_ref,
    rap_years = if (is.na(time_ref) || is.na(time_high)) NA_real_ else (time_ref - time_high)
  )
}

# Design share of each group of a scheme: 1/k for k quantiles; p, 1 - 2p and p for the
# Bottom/Middle/Top p% extreme tails. Fixed by construction, so nothing unpublished enters.
scheme_design_shares <- function(q_obj, strata) {
  strata <- as.character(strata)
  if (!is.null(q_obj$percentile)) {
    p <- as.numeric(q_obj$percentile) / 100
    return(setNames(ifelse(strata == "Middle", 1 - 2 * p, p), strata))
  }
  k <- q_obj$n_quantiles %||% length(unique(strata))
  setNames(ifelse(strata == "Q_ref", 2 / k, 1 / k), strata)   # Q_ref = the two middle quantiles
}

calculate_paf <- function(absolute_risks, reference_stratum, shares) {
  if (nrow(absolute_risks)==0) return(data.table())
  # Disclosure: uses only PUBLISHED absolute risks (suppressed strata are NA; under Rule P a
  # failing horizon is all-NA, giving paf = NA). The population risk at t is the mixture of
  # the group risks weighted by each group's share of the cohort at time 0 (the design
  # share). Up to rc5 the weights were the numbers still at risk at t, which over-weight the
  # low-risk groups (more of them remain at risk) and so understated pop_risk and the PAF.
  res <- absolute_risks[, .(
    pop_risk = if (all(is.finite(ci)) && all(stratum %in% names(shares)))
                 sum(ci * shares[as.character(stratum)]) / sum(shares[as.character(stratum)]) else NA_real_,
    ref_risk = ci[stratum==reference_stratum][1]
  ), by=time]
  res[!is.finite(pop_risk), pop_risk := NA_real_]
  res[, paf := ifelse(is.finite(pop_risk) & pop_risk>0 & is.finite(ref_risk),
                      (pop_risk - ref_risk)/pop_risk, NA_real_)]
  res
}

calculate_median_times <- function(DT, strata_col, time_col="TIME", status_col="PHENO", min_cell_count = NA_real_) {
  if (!is.factor(DT[[strata_col]])) DT[[strata_col]] <- factor(DT[[strata_col]])
  lv <- levels(DT[[strata_col]])
  out <- vector("list", length(lv))
  for (i in seq_along(lv)) {
    st <- lv[i]
    df <- DT[get(strata_col)==st]
    if (nrow(df) < 2) next
    fit <- survfit(Surv(get(time_col), get(status_col)) ~ 1, data=df)
    sm  <- summary(fit)
    tab <- suppressWarnings(as.list(sm$table))
    out[[i]] <- data.table(
      stratum = st,
      median_time = suppressWarnings(as.numeric(tab$median)),
      median_lower = suppressWarnings(as.numeric(tab$`0.95LCL`)),
      median_upper = suppressWarnings(as.numeric(tab$`0.95UCL`))
    )
  }
  res <- rbindlist(out, fill=TRUE)
  if (is.finite(min_cell_count)) {
    # Disclosure Rule G (not horizon-specific -> group N and TOTAL events) and
    # Rule P (any failing stratum blanks every stratum of the scheme). Rows are
    # kept for every level, including levels too small to fit.
    cnt <- .strata_counts(DT, strata_col, time_col, status_col)
    if (!"stratum" %in% names(res)) res <- data.table(stratum = character(0), median_time = numeric(0),
                                                      median_lower = numeric(0), median_upper = numeric(0))
    res <- merge(data.table(stratum = lv), res, by = "stratum", all.x = TRUE, sort = FALSE)
    res[, suppression_reason := vapply(stratum, function(s)
      .group_gate_reason(cnt$N[[s]], cnt$D_at(s, Inf), min_cell_count), character(1))]
    # A published median (or CI bound) t also says "D_g(t) events by t", so Rule G
    # applies at each published time as well.
    res[is.na(suppression_reason), suppression_reason := vapply(seq_len(.N), function(i) {
      ts <- c(median_time[i], median_lower[i], median_upper[i]); ts <- ts[is.finite(ts)]
      if (any(vapply(ts, function(t) is_small_count(cnt$D_at(stratum[i], t), min_cell_count), logical(1))))
        "time_events" else NA_character_ }, character(1))]
    if (any(!is.na(res$suppression_reason))) res[is.na(suppression_reason), suppression_reason := "partition"]
    res[, minimum_cell_count_pass := is.na(suppression_reason)]
    res[minimum_cell_count_pass == FALSE, `:=`(median_time = NA_real_, median_lower = NA_real_, median_upper = NA_real_)]
    setcolorder(res, c(setdiff(names(res), "suppression_reason"), "suppression_reason"))
  }
  res
}


# Predicted absolute risk now comes from the shared helper (prs_risk_utils.R).
#
# The previous implementation had two defects:
#   (1) survfit(fit, newdata=)$surv is a times x individuals matrix, but the
#       code took S[, idx] with idx a TIME index — returning one individual's
#       whole survival curve instead of every individual's risk at t. It raised
#       no error whenever n_times happened to equal n_individuals.
#   (2) it used a nearest-neighbour time lookup, which can select a time AFTER
#       the requested horizon, and indexed a start-stop model's baseline (age
#       scale) with a follow-up-scale horizon.
# This function feeds calculate_decision_curve(), so both defects propagated
# into net_benefit.csv and clinical_utility_metrics.csv.
predict_risk_at_time <- function(fit, newdata, t) {
  predict_risk_at_horizon(fit, newdata, t, start_col = "START")
}

# SURVIVAL DECISION CURVE (Vickers). The event probability among the
# threshold-positive group is estimated by Kaplan-Meier AT THE HORIZON, not by
# counting eventual events:
#
#   NB(p) = [1-S(t | risk>=p)] * P(risk>=p) - (p/(1-p)) * S(t | risk>=p) * P(risk>=p)
#
# Counting eventual `PHENO` instead (the previous implementation) treats an event
# occurring after t as a true positive at t, and someone censored before t as a
# true negative — so net benefit, sensitivity, specificity, PPV and NPV were not
# horizon-specific quantities at all.
.km_risk_at <- function(time, status, t) {
  if (!length(time)) return(NA_real_)
  s <- tryCatch(survival::survfit(survival::Surv(time, status) ~ 1), error=function(e) NULL)
  if (is.null(s) || !length(s$time)) return(0)
  idx <- findInterval(t, s$time)
  1 - if (idx == 0L) 1 else s$surv[idx]
}

calculate_decision_curve <- function(DT, t, fit, status_col="PHENO", time_col="TIME",
                                     high_risk_threshold=0.20, min_cell_count=10L, other_t=numeric(0),
                                     key_thresholds=numeric(0)) {
  pred_risk <- predict_risk_at_time(fit, DT, t)
  tt <- DT[[time_col]]; ss <- DT[[status_col]]
  # Unsupported horizons now yield NA risk (see prs_risk_utils.R); those rows
  # cannot be classified and must not silently count as low risk.
  usable   <- is.finite(pred_risk)
  n_unusable <- sum(!usable)
  if (n_unusable > 0)
    cat(sprintf("  ⚠ %d/%d individuals have NA predicted risk at t=%.2f (outside baseline support); excluded.\n",
                n_unusable, length(pred_risk), t))
  if (!any(usable)) return(NULL)
  pr <- pred_risk[usable]; tt <- tt[usable]; ss <- ss[usable]
  n  <- length(pr)

  # Event probability in the whole (usable) sample, by KM at the horizon.
  risk_all <- .km_risk_at(tt, ss, t)
  # Disclosure: the usable sample is the cohort minus the excluded set (clinical complete cases,
  # strata without a prediction). Its decision curve at t is withheld when
  # that set's size / events / non-events / at-risk at t are 1..T-1 (cohort minus subset).
  # Withheld as a whole: with little censoring the group risks x proportions add up to it.
  u_ok <- excluded_set_ok(DT[[time_col]], DT[[status_col]], !usable, t, min_cell_count, other_t)

  # Disclosure Rule G (high- AND low-risk groups): group size, events by the
  # horizon, and non-events (N - D) must each be 0 or >= T.
  T_ <- min_cell_count
  ev_t <- !is.na(ss) & ss != 0 & is.finite(tt) & tt <= t
  E_t  <- sum(ev_t)
  .grp_counts <- function(hi) { nh <- sum(hi); eh <- sum(hi & ev_t); c(nh = nh, eh = eh, ne = nh - eh) }
  .grp_fail <- function(cn) {
    nl <- n - cn[["nh"]]; el <- E_t - cn[["eh"]]
    any(is_small_count(c(cn[["nh"]], cn[["eh"]], cn[["ne"]], nl, el, nl - el), T_))
  }

  thr_seq <- seq(0.01, 0.99, by=0.01)
  # Disclosure Rule D: thresholds are nested (the high-risk group only shrinks as the
  # threshold rises, and so do its events and non-events), so a set of published rows is safe
  # when every two NEIGHBOURING published rows - and the treat-all row (whole usable sample,
  # cohort-level) before the first - differ by 0 or >= T in n_high, events and non-events;
  # rows further apart then differ by sums of such steps. The key thresholds (the high-risk
  # threshold and those of delta_net_benefit.csv) are placed first, chained from treat-all,
  # so whether they are published does not depend on the thresholds just below them; every
  # other threshold is then added only if it differs from both published neighbours by 0 or >= T.
  hi_l <- lapply(thr_seq, function(thr) pr >= thr)
  cns  <- lapply(hi_l, .grp_counts)
  gfail <- vapply(cns, .grp_fail, logical(1))
  allc <- c(nh = n, eh = E_t, ne = n - E_t)
  .ok_step <- function(a, b) !any(is_small_count(abs(a - b), T_))
  is_key <- round(thr_seq, 2) %in% round(c(key_thresholds, high_risk_threshold), 2)
  pub <- rep(FALSE, length(thr_seq))
  prev <- allc
  for (i in which(is_key & !gfail)) if (.ok_step(cns[[i]], prev)) { pub[i] <- TRUE; prev <- cns[[i]] }
  for (i in which(!is_key & !gfail)) {
    lo <- suppressWarnings(max(which(pub[seq_len(i - 1L)])))
    hi_n <- which(pub & seq_along(pub) > i)
    if ((if (is.finite(lo)) .ok_step(cns[[i]], cns[[lo]]) else .ok_step(cns[[i]], allc)) &&
        (!length(hi_n) || .ok_step(cns[[i]], cns[[hi_n[1]]]))) pub[i] <- TRUE
  }
  pub_counts <- cns[pub]
  nb_list <- vector("list", length(thr_seq))
  for (i in seq_along(thr_seq)) {
    thr <- thr_seq[i]
    w   <- thr/(1-thr)
    treat_all_nb <- risk_all - (1 - risk_all) * w
    hi  <- hi_l[[i]]
    p_hi <- mean(hi)
    if (sum(hi) > 0) {
      risk_hi  <- .km_risk_at(tt[hi], ss[hi], t)
      nb_model <- risk_hi * p_hi - (1 - risk_hi) * p_hi * w
    } else { risk_hi <- NA_real_; nb_model <- 0 }
    reason <- if (gfail[i]) "group_events" else if (!pub[i]) "threshold_difference" else NA_character_
    if (!is.na(reason)) { nb_model <- NA_real_; risk_hi <- NA_real_; p_hi <- NA_real_ }
    nb_list[[i]] <- data.table(
      time_horizon=t, threshold=thr,
      nb_model=nb_model, nb_all=treat_all_nb, nb_none=0,
      km_risk_high_risk=risk_hi, km_risk_all=risk_all,
      # Raw n_high_risk is NOT published (Rule D: prefer dropping derivable counts);
      # the proportion is kept, rounded, and only on rows that pass Rules G and D.
      prop_high_risk=round(p_hi, 3),
      minimum_cell_count_pass=is.na(reason), suppression_reason=reason
    )
  }
  nb_dt <- rbindlist(nb_list)

  # Horizon-specific operating characteristics, all from KM at t.
  thr <- high_risk_threshold
  hi  <- pr >= thr
  p_hi <- mean(hi)
  if (sum(hi) == 0)
    cat(sprintf(paste0("  ⚠ No individual reaches the %.0f%% risk threshold at t=%.2f ",
                       "(max predicted risk %.4f); operating characteristics are NA.\n",
                       "    Lower --high_risk_threshold or use a longer horizon.\n"),
                100*thr, t, max(pr, na.rm=TRUE)))
  risk_hi <- if (sum(hi)  > 0) .km_risk_at(tt[hi],  ss[hi],  t) else NA_real_
  risk_lo <- if (sum(!hi) > 0) .km_risk_at(tt[!hi], ss[!hi], t) else NA_real_
  # Expected event / non-event mass, from KM rather than observed counts.
  tp <- risk_hi * p_hi
  fn <- risk_lo * (1 - p_hi)
  fp <- (1 - risk_hi) * p_hi
  tn <- (1 - risk_lo) * (1 - p_hi)
  sens <- if (is.finite(tp + fn) && (tp + fn) > 0) tp/(tp + fn) else NA_real_
  spec <- if (is.finite(tn + fp) && (tn + fp) > 0) tn/(tn + fp) else NA_real_
  ppv  <- if (is.finite(risk_hi)) risk_hi else NA_real_
  npv  <- if (is.finite(risk_lo)) 1 - risk_lo else NA_real_
  row  <- nb_dt[abs(threshold - thr) < 1e-9]
  # Disclosure Rules G + D for the operating-point row: same high/low-group gates,
  # and its counts must differ from EVERY published net_benefit row by 0 or >= T
  # (otherwise it would reveal a row that net_benefit blanked).
  cn <- .grp_counts(hi)
  m_reason <- if (.grp_fail(cn)) "group_events"
              else if (length(pub_counts) && any(vapply(pub_counts, function(pc)
                         any(is_small_count(abs(cn - pc), T_)), logical(1)))) "threshold_difference"
              else NA_character_
  m_ok <- is.na(m_reason)
  metrics <- data.table(
    time_horizon=t, threshold=thr,
    sensitivity=if (m_ok) sens else NA_real_, specificity=if (m_ok) spec else NA_real_,
    ppv=if (m_ok) ppv else NA_real_, npv=if (m_ok) npv else NA_real_,
    km_risk_high_risk=if (m_ok) risk_hi else NA_real_, km_risk_low_risk=if (m_ok) risk_lo else NA_real_,
    km_risk_all=risk_all,
    # Disclosure: a small (1..T-1) exclusion count is blanked.
    # Published only when it is 0 or exactly the clinical complete-case exclusion that stage 01
    # already publishes (N_core - N_clinical); any other value mixes in an unsupported subset
    # (e.g. a T1-status stratum without follow-up) that differencing would reveal.
    # ... and never when it is 1..T-1 or the excluded set fails its gate (stage 01 withholds a small
    # N_core - N_clinical too).
    n_excluded_unsupported=if (n_unusable == 0 || (u_ok && !is_small_count(n_unusable, min_cell_count) &&
                                                   is.finite(.n_clin_excl) && n_unusable == .n_clin_excl)) n_unusable else NA_integer_,
    estimator="KM-based survival decision curve (Vickers); apparent, same-sample",
    nb_model=if (m_ok && nrow(row)) row$nb_model else NA_real_,
    nb_all=if (nrow(row)) row$nb_all else NA_real_,
    prop_high_risk=if (m_ok) round(p_hi, 3) else NA_real_,
    minimum_cell_count_pass=m_ok, suppression_reason=m_reason
  )
  if (!u_ok) {
    est <- c("nb_model", "nb_all", "km_risk_high_risk", "km_risk_low_risk", "km_risk_all", "prop_high_risk",
             "sensitivity", "specificity", "ppv", "npv")
    .wh <- function(x) {
      x <- copy(x); for (cc in intersect(est, names(x))) x[, (cc) := NA_real_]
      x[, `:=`(minimum_cell_count_pass = FALSE, suppression_reason = "excluded_set")][]
    }
    nb_dt <- .wh(nb_dt); metrics <- .wh(metrics)
  }
  list(net_benefit=nb_dt, metrics=metrics, predicted_risk=pred_risk)
}

# ==============================================================================
# MAIN
# ==============================================================================
cat("==============================================================================\n")
cat("CUMULATIVE INCIDENCE ANALYSIS\n")
cat("==============================================================================\n\n")

all_results <- list()

# Discover keys from quantile_list or DT
keys <- names(quantile_list)
if (is.null(keys) || length(keys)==0) {
  cand_cols <- grep("PRS|Q[0-9]+|quantile|extreme|group", names(DT), value=TRUE, ignore.case=TRUE)
  keys <- unique(c("Q5","Q10","quantile_extreme_1","quantile_extreme_5", cand_cols))
}

for (q_name in keys) {
  cat("Analyzing key:", q_name, "\n")
  cat("----------------------------------------------------------------------\n")
  
  strata_col_raw <- resolve_strata_column(DT, quantile_list, q_name)
  if (is.na(strata_col_raw) || !strata_col_raw %in% names(DT)) {
    cat("  Error: No valid strata column found for key '", q_name, "'.\n\n", sep="")
    all_results[[q_name]] <- NULL
    next
  }
  cat("  Using strata column:", strata_col_raw, "\n")
  
  if (!is.factor(DT[[strata_col_raw]])) DT[[strata_col_raw]] <- factor(DT[[strata_col_raw]])
  strata_levels <- levels(DT[[strata_col_raw]])
  cat("  Strata levels:", paste(strata_levels, collapse=", "), "\n")
  
  # 1) Survival curves by stratum
  cat("  1. Calculating cumulative incidence curves...\n")
  surv_curves <- get_strata_survival(DT, strata_col_raw, timeCol, statusCol)
  if (nrow(surv_curves)==0) {
    cat("  Warning: no survival data for this key; skipping.\n\n")
    all_results[[q_name]] <- NULL
    next
  }
  # max_time is a DISPLAY bound (95th pct by default). It must NOT truncate the
  # curve used for estimation, or a valid horizon past the 95th percentile is
  # wrongly reported unsupported. Keep the full curve for every numeric
  # calculation and the (private) dense export; truncate only for plotting.
  surv_curves[, `:=`(
    ci = 1 - surv,
    ci_lower = 1 - surv_upper,
    ci_upper = 1 - surv_lower
  )]
  surv_curves_plot <- surv_curves[time <= opt$max_time]
  
  # 2) Absolute risks at target times (pre-filtered times from 01*R)
  cat("  2. Estimating absolute risks at target times...\n")
  strata_counts <- .strata_counts(DT, strata_col_raw, timeCol, statusCol)
  absolute_risks <- calculate_absolute_risks(surv_curves, time_points, min_cell_count = opt$min_cell_count,
                                             counts = strata_counts)
  
  if (nrow(absolute_risks)>0) {
    cat("    Absolute risk ranges:\n")
    for (tp in time_points) {
      rr <- absolute_risks[time==tp]
      if (nrow(rr)>0 && any(is.finite(rr$ci))) {
        r <- range(rr$ci*100, na.rm=TRUE)
        cat(sprintf("      %g years: %.1f%% - %.1f%%\n", tp, r[1], r[2]))
      }
    }
  }
  
  # 3) Risk differences vs reference
  ref_label <- opt$reference_quantile
  if (!ref_label %in% strata_levels) {
    cat("  Note: reference label '", ref_label, "' not present; using '", strata_levels[1], "'.\n", sep="")
    ref_label <- strata_levels[1]
  }
  cat("  Reference stratum:", ref_label, "\n")
  risk_differences <- calculate_risk_differences(absolute_risks, ref_label)
  
  # 4) NNS
  cat("  3. Calculating number needed to screen (NNS)...\n")
  # NNS is a clinical-utility output: computed only when opted in. Inverting a
  # between-quantile risk difference is not a number needed to screen unless a
  # screening action, comparator and causal effect are defined.
  nns <- if (isTRUE(opt$enable_clinical_utility)) calculate_nns(risk_differences) else data.table()
  
  # 5) Plots (optional)
  if (opt$generate_plots) {
    cat("  4. Generating cumulative incidence plots...\n")
    # Disclosure Rule F: plot only strata passing Rule G at the plotted end time,
    # and truncate at the last time every plotted stratum has n_risk >= T.
    # Dropping a stratum can extend the end time, so iterate to a fixed point.
    T_ <- opt$min_cell_count
    plot_strata <- strata_counts$levels[!is_small_count(strata_counts$N, T_) & strata_counts$N > 0]
    plot_strata <- intersect(plot_strata, unique(surv_curves$stratum))
    t_end <- NA_real_
    repeat {
      if (!length(plot_strata)) break
      t_end <- min(opt$max_time, vapply(plot_strata, function(s) {
        x <- surv_curves[stratum == s & n_risk >= T_]; if (nrow(x)) max(x$time) else -Inf }, numeric(1)))
      fails <- vapply(plot_strata, function(s) {
        if (!is.finite(t_end)) return(TRUE)
        !is.na(.group_gate_reason(strata_counts$N[[s]],
                                  max(.curve_events_by(surv_curves[stratum == s], t_end),
                                      strata_counts$D_at(s, t_end)), T_)) }, logical(1))
      if (!any(fails)) break
      plot_strata <- plot_strata[!fails]
    }
    n_drop_plot <- length(setdiff(strata_levels, plot_strata))
    if (n_drop_plot > 0) cat(sprintf("    Rule F: %d stratum/strata omitted from the plot (fail Rule G at the plotted end time).\n", n_drop_plot))
    surv_curves_plot <- if (length(plot_strata) && is.finite(t_end))
      surv_curves[stratum %in% plot_strata & time <= t_end] else surv_curves[0]
  }
  if (opt$generate_plots && nrow(surv_curves_plot) == 0) {
    cat("    Rule F: no stratum passes the disclosure gates; cumulative incidence plot not written.\n")
  } else if (opt$generate_plots) {
    p_ci <- ggplot(surv_curves_plot, aes(x=time, y=ci, color=stratum, fill=stratum)) +
      geom_line(linewidth=1) +
      geom_ribbon(aes(ymin=ci_lower, ymax=ci_upper), alpha=0.2, color=NA) +
      scale_y_continuous(labels=scales::percent_format(accuracy=1), limits=c(0,1)) +
      scale_x_continuous(breaks=seq(0, max(surv_curves_plot$time, na.rm=TRUE), by=5)) +
      labs(title=paste0("Cumulative risk (1-KM) by ", q_name),
           x="Time (years)", y="Cumulative risk (1-KM)",
           color="Stratum", fill="Stratum") +
      theme_bw(base_size=12) +
      theme(legend.position="right", panel.grid.minor=element_blank(),
            plot.title=element_text(hjust=0.5, face="bold"))
    out_ci <- file.path(opt$outdir, paste0(prefix, "cumulative_incidence_", q_name, ".png"))
    save_plot_cairo(p_ci, out_ci, width=opt$figure_width, height=opt$figure_height, dpi=opt$dpi, formats=trimws(strsplit(opt$plot_formats, ",")[[1]]))
    cat("    ✓ Saved:", basename(out_ci), "\n")
  } else {
    cat("  4. Skipping plots (--generate_plots not set)\n")
  }
  
  # 6) Risk table (wide)
  cat("  5. Building risk table...\n")
  risk_table <- dcast(absolute_risks, stratum ~ time, value.var="ci")
  risk_table[, N := as.integer(strata_counts$N[as.character(stratum)])]
  # Disclosure: risk cells come from absolute_risks, which already applies Rules
  # G/P (so N + risk cannot yield a small event count). N of percentile groups is
  # public by design, but if ANY stratum has N in 1..T-1, Rule P blanks the N of
  # every stratum in this scheme (else it is recoverable from the cohort total).
  small_any <- any(is_small_count(risk_table$N, opt$min_cell_count))
  ar_pass <- absolute_risks[, .(p = all(minimum_cell_count_pass)), by = stratum]
  risk_table[, minimum_cell_count_pass := !small_any & ar_pass$p[match(as.character(stratum), ar_pass$stratum)] %in% TRUE]
  if (small_any) risk_table[, N := NA_integer_]
  setcolorder(risk_table, c("stratum","N","minimum_cell_count_pass",
                            setdiff(names(risk_table), c("stratum","N","minimum_cell_count_pass"))))
  for (col in names(risk_table)) if (!col %in% c("stratum","N","minimum_cell_count_pass"))
    risk_table[[col]] <- ifelse(is.na(risk_table[[col]]), NA_character_, sprintf("%.1f%%", 100*risk_table[[col]]))
  
  # Store
  all_results[[q_name]] <- list(
    surv_curves = surv_curves,
    absolute_risks = absolute_risks,
    risk_differences = risk_differences,
    nns = nns,
    risk_table = risk_table,
    strata_col = strata_col_raw,
    strata_levels = strata_levels,
    strata_counts = strata_counts,
    reference = ref_label
  )
  cat("\n")
}

# ==============================================================================
# STRATUM COMPARISON (log-rank on 1-KM curves; NOT Gray's test — single event type)
# ==============================================================================
cat("==============================================================================\n")
cat("STRATUM COMPARISON (log-rank on 1-KM curves)\n")
cat("==============================================================================\n\n")

gray_results <- list()
for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  strata_col_raw <- all_results[[q_name]]$strata_col
  cat("Testing", q_name, "...\n")
  Dclean <- sanitize_surv_data(DT, strata_col=strata_col_raw, time_col=timeCol, status_col=statusCol)
  gt <- perform_logrank_test(Dclean, strata_col="STRATA", time_col="TIME", status_col="PHENO")
  if (!is.null(gt)) {
    cat("  Overall p-value:", if (!is.null(gt$pvalue_overall)) format.pval(gt$pvalue_overall) else "NA", "\n\n")
    gray_results[[q_name]] <- gt
  } else {
    cat("  Gray's test not available.\n\n")
  }
}

# ==============================================================================
# BOOTSTRAP CIs FOR RISK DIFFERENCES
# ==============================================================================
cat("==============================================================================\n")
cat("BOOTSTRAP CONFIDENCE INTERVALS\n")
cat("==============================================================================\n\n")

# OFF BY DEFAULT. This resamples survfit for every
# (PRS role x quantile scheme x non-reference group x horizon) combination at
# n_bootstrap iterations — hundreds of thousands of survfit() calls per trajectory
# — and it ran regardless of --enable_clinical_utility. The risk-difference POINT
# estimates and their KM-derived bounds are always produced; only the resampling
# CIs are gated. Enable with --bootstrap_risk_differences.
bootstrap_ci_results <- list()
bootstrap_ci_dt <- data.table()
if (isTRUE(opt$bootstrap_risk_differences) && opt$n_bootstrap > 0) {
cat("Computing bootstrap CIs for risk differences (", opt$n_bootstrap, " iterations)...\n\n", sep="")

for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  strata_col_raw <- all_results[[q_name]]$strata_col
  ref_label      <- all_results[[q_name]]$reference
  
  Dclean <- sanitize_surv_data(DT, strata_col=strata_col_raw, time_col=timeCol, status_col=statusCol)
  lv <- levels(Dclean$STRATA)
  if (!ref_label %in% lv) {
    cat("  Skipping", q_name, "- reference label not present in cleaned data.\n")
    next
  }
  
  abs_r <- all_results[[q_name]]$absolute_risks
  .pub <- function(s, t) isTRUE(abs_r[stratum == s & time == t]$minimum_cell_count_pass[1])
  for (st in lv) {
    if (st == ref_label) next
    for (tp in time_points) {
      # Disclosure Rules G/P: no bootstrap row for a stratum/horizon (or reference)
      # whose absolute risk is suppressed -- the row is dropped, matching risk_differences.
      if (!.pub(st, tp) || !.pub(ref_label, tp)) next
      cat(sprintf("  Bootstrapping %s : %s vs %s @ %g years...\r", q_name, st, ref_label, tp))
      br <- boot(
        data = Dclean[, .(STRATA, TIME, PHENO)],
        statistic = function(dat, ind) bootstrap_risk_difference_safe(
          data = dat, indices = ind, time_point = tp,
          stratum_high = st, stratum_ref = ref_label,
          time_col = "TIME", status_col = "PHENO", strata_col = "STRATA"
        ),
        R = opt$n_bootstrap
      )
      tvals <- br$t[is.finite(br$t)]
      if (length(tvals) < max(50, 0.2*opt$n_bootstrap)) {
        ci_low <- NA_real_; ci_up <- NA_real_; est <- mean(tvals)
      } else {
        est <- mean(tvals)
        ci  <- tryCatch(boot.ci(br, type="perc"), error=function(e) NULL)
        if (!is.null(ci) && !is.null(ci$percent)) {
          ci_low <- ci$percent[4]; ci_up <- ci$percent[5]
        } else { ci_low <- NA_real_; ci_up <- NA_real_ }
      }
      bootstrap_ci_results[[length(bootstrap_ci_results)+1]] <- data.table(
        quantile_type = q_name, stratum = st, time = tp,
        risk_diff = est, ci_lower = ci_low, ci_upper = ci_up,
        n_boot = length(tvals)
      )
    }
  }
}
cat("\n")
bootstrap_ci_dt <- if (length(bootstrap_ci_results)>0) rbindlist(bootstrap_ci_results, fill=TRUE) else data.table()
cat("✓ Bootstrap confidence intervals computed\n\n")
} else {
  cat("Skipping risk-difference bootstrap (default). Use --bootstrap_risk_differences to enable.\n\n")
}

# ==============================================================================
# RAP
# ==============================================================================
cat("==============================================================================\n")
cat("RISK ADVANCEMENT PERIOD (RAP)\n")
cat("==============================================================================\n\n")

rap_results <- list()
for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  surv_curves <- all_results[[q_name]]$surv_curves
  # Highest stratum by level order (lexical sort() picked "Q9" over "Q10").
  lv <- intersect(.ordered_levels(all_results[[q_name]]$strata_levels), unique(surv_curves$stratum))
  if (length(lv) < 2) next
  high <- lv[length(lv)]
  ref  <- all_results[[q_name]]$reference
  # Disclosure Rule G (group N and TOTAL events) for both groups, with Rule P over
  # the scheme; calculate_rap() also restricts to times with n_risk >= T in both.
  cnt <- all_results[[q_name]]$strata_counts
  g_reason <- vapply(cnt$levels, function(s) .group_gate_reason(cnt$N[[s]], cnt$D_at(s, Inf), opt$min_cell_count), character(1))
  rap_reason <- if (!is.na(g_reason[[high]])) g_reason[[high]] else if (!is.na(g_reason[[ref]])) g_reason[[ref]]
                else if (any(!is.na(g_reason))) "partition" else NA_character_
  for (rl in rap_thresholds) {
    rap <- calculate_rap(surv_curves, stratum_high=high, stratum_ref=ref, risk_level=rl,
                         min_cell_count=opt$min_cell_count)
    if (!is.na(rap_reason)) rap[, `:=`(time_high = NA_real_, time_ref = NA_real_, rap_years = NA_real_)]
    rap[, `:=`(minimum_cell_count_pass = is.na(rap_reason), suppression_reason = rap_reason)]
    rap[, quantile_type := q_name]
    rap_results[[length(rap_results)+1]] <- rap
    if (!is.na(rap$rap_years)) {
      cat(sprintf("  %s @ %.0f%%: RAP = %.1f years (high vs %s)\n",
                  q_name, rl*100, rap$rap_years, ref))
    }
  }
}
rap_dt <- if (length(rap_results)>0) rbindlist(rap_results, fill=TRUE) else data.table()
cat("\n✓ Risk advancement period calculated\n\n")

# ==============================================================================
# PAF
# ==============================================================================
cat("==============================================================================\n")
cat("POPULATION ATTRIBUTABLE FRACTION (PAF)\n")
cat("==============================================================================\n\n")

paf_results <- list()
# Population attributable fraction is clinical-utility only: it presumes an
# intervention that removes the excess risk, which this pipeline does not define.
if (isTRUE(opt$enable_clinical_utility)) for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  abs_r <- all_results[[q_name]]$absolute_risks
  ref   <- all_results[[q_name]]$reference
  paf   <- calculate_paf(abs_r, ref, scheme_design_shares(quantile_list[[q_name]], unique(abs_r$stratum)))
  paf[, quantile_type := q_name]
  paf_results[[length(paf_results)+1]] <- paf
}
paf_dt <- if (length(paf_results)>0) rbindlist(paf_results, fill=TRUE) else data.table()
if (nrow(paf_dt)>0) {
  cat("  Example PAF at last time:\n")
  lastt <- max(paf_dt$time)
  ex <- paf_dt[time==lastt][1]
  if (nrow(ex)) cat(sprintf("  %g years: PAF = %.1f%% (Pop %.1f%%, Ref %.1f%%)\n",
                            lastt, ex$paf*100, ex$pop_risk*100, ex$ref_risk*100))
}
cat("\n✓ Population attributable fraction calculated\n\n")

# ==============================================================================
# MEDIAN TIME TO EVENT
# ==============================================================================
cat("==============================================================================\n")
cat("MEDIAN TIME TO EVENT\n")
cat("==============================================================================\n\n")

median_results <- list()
for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  sc <- all_results[[q_name]]$strata_col
  med <- calculate_median_times(DT, sc, timeCol, statusCol, min_cell_count = opt$min_cell_count)
  med[, quantile_type := q_name]
  median_results[[length(median_results)+1]] <- med
}
median_dt <- if (length(median_results)>0) rbindlist(median_results, fill=TRUE) else data.table()
cat("✓ Median time to event calculated\n\n")

# ==============================================================================
# RISK PER SD OF PRS - REMOVED
# ==============================================================================
# The former risk_per_sd output merged a GROUP-level KM risk onto individuals and
# regressed it on individual PRS (lm(ci ~ PRS)). That is pseudo-replication: every
# member of a quantile shares one outcome value, so the SE and p-value were
# meaningless, and it always used PRS_std (the ONSET score) even when the strata
# came from another PRS role. The correctly estimated per-SD effect is the
# continuous-PRS Cox coefficient, already reported in *_all_coefficients.csv.


# ==============================================================================
# DECISION CURVES
# ==============================================================================
cat("==============================================================================\n")
cat("CLINICAL UTILITY ANALYSIS (Decision Curves)\n")
cat("==============================================================================\n\n")

# Model selection. Previously hardcoded to "minimal", which contains only the
# PRIMARY PRS (the onset score as the driver supplies it) — so the decision
# curves described M1, not the manuscript's M5/M2 comparison.
.resolve_risk_model <- function(want) {
  mm <- results$metadata$model_map
  # Case-insensitive match against the fitted-list names. The model_map labels the
  # covariate-only model "Base", but stage 01 keys the fitted list lowercase "base"
  # (03/04/05 alias this too); without the fold, --risk_model=M0 / Base would stop().
  .ci_name <- function(x) {
    hit <- names(fitted_models)[tolower(names(fitted_models)) == tolower(x)]
    if (length(hit)) hit[1] else NA_character_
  }
  if (!is.null(want) && nzchar(want)) {
    if (want %in% names(fitted_models)) return(want)
    ci <- .ci_name(want); if (!is.na(ci)) return(ci)   # e.g. want="Base" -> "base"
    if (!is.null(mm)) {
      # core ladder first: with clinical covariates the Clinical_* model carries the same id
      hit <- as.data.table(mm)[model_id == want][order(if ("ladder" %in% names(mm)) ladder != "core" else 0L), model]
      if (length(hit)) {
        if (hit[1] %in% names(fitted_models)) return(as.character(hit[1]))
        ci <- .ci_name(hit[1]); if (!is.na(ci)) return(ci)  # e.g. M0 -> "Base" -> "base"
      }
    }
    stop("--risk_model '", want, "' not found. Available: ",
         paste(names(fitted_models), collapse = ", "))
  }
  # Default: manuscript M5 (outcome + progression) if present, else legacy behaviour.
  if (!is.null(mm)) {
    hit <- as.data.table(mm)[model_id == "M5"][order(if ("ladder" %in% names(mm)) ladder != "core" else 0L), model]
    if (length(hit) && hit[1] %in% names(fitted_models)) return(as.character(hit[1]))
  }
  if ("minimal" %in% names(fitted_models)) "minimal" else names(fitted_models)[1]
}
minimal_model_name <- .resolve_risk_model(opt$risk_model)
fit <- fitted_models[[minimal_model_name]]
cat("Risk model for decision curves / predicted risk:", minimal_model_name, "\n\n")

# Per-stratum baseline support at each evaluated horizon. Beyond the last observed
# baseline event time the conditional survival ratio collapses to 1, which would
# report an UNSUPPORTED horizon as exactly zero risk; the helper now returns NA
# there, and this table says which strata/horizons are affected. In a stratified
# prospective model one T1_STATUS stratum can be unsupported while the pooled
# sample looks fine, so support is reported per stratum.
hs_all <- tryCatch({
  rbindlist(lapply(time_points, function(tp) {
    h <- horizon_support(fit, DT, tp)
    h$horizon <- tp
    h$model   <- minimal_model_name
    h
  }), fill = TRUE)
}, error = function(e) { cat("  Note: horizon support unavailable:", conditionMessage(e), "\n"); NULL })
if (!is.null(hs_all) && nrow(hs_all)) {
  # Disclosure: per-stratum support counts can be small in a thin stratum.
  suppress_small_cells(hs_all,
                       count_cols = intersect(c("n","n_at_risk_at_end","n_events_by_end"), names(hs_all)),
                       threshold = opt$min_cell_count,
                       estimate_cols = intersect(c("censoring_survival"), names(hs_all)))
  fwrite(hs_all, file.path(opt$outdir, paste0(prefix, "horizon_support.csv")))
  cat("✓ Saved horizon_support.csv\n")
  bad <- hs_all[supported == FALSE]
  if (nrow(bad))
    cat("  ⚠ Unsupported horizon/stratum combinations (risks are NA, not 0):\n",
        paste0("      ", bad$stratum, " @ ", bad$horizon, "y\n", collapse = ""), sep = "")
  cat("\n")
}

# Decision curves are clinical-utility only. horizon_support above stays
# unconditional: it is a QC diagnostic for the descriptive risks, not a utility metric.
nb_thr <- suppressWarnings(as.numeric(trimws(unlist(strsplit(opt$nb_thresholds, ",")))))
nb_thr <- sort(unique(round(nb_thr[is.finite(nb_thr) & nb_thr > 0 & nb_thr < 1], 2)))
clinical_utility <- NULL
# Predicted risks per model id and horizon, kept for the paired net-benefit differences below.
nb_pred <- list()
.split_ids <- function(s) { x <- trimws(unlist(strsplit(if (is.null(s)) "" else s, "[,:]"))); x[nzchar(x)] }
.model_id_of <- function(nm) {
  mm <- results$metadata$model_map
  if (!is.null(mm)) { hit <- as.data.table(mm)[tolower(model) == tolower(nm), model_id]; if (length(hit)) return(as.character(hit[1])) }
  nm
}
if (isTRUE(opt$enable_clinical_utility)) {
  # One decision curve per model on the same people: the risk model, --utility_models and the
  # members of --nb_pairs. A single model against treat-all / treat-none cannot show whether a
  # score adds net benefit; the M5 - M2 difference (delta_net_benefit.csv) does.
  want_ids <- unique(c(if (!is.null(opt$risk_model) && nzchar(opt$risk_model)) opt$risk_model else .model_id_of(minimal_model_name),
                       .split_ids(opt$utility_models), .split_ids(opt$nb_pairs)))
  util_models <- character(0)   # names: model id as requested; values: fitted-list name
  for (id in want_ids) {
    nm <- tryCatch(.resolve_risk_model(id), error = function(e) NA_character_)
    if (is.na(nm)) { cat("  Note: decision-curve model", id, "is not fitted in this run; skipped.\n"); next }
    # label by manuscript id, so "--risk_model Outcome_Progression" and "M5" are one curve labelled M5
    if (!nm %in% util_models) util_models[.model_id_of(nm)] <- nm
  }
  dc_times <- if (opt$decision_curves_all_times) time_points else time_points[length(time_points)]
  # Without --decision_curves_all_times the LONGEST horizon is used, not the shortest: at the
  # shortest horizon predicted risks sit below any clinically plausible threshold.
  cat("Decision-curve models:", paste(sprintf("%s (%s)", names(util_models), util_models), collapse=", "), "\n")
  cat("Decision-curve horizons:", paste(dc_times, collapse=", "),
      if (!opt$decision_curves_all_times) "(longest only; use --decision_curves_all_times for all)" else "", "\n\n")
  nb_all <- list(); met_all <- list()
  for (id in names(util_models)) for (tp in dc_times) {
    dc <- calculate_decision_curve(DT, tp, fitted_models[[util_models[[id]]]], status_col=statusCol,
                                   high_risk_threshold=opt$high_risk_threshold, min_cell_count=opt$min_cell_count,
                                   other_t=if (opt$decision_curves_all_times) time_points else numeric(0),
                                   key_thresholds=nb_thr)
    if (is.null(dc)) next
    tag <- data.table(model_id = id, model = util_models[[id]])
    nb_all[[length(nb_all)+1]]   <- cbind(tag, dc$net_benefit)
    met_all[[length(met_all)+1]] <- cbind(tag, dc$metrics)
    if (is.null(nb_pred[[id]])) nb_pred[[id]] <- list()
    nb_pred[[id]][[as.character(tp)]] <- dc$predicted_risk
  }
  nb_tab <- rbindlist(nb_all, fill=TRUE); met_tab <- rbindlist(met_all, fill=TRUE)
  # Disclosure (Rule D across horizons and models): a person's predicted risk rises with the horizon,
  # so a model's high-risk group at (t1, p) is usually nested in its group at (t2, p') - exactly when
  # the model has no strata - and each published row gives its group size exactly
  # (nb_model, km_risk_high_risk and the usable N). All published rows are one family: a row is kept only if, against every kept row of another horizon whose
  # group contains or is contained in its own, the band between them has 0 or >= T people, and
  # 0 or >= T events and non-events by either horizon (groups of other models included). Key thresholds are admitted first, those at
  # --nb_priority_times (default 10 then 5 years) before the other horizons.
  # Dropping rows never breaks the within-horizon chain (neighbours then differ by sums of steps).
  if (nrow(nb_tab)) {
    T_ <- opt$min_cell_count
    tt_all <- DT[[timeCol]]; ev_all <- !is.na(DT[[statusCol]]) & DT[[statusCol]] != 0
    .wh_rows <- function(sel, why) {
      nb_tab[sel, `:=`(nb_model = NA_real_, km_risk_high_risk = NA_real_, prop_high_risk = NA_real_,
                       minimum_cell_count_pass = FALSE, suppression_reason = why)]
    }
    # Rule E across horizons and models: each row's exact high-risk proportion has the usable N as
    # its denominator, so two usable sets (people with a prediction) that differ by 1..T-1 people,
    # events or non-events would reveal that difference. Such (model, horizon) curves are withheld.
    ukeys <- unique(nb_tab[, .(model_id, time_horizon)])
    umask <- lapply(seq_len(nrow(ukeys)), function(i) is.finite(nb_pred[[ukeys$model_id[i]]][[as.character(ukeys$time_horizon[i])]]))
    ubad <- usable_sets_conflict(umask, ukeys$time_horizon, tt_all, ev_all, T_)
    if (any(ubad)) {
      bk <- paste(ukeys$model_id, ukeys$time_horizon)[ubad]
      # as the within-curve Rule E: the whole-sample columns go too (km_risk_all x n_usable = events)
      sel <- paste(nb_tab$model_id, nb_tab$time_horizon) %in% bk
      .wh_rows(sel & nb_tab$minimum_cell_count_pass, "excluded_set")
      nb_tab[sel, c("nb_all", "km_risk_all") := NA_real_]
      ms <- paste(met_tab$model_id, met_tab$time_horizon) %in% bk
      if (any(ms)) {
        for (cc in intersect(c("sensitivity", "specificity", "ppv", "npv", "km_risk_high_risk", "km_risk_low_risk",
                               "km_risk_all", "nb_model", "nb_all", "prop_high_risk"), names(met_tab))) met_tab[ms, (cc) := NA_real_]
        met_tab[ms, `:=`(minimum_cell_count_pass = FALSE, suppression_reason = "excluded_set")]
      }
    }
    # One family over ALL models and horizons: high-risk groups of different models are often
    # nested too (e.g. M5 and M5a, or M2 inside M5). Pairs of the same model and horizon are covered
    # by the within-horizon chain; every other pair with containment is checked here.
    prio <- suppressWarnings(as.numeric(trimws(unlist(strsplit(opt$nb_priority_times, ",")))))
    mord <- unique(nb_tab$model_id)
    cand <- nb_tab[minimum_cell_count_pass == TRUE & is.finite(nb_model),
                   .(model_id, time_horizon, threshold, key = round(threshold, 2) %in% round(c(nb_thr, opt$high_risk_threshold), 2))]
    cand[, rank := match(time_horizon, prio)][is.na(rank), rank := length(prio) + 1L]
    cand <- cand[order(-key, rank, match(model_id, mord), time_horizon, threshold)]
    # Each group {pr >= p} is the top k of its curve's ranking (decreasing risk, no prediction last),
    # so A (top kA of ranking a) is inside B (top kB of ranking b) exactly when the largest b-rank
    # among A is <= kB: cummax along ranking a gives that for every kA at once. Band events come
    # from cumulative event counts along each ranking. Every comparison is then O(1).
    ck <- paste(cand$model_id, cand$time_horizon); keys <- unique(ck)
    ord <- lapply(keys, function(kk) { x <- strsplit(kk, " ")[[1]]; pr <- nb_pred[[x[1]]][[x[2]]]
                                       order(-ifelse(is.finite(pr), pr, -Inf)) })
    names(ord) <- keys
    rk <- lapply(ord, function(o) { r <- integer(length(o)); r[o] <- seq_along(o); r })
    hs <- sort(unique(cand$time_horizon))
    cev <- lapply(ord, function(o) lapply(hs, function(h) c(0L, cumsum((ev_all & tt_all <= h)[o]))))
    kA_of <- function(i) { x <- nb_pred[[cand$model_id[i]]][[as.character(cand$time_horizon[i])]]
                           sum(is.finite(x) & x >= cand$threshold[i]) }
    cand[, k := vapply(seq_len(.N), kA_of, numeric(1))]
    cm <- list()   # cm[[a]][[b]] = c(0, cummax of b-rank along ranking a)
    .cm <- function(a, b) {
      if (is.null(cm[[a]][[b]])) { if (is.null(cm[[a]])) cm[[a]] <<- list(); cm[[a]][[b]] <<- c(0L, cummax(rk[[b]][ord[[a]]])) }
      cm[[a]][[b]]
    }
    kept <- list(); drop <- logical(nrow(cand))
    for (i in seq_len(nrow(cand))) {
      a <- ck[i]; kA <- cand$k[i]; ha <- match(cand$time_horizon[i], hs)
      bad <- FALSE
      for (kp in kept) {
        b <- kp$key; kB <- kp$k
        if (b == a) next          # same model and horizon: the within-horizon chain covers it
        if (kA == 0 || kB == 0) next   # an empty group reveals nothing
        if (kA <= kB && .cm(a, b)[kA + 1L] <= kB) {        # A inside B
          sm <- a; ks <- kA; bg <- b; kb <- kB
        } else if (kB <= kA && .cm(b, a)[kB + 1L] <= kA) { # B inside A
          sm <- b; ks <- kB; bg <- a; kb <- kA
        } else next
        hb <- kp$hi
        nb_ <- kb - ks
        e1 <- cev[[bg]][[ha]][kb + 1L] - cev[[sm]][[ha]][ks + 1L]
        e2 <- cev[[bg]][[hb]][kb + 1L] - cev[[sm]][[hb]][ks + 1L]
        if (any(is_small_count(c(nb_, e1, e2, nb_ - e1, nb_ - e2), T_))) { bad <- TRUE; break }
      }
      if (bad) drop[i] <- TRUE else kept[[length(kept) + 1L]] <- list(key = a, k = kA, hi = ha)
    }
    if (any(drop)) {
      dd <- cand[drop]
      .wh_rows(paste(nb_tab$model_id, nb_tab$time_horizon, round(nb_tab$threshold, 2)) %in%
                 paste(dd$model_id, dd$time_horizon, round(dd$threshold, 2)), "horizon_difference")
      for (id in unique(dd$model_id))
        cat(sprintf("  %s: %d decision-curve row(s) withheld (nested groups across horizons/models: horizon_difference)\n",
                    id, sum(dd$model_id == id)))
    }
    # The operating-point row describes the same group as the net_benefit row at that threshold:
    # it is kept only where that row is still published.
    ok_rows <- nb_tab[minimum_cell_count_pass == TRUE & round(threshold, 2) == round(opt$high_risk_threshold, 2),
                      paste(model_id, time_horizon)]
    mb <- met_tab$minimum_cell_count_pass & !paste(met_tab$model_id, met_tab$time_horizon) %in% ok_rows
    if (any(mb)) {
      for (cc in intersect(c("sensitivity", "specificity", "ppv", "npv", "km_risk_high_risk", "km_risk_low_risk",
                             "nb_model", "prop_high_risk"), names(met_tab))) met_tab[mb, (cc) := NA_real_]
      met_tab[mb, `:=`(minimum_cell_count_pass = FALSE, suppression_reason = "net_benefit_row_withheld")]
    }
  }
  clinical_utility <- list(net_benefit = nb_tab, metrics_at_threshold = met_tab, time_points = dc_times)
  if (opt$generate_plots && nrow(clinical_utility$net_benefit)) {
    for (tp in dc_times) {
      tp_data <- clinical_utility$net_benefit[time_horizon == tp]
      ref <- tp_data[model_id == tp_data$model_id[1]]
      # Disclosure Rule F: each model curve shows only published (Rule G/D) thresholds.
      p <- ggplot(mapping = aes(x = threshold)) +
        geom_line(data = tp_data[minimum_cell_count_pass == TRUE], aes(y = nb_model, color = model_id), linewidth = 1) +
        geom_line(data = ref, aes(y = nb_all,  color = "Treat all"),  linewidth = 1, linetype = "dashed") +
        geom_line(data = ref, aes(y = nb_none, color = "Treat none"), linewidth = 1, linetype = "dotted") +
        scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
        labs(title = paste0("Decision Curve (", tp, "-year)"), x = "Risk Threshold", y = "Net Benefit", color = "Strategy") +
        theme_bw(base_size = 12) + theme(legend.position = "right", panel.grid.minor = element_blank(),
                                         plot.title = element_text(hjust = 0.5, face = "bold"))
      f <- file.path(opt$outdir, paste0(prefix, if (opt$decision_curves_all_times) paste0("decision_curve_", tp, "yr.png") else "decision_curve.png"))
      save_plot_cairo(p, f, width=opt$figure_width, height=opt$figure_height*0.75, dpi=opt$dpi, formats=trimws(strsplit(opt$plot_formats, ",")[[1]]))
      cat("  ✓", basename(f), "\n")
    }
  }
}  # end enable_clinical_utility (decision curves)

# ==============================================================================
# LIFETIME RISK
# ==============================================================================
cat("==============================================================================\n")
cat("LIFETIME RISK ESTIMATION\n")
cat("==============================================================================\n\n")

lifetime_results <- list()
# Maximum observed cumulative risk (NOT lifetime risk) - clinical-utility only.
if (isTRUE(opt$enable_clinical_utility)) for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  sc <- all_results[[q_name]]$surv_curves
  cnt <- all_results[[q_name]]$strata_counts
  # Disclosure: only times where the stratum still has n_risk >= T; Rule G at
  # that time (N, D_g(t), N - D_g(t)); Rule P blanks the whole scheme on any failure.
  lr <- sc[n_risk >= opt$min_cell_count,
           .(max_observed_cumulative_risk = max(ci, na.rm=TRUE), max_time = max(time, na.rm=TRUE)), by=stratum]
  lr <- merge(data.table(stratum = cnt$levels), lr, by = "stratum", all.x = TRUE, sort = FALSE)
  lr[, suppression_reason := vapply(seq_len(.N), function(i) {
    s <- stratum[i]; tm <- max_time[i]
    r <- .group_gate_reason(cnt$N[[s]], if (is.finite(tm)) cnt$D_at(s, tm) else 0, opt$min_cell_count)
    if (is.na(r) && !is.finite(tm) && cnt$N[[s]] > 0) r <- "n_risk"
    r }, character(1))]
  if (any(!is.na(lr$suppression_reason))) lr[is.na(suppression_reason), suppression_reason := "partition"]
  lr[, minimum_cell_count_pass := is.na(suppression_reason)]
  lr[minimum_cell_count_pass == FALSE, `:=`(max_observed_cumulative_risk = NA_real_, max_time = NA_real_)]
  lr[, quantile := q_name]
  lifetime_results[[q_name]] <- lr
  print(lr[, .(stratum, minimum_cell_count_pass, max_observed_cumulative_risk=sprintf("%.1f%%", max_observed_cumulative_risk*100),
               max_time=sprintf("%.1f years", max_time))])
  cat("\n")
}
lifetime_dt <- rbindlist(lifetime_results, fill=TRUE)

# ==============================================================================
# DISCLOSURE ACROSS HORIZONS AND NESTED SCHEMES (same gate as stage 02)
# ==============================================================================
# scheme_horizon_gate (prs_risk_utils.R): a scheme is published at a horizon only if every
# interval since its previous published horizon, for every group and every band between
# nested groups on the same score, has 0 or >= T events, censorings and risk-set exits.
# Otherwise risk(h) - risk(h0), or n_risk(h0) - n_risk(h), times the group N would recover
# a small count. Totals (comparison tests) use horizon Inf; data-determined times (median,
# RAP, max observed risk) are checked against the published horizons of their scheme.
.schemes_pub <- names(all_results)[!vapply(all_results, is.null, logical(1))]
# The gate is built from the same selected scheme list as stage 02 (select_role_quantiles with the
# same --score_role / --role_quantiles), so the two stages take identical decisions.
scheme_gate <- load_or_build_gate(file.path(opt$outdir, paste0(prefix, "scheme_horizon_gate.csv")), DT, names(quantile_list),
                                  metadata, time_points, opt$min_cell_count, timeCol, statusCol)
if (!is.null(scheme_gate)) {
  .member <- function(q, s) { v <- DT[[paste0("PRS_", q)]]; !is.na(v) & as.character(v) == as.character(s) }
  .tp_ok <- function(q, s, tt) time_point_ok(DT[[timeCol]], DT[[statusCol]], .member(q, s), tt, scheme_gate, q, opt$min_cell_count)
  for (q_name in .schemes_pub) {
    r <- all_results[[q_name]]
    r$absolute_risks <- apply_scheme_gate(r$absolute_risks, scheme_gate, q_name, r$absolute_risks$time,
                                          c("ci", "ci_lower", "ci_upper", "n_risk"))
    r$risk_differences <- apply_scheme_gate(r$risk_differences, scheme_gate, q_name, r$risk_differences$time,
                                            c("ci", "ci_lower", "ci_upper", "n_risk", "ref_ci", "ref_ci_lower", "ref_ci_upper",
                                              "risk_diff", "risk_diff_marginal_lower", "risk_diff_marginal_upper"))
    if (!is.null(r$nns) && nrow(r$nns))
      r$nns <- apply_scheme_gate(r$nns, scheme_gate, q_name, r$nns$time, c("risk_diff", "nns", "nns_lower", "nns_upper"))
    if (!is.null(r$risk_table) && nrow(r$risk_table)) {
      r$risk_table <- apply_scheme_gate_wide(r$risk_table, scheme_gate, q_name)
      if (!any(scheme_gate[scheme == q_name, pass]) && "N" %in% names(r$risk_table)) r$risk_table[, N := NA_integer_]
    }
    all_results[[q_name]] <- r
    if (!is.null(gray_results[[q_name]]))
      gray_results[[q_name]]$tests <- apply_scheme_gate(gray_results[[q_name]]$tests, scheme_gate, q_name, Inf, c("statistic", "df", "pvalue"))
  }
  if (nrow(bootstrap_ci_dt))
    bootstrap_ci_dt <- apply_scheme_gate(bootstrap_ci_dt, scheme_gate, bootstrap_ci_dt$quantile_type, bootstrap_ci_dt$time,
                                         c("risk_diff", "ci_lower", "ci_upper"))
  if (nrow(paf_dt))
    paf_dt <- apply_scheme_gate(paf_dt, scheme_gate, paf_dt$quantile_type, paf_dt$time, c("pop_risk", "ref_risk", "paf"))
  if (nrow(paf_dt)) {   # pop_risk is a cohort-level risk
    bad <- !gate_lookup(scheme_gate, ".all", paf_dt$time)
    if (any(bad)) paf_dt[bad, c("pop_risk", "paf") := NA_real_]
  }
  # Whole-cohort KM risk at consecutive horizons (decision curves): the ".all" scheme of the gate.
  # Only the cohort-level columns are blanked; the row flags keep their threshold-level meaning.
  if (!is.null(clinical_utility)) for (nm in c("net_benefit", "metrics_at_threshold")) {
    x <- clinical_utility[[nm]]
    if (is.null(x) || !nrow(x) || !"time_horizon" %in% names(x)) next
    bad <- !gate_lookup(scheme_gate, ".all", x$time_horizon)
    if (any(bad)) {
      x <- copy(x); for (cc in intersect(c("nb_all", "km_risk_all"), names(x))) x[bad, (cc) := NA_real_]
      # at such a horizon a high- or low-risk group that is the whole sample is the cohort too
      if ("prop_high_risk" %in% names(x)) {
        whole <- bad & is.finite(x$prop_high_risk) & (x$prop_high_risk >= 1 - 1e-12 | x$prop_high_risk <= 1e-12)
        for (cc in intersect(c("km_risk_high_risk", "km_risk_low_risk", "nb_model", "sensitivity", "specificity", "ppv", "npv"), names(x)))
          x[whole, (cc) := NA_real_]
      }
    }
    clinical_utility[[nm]] <- x
  }
  if (nrow(rap_dt)) {   # both groups' reaching times must sit cleanly between published horizons
    bad <- vapply(seq_len(nrow(rap_dt)), function(i) { x <- rap_dt[i]
      # rule P: both groups of the comparison at both published times
      !all(vapply(list(c(x$stratum_high, x$time_high), c(x$stratum_ref, x$time_ref), c(x$stratum_high, x$time_ref),
                       c(x$stratum_ref, x$time_high)), function(z) .tp_ok(x$quantile_type, z[1], as.numeric(z[2])), logical(1))) }, logical(1))
    if (any(bad)) rap_dt[bad, `:=`(time_high = NA_real_, time_ref = NA_real_, rap_years = NA_real_, minimum_cell_count_pass = FALSE,
                                  suppression_reason = fifelse(is.na(suppression_reason), "time_vs_horizons", suppression_reason))]
  }
  if (nrow(median_dt)) {   # rule P per scheme
    bad <- vapply(seq_len(nrow(median_dt)), function(i) { x <- median_dt[i]
      !all(vapply(c(x$median_time, x$median_lower, x$median_upper), function(tt) .tp_ok(x$quantile_type, x$stratum, tt), logical(1))) }, logical(1))
    if (any(bad)) {
      bi <- which(median_dt$quantile_type %in% unique(median_dt$quantile_type[bad]))
      median_dt[bi, `:=`(median_time = NA_real_, median_lower = NA_real_, median_upper = NA_real_, minimum_cell_count_pass = FALSE,
                         suppression_reason = fifelse(is.na(suppression_reason), "time_vs_horizons", suppression_reason))]
    }
  }
  if (nrow(lifetime_dt)) {   # rule P per scheme
    bad <- vapply(seq_len(nrow(lifetime_dt)), function(i) { x <- lifetime_dt[i]
      !.tp_ok(x$quantile, x$stratum, x$max_time) }, logical(1))
    if (any(bad)) {
      bi <- which(lifetime_dt$quantile %in% unique(lifetime_dt$quantile[bad]))
      lifetime_dt[bi, `:=`(max_observed_cumulative_risk = NA_real_, max_time = NA_real_, minimum_cell_count_pass = FALSE,
                           suppression_reason = fifelse(is.na(suppression_reason), "time_vs_horizons", suppression_reason))]
    }
  }
}

# ==============================================================================
# PAIRED NET-BENEFIT DIFFERENCES (clinical utility)
# ==============================================================================
# delta NB = NB(A) - NB(B) on the same people at the same horizon and threshold, from the
# net_benefit rows AFTER every disclosure gate: a difference is published only where both
# models' rows are published, so it reveals nothing the two rows do not. Its standard error
# comes from resampling people with the predicted risks held fixed (the models are not refit),
# matching the apparent, same-sample estimate it describes; it lets sites' differences be pooled.
# (Weighted Kaplan-Meier helpers km_sorted / km_risk_w / nb_w: prs_risk_utils.R.)
delta_nb_dt <- data.table()
nb_pairs <- if (isTRUE(opt$enable_clinical_utility) && !is.null(clinical_utility)) {
  pp <- trimws(unlist(strsplit(if (is.null(opt$nb_pairs)) "" else opt$nb_pairs, ","))); pp <- pp[nzchar(pp)]
  lapply(strsplit(pp, ":"), function(x) vapply(trimws(x), function(id) {
    nm <- tryCatch(.resolve_risk_model(id), error = function(e) NA_character_)
    if (is.na(nm)) id else .model_id_of(nm) }, character(1), USE.NAMES = FALSE))
} else list()
if (length(nb_pairs) && length(nb_thr)) {
  cat("==============================================================================\n")
  cat("PAIRED NET-BENEFIT DIFFERENCES\n")
  cat("==============================================================================\n\n")
  nbt <- clinical_utility$net_benefit
  rows <- list()
  for (pr_ab in nb_pairs) {
    if (length(pr_ab) != 2 || !all(pr_ab %in% names(nb_pred))) {
      cat("  Note: pair", paste(pr_ab, collapse=":"), "skipped (a model is not fitted in this run).\n"); next
    }
    a <- pr_ab[1]; b <- pr_ab[2]
    for (tp in clinical_utility$time_points) {
      na <- nbt[model_id == a & time_horizon == tp & round(threshold, 2) %in% nb_thr]
      nb_ <- nbt[model_id == b & time_horizon == tp & round(threshold, 2) %in% nb_thr]
      if (!nrow(na) || !nrow(nb_)) next
      m <- merge(na[, .(threshold = round(threshold, 2), nb_a = nb_model, prop_high_a = prop_high_risk, pass_a = minimum_cell_count_pass)],
                 nb_[, .(threshold = round(threshold, 2), nb_b = nb_model, prop_high_b = prop_high_risk, pass_b = minimum_cell_count_pass)],
                 by = "threshold")
      m[, ok := pass_a & pass_b & is.finite(nb_a) & is.finite(nb_b)]
      m[, delta_nb := fifelse(ok, nb_a - nb_b, NA_real_)]
      m[, `:=`(delta_nb_se = NA_real_, delta_nb_lower = NA_real_, delta_nb_upper = NA_real_, n_boot = 0L)]
      pa <- nb_pred[[a]][[as.character(tp)]]; pb <- nb_pred[[b]][[as.character(tp)]]
      thr_b <- m[ok == TRUE, threshold]
      # SE only when both models are evaluated on the same people (else it would describe another sample)
      if (opt$nb_bootstrap > 0 && length(thr_b) && length(pa) == nrow(DT) && length(pb) == nrow(DT) &&
          identical(is.finite(pa), is.finite(pb))) {
        use <- is.finite(pa) & is.finite(pb)
        k <- km_sorted(DT[[timeCol]][use], DT[[statusCol]][use], tp)
        xa <- pa[use][k$o]; xb <- pb[use][k$o]; n <- length(xa)
        set.seed(opt$bootstrap_seed)
        bs <- matrix(NA_real_, opt$nb_bootstrap, length(thr_b))
        for (bb in seq_len(opt$nb_bootstrap)) {
          w <- tabulate(sample.int(n, n, replace = TRUE), n)
          bs[bb, ] <- vapply(thr_b, function(p) nb_w(k, w, xa, p) - nb_w(k, w, xb, p), numeric(1))
        }
        for (j in seq_along(thr_b)) {
          v <- bs[is.finite(bs[, j]), j]
          # sd 0: nobody is above the threshold under either model in any resample (delta is 0
          # by construction); no SE, so a pooled inverse-variance analysis drops the row.
          if (length(v) >= 50 && sd(v) > 0)
            m[threshold == thr_b[j], `:=`(delta_nb_se = sd(v), delta_nb_lower = unname(quantile(v, 0.025)),
                                          delta_nb_upper = unname(quantile(v, 0.975)), n_boot = length(v))]
        }
      }
      m[, `:=`(minimum_cell_count_pass = ok, suppression_reason = fifelse(ok, NA_character_, "model_row_withheld"))]
      m[ok == FALSE, `:=`(nb_a = NA_real_, nb_b = NA_real_, prop_high_a = NA_real_, prop_high_b = NA_real_, n_boot = NA_integer_)]
      rows[[length(rows)+1]] <- data.table(model_a = a, model_b = b, time_horizon = tp,
        m[, .(threshold, nb_a, nb_b, prop_high_a, prop_high_b, delta_nb, delta_nb_se, delta_nb_lower, delta_nb_upper, n_boot,
              minimum_cell_count_pass, suppression_reason)],
        estimator = "NB(A) - NB(B), KM-based (Vickers); apparent; bootstrap over people, predictions fixed")
    }
  }
  delta_nb_dt <- rbindlist(rows, fill = TRUE)
  if (nrow(delta_nb_dt)) for (r in split(delta_nb_dt[minimum_cell_count_pass == TRUE], by = c("model_a", "model_b", "time_horizon")))
    cat(sprintf("  %s - %s @ %gy: %s\n", r$model_a[1], r$model_b[1], r$time_horizon[1],
                paste(sprintf("%.0f%%: %+.5f (SE %.5f)", 100*r$threshold, r$delta_nb, r$delta_nb_se), collapse = "; ")))
  cat("\n")
}

# ==============================================================================
# SAVE RESULTS
# ==============================================================================
cat("==============================================================================\n")
cat("SAVING RESULTS\n")
cat("==============================================================================\n\n")

for (q_name in names(all_results)) {
  if (is.null(all_results[[q_name]])) next
  fwrite(all_results[[q_name]]$surv_curves,     file.path(opt$outdir, paste0(prefix, "ci_curves_", q_name, ".csv")))
  fwrite(all_results[[q_name]]$absolute_risks,  file.path(opt$outdir, paste0(prefix, "absolute_risks_", q_name, ".csv")))
  fwrite(all_results[[q_name]]$risk_differences,file.path(opt$outdir, paste0(prefix, "risk_differences_", q_name, ".csv")))
  if (opt$enable_clinical_utility &&
      !is.null(all_results[[q_name]]$nns) && nrow(all_results[[q_name]]$nns)>0) {
    fwrite(all_results[[q_name]]$nns,           file.path(opt$outdir, paste0(prefix, "nns_", q_name, ".csv")))
  }
  fwrite(all_results[[q_name]]$risk_table,      file.path(opt$outdir, paste0(prefix, "risk_table_", q_name, ".csv")))
}
cat("✓ Saved cumulative incidence results (1-KM cumulative risk under independent censoring)\n")

if (length(gray_results)>0) {
  # NOT Gray's test: Gray's test compares cumulative INCIDENCE functions under
  # competing risks, and this pipeline models a single event type with death not
  # treated as a competing event. What is computed is a log-rank-family comparison
  # of 1-KM curves across PRS strata, so the file is named for what it is.
  for (q_name in names(gray_results)) if (!is.null(gray_results[[q_name]])) {
    fwrite(gray_results[[q_name]]$tests,        file.path(opt$outdir, paste0(prefix, "strata_comparison_test_", q_name, ".csv")))
  }
  cat("✓ Saved stratum comparison tests (log-rank family on 1-KM curves)\n")
}

if (nrow(bootstrap_ci_dt)>0) {
  fwrite(bootstrap_ci_dt,                       file.path(opt$outdir, paste0(prefix, "bootstrap_ci.csv")))
  cat("✓ Saved bootstrap confidence intervals\n")
}

if (nrow(rap_dt)>0) {
  fwrite(rap_dt,                                file.path(opt$outdir, paste0(prefix, "risk_advancement_period.csv")))
  cat("✓ Saved risk advancement period\n")
}

if (opt$enable_clinical_utility && nrow(paf_dt)>0) {
  fwrite(paf_dt,                                file.path(opt$outdir, paste0(prefix, "population_attributable_fraction.csv")))
  cat("✓ Saved population attributable fraction (opt-in)\n")
}

if (nrow(median_dt)>0) {
  fwrite(median_dt,                             file.path(opt$outdir, paste0(prefix, "median_times.csv")))
  cat("✓ Saved median time to event\n")
}

if (opt$enable_clinical_utility && !is.null(clinical_utility)) {
  fwrite(clinical_utility$net_benefit,         file.path(opt$outdir, paste0(prefix, "net_benefit.csv")))
  fwrite(clinical_utility$metrics_at_threshold,file.path(opt$outdir, paste0(prefix, "clinical_utility_metrics.csv")))
  cat("✓ Saved clinical utility results (KM-based survival DCA, APPARENT performance)\n")
  unlink(file.path(opt$outdir, paste0(prefix, "delta_net_benefit.csv")))
  if (nrow(delta_nb_dt)) {
    fwrite(delta_nb_dt,                         file.path(opt$outdir, paste0(prefix, "delta_net_benefit.csv")))
    cat("✓ Saved delta_net_benefit.csv (paired net-benefit differences)\n")
  }
}

if (opt$enable_clinical_utility) {
  fwrite(lifetime_dt,                            file.path(opt$outdir, paste0(prefix, "max_observed_cumulative_risk.csv")))
  cat("✓ Saved max_observed_cumulative_risk.csv (opt-in; max observed 1-KM risk at longest follow-up, NOT a lifetime projection)\n")
}

# Save a comprehensive RDS
all_outputs <- list(
  cumulative_incidence = all_results,
  statistical_tests = list(gray_test = gray_results, bootstrap_ci = bootstrap_ci_dt),
  advanced_metrics = list(risk_advancement_period = rap_dt, population_attributable_fraction = paf_dt,
                          median_times = median_dt),
  clinical_utility = clinical_utility,
  lifetime_risks = lifetime_dt,
  settings = list(
    time_points = time_points,
    max_time = opt$max_time,
    reference_quantile = opt$reference_quantile,
    high_risk_threshold = opt$high_risk_threshold,
    n_bootstrap = opt$n_bootstrap,
    bootstrap_seed = opt$bootstrap_seed,
    rap_thresholds = rap_thresholds,
    generate_plots = opt$generate_plots,
    decision_curves_all_times = opt$decision_curves_all_times,
    used_saved_timepoints = isTRUE(opt$use_supported_times)
  ),
  # also surface where times came from
  consumed_timepoints_source = list(
    from_requested_timepoints_ghat_csv = !is.null(read_saved_requested_times(opt$models_file)),
    from_metadata_alias = !is.null(find_supported_times_from_metadata(results, DT))
  ),
  metadata = metadata
)
saveRDS(all_outputs, file.path(opt$outdir, paste0(prefix, "results.rds")))
cat("✓ Saved comprehensive results object\n\n")

# ==============================================================================
# SUMMARY
# ==============================================================================
cat("==============================================================================\n")
cat("SUMMARY\n")
cat("==============================================================================\n\n")
cat("✓ Analysis completed!\n\n")
cat("Outputs saved to:", opt$outdir, "\n")
cat("Log file:", log_file, "\n")

sink(type="message"); sink(type="output"); close(log_con)
