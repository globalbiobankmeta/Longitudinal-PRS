#!/usr/bin/env Rscript
# ==============================================================================
# 07_shared_t1_competing.R - Shared-T1 design: which downstream event comes next?
# ==============================================================================
# Among individuals with the SAME index disease T1 who are free of every candidate
# downstream outcome T2_1..T2_J at the index, this stage asks whether outcome PRS
# and progression PRS improve prediction of WHICH T2 occurs first (and when).
#
# Inputs are the stage-01 outputs (data_processed.rds + fitted_models.rds) of the
# J member trajectories T1toT2_1 ... T1toT2_J, so cohort construction, exclusions,
# timing QC, prospective indexing and covariate terms are exactly those of the
# main pipeline (nothing in 00-06 is modified or re-implemented).
#
# Cohort   : intersection of the J member cohorts (= free of every T2 at index).
# Outcome  : first T2 (competing events), optional DEATH from --death_file.
# Models   : cause-specific Cox (riskRegression::CSC), one hazard per cause.
#   C0  covariates
#   C1  C0 + matched outcome PRS (PRS_T0T2,j)            } per-cause matched ladder
#   C2  C1 + matched progression PRS (PRS_T1T2,j)        }
#   C3  C0 + ALL J outcome PRS                           } manuscript comparison:
#   C4  C3 + ALL J progression PRS   (primary: C4 vs C3) } cov + sum PRS_T0T2 (+ sum PRS_T1T2)
#   C5  C4 + onset PRS (--with_onset)
#   per cause, supporting: C3 + matched progression only (CSm), C3 + cross only (CSx)
#   -> matched beyond cross = C4 vs CSx ; cross beyond matched = C4 vs CSm
# Metrics  : competing-risk time-dependent AUC and Brier (riskRegression::Score with
#            cens.model="km", apparent/in-sample as stage 03), IBS/iAUC, decile
#            calibration against Aalen-Johansen CIFs, top-1 next-event accuracy,
#            relative-probability profiles, matched-vs-cross matrix + classification.
# Rare causes (< --min_events_per_cause first events) keep their competing role but
# get a covariates-only hazard (--rare_cause_action=reduced), or are merged into
# OTHER, or treated as censoring (exclude).
#
# Author: Ying Wang (yiwang@broadinstitute.org)
# ==============================================================================

.PRS_MIN_VERSIONS <- c(optparse="1.7.0", data.table="1.14.0", survival="3.5",
                       riskRegression="2023.03.22", ggplot2="3.4.0", splines="0", prodlim="2019.11.13")
load_package <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (identical(Sys.getenv("PRS_ALLOW_INSTALL"), "1")) install.packages(pkg, repos = "https://cloud.r-project.org/", quiet = TRUE)
    else stop("Required package not installed: ", pkg, "\n  install.packages(\"", pkg, "\")  (or set PRS_ALLOW_INSTALL=1)")
  }
  minv <- .PRS_MIN_VERSIONS[[pkg]]
  if (!is.null(minv) && nzchar(minv) && minv != "0") {
    have <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
    if (!is.na(have) && utils::compareVersion(have, minv) < 0) stop("Package '", pkg, "' is ", have, " but >= ", minv, " is required.")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
invisible(lapply(c("optparse", "data.table", "survival", "splines", "riskRegression", "prodlim", "ggplot2"), load_package))

resolve_script_dir <- function() {
  env_dir <- Sys.getenv("PRS_SCRIPT_DIR", unset = "")
  if (nzchar(env_dir)) return(normalizePath(env_dir, winslash = "/", mustWork = TRUE))
  args <- commandArgs(trailingOnly = FALSE); file_arg <- grep("^--file=", args, value = TRUE)
  if (!length(file_arg)) return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  p <- gsub("~+~", " ", sub("^--file=", "", file_arg[[1]]), fixed = TRUE)
  dirname(normalizePath(p, winslash = "/", mustWork = TRUE))
}
.this_dir <- resolve_script_dir()
source(file.path(.this_dir, "prs_shared_utils.R"))

# ==============================================================================
# CLI
# ==============================================================================
option_list <- list(
  make_option("--hub", type="character", default=NULL, help="Shared index disease T1 (e.g. T2D) [required]"),
  make_option("--trajectories", type="character", default=NULL, help="Comma-separated member trajectories T1toT2_j [required]"),
  make_option("--fitted_models", type="character", default=NULL, help="Comma-separated stage-01 fitted_models.rds paths (same order)"),
  make_option("--data_processed", type="character", default=NULL, help="Comma-separated stage-01 data_processed.rds paths (same order)"),
  make_option("--cause_labels", type="character", default=NULL, help="Optional comma-separated cause labels (default: T2 parsed from trajectory names)"),
  make_option("--death_file", type="character", default=NULL, help="Optional death file (IID + age at death) -> DEATH competing cause"),
  make_option("--death_id_col", type="character", default="IID", help="ID column of --death_file [IID]"),
  make_option("--death_age_col", type="character", default="age_death", help="Age-at-death column of --death_file [age_death]"),
  make_option("--death_tolerance_days", type="numeric", default=30, help="Death assigned when |age_death - exit age| <= tol [30]"),
  make_option("--min_events_death", type="integer", default=50L, help="Model DEATH as a cause only with >= this many deaths [50]"),
  make_option("--time_points", type="character", default=NULL, help="Comma-separated horizons (years). Default: stage-01 --time_points"),
  make_option("--min_events", type="integer", default=10L, help="Per-cause min events by t for a horizon [10]"),
  make_option("--min_at_risk", type="integer", default=50L, help="Min at risk at t [50]"),
  make_option("--ghat_threshold", type="numeric", default=0.02, help="Min censoring survival at t [0.02]"),
  make_option("--min_events_per_cause", type="integer", default=50L, help="Causes with fewer FIRST events are 'rare' [50]"),
  make_option("--rare_cause_action", type="character", default="reduced", help="reduced|merge|exclude [reduced]"),
  make_option("--min_epv", type="numeric", default=5, help="Warn when a modelled cause has fewer events per parameter than this in C4 [5]"),
  make_option("--tie_rule", type="character", default="drop", help="Same-day ties between two T2: drop|priority [drop]"),
  make_option("--cause_priority", type="character", default=NULL, help="Comma-separated cause order used by --tie_rule=priority"),
  make_option("--tie_tolerance_days", type="numeric", default=1, help="Two T2 within this many days of each other are a tie [1]"),
  make_option("--censor_tolerance_days", type="numeric", default=1, help="Members' censoring times may differ by this much before counting as inconsistent [1]"),
  make_option("--max_inconsistent_frac", type="numeric", default=0.005, help="Stop if censored-before-event > this fraction [0.005]"),
  make_option("--with_onset", action="store_true", default=FALSE, help="Also fit C5 = C4 + onset PRS"),
  make_option("--progression_score", type="character", default="original",
              help="Progression PRS used: original | adjusted (the collider-bias-adjusted score; every member must have been fitted with --progression-adj-prs-file) [original]"),
  make_option("--cens_model", type="character", default="km", help="Score() censoring model: km|cox [km]"),
  make_option("--skip_ci", action="store_true", default=FALSE),
  make_option("--n_boot", type="integer", default=0L, help="Bootstrap reps for Score() (0 = influence-function CIs) [0]"),
  make_option("--seed", type="integer", default=42L, help="Random seed [42]"),
  make_option("--calibration_groups", type="integer", default=10L, help="Risk groups for calibration before disclosure merging [10]"),
  make_option("--alpha", type="numeric", default=0.05, help="Significance level of the matched-vs-cross classification [0.05]"),
  make_option("--min_cell_count", type="integer", default=10L, help="Disclosure threshold T: counts 1..T-1 are withheld, with every statistic and total that would reveal them; also the floor of --min_events, --min_at_risk, --min_events_per_cause, --min_events_death [10]"),
  make_option("--make_plots", action="store_true", default=FALSE),
  make_option("--plot_formats", type="character", default="png", help="Figure formats, comma-separated [png]"),
  make_option("--cohort", type="character", default=NULL, help="Cohort label for the prefix [from the member runs]"),
  make_option("--ancestry", type="character", default=NULL, help="Ancestry label for the prefix [from the member runs]"),
  make_option("--prs_method", type="character", default=NULL, help="PRS method label for the prefix [from the member runs]"),
  make_option("--prefix", type="character", default="", help="Output prefix stem (the driver passes it)"),
  make_option("--outdir", type="character", default="output", help="Output directory [output]"),
  make_option("--verbose", action="store_true", default=TRUE)
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Shared-T1 design: cause-specific Cox + competing-risk metrics over all T2 of one T1"))
for (req in c("hub", "trajectories", "fitted_models", "data_processed"))
  if (is.null(opt[[req]])) stop("--", req, " is required")
trajs <- csv_list(opt$trajectories); fm_files <- csv_list(opt$fitted_models); dp_files <- csv_list(opt$data_processed)
if (length(trajs) < 2) stop("At least two member trajectories are required")
if (length(fm_files) != length(trajs) || length(dp_files) != length(trajs))
  stop("--fitted_models and --data_processed must list one file per trajectory, in the same order")
opt$rare_cause_action <- match.arg(opt$rare_cause_action, c("reduced", "merge", "exclude"))
opt$tie_rule <- match.arg(opt$tie_rule, c("drop", "priority"))
opt$cens_model <- match.arg(opt$cens_model, c("km", "cox"))
opt$progression_score <- match.arg(opt$progression_score, c("original", "adjusted"))
# Disclosure: reliability floors are never below the disclosure threshold T, so a horizon,
# a modelled cause or a modelled DEATH cannot rest on 1..T-1 events.
T_cell <- opt$min_cell_count
opt$min_events <- max(opt$min_events, T_cell); opt$min_at_risk <- max(opt$min_at_risk, T_cell)
if (opt$min_events_per_cause < T_cell) { cat("Note: --min_events_per_cause raised to --min_cell_count =", T_cell, "\n"); opt$min_events_per_cause <- T_cell }
if (opt$min_events_death < T_cell) { cat("Note: --min_events_death raised to --min_cell_count =", T_cell, "\n"); opt$min_events_death <- T_cell }
set.seed(opt$seed)

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
pairs <- Map(load_stage01_pair, fm_files, dp_files, trajs)
names(pairs) <- trajs
J <- length(pairs)
meta1 <- pairs[[1]]$meta
cohort   <- opt$cohort     %||% meta1$options$cohort     %||% ""
ancestry <- opt$ancestry   %||% meta1$options$ancestry   %||% ""
method   <- opt$prs_method %||% meta1$options$prs_method %||% ""
mode <- meta1$mode
if (nzchar(opt$prefix)) prefix <- paste0(opt$prefix, "_07_shared_t1_") else {
  parts <- c(cohort, ancestry, method, paste0("sharedT1_", opt$hub)); parts <- parts[nzchar(parts)]
  if (!identical(mode, "gwas_aligned")) parts <- c(parts, mode)
  prefix <- paste0(paste(parts, collapse = "_"), "_07_shared_t1_")
}
log_file <- file.path(opt$outdir, paste0(prefix, "log.txt"))
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output", split = opt$verbose); sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(type = "output"); close(log_con) }, add = TRUE)

cat("==============================================================================\n")
cat("07_shared_t1_competing.R  |  hub:", opt$hub, " | members:", paste(trajs, collapse = ", "), "\n")
cat("Start:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | prefix:", prefix, "\n")
cat("==============================================================================\n\n")
W <- function(dt, name) write_table(dt, opt$outdir, prefix, name)

# ==============================================================================
# 1. Consistency of the member runs
# ==============================================================================
cat("MEMBER CONSISTENCY\n------------------\n")
modes <- vapply(pairs, function(p) p$meta$mode, character(1))
if (length(unique(modes)) > 1) stop("Members were run in different analysis modes: ", paste(unique(modes), collapse = ", "))
covs_l <- lapply(pairs, function(p) p$meta$covs)
if (!all(vapply(covs_l, function(v) identical(v, covs_l[[1]]), logical(1))))
  stop("Members use different covariate sets; rerun stage 01 with identical --covariates")
covs <- covs_l[[1]]
sdf <- unique(vapply(pairs, function(p) p$meta$spline_df, integer(1)))
if (length(sdf) > 1) stop("Members use different --age_spline_df: ", paste(sdf, collapse = ","))
t1s <- vapply(pairs, function(p) p$meta$traj$T1, character(1))
if (any(t1s != opt$hub)) cat("  ⚠ trajectory T1 names differ from --hub:", paste(unique(t1s), collapse = ","), "\n")
causes <- if (!is.null(opt$cause_labels)) csv_list(opt$cause_labels) else vapply(pairs, function(p) p$meta$traj$T2, character(1))
if (length(causes) != J || anyDuplicated(causes)) stop("Cause labels must be unique and one per trajectory: ", paste(causes, collapse = ","))
cat("  mode:", mode, " | covariates:", paste(covs, collapse = ","), "\n  causes:", paste(causes, collapse = ", "), "\n")
prog_role <- progression_role(pairs, opt$progression_score)
adj_check <- progression_adj_check(pairs)
cat("  progression score:", opt$progression_score, "(", prog_role, ")\n")

index_cols <- intersect(c("AGE_T1", "AGE_INDEX", "T1_DURATION", "T1_STATUS"), Reduce(intersect, lapply(pairs, function(p) names(p$DT))))
dt_list <- lapply(pairs, `[[`, "DT")
checks <- check_identical_across(dt_list, cols = c(covs, index_cols), tol = 1e-6, cor_cols = c("Onset_std"))
checks[, member := trajs[member]]
bad <- checks[status %in% c("MISMATCH", "SIGN_FLIPPED")]
if (nrow(bad)) {
  print(bad)
  stop("Member runs disagree for the same individuals (see above). Same T1 must give identical index ages, ",
       "covariates and onset-PRS orientation; check --recruit_file, --incident_lag_days and --prs_signs of the member runs.")
}
cat("  ✓ covariates, index ages and onset PRS identical across members for shared individuals\n")

# ==============================================================================
# 2. Cohort and first downstream event
# ==============================================================================
cat("\nCOHORT AND FIRST EVENT\n----------------------\n")
carry <- unique(c(covs, index_cols, "TIME_SINCE_T1", "timing_category", "Onset_std"))
fe <- build_first_event(dt_list, causes, tie_rule = opt$tie_rule, priority = csv_list(opt$cause_priority),
                        tie_tol_days = opt$tie_tolerance_days, censor_tol_days = opt$censor_tolerance_days, carry_cols = carry)
D <- fe$D
for (j in seq_len(J)) {
  d <- dt_list[[j]]; rc <- pairs[[j]]$meta$role_cols
  D[[paste0("Outcome_std_", causes[j])]]     <- d[[rc$outcome]][match(D$IID, d$IID)]
  D[[paste0("Progression_std_", causes[j])]] <- d[[rc[[prog_role]]]][match(D$IID, d$IID)]
}
D <- copy(D)   # [[<- above left a non-over-allocated table; copy() restores by-reference := semantics
print(fe$summary)
attrition <- data.table(stage = c("union_of_members", "intersection_all_T2_free", "ties_resolved"),
                        N_remaining = c(fe$summary$n_union, fe$summary$n_intersection, nrow(D)),
                        events_remaining = c(NA_integer_, fe$summary$n_any_first_event, sum(D$EVENT > 0)))
frac_inc <- fe$summary$n_censored_before_event / fe$summary$n_intersection
if (frac_inc > opt$max_inconsistent_frac)
  stop(sprintf("%.2f%% of the cohort is censored in one member before an event recorded by another (> --max_inconsistent_frac). ",
               100 * frac_inc), "The member phenotype files do not share an exit definition.")

# --- optional death ------------------------------------------------------------
death_modelled <- FALSE; death_summary <- NULL; death_code <- NA_integer_
index_age_col <- if (identical(mode, "prospective")) "AGE_INDEX" else "AGE_T1"
if (!is.null(opt$death_file)) {
  if (!file.exists(opt$death_file)) stop("--death_file not found: ", opt$death_file)
  if (!index_age_col %in% names(D)) stop("Death linkage needs ", index_age_col, " in the processed data")
  att <- attach_death(D, opt$death_file, opt$death_id_col, opt$death_age_col, opt$death_tolerance_days, index_age_col, death_code = J + 1L)
  D <- att$D; death_summary <- att$summary
  print(death_summary)
  if (death_summary$n_death_events >= opt$min_events_death) { death_modelled <- TRUE; death_code <- J + 1L
    cat("  DEATH modelled as competing cause (", death_summary$n_death_events, " deaths)\n", sep = "")
  } else {
    cat("  ⚠ Only ", death_summary$n_death_events, " linked deaths (< --min_events_death=", opt$min_events_death,
        "): death treated as censoring, as in the main pipeline\n", sep = "")
    D[EVENT == J + 1L, EVENT := 0L]
  }
  death_summary[, modelled := death_modelled]
}
attrition <- rbind(attrition, data.table(stage = "death_attached", N_remaining = nrow(D), events_remaining = sum(D$EVENT > 0)))

# --- cause table & rare causes -------------------------------------------------
orig_event <- copy(D$EVENT)   # a copy: D[..., EVENT := ...] below modifies the column in place; first event per person (T2 = member index), before rare causes are merged/excluded
cause_tab <- data.table(code = seq_len(J), cause = causes, type = "T2",
                        n_first_events = as.integer(table(factor(D$EVENT, levels = seq_len(J)))))
if (death_modelled) cause_tab <- rbind(cause_tab, data.table(code = death_code, cause = "DEATH", type = "DEATH",
                                                             n_first_events = sum(D$EVENT == death_code)))
cause_tab[, is_rare := type == "T2" & n_first_events < opt$min_events_per_cause]
cause_tab[, modelled := type == "T2" & !is_rare]
cause_tab[, action := ifelse(is_rare, opt$rare_cause_action, ifelse(type == "DEATH", "covariates_only", "modelled"))]
if (any(cause_tab$is_rare)) {
  rc <- cause_tab[is_rare == TRUE, cause]
  cat("  ⚠ Rare cause(s) below --min_events_per_cause=", opt$min_events_per_cause, ": ", paste(rc, collapse = ", "),
      "  -> action: ", opt$rare_cause_action, "\n", sep = "")
  if (opt$rare_cause_action == "exclude") {
    D[EVENT %in% cause_tab[is_rare == TRUE, code], EVENT := 0L]
    cause_tab <- cause_tab[is_rare == FALSE]
  } else if (opt$rare_cause_action == "merge") {
    other_code <- max(cause_tab$code) + 1L
    D[EVENT %in% cause_tab[is_rare == TRUE, code], EVENT := other_code]
    cause_tab <- rbind(cause_tab[is_rare == FALSE],
                       data.table(code = other_code, cause = "OTHER_T2", type = "OTHER", n_first_events = sum(D$EVENT == other_code),
                                  is_rare = FALSE, modelled = FALSE, action = "covariates_only"))
  }
}
# recode EVENT to contiguous 1..K in cause_tab order (CSC needs codes 1..K)
setorder(cause_tab, code)
new_code <- setNames(seq_len(nrow(cause_tab)), cause_tab$code)
D[, EVENT := ifelse(EVENT == 0L, 0L, as.integer(new_code[as.character(EVENT)]))]
cause_tab[, code := seq_len(.N)]
K <- nrow(cause_tab); t2_codes <- cause_tab[type == "T2", code]; t2_labels <- cause_tab[type == "T2", cause]
mod_codes <- cause_tab[modelled == TRUE, code]; mod_labels <- cause_tab[modelled == TRUE, cause]
if (!length(mod_codes)) stop("No cause reaches --min_events_per_cause; nothing to model")
if (nrow(cause_tab) < 2) stop("Only one cause is left after --rare_cause_action=", opt$rare_cause_action,
                              "; a competing-risk analysis needs at least two. Use --rare_cause_action=reduced or merge.")
attrition <- rbind(attrition, data.table(stage = "final_analysis", N_remaining = nrow(D), events_remaining = sum(D$EVENT > 0)))
cat("\nCause table:\n"); print(cause_tab)

# --- Disclosure gates (rc4 rules G/P/D, threshold T = --min_cell_count) ----------------
# fail_causes      : first-event count 1..T-1 -> every statistic of that cause is withheld.
# count_blank      : causes whose first-event COUNTS are withheld (all causes when the
#                    censored count is 1..T-1, since N - sum(causes) would recover it).
# totals_blank     : totals of first events are withheld whenever any per-cause count is,
#                    so a withheld cause cannot be recovered by subtraction.
# n_gate_fail      : the cohort N differs from a member's stage-01 N (published by that run)
#                    by 1..T-1 -> the cohort N is withheld in every table (W() below).
cause_fail <- setNames(is_small_count(cause_tab$n_first_events, T_cell), cause_tab$cause)
fail_causes <- names(cause_fail)[cause_fail]
censored_fail <- is_small_count(sum(D$EVENT == 0), T_cell)
count_blank <- if (censored_fail) cause_tab$cause else fail_causes
# A cause's first-event count F is also withheld when, against the member's own published
# stage-01 counts (N_j, E_j), the people or events lost to the shared cohort, the non-events
# lost, the events of cause j that were not first (E_in - F), or E_j - F are 1..T-1.
member_diff_bad <- setNames(vapply(seq_len(J), function(j) {
  cz <- causes[j]; Nj <- pairs[[j]]$meta$n_obs; Ej <- pairs[[j]]$meta$n_events
  ev_in <- sum(D[[paste0("PHENO_", cz)]] == 1)
  Fj <- sum(orig_event == j)   # the cause's own first events, also when it was merged into OTHER_T2
  any(is_small_count(c(Ej - ev_in, (Nj - nrow(D)) - (Ej - ev_in), ev_in - Fj, Ej - Fj), T_cell))
}, logical(1)), causes)
count_blank <- unique(c(count_blank, intersect(names(member_diff_bad)[member_diff_bad], cause_tab$cause)))
# A merged cause's first events are published inside OTHER_T2 (exactly so when it is the only one).
if ("OTHER_T2" %in% cause_tab$cause && any(member_diff_bad[setdiff(causes, cause_tab$cause)]))
  count_blank <- unique(c(count_blank, "OTHER_T2"))
totals_blank <- length(count_blank) > 0 || censored_fail
# An excluded rare cause (rare_cause_action=exclude) has no row of its own, but the totals give its
# first events back (attrition before minus after exclusion, totals minus modelled causes): when
# those differ from the member's own count by 1..T-1, the totals are withheld too.
if (any(member_diff_bad[setdiff(causes, cause_tab$cause)])) totals_blank <- TRUE
dN <- vapply(pairs, function(p) as.integer(p$meta$n_obs), integer(1)) - nrow(D)
n_gate_fail <- any(is_small_count(dN, T_cell))
if (length(fail_causes)) cat("  Disclosure: fewer than ", T_cell, " first events for ", paste(fail_causes, collapse = ", "),
                             "; its statistics and all first-event totals are withheld from the published tables\n", sep = "")
if (censored_fail) cat("  Disclosure: fewer than ", T_cell, " event-free people; first-event counts are withheld\n", sep = "")
if (n_gate_fail) cat("  Disclosure: the shared cohort differs from a member's stage-01 N by fewer than ", T_cell,
                     " people; the cohort N is withheld from the published tables\n", sep = "")
N_COLS <- c("n", "N_in_cohort", "n_cohort", "shared_N", "n_analysed")
W <- function(dt, name) {
  if (!is.null(dt) && n_gate_fail) { dt <- copy(dt); for (cc in intersect(N_COLS, names(dt))) dt[, (cc) := NA] }
  write_table(dt, opt$outdir, prefix, name)
}

# --- PRS: re-standardise on the analysis cohort -------------------------------
prs_out <- paste0("Outcome_std_", causes); prs_prog <- paste0("Progression_std_", causes)
prs_all <- c("Onset_std", prs_out, prs_prog)
D <- copy(restandardise(D, prs_all))
prs_lookup <- rbind(data.table(variable = "Onset_std", prs_role = "onset", prs_trajectory_T2 = NA_character_),
                    data.table(variable = prs_out, prs_role = "outcome", prs_trajectory_T2 = causes),
                    data.table(variable = prs_prog, prs_role = "progression", prs_trajectory_T2 = causes))
prog_id <- if (prog_role == "progression_adj") "PRS_T1T2adj" else "PRS_T1T2"
prs_lookup[, prs_id := ifelse(prs_role == "onset", "PRS_T0T1", ifelse(prs_role == "outcome", paste0("PRS_T0T2[", prs_trajectory_T2, "]"),
                                                                        paste0(prog_id, "[", prs_trajectory_T2, "]")))]
W(prs_correlation_table(D, prs_all), "prs_correlation")
W(prs_vif_table(D, c(prs_out, prs_prog)), "prs_vif")

# --- covariate terms ------------------------------------------------------------
cat("\nCOVARIATE TERMS\n")
ct <- build_covariate_terms(D, mode, sdf)
model_covs <- c(covs, ct$extra_terms, ct$strata_term)
term_chk <- rbindlist(lapply(pairs, function(p) data.table(
  check = "covariate_terms", member = p$meta$label, n_checked = NA_integer_, n_mismatch = NA_integer_, max_abs_diff = NA_real_,
  status = if (identical(paste(ct$extra_terms, collapse = " + "), ifelse(is.na(p$meta$age_term), "", p$meta$age_term)) &&
               identical(if (length(ct$strata_term)) ct$strata_term else NA_character_, p$meta$strata_term)) "OK" else "DIFFERS_FROM_MEMBER")))
if (any(term_chk$status != "OK")) cat("  ⚠ covariate/strata terms rebuilt on the merged cohort differ from some member runs (see consistency_checks.csv)\n")
checks <- rbind(checks, term_chk, adj_check, fill = TRUE)
checks <- suppress_small_cells(checks, "n_mismatch", opt$min_cell_count)
# n_checked (people shared by two members) is not published: member N minus it is a derivable count.
W(checks[, !"n_checked"], "consistency_checks")

# ==============================================================================
# 3. Horizons
# ==============================================================================
cat("\nHORIZONS\n--------\n")
times_req <- if (!is.null(opt$time_points)) num_list(opt$time_points) else num_list(meta1$time_points_raw)
if (!length(times_req)) times_req <- c(1, 2, 5, 10, 15, 20)
audit <- horizon_audit_competing(D, times_req, mod_codes, mod_labels, opt$min_events, opt$min_at_risk, opt$ghat_threshold)
eval_times <- audit$common_times
# horizon_audit is written below, once its censoring survival has been gated.
cat("  requested:", paste(times_req, collapse = ", "), "\n  supported for every modelled cause:", paste(eval_times, collapse = ", "), "\n")

# ==============================================================================
# 4. Models
# ==============================================================================
cat("\nCAUSE-SPECIFIC MODELS\n---------------------\n")
term_set <- function(model_id, j) {   # predictor strings for cause code j
  base <- model_covs
  if (!j %in% mod_codes) return(base)
  cz <- cause_tab[code == j, cause]
  switch(model_id,
         C0 = base,
         C1 = c(paste0("Outcome_std_", cz), base),
         C2 = c(paste0("Outcome_std_", cz), paste0("Progression_std_", cz), base),
         C3 = c(prs_out, base),
         C4 = c(prs_out, prs_prog, base),
         C5 = c(prs_out, prs_prog, "Onset_std", base),
         CSm = c(prs_out, paste0("Progression_std_", cz), base),
         CSx = c(prs_out, setdiff(prs_prog, paste0("Progression_std_", cz)), base))
}
ladder <- c("C0", "C1", "C2", "C3", "C4", if (opt$with_onset) "C5")
csc <- list()
for (m in ladder) {
  csc[[m]] <- fit_csc(lapply(seq_len(K), function(j) term_set(m, j)), D, what = m)
  if (is.null(csc[[m]])) stop("Model ", m, " could not be fitted")
  cat("  ✓ ", m, "\n", sep = "")
}
cause_fit <- function(m, j) csc[[m]]$models[[j]]
# supporting per-cause fits (coxph with other causes censored == cause-specific hazard)
supp <- list()
for (j in mod_codes) {
  D[, .EV := as.integer(EVENT == j)]
  supp[[paste0("CSm_", j)]] <- fit_cox(safe_formula("Surv(TIME, .EV)", term_set("CSm", j)), D, paste0("CSm cause ", j))
  supp[[paste0("CSx_", j)]] <- fit_cox(safe_formula("Surv(TIME, .EV)", term_set("CSx", j)), D, paste0("CSx cause ", j))
}
D[, .EV := NULL]

# --- model stats, coefficients ---------------------------------------------------
cause_models <- rbindlist(lapply(ladder, function(m) rbindlist(lapply(seq_len(K), function(j)
  fit_stats_row(cause_fit(m, j), m, cause_tab$cause[j], paste(term_set(m, j), collapse = " + "), j %in% mod_codes)))))
cause_models[, events_per_parameter := ifelse(n_parameters > 0, n_events / n_parameters, NA_real_)]
low_epv <- cause_models[model_id == "C4" & prs_modelled == TRUE & is.finite(events_per_parameter) & events_per_parameter < opt$min_epv]
if (nrow(low_epv)) cat("  ⚠ Events per parameter below ", opt$min_epv, " in C4 for: ",
                       paste(sprintf("%s (%.1f)", low_epv$cause, low_epv$events_per_parameter), collapse = ", "),
                       " — cause-level estimates for these causes are low-powered; consider --min_events_per_cause\n", sep = "")
cm_pub <- copy(cause_models)
cm_pub[, `:=`(minimum_cell_count_pass = !cause %in% fail_causes,
              suppression_reason = ifelse(cause %in% fail_causes, "group_events", NA_character_))]
if (length(fail_causes)) {   # a cause with 1..T-1 events: every statistic of its models (se ~ 1/sqrt(D))
  stat_cols <- setdiff(names(cm_pub), c("cause", "model_id", "formula", "prs_modelled", "minimum_cell_count_pass", "suppression_reason"))
  cm_pub[cause %in% fail_causes, (stat_cols) := NA]
}
if (length(count_blank)) cm_pub[cause %in% count_blank, c("n_events", "events_per_parameter") := NA]
W(cm_pub, "cause_models")
all_coefs <- rbindlist(lapply(ladder, function(m) rbindlist(lapply(seq_len(K), function(j)
  tidy_coefs(cause_fit(m, j), m, cause_tab$cause[j], prs_lookup)))), fill = TRUE)
ac_pub <- copy(all_coefs)
if (length(fail_causes)) {
  num_cols <- names(ac_pub)[vapply(ac_pub, is.numeric, logical(1))]
  ac_pub[cause %in% fail_causes, (num_cols) := NA]
}
W(ac_pub, "all_coefficients")

# --- LRTs ----------------------------------------------------------------------
tests <- list(
  list("C1_vs_C0", "C1", "C0", "matched outcome PRS beyond covariates", FALSE),
  list("C2_vs_C1", "C2", "C1", "matched progression PRS beyond matched outcome PRS", FALSE),
  list("C3_vs_C0", "C3", "C0", "all outcome PRS beyond covariates", FALSE),
  list("C4_vs_C3", "C4", "C3", "all progression PRS beyond all outcome PRS (manuscript primary)", TRUE),
  list("C4_vs_CSx", "C4", "CSx", "matched progression PRS beyond cross progression PRS", FALSE),
  list("C4_vs_CSm", "C4", "CSm", "cross progression PRS beyond matched progression PRS", FALSE))
if (opt$with_onset) tests <- c(tests, list(list("C5_vs_C4", "C5", "C4", "onset PRS beyond all outcome + progression PRS", FALSE)))
get_fit <- function(m, j) if (m %in% names(csc)) cause_fit(m, j) else supp[[paste0(m, "_", j)]]
lrt <- rbindlist(lapply(tests, function(tt) rbindlist(lapply(mod_codes, function(j) {
  r <- lrt_pair(get_fit(tt[[3]], j), get_fit(tt[[2]], j))
  data.table(cause = cause_tab$cause[j], test = tt[[1]], model_full = tt[[2]], model_reduced = tt[[3]], description = tt[[4]],
             df = r$df, chisq = r$chisq, p = r$p, n = nrow(D), n_events_cause = sum(D$EVENT == j), is_primary = tt[[5]])
}))))
joint <- lrt[, .(cause = "ALL_joint", df = sum(df), chisq = sum(chisq), n = nrow(D), n_events_cause = sum(D$EVENT %in% mod_codes)),
             by = .(test, model_full, model_reduced, description, is_primary)]
joint[, p := pchisq(chisq, df, lower.tail = FALSE)]
lrt <- rbind(lrt, joint, fill = TRUE)
lrt_pub <- copy(lrt)
if (censored_fail) lrt_pub[, n_events_cause := NA]
# a cause whose first-event count is withheld elsewhere (count_blank) is withheld here too, and so
# is the joint row's sum over causes whenever any per-cause total is
lrt_pub[cause %in% count_blank, n_events_cause := NA]
if (totals_blank) lrt_pub[cause == "ALL_joint", n_events_cause := NA]
W(lrt_pub, "cause_lrt")
cat("\nPrimary test (C4 vs C3) per cause:\n"); print(lrt[test == "C4_vs_C3", .(cause, df, chisq, p)])

# --- matched-vs-cross matrix and classification (from C4) ------------------------
mvc <- all_coefs[model_id == "C4" & prs_role == "progression" & cause %in% mod_labels]
mvc[, rank_within_cause := frank(-coef, ties.method = "first"), by = cause]
setnames(mvc, "prs_trajectory_T2", "prs_trajectory")
W(mvc[, .(cause, prs_trajectory, prs_id, model_id, coef, se_coef, HR, CI_lower, CI_upper, p, is_matched, rank_within_cause)], "matched_vs_cross_matrix")
classif <- rbindlist(lapply(mod_codes, function(j) {
  fit <- cause_fit("C4", j); V <- vcov(fit)
  cf <- all_coefs[model_id == "C4" & cause == cause_tab$cause[j] & prs_role == "progression"]
  cl <- classify_matched_vs_cross(cf, V, opt$alpha)
  cl[, `:=`(cause = cause_tab$cause[j], alpha = opt$alpha,
            p_matched_beyond_cross = lrt[cause == cause_tab$cause[j] & test == "C4_vs_CSx", p],
            p_cross_beyond_matched = lrt[cause == cause_tab$cause[j] & test == "C4_vs_CSm", p])]
  cl
}), fill = TRUE)
setcolorder(classif, "cause")
W(classif, "matched_vs_cross_classification")
cat("\nMatched-vs-cross classification:\n"); print(classif[, .(cause, class, matched_coef, strongest_cross, strongest_cross_coef, dominance_p)])

# Aalen-Johansen CIFs and their disclosure decisions come first: the horizons scored and
# evaluated below are limited to those where every modelled cause's CIF is published.
aj_all <- rbindlist(lapply(seq_len(K), function(j) { a <- aj_cif(D$TIME, D$EVENT, sort(unique(c(eval_times, times_req))), j); a[, cause := cause_tab$cause[j]]; a }))
aj_all <- gate_aj_rows(aj_all, D, setNames(cause_tab$code, cause_tab$cause), T_cell)
# Rule I across horizons: CIF(t) - CIF(t0) times N recovers a cause's events in between.
for (j in seq_len(K)) {
  rr <- which(aj_all$cause == cause_tab$cause[j] & aj_all$minimum_cell_count_pass)
  rr <- rr[order(aj_all$time_years[rr])]
  if (length(rr) < 2) next
  keep <- cross_horizon_keep(D$TIME, D$EVENT == j, rep(list(rep(1L, nrow(D))), length(rr)), aj_all$time_years[rr], T_cell)
  bad <- rr[!keep]
  if (length(bad)) aj_all[bad, `:=`(cif = NA_real_, se = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = "horizon_gate")]
}
# Against the member runs: a member publishes its own events by t (risk tables, calibration), so
# member events by t minus the shared first events by t (people whose event j came after another
# T2, or who left the shared cohort), and the matching non-event difference, must be 0 or >= T at
# every published horizon, and between published horizons and the whole-follow-up totals.
for (r in seq_len(K)) {
  lb <- cause_tab$cause[r]
  mem_j <- if (lb %in% causes) match(lb, causes) else if (lb == "OTHER_T2") which(!causes %in% cause_tab$cause) else integer(0)
  if (!length(mem_j)) next
  .dv <- function(t) unlist(lapply(mem_j, function(j) { d <- dt_list[[j]]
    me <- sum(d$PHENO == 1 & d$TIME <= t); fs <- sum(orig_event == j & D$TIME <= t)
    c(me - fs, (nrow(d) - me) - (nrow(D) - fs)) }))
  kept_v <- list(.dv(Inf))
  rr <- which(aj_all$cause == lb & aj_all$minimum_cell_count_pass)
  for (i in rr[order(aj_all$time_years[rr])]) {
    v <- .dv(aj_all$time_years[i])
    ok <- !any(is_small_count(abs(v), T_cell)) && all(vapply(kept_v, function(k) !any(is_small_count(abs(v - k), T_cell)), logical(1)))
    if (ok) kept_v[[length(kept_v) + 1]] <- v
    else aj_all[i, `:=`(cif = NA_real_, se = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = "horizon_gate")]
  }
}
# With the cohort N withheld (n_gate_fail), a CIF at a horizon nobody is censored by is F/N exactly,
# which gives N back.
if (n_gate_fail) {
  for (i in which(aj_all$minimum_cell_count_pass)) if (!any(D$EVENT == 0 & D$TIME <= aj_all$time_years[i]))
    aj_all[i, `:=`(cif = NA_real_, se = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = "horizon_gate")]
}
# Whole-follow-up totals per cause (first_event_distribution, cohort_summary, attrition) count as a
# final horizon: a cause's events by its last published horizon (CIF x N with little censoring,
# top-1 cells exactly) subtracted from its total give its events after that horizon. Walking back
# from the last kept horizon, a horizon is withdrawn while the cause's later events, or everyone
# else's later exits, are 1..T-1.
for (j in seq_len(K)) {
  rr <- which(aj_all$cause == cause_tab$cause[j] & aj_all$minimum_cell_count_pass)
  for (r in rev(rr[order(aj_all$time_years[rr])])) {
    late <- D$TIME > aj_all$time_years[r]
    if (!any(is_small_count(c(sum(late & D$EVENT == j), sum(late & D$EVENT != j)), T_cell))) break
    aj_all[r, `:=`(cif = NA_real_, se = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = "horizon_gate")]
  }
}
W(aj_all, "cif_aalen_johansen")
# Score's AUC x cases x controls (no censoring before t) and the null-model Brier (= F(1 - F)) give
# a cause's events by t back, and top-1 cells are counts of first events by t: only horizons whose
# AJ row passes for every modelled cause are scored / evaluated.
pub_times <- eval_times[vapply(eval_times, function(t) all(vapply(mod_labels, function(lb)
  isTRUE(aj_all[cause == lb & abs(time_years - t) < 1e-9, minimum_cell_count_pass][1]), logical(1))), logical(1))]
# Top-1 tables count every T2 class (modelled or not) by t, and with_event_free's n_eval gives the
# censored and non-T2 exits by t; all of these also have published totals. Top-1 is evaluated only
# where every cause's AJ row passes and the censored / non-T2 exits by and after t are 0 or >= T.
# Excluded rare causes count as censored here: their first events by t are inside the censored
# counts (with_event_free n_eval, censoring survival), so the member check of each excluded cause
# (member events by t minus its first events by t, and the non-event difference; between horizons
# and against the whole follow-up) decides which horizons those may be published at.
excl_j <- which(!causes %in% cause_tab$cause & !"OTHER_T2" %in% cause_tab$cause)
excl_ok <- function(times) {
  ok <- rep(TRUE, length(times)); if (!length(excl_j)) return(ok)
  for (j in excl_j) {
    d <- dt_list[[j]]
    dv <- function(t) { me <- sum(d$PHENO == 1 & d$TIME <= t); fs <- sum(orig_event == j & D$TIME <= t)
                        c(me - fs, (nrow(d) - me) - (nrow(D) - fs)) }
    kept <- list(dv(Inf))
    for (i in order(times)) if (ok[i]) {
      v <- dv(times[i])
      if (!any(is_small_count(abs(v), T_cell)) && all(vapply(kept, function(k) !any(is_small_count(abs(v - k), T_cell)), logical(1))))
        kept[[length(kept) + 1]] <- v else ok[i] <- FALSE
    }
  }
  ok
}
# one chain over every horizon that may publish (top-1 and censoring survival), so the two kept sets
# are consistent with each other
x_keep <- (function(x) x[excl_ok(x)])(sort(unique(c(pub_times, audit$table$time_years))))
pub_times_x <- pub_times[pub_times %in% x_keep]
top1_times <- pub_times_x[vapply(pub_times_x, function(t) {
  all(vapply(cause_tab$cause, function(lb) isTRUE(aj_all[cause == lb & abs(time_years - t) < 1e-9, minimum_cell_count_pass][1]), logical(1))) &&
  { late <- D$TIME > t; nt2 <- !D$EVENT %in% t2_codes
    !any(is_small_count(c(sum(late & D$EVENT == 0), sum(late & nt2), sum(!late & D$EVENT == 0), sum(!late & nt2)), T_cell)) }
}, logical(1))]
# Censoring survival in horizon_audit: G(t) inverts to the number censored by t, so it is published
# only where the censored by t, and between consecutive published horizons, are 0 or >= T.
{
  cz <- D$EVENT == 0; gk <- numeric(0)
  a_times <- sort(unique(audit$table$time_years)); a_times <- a_times[a_times %in% x_keep]
  for (t in a_times) {
    prev <- if (length(gk)) max(gk) else 0
    if (!any(is_small_count(c(sum(cz & D$TIME <= t), sum(cz & D$TIME > prev & D$TIME <= t)), T_cell))) gk <- c(gk, t)
  }
  # the censored total is published too (first_event_distribution): the last horizon also needs
  # 0 or >= T censorings after it
  while (length(gk) && is_small_count(sum(cz & D$TIME > max(gk)), T_cell)) gk <- gk[-length(gk)]
  aud_pub <- copy(audit$table); aud_pub[!time_years %in% gk, ghat := NA_real_]
  W(aud_pub, "horizon_audit")
}
if (length(pub_times) < length(eval_times))
  cat("Disclosure: horizon(s)", paste(setdiff(eval_times, pub_times), collapse = ", "),
      "not scored (a cause's cumulative incidence is withheld there)\n")

# ==============================================================================
# 5. Competing-risk discrimination and prediction error
# ==============================================================================
cat("\nCOMPETING-RISK METRICS (riskRegression::Score)\n----------------------------------------------\n")
key_pairs <- c("C4:C3", "C2:C1", "C3:C0", "C1:C0", if (opt$with_onset) "C5:C4")
sc_auc <- list(); sc_brier <- list(); sc_auc_c <- list(); sc_brier_c <- list()
if (length(pub_times)) {
  for (j in mod_codes) {
    lab <- cause_tab$cause[j]
    s <- score_by_cause(csc[ladder], D, j, lab, pub_times, opt$cens_model, !opt$skip_ci, opt$n_boot, opt$seed, key_pairs)
    if (is.null(s)) next
    sc_auc[[lab]] <- s$auc; sc_brier[[lab]] <- s$brier; sc_auc_c[[lab]] <- s$auc_contrasts; sc_brier_c[[lab]] <- s$brier_contrasts
    cat("  ✓ cause ", lab, "\n", sep = "")
  }
} else cat("  ⚠ no horizon is supported (and published) for every modelled cause; Score() skipped\n")
auc_dt <- rbindlist(sc_auc, fill = TRUE); brier_dt <- rbindlist(sc_brier, fill = TRUE)
auc_c_dt <- rbindlist(sc_auc_c, fill = TRUE); brier_c_dt <- rbindlist(sc_brier_c, fill = TRUE)
if (nrow(auc_dt)) {
  W(auc_dt, "rr_auc_by_time"); W(auc_c_dt, "rr_auc_contrasts")
  iauc <- trapezoid_integrate(auc_dt, "AUC", 0.5, c("cause", "model")); setnames(iauc, "integrated", "iAUC_at_tau")
  W(iauc, "rr_iauc_by_time")
}
if (nrow(brier_dt)) {
  if ("IBS" %in% names(brier_dt)) setnames(brier_dt, "IBS", "IBS_score_from_first_horizon")
  W(brier_dt, "rr_brier_curve"); W(brier_c_dt, "rr_brier_contrasts")
  ibs <- trapezoid_integrate(brier_dt, "Brier", 0, c("cause", "model")); setnames(ibs, "integrated", "IBS_at_tau")
  ibs[, ibs_source := "trapezoid_from_0"]
  W(ibs, "rr_ibs_by_time")
}
if (nrow(auc_c_dt)) { cat("\nΔAUC C4 vs C3:\n"); print(auc_c_dt[contrast_label == "C4:C3", intersect(c("cause", "time_years", "delta.AUC", "lower", "upper", "p"), names(auc_c_dt)), with = FALSE]) }

# ==============================================================================
# 6. Predicted CIFs: calibration, top-1 next event, relative probabilities
# ==============================================================================
cat("\nPREDICTED CUMULATIVE INCIDENCE\n------------------------------\n")
cif_pred <- list()   # cif_pred[[model]][[time]] = n x K matrix
if (length(eval_times)) for (m in ladder) {
  cif_pred[[m]] <- lapply(seq_along(eval_times), function(ti) {
    mat <- sapply(seq_len(K), function(j) as.numeric(riskRegression::predictRisk(csc[[m]], newdata = D, times = eval_times[ti], cause = j)))
    if (!is.matrix(mat)) mat <- matrix(mat, ncol = K)
    colnames(mat) <- cause_tab$cause; mat
  })
  tot <- max(vapply(cif_pred[[m]], function(mm) max(rowSums(mm), na.rm = TRUE), numeric(1)))
  if (!is.finite(tot) || tot > 1 + 1e-6) stop("Sum of predicted CIFs exceeds 1 for model ", m, " (", tot, ")")
  cat("  ✓ ", m, ": max sum of CIFs over causes = ", sprintf("%.4f", tot), "\n", sep = "")
}

# --- calibration ----------------------------------------------------------------
cal_groups <- list(); cal_metrics <- list(); cal_members <- list()
for (m in intersect(c("C2", "C4"), ladder)) for (ti in seq_along(eval_times)) for (j in mod_codes) {
  r <- decile_calibration_cif(cif_pred[[m]][[ti]][, j], D$TIME, D$EVENT, j, eval_times[ti], opt$calibration_groups, opt$min_cell_count)
  if (is.null(r)) next
  cal_members[[length(cal_members) + 1]] <- list(m = m, j = j, t = eval_times[ti], g = r$group_of_row)
  cal_groups[[length(cal_groups) + 1]] <- cbind(data.table(cause = cause_tab$cause[j], model = m, time_years = eval_times[ti]), r$groups)
  cal_metrics[[length(cal_metrics) + 1]] <- cbind(data.table(cause = cause_tab$cause[j], model = m), r$metrics)
}
cal_groups <- rbindlist(cal_groups); cal_metrics <- rbindlist(cal_metrics)
# Rule I across horizons (same check as stage 05): per model x cause, a horizon's deciles are
# kept only if every block of the coarsest common partition with each earlier kept horizon has
# 0 or >= T cause events and other exits in between.
if (length(cal_members)) {
  ck <- rbindlist(lapply(seq_along(cal_members), function(i) data.table(i = i, m = cal_members[[i]]$m, j = cal_members[[i]]$j, t = cal_members[[i]]$t)))
  drop <- list()
  for (key in unique(ck[, paste(m, j)])) {
    x <- ck[paste(m, j) == key][order(t)]
    keep <- cross_horizon_keep(D$TIME, D$EVENT == x$j[1], lapply(x$i, function(i) cal_members[[i]]$g), x$t, T_cell)
    if (any(!keep)) drop[[length(drop) + 1]] <- data.table(model = x$m[!keep], cause = cause_tab$cause[x$j[1]], time_years = x$t[!keep])
  }
  if (length(drop)) {
    drop <- rbindlist(drop)
    cal_groups <- cal_groups[!paste(model, cause, time_years) %in% drop[, paste(model, cause, time_years)]]
    cal_metrics <- cal_metrics[!paste(model, cause, time_years) %in% drop[, paste(model, cause, time_years)]]
  }
}
# A cause x horizon whose AJ CIF is withheld publishes no calibration either (its groups add up to it).
if (nrow(cal_groups)) {
  aj_ok <- aj_all[minimum_cell_count_pass == TRUE, paste(cause, signif(time_years, 10))]
  cal_groups <- cal_groups[paste(cause, signif(time_years, 10)) %in% aj_ok]
  cal_metrics <- cal_metrics[paste(cause, signif(time_years, 10)) %in% aj_ok]
}
# With the cohort N withheld, a group's observed CIF and its standard error (e/n, F(1-F)/n with
# no censoring) give its size back, and the sizes add up to N: no group rows are published then.
if (nrow(cal_groups)) {
  if (n_gate_fail) cat("  Disclosure: calibration groups withheld (the cohort N is withheld)\n")
  else W(cal_groups[, !"var_O"], "calibration_by_cause")
  W(cal_metrics, "calibration_metrics_by_cause")
}

# --- top-1 next event -----------------------------------------------------------
top1 <- list(); conf <- list()
if (length(top1_times) && length(t2_codes) >= 2) {
  # Rule I across horizons: a cell at t minus the same cell at t0 counts first events of one cause
  # (or exits from the event-free class) in between among people with the same predicted class.
  # Per model x definition, a horizon is kept only if, against every earlier kept horizon, each
  # block of the predicted-class groupings has 0 or >= T events of every T2 cause and 0 or >= T
  # other exits (censorings, other events) in between.
  t1_kept <- list()
  .pred_class <- function(mat, def) {
    if (def == "with_event_free") max.col(cbind(mat[, t2_codes, drop = FALSE], pmax(0, 1 - rowSums(mat))), ties.method = "first")
    else max.col(mat[, t2_codes, drop = FALSE], ties.method = "first")
  }
  # Checked against the kept horizons of EVERY definition of the model: with_event_free's T2 cells
  # equal event_only's when nobody is predicted event-free, so they can be differenced across both.
  .cross_ok <- function(m, g, t) {
    prev <- unlist(lapply(c("event_only", "event_only_ipcw", "with_event_free"), function(d) t1_kept[[paste(m, d)]]), recursive = FALSE)
    for (pv in prev) for (ind in c(lapply(t2_codes, function(c) D$EVENT == c), list(!D$EVENT %in% t2_codes)))
      if (!cross_horizon_keep(D$TIME, ind, list(pv$g, g), c(pv$t, t), T_cell)[2]) return(FALSE)
    TRUE
  }
  for (ti in which(eval_times %in% top1_times)) for (def in c("event_only", "event_only_ipcw", "with_event_free")) {
    res <- list(); pcls <- list()
    for (m in ladder) {
      mat <- cif_pred[[m]][[ti]]; surv_t <- pmax(0, 1 - rowSums(mat))
      res[[m]] <- top1_accuracy(mat[, t2_codes, drop = FALSE], surv_t, D$TIME, D$EVENT, eval_times[ti], t2_codes, t2_labels, def)
      pcls[[m]] <- .pred_class(mat, def)
    }
    # Disclosure: accuracy x n_eval, the class sizes and the confusion cells are counts. A
    # (model, horizon, definition) passes only when the evaluation set, every observed class,
    # the correct and incorrect totals and every confusion cell are 0 or >= T; a comparison
    # with C3 / C0 also needs both discordant counts 0 or >= T.
    top1_ok <- vapply(ladder, function(m) {
      cf <- res[[m]]$confusion; ne <- sum(cf$N); nc <- sum(cf[observed == predicted, N])
      cls <- cf[, .(N = sum(N)), by = observed]$N
      !any(is_small_count(c(ne, nc, ne - nc, cls, cf$N), T_cell))
    }, logical(1))
    cross_ok <- vapply(ladder, function(m) .cross_ok(m, pcls[[m]], eval_times[ti]), logical(1))
    # Same horizon, two definitions: a with_event_free T2 prediction is also the event_only one, so
    # event_only cell (c, p) minus with_event_free cell (c, p) counts cause-c events predicted p by
    # event_only and event-free by with_event_free. Those counts must be 0 or >= T when both publish.
    if (def == "with_event_free") {
      elig_t <- D$EVENT %in% t2_codes & D$TIME <= eval_times[ti]
      for (m in ladder) if (isTRUE(eo_ok[[m]]) && top1_ok[[m]] && cross_ok[[m]]) {
        moved <- elig_t & pcls[[m]] == length(t2_codes) + 1L
        cnt <- table(factor(D$EVENT[moved], levels = t2_codes), factor(eo_pcls[[m]][moved], levels = seq_along(t2_codes)))
        if (any(is_small_count(as.vector(cnt), T_cell))) cross_ok[[m]] <- FALSE
      }
    }
    for (m in ladder) if (top1_ok[[m]] && cross_ok[[m]])
      t1_kept[[paste(m, def)]] <- c(t1_kept[[paste(m, def)]], list(list(g = pcls[[m]], t = eval_times[ti])))
    top1_ok <- top1_ok & cross_ok
    # with_event_free's evaluation set is N minus the censored / non-T2 exits by t: N when nobody has
    # left, and its cells add up to it, so it is not published while the cohort N is withheld.
    if (def == "with_event_free" && n_gate_fail) top1_ok[] <- FALSE
    if (def == "event_only") { eo_ok <- top1_ok; eo_pcls <- pcls }
    disc_ok <- function(m, ref) {
      e <- res[[m]]$elig; a <- sum(res[[m]]$correct[e] & !res[[ref]]$correct[e]); b <- sum(!res[[m]]$correct[e] & res[[ref]]$correct[e])
      !any(is_small_count(c(a, b), T_cell))
    }
    for (m in ladder) {
      row <- copy(res[[m]]$row); row[, model := m]
      row[, delta_vs_C3 := accuracy - res[["C3"]]$row$accuracy]
      row[, mcnemar_p_vs_C3 := if (m == "C3") NA_real_ else mcnemar_exact(res[[m]]$correct, res[["C3"]]$correct, res[[m]]$elig)]
      row[, delta_vs_C0 := accuracy - res[["C0"]]$row$accuracy]
      row[, `:=`(minimum_cell_count_pass = top1_ok[[m]], suppression_reason = if (top1_ok[[m]]) NA_character_ else if (!cross_ok[[m]]) "horizon_gate" else "small_cell")]
      if (!top1_ok[[m]]) row[, c("n_eval", "accuracy", "majority_baseline") := NA]
      if (!top1_ok[[m]] || !top1_ok[["C3"]] || (m != "C3" && !disc_ok(m, "C3"))) row[, c("delta_vs_C3", "mcnemar_p_vs_C3") := NA_real_]
      if (!top1_ok[[m]] || !top1_ok[["C0"]] || (m != "C0" && !disc_ok(m, "C0"))) row[, delta_vs_C0 := NA_real_]
      top1[[length(top1) + 1]] <- row
      cf <- copy(res[[m]]$confusion); cf[, `:=`(model = m, time_years = eval_times[ti], definition = def)]
      cf[, `:=`(minimum_cell_count_pass = top1_ok[[m]], suppression_reason = if (top1_ok[[m]]) NA_character_ else if (!cross_ok[[m]]) "horizon_gate" else "partition")]
      if (!top1_ok[[m]]) cf[, N := NA_integer_]
      conf[[length(conf) + 1]] <- cf
    }
  }
  top1 <- rbindlist(top1); setcolorder(top1, c("model", "time_years", "definition"))
  conf <- rbindlist(conf); setnames(conf, "N", "n_cell")
  W(top1, "top1_accuracy"); W(conf, "top1_confusion")
  cat("\nTop-1 accuracy (event_only; withheld cells shown as NA):\n"); print(top1[definition == "event_only", .(model, time_years, n_eval, accuracy, majority_baseline, delta_vs_C3, mcnemar_p_vs_C3)])
} else {
  top1 <- NULL
  # No horizon where every T2 cause's CIF and the censoring counts can be published: say so
  # explicitly rather than leaving the tables out.
  if (length(eval_times) && length(t2_codes) >= 2) {
    ph <- data.table(model = NA_character_, time_years = NA_real_, definition = NA_character_, n_eval = NA_integer_,
                     accuracy = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = "horizon_gate")
    W(ph, "top1_accuracy"); W(ph[, .(model, time_years, definition, minimum_cell_count_pass, suppression_reason)], "top1_confusion")
    cat("\nTop-1 accuracy withheld: no horizon where every T2 cause's cumulative incidence is published\n")
  }
}

# --- relative-probability profiles (reference individual, C4) --------------------
prof <- NULL; by_dec <- NULL
if (length(eval_times) && "C4" %in% ladder) {
  ref_cols <- unique(c(covs, intersect(index_cols, names(D))))
  nd0 <- reference_newdata(D, ref_cols)
  for (v in prs_all) nd0[[v]] <- 0
  prof <- rbindlist(lapply(mod_codes, function(j) {
    pv <- paste0("Progression_std_", cause_tab$cause[j])
    nd <- nd0[rep(1, 5)]; nd[[pv]] <- seq(-2, 2, by = 1)
    rbindlist(lapply(seq_along(eval_times), function(ti) {
      mat <- sapply(seq_len(K), function(k) as.numeric(riskRegression::predictRisk(csc[["C4"]], newdata = nd, times = eval_times[ti], cause = k)))
      if (!is.matrix(mat)) mat <- matrix(mat, ncol = K)
      rel <- mat[, t2_codes, drop = FALSE] / pmax(rowSums(mat[, t2_codes, drop = FALSE]), 1e-12)
      rbindlist(lapply(seq_len(K), function(k) data.table(prs_varied = pv, sd_value = nd[[pv]], time_years = eval_times[ti],
                                                          cause = cause_tab$cause[k], cif = mat[, k],
                                                          relative_prob = if (k %in% t2_codes) rel[, match(k, t2_codes)] else NA_real_)))
    }))
  }))
  # A cause with 1..T-1 first events: its predicted CIFs (summed over people) reproduce the count.
  if (length(fail_causes)) prof[cause %in% fail_causes, `:=`(cif = NA_real_, relative_prob = NA_real_)]
  W(prof, "relative_probability_profiles")
  by_dec <- rbindlist(lapply(mod_codes, function(j) {
    pv <- paste0("Progression_std_", cause_tab$cause[j])
    dec <- cut(D[[pv]], breaks = unique(quantile(D[[pv]], probs = seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE)
    rbindlist(lapply(which(eval_times %in% pub_times), function(ti) {
      mat <- cif_pred[["C4"]][[ti]]; rel <- mat[, t2_codes, drop = FALSE] / pmax(rowSums(mat[, t2_codes, drop = FALSE]), 1e-12)
      rbindlist(lapply(sort(unique(dec)), function(g) { idx <- dec == g
        rbindlist(lapply(seq_len(K), function(k) data.table(prs_of_decile = pv, decile = g, n = sum(idx), time_years = eval_times[ti],
                                                            cause = cause_tab$cause[k], mean_cif = mean(mat[idx, k]),
                                                            mean_relative_prob = if (k %in% t2_codes) mean(rel[idx, match(k, t2_codes)]) else NA_real_)))
      }))
    }))
  }))
  # Only horizons where every cause's CIF is published: n x mean predicted CIF summed over deciles
  # is close to a cause's events by t.
  by_dec <- suppress_small_cells(by_dec, "n", opt$min_cell_count, c("mean_cif", "mean_relative_prob"))
  if (length(fail_causes)) by_dec[cause %in% fail_causes, `:=`(mean_cif = NA_real_, mean_relative_prob = NA_real_)]
  W(by_dec, "relative_probability_by_decile")
}

# ==============================================================================
# 7. Cohort description, stage-01 cross-check, run status
# ==============================================================================
# Member N / events and the median event time are not published here: the member runs publish
# their own N and events, and a difference of 1..T-1 to the shared cohort would be a derivable
# count (checked below); a sample median of event times is an individual's value.
cohort_summary <- rbindlist(lapply(seq_len(J), function(j) {
  p <- pairs[[j]]; cz <- causes[j]; code <- if (cz %in% cause_tab$cause) cause_tab[cause == cz, code] else NA_integer_
  ev_in <- sum(D[[paste0("PHENO_", cz)]] == 1); fe_j <- if (is.na(code)) NA_integer_ else sum(D$EVENT == code)
  # A merged / excluded rare cause has no first-event count of its own here; events_not_first is
  # then not published (it would recover that count from events_in_cohort).
  data.table(trajectory = p$meta$label, cause = cz, N_in_cohort = nrow(D), events_in_cohort = ev_in, first_events = fe_j,
             events_not_first = if (is.na(fe_j)) NA_integer_ else ev_in - fe_j,
             .member_diff_small = isTRUE(member_diff_bad[[cz]]))
}))
cohort_summary[, `:=`(minimum_cell_count_pass = TRUE, suppression_reason = NA_character_)]
{
  bad <- is_small_count(cohort_summary$events_in_cohort, T_cell) | is_small_count(cohort_summary$first_events, T_cell) |
         is_small_count(cohort_summary$events_not_first, T_cell) | cohort_summary$cause %in% count_blank
  diffbad <- cohort_summary$.member_diff_small & !bad
  cohort_summary[bad | diffbad, c("events_in_cohort", "first_events", "events_not_first") := NA]
  cohort_summary[bad, `:=`(minimum_cell_count_pass = FALSE, suppression_reason = "small_cell")]
  cohort_summary[diffbad, `:=`(minimum_cell_count_pass = FALSE, suppression_reason = "difference_to_member_run")]
  cohort_summary[, .member_diff_small := NULL]
}
W(cohort_summary, "cohort_summary")
fed <- copy(cause_tab)[, .(cause, type, n_first_events, pct_cohort = 100 * n_first_events / nrow(D),
                          pct_of_events = 100 * n_first_events / sum(D$EVENT > 0), is_rare, action)]
fed <- rbind(fed, data.table(cause = "none (censored)", type = "censored", n_first_events = sum(D$EVENT == 0),
                             pct_cohort = 100 * mean(D$EVENT == 0), pct_of_events = NA_real_, is_rare = FALSE, action = ""))
fed[, `:=`(minimum_cell_count_pass = TRUE, suppression_reason = NA_character_)]
if (n_gate_fail) fed[, pct_cohort := NA_real_]   # n / pct_cohort would give the withheld cohort N
if (length(count_blank) || censored_fail) {   # withheld rows lose their percentages too (pct x N = count)
  fed[cause %in% count_blank, `:=`(n_first_events = NA, pct_cohort = NA_real_, pct_of_events = NA_real_,
                                   minimum_cell_count_pass = FALSE, suppression_reason = "group_events")]
  fed[type == "censored", `:=`(n_first_events = NA, pct_cohort = NA_real_, minimum_cell_count_pass = FALSE,
                               suppression_reason = "complement_counts")]
  fed[, pct_of_events := NA_real_]   # n / pct_of_events would recover the withheld total
}
W(fed, "first_event_distribution")
att_pub <- copy(attrition)
if (totals_blank) att_pub[, events_remaining := NA_integer_]
att_pub <- coarsen_attrition(att_pub, T_cell)
# Rule D against the member runs: a published N that differs from a member's own N by 1..T-1.
memN <- vapply(pairs, function(p) as.integer(p$meta$n_obs), integer(1))
for (i in seq_len(nrow(att_pub))) {
  v <- suppressWarnings(as.numeric(att_pub$N_remaining[i]))
  if (is.finite(v) && any(is_small_count(abs(memN - v), T_cell))) att_pub[i, N_remaining := NA]
}
if (n_gate_fail) att_pub[stage != "union_of_members", N_remaining := NA]
# The union of the members is at least each member's N, so it can sit within 1..T-1 of a member's
# earlier published attrition rows (PRS loaded, phenotype matched), which are not available here:
# it is not published.
att_pub[stage == "union_of_members", N_remaining := NA]
write_table(att_pub, opt$outdir, prefix, "attrition")
ties_blank <- FALSE
if (!is.null(fe$tie_pairs)) {   # all-or-none: the pairs sum to the tie total
  tp <- suppress_partition_all_or_none(copy(fe$tie_pairs), "n_ties", T_cell)
  ties_blank <- !all(tp$minimum_cell_count_pass)
  W(tp, "tie_pairs")
}
if (!is.null(death_summary)) W(suppress_small_cells(copy(death_summary), c("n_linked", "n_death_events", "n_death_before_exit", "n_death_after_exit", "n_death_after_T2"), opt$min_cell_count), "death_linkage")
fu <- survfit(Surv(TIME, as.integer(EVENT == 0)) ~ 1, data = D)
timing <- data.table(hub = opt$hub, analysis_mode = mode, n_cohort = nrow(D),
                     n_first_events = if (totals_blank) NA_integer_ else sum(D$EVENT > 0),
                     n_causes_total = K, n_causes_modelled = length(mod_codes),
                     median_followup_reverseKM = unname(summary(fu)$table["median"]),
                     n_ties = fe$summary$n_ties, n_inconsistent_censoring = fe$summary$n_inconsistent_censoring,
                     n_censored_before_event = fe$summary$n_censored_before_event, tie_rule = opt$tie_rule)
timing <- suppress_small_cells(timing, c("n_ties", "n_inconsistent_censoring", "n_censored_before_event"), opt$min_cell_count)
if (ties_blank) timing[, n_ties := NA_integer_]
W(timing, "timing_qc")

crosscheck <- rbindlist(lapply(seq_len(J), function(j) {
  p <- pairs[[j]]; ref <- stage01_reference(p, adjusted = prog_role == "progression_adj"); cz <- causes[j]
  code <- if (cz %in% cause_tab$cause) cause_tab[cause == cz, code] else NA_integer_
  modelled <- !is.na(code) && code %in% mod_codes
  c2 <- if (modelled) all_coefs[model_id == "C2" & cause == cz & variable == paste0("Progression_std_", cz)] else NULL
  c2o <- if (modelled) all_coefs[model_id == "C2" & cause == cz & variable == paste0("Outcome_std_", cz)] else NULL
  data.table(trajectory = p$meta$label, cause = cz, modelled = modelled,
             stage01_N = ref$n, stage01_events = ref$n_events, shared_N = nrow(D),
             shared_first_events = if (is.na(code) || cz %in% count_blank) NA_integer_ else sum(D$EVENT == code),
             stage01_M5_progression_coef = ref$M5_prog_coef, stage01_M5_progression_se = ref$M5_prog_se,
             C2_progression_coef = if (!is.null(c2) && nrow(c2)) c2$coef else NA_real_,
             C2_progression_se   = if (!is.null(c2) && nrow(c2)) c2$se_coef else NA_real_,
             stage01_M5_outcome_coef = ref$M5_outc_coef, C2_outcome_coef = if (!is.null(c2o) && nrow(c2o)) c2o$coef else NA_real_,
             stage01_M0_cindex = ref$M0_cindex,
             C0_cindex = if (!is.na(code) && !cz %in% fail_causes) cause_models[model_id == "C0" & cause == cz, concordance] else NA_real_,
             stage01_M5_vs_M2_p = ref$M5_vs_M2_p, C2_vs_C1_p = if (modelled) lrt[cause == cz & test == "C2_vs_C1", p] else NA_real_)
}))
W(crosscheck, "stage01_crosscheck")

run_status <- data.table(
  hub = opt$hub, analysis_mode = mode, progression_score = opt$progression_score, n_members = J, n_cohort = nrow(D),
  n_first_events = if (totals_blank) NA_integer_ else sum(D$EVENT > 0),
  causes_modelled = paste(mod_labels, collapse = "+"),
  causes_rare = paste(cause_tab[is_rare == TRUE, cause], collapse = "+"), rare_cause_action = opt$rare_cause_action,
  causes_low_epv = paste(low_epv$cause, collapse = "+"),
  death_modelled = death_modelled, tie_rule = opt$tie_rule,
  horizons = paste(eval_times, collapse = ","),
  C4_vs_C3_available = all(is.finite(lrt[test == "C4_vs_C3" & cause != "ALL_joint", p])),
  C2_vs_C1_available = all(is.finite(lrt[test == "C2_vs_C1" & cause != "ALL_joint", p])),
  matched_vs_cross_available = all(!is.na(classif$class)),
  score_available = nrow(auc_dt) > 0 && nrow(auc_c_dt) > 0,
  calibration_available = nrow(cal_metrics) > 0,
  top1_available = !is.null(top1) && nrow(top1) > 0)
run_status[, run_complete := C4_vs_C3_available & matched_vs_cross_available & score_available]
W(run_status, "run_status")

# ==============================================================================
# 8. Figures
# ==============================================================================
if (opt$make_plots) {
  fmts <- csv_list(opt$plot_formats)
  th <- theme_bw(base_size = 12) + theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold"))
  # HR matrix (C4, progression PRS x cause)
  if (nrow(mvc)) {
    mvc[, stars := ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))]
    g <- ggplot(mvc, aes(x = prs_trajectory, y = cause, fill = coef)) + geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.2f%s", HR, stars)), size = 3) +
      scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, name = "log HR / SD") +
      labs(x = "Progression PRS (T1 -> T2)", y = "Cause-specific hazard of first T2", title = paste0(opt$hub, ": matched vs cross progression PRS (C4)")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_hr_matrix.png")), 8, 5, 300, fmts)
  }
  if (nrow(auc_dt)) {
    g <- ggplot(auc_dt[model %in% c("C0", "C3", "C4")], aes(x = time_years, y = AUC, colour = model)) +
      geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.15, colour = NA) + geom_line(linewidth = 1) + geom_point() +
      facet_wrap(~cause) + labs(x = "Years since index", y = "Competing-risk AUC(t)", title = paste0(opt$hub, ": cause-specific discrimination")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_auc_by_cause.png")), 9, 5, 300, fmts)
    g <- ggplot(brier_dt[model %in% c("Null model", "C0", "C3", "C4")], aes(x = time_years, y = Brier, colour = model)) +
      geom_line(linewidth = 1) + geom_point() + facet_wrap(~cause, scales = "free_y") +
      labs(x = "Years since index", y = "Competing-risk Brier(t)", title = paste0(opt$hub, ": cause-specific prediction error")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_brier_by_cause.png")), 9, 5, 300, fmts)
  }
  aj_plot <- aj_all[is.finite(cif)]
  if (nrow(aj_plot)) {
    g <- ggplot(aj_plot, aes(x = time_years, y = cif, fill = cause)) + geom_area(alpha = 0.85, colour = "white") +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      labs(x = "Years since index", y = "Cumulative incidence of first downstream event", title = paste0(opt$hub, ": Aalen-Johansen CIF by cause")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_cif_stacked.png")), 7, 5, 300, fmts)
  }
  if (nrow(cal_groups) && !n_gate_fail) for (cz in mod_labels) {
    g <- ggplot(cal_groups[cause == cz & model == "C4"], aes(x = pred_cif, y = obs_cif)) + geom_abline(linetype = 2, colour = "grey50") +
      geom_errorbar(aes(ymin = pmax(0, obs_cif - 1.96 * obs_se), ymax = obs_cif + 1.96 * obs_se), width = 0, colour = "grey60") +
      geom_point(colour = "#2c7fb8", size = 2) + facet_wrap(~time_years, labeller = label_both, scales = "free") +
      labs(x = "Predicted CIF (C4)", y = "Observed CIF (Aalen-Johansen)", title = paste0(opt$hub, " -> ", cz, ": calibration by decile")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_calibration_", cz, ".png")), 9, 6, 300, fmts)
  }
  if (!is.null(prof) && nrow(prof)) {
    pd <- prof[!is.na(relative_prob) & time_years == max(eval_times)]
    g <- ggplot(pd, aes(x = sd_value, y = relative_prob, colour = cause)) + geom_line(linewidth = 1) + geom_point() +
      facet_wrap(~prs_varied) + scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      labs(x = "Progression PRS (SD units; other PRS at 0)", y = paste0("Relative probability of next event by ", max(eval_times), " y"),
           title = paste0(opt$hub, ": how each progression PRS shifts the next-event mix (C4)")) + th
    save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t1_relative_probability.png")), 9, 5, 300, fmts)
  }
  cat("  ✓ figures written\n")
}

# ==============================================================================
# 9. Save
# ==============================================================================
saveRDS(D, file.path(opt$outdir, paste0(prefix, "data_merged.rds")))
saveRDS(list(csc = csc, supporting = supp, cause_table = cause_tab, ladder = ladder, model_covs = model_covs,
             eval_times = eval_times, prs_lookup = prs_lookup, options = opt, members = trajs,
             timestamp = Sys.time()), file.path(opt$outdir, paste0(prefix, "fitted_csc.rds")))
if (length(cif_pred)) saveRDS(cif_pred, file.path(opt$outdir, paste0(prefix, "predicted_cif.rds")))
cat("\nRUN COMPLETE:", if (run_status$run_complete) "yes" else "NO", "\nEnd:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
