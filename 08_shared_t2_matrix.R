#!/usr/bin/env Rscript
# ==============================================================================
# 08_shared_t2_matrix.R - Shared-T2 design: matched vs cross progression PRS
# ==============================================================================
# Several index diseases T1_1..T1_K converge on the same downstream outcome T2
# (e.g. heart failure after CAD, MI, hypertension, T2D, obesity, angina). Within
# each T1_i cohort (its stage-01 processed data), this stage asks whether the
# MATCHED progression PRS (T1_i -> T2) carries information beyond the CROSS
# progression PRSs (T1_k -> T2, k != i) for the same outcome, and how homogeneous
# the matched effect is across upstream diseases.
#
# Per cohort i (Surv(START, STOP, PHENO), stage-01 covariate terms):
#   S0  covariates
#   S1  S0 + outcome PRS (== stage-01 M2)
#   S2  S1 + matched progression PRS (== stage-01 M5)   -> S2 vs S1 reproduces M5 vs M2
#   S3  S1 + ALL K progression PRS                     -> S3 vs S4 = matched beyond cross (primary)
#   S4  S1 + cross progression PRS only                -> S3 vs S2 = cross beyond matched
#   S1k S1 + one cross PRS at a time (single-add HRs)
# Cross scores are read from the raw .sscore files (they are absent from other
# cohorts' processed data), oriented with the member's recorded --prs_signs, and
# standardised within cohort i. The re-standardised matched score must agree with
# the cohort's own Progression_std (a file-mapping check).
#
# Author: Ying Wang (yiwang@broadinstitute.org)
# ==============================================================================

.PRS_MIN_VERSIONS <- c(optparse="1.7.0", data.table="1.14.0", survival="3.5", ggplot2="3.4.0", splines="0")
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
invisible(lapply(c("optparse", "data.table", "survival", "splines", "ggplot2"), load_package))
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

option_list <- list(
  make_option("--hub", type="character", default=NULL, help="Shared downstream outcome T2 (e.g. HEARTFAIL) [required]"),
  make_option("--trajectories", type="character", default=NULL, help="Comma-separated member trajectories T1_k to HUB [required]"),
  make_option("--fitted_models", type="character", default=NULL, help="Comma-separated stage-01 fitted_models.rds (same order)"),
  make_option("--data_processed", type="character", default=NULL, help="Comma-separated stage-01 data_processed.rds (same order)"),
  make_option("--progression_prs_files", type="character", default=NULL, help="Comma-separated raw progression .sscore files, one per member (same order)"),
  make_option("--also_require_prs_files", type="character", default=NULL,
              help="Optional comma-separated .sscore files, one per member: people lacking any of these are dropped too (the driver passes the other progression score, so the original and adjusted passes analyse the same people)"),
  make_option("--prs_score_col", type="character", default="SCORE1_SUM", help="Score column in the .sscore files [SCORE1_SUM]"),
  make_option("--id_col", type="character", default="IID", help="ID column in the .sscore files [IID]"),
  make_option("--prs_signs", type="character", default=NULL, help="Optional comma-separated +1/-1 per member progression score (default: member's recorded --prs_signs)"),
  make_option("--min_events_per_cohort", type="integer", default=50L, help="Cohorts with fewer events are skipped (never below --min_cell_count) [50]"),
  make_option("--progression_score", type="character", default="original",
              help="original | adjusted: use the collider-bias-adjusted progression scores (--progression_prs_files must then be the adjusted .sscore files, and every member must have been fitted with --progression-adj-prs-file) [original]"),
  make_option("--alpha", type="numeric", default=0.05, help="Significance level of the matched-vs-cross classification [0.05]"),
  make_option("--min_cell_count", type="integer", default=10L, help="Disclosure threshold T: a cohort's N and events are withheld when 1..T-1 people or events were dropped for a missing cross score [10]"),
  make_option("--seed", type="integer", default=42L, help="Random seed [42]"),
  make_option("--make_plots", action="store_true", default=FALSE),
  make_option("--plot_formats", type="character", default="png", help="Figure formats, comma-separated [png]"),
  make_option("--cohort", type="character", default=NULL, help="Cohort label for the prefix [from the member runs]"),
  make_option("--ancestry", type="character", default=NULL, help="Ancestry label for the prefix [from the member runs]"),
  make_option("--prs_method", type="character", default=NULL, help="PRS method label for the prefix [from the member runs]"),
  make_option("--prefix", type="character", default="", help="Output prefix stem (the driver passes it)"),
  make_option("--outdir", type="character", default="output", help="Output directory [output]"),
  make_option("--verbose", action="store_true", default=TRUE)
)
opt <- parse_args(OptionParser(option_list = option_list, description = "Shared-T2 design: matched vs cross progression PRS across upstream cohorts"))
for (req in c("hub", "trajectories", "fitted_models", "data_processed", "progression_prs_files"))
  if (is.null(opt[[req]])) stop("--", req, " is required")
trajs <- csv_list(opt$trajectories); fm_files <- csv_list(opt$fitted_models); dp_files <- csv_list(opt$data_processed)
prs_files <- csv_list(opt$progression_prs_files)
K <- length(trajs)
if (K < 2) stop("At least two member trajectories are required")
if (length(fm_files) != K || length(dp_files) != K || length(prs_files) != K)
  stop("--fitted_models, --data_processed and --progression_prs_files must each list one entry per trajectory")
also_files <- if (is.null(opt$also_require_prs_files)) character(0) else csv_list(opt$also_require_prs_files)
if (length(also_files) && length(also_files) != K) stop("--also_require_prs_files must list one entry per trajectory")
opt$progression_score <- match.arg(opt$progression_score, c("original", "adjusted"))
T_cell <- opt$min_cell_count
if (opt$min_events_per_cohort < T_cell) opt$min_events_per_cohort <- T_cell
set.seed(opt$seed)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
pairs <- Map(load_stage01_pair, fm_files, dp_files, trajs); names(pairs) <- trajs
meta1 <- pairs[[1]]$meta
cohort   <- opt$cohort     %||% meta1$options$cohort     %||% ""
ancestry <- opt$ancestry   %||% meta1$options$ancestry   %||% ""
method   <- opt$prs_method %||% meta1$options$prs_method %||% ""
mode <- meta1$mode
if (nzchar(opt$prefix)) prefix <- paste0(opt$prefix, "_08_shared_t2_") else {
  parts <- c(cohort, ancestry, method, paste0("sharedT2_", opt$hub)); parts <- parts[nzchar(parts)]
  if (!identical(mode, "gwas_aligned")) parts <- c(parts, mode)
  prefix <- paste0(paste(parts, collapse = "_"), "_08_shared_t2_")
}
log_file <- file.path(opt$outdir, paste0(prefix, "log.txt"))
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output", split = opt$verbose); sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(type = "output"); close(log_con) }, add = TRUE)
cat("==============================================================================\n")
cat("08_shared_t2_matrix.R  |  hub T2:", opt$hub, " | members:", paste(trajs, collapse = ", "), "\n")
cat("Start:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | prefix:", prefix, "\n")
cat("==============================================================================\n\n")
W <- function(dt, name) write_table(dt, opt$outdir, prefix, name)
prog_role <- progression_role(pairs, opt$progression_score); adjusted <- prog_role == "progression_adj"
adj_check <- progression_adj_check(pairs)
covsets <- vapply(pairs, function(p) paste(c(p$meta$covs, p$meta$age_term, p$meta$strata_term), collapse = " + "), character(1))
same_covs <- length(unique(covsets)) == 1L
if (!same_covs) cat("  ⚠ members use different covariate / spline / strata terms; cohort estimates are not on a common model, so the pooled HRs are descriptive:\n",
                    paste0("    ", names(covsets), ": ", covsets, collapse = "\n"), "\n", sep = "")

modes <- vapply(pairs, function(p) p$meta$mode, character(1))
if (length(unique(modes)) > 1) stop("Members were run in different analysis modes: ", paste(unique(modes), collapse = ", "))
t2s <- vapply(pairs, function(p) p$meta$traj$T2, character(1)); t1s <- vapply(pairs, function(p) p$meta$traj$T1, character(1))
if (any(t2s != opt$hub)) cat("  ⚠ trajectory T2 names differ from --hub:", paste(unique(t2s), collapse = ","), "\n")
if (anyDuplicated(t1s)) stop("Upstream T1 names must be unique: ", paste(t1s, collapse = ","))
prog_labels <- paste0("Prog_", t1s)   # PRS_T1T2[T1_k -> hub]
sign_label <- if (adjusted) "ProgressionAdj" else "Progression"
signs <- if (!is.null(opt$prs_signs)) as.numeric(csv_list(opt$prs_signs)) else
  vapply(pairs, function(p) if (sign_label %in% p$meta$prs_signs) -1 else 1, numeric(1))
if (length(signs) != K || !all(signs %in% c(-1, 1))) stop("--prs_signs must give K values in {-1, 1}")
cat("  progression scores:", paste(sprintf("%s(%+d)", prog_labels, as.integer(signs)), collapse = ", "), "\n")

# ==============================================================================
# Per-cohort fits
# ==============================================================================
coefs <- list(); lrt <- list(); mstats <- list(); consist <- list(); cohort_sum <- list(); classif <- list(); cors <- list(); vifs <- list()
fits_all <- list(); ids_all <- list()
for (i in seq_len(K)) {
  p <- pairs[[i]]; D <- copy(p$DT); lab <- trajs[i]; T1 <- t1s[i]
  cat("\n=== cohort ", i, ": ", lab, " (N=", nrow(D), ", events=", sum(D$PHENO == 1), ") ===\n", sep = "")
  if (sum(D$PHENO == 1) < opt$min_events_per_cohort) {
    cat("  ⚠ fewer than --min_events_per_cohort events; cohort skipped\n")
    # N / events equal the member's own stage-01 figures (published by that run); nothing new.
    cohort_sum[[i]] <- data.table(trajectory = lab, T1 = T1, N = nrow(D), events = sum(D$PHENO == 1), analysed = FALSE)
    next
  }
  N0 <- nrow(D); E0 <- sum(D$PHENO == 1)
  # attach all K raw progression scores, orient, standardise within cohort i
  n_missing <- integer(K)
  for (k in seq_len(K)) {
    a <- attach_sscore(D, prs_files[k], prog_labels[k], opt$prs_score_col, opt$id_col, signs[k])
    D <- a$D; n_missing[k] <- a$n_missing
    D[[prog_labels[k]]] <- signs[k] * D[[prog_labels[k]]]
  }
  D <- copy(D)
  ok <- complete.cases(D[, prog_labels, with = FALSE])
  for (k in seq_along(also_files)) {   # same people in the original and adjusted passes
    a <- attach_sscore(D, also_files[k], ".also_req", opt$prs_score_col, opt$id_col, 1)
    ok <- ok & is.finite(a$D[[".also_req"]])
  }
  if (".also_req" %in% names(D)) D[, .also_req := NULL]
  n_drop <- sum(!ok); D <- D[ok]
  # Disclosure (Rule D): the member run publishes N0 / E0; if 1..T-1 people or events are lost
  # here for lacking a cross score, this cohort's N and events are withheld in every table.
  e_drop <- E0 - sum(D$PHENO == 1)
  cohort_n_blank <- any(is_small_count(c(n_drop, e_drop, n_drop - e_drop), T_cell))
  if (cohort_n_blank) cat("  Disclosure: fewer than ", T_cell, " people or events dropped; this cohort's N and events are withheld\n", sep = "")
  if (n_drop) cat("  ⚠ ", n_drop, " individuals lack at least one cross PRS and were dropped (S2 vs S1 will not reproduce stage 01 exactly)\n", sep = "")
  # The analysed sample must still pass the cohort minimum, and its events and non-events the
  # threshold, after that drop (the check above ran on the member's full sample).
  E1 <- sum(D$PHENO == 1)
  if (E1 < max(opt$min_events_per_cohort, T_cell) || is_small_count(nrow(D) - E1, T_cell)) {
    cat("  ⚠ after dropping people without every cross PRS, fewer than --min_events_per_cohort (or T) events or non-events remain; cohort skipped\n")
    # N / events of the reduced sample differ from the member's own figures: not published.
    cohort_sum[[i]] <- data.table(trajectory = lab, T1 = T1, N = NA_integer_, events = NA_integer_, analysed = FALSE,
                                  n_dropped_missing_prs = NA_integer_)
    next
  }
  D <- copy(restandardise(D, prog_labels))
  r_match <- cor(D[[prog_labels[i]]], D[[p$meta$role_cols[[prog_role]]]])
  consist[[i]] <- data.table(trajectory = lab, check = paste0("matched raw score vs stage-01 ", if (adjusted) "ProgressionAdj_std" else "Progression_std"),
                             correlation = r_match, n_dropped_missing_prs = if (is_small_count(n_drop, T_cell)) NA_integer_ else n_drop,
                             status = if (r_match > 0.9999) "OK" else if (r_match < -0.9999) "SIGN_FLIPPED" else "MISMATCH")
  if (r_match < 0.9999) stop(lab, ": re-standardised matched progression score does not reproduce Progression_std (r=", round(r_match, 4),
                             "). Check --progression_prs_files order and --prs_signs.")
  rc <- p$meta$role_cols
  model_covs <- c(p$meta$covs, if (!is.na(p$meta$age_term) && nzchar(p$meta$age_term)) p$meta$age_term,
                  if (!is.na(p$meta$strata_term) && nzchar(p$meta$strata_term)) p$meta$strata_term)
  resp <- "Surv(START, STOP, PHENO)"
  cross <- setdiff(prog_labels, prog_labels[i])
  spec <- list(S0 = model_covs, S1 = c(rc$outcome, model_covs), S2 = c(rc$outcome, prog_labels[i], model_covs),
               S3 = c(rc$outcome, prog_labels, model_covs), S4 = c(rc$outcome, cross, model_covs))
  for (k in cross) spec[[paste0("S1_", k)]] <- c(rc$outcome, k, model_covs)
  fits <- lapply(names(spec), function(m) fit_cox(safe_formula(resp, spec[[m]]), D, paste(lab, m))); names(fits) <- names(spec)
  if (any(vapply(fits[c("S0", "S1", "S2", "S3", "S4")], is.null, logical(1)))) stop(lab, ": a core model failed")
  fits_all[[lab]] <- fits
  lookup <- rbind(data.table(variable = rc$outcome, prs_role = "outcome", prs_trajectory_T2 = opt$hub, prs_T1 = NA_character_),
                  data.table(variable = prog_labels, prs_role = "progression", prs_trajectory_T2 = opt$hub, prs_T1 = t1s))
  lookup[, prs_id := ifelse(prs_role == "outcome", "PRS_T0T2", paste0("PRS_T1T2[", prs_T1, "->", opt$hub, "]"))]
  cf <- rbindlist(lapply(names(fits), function(m) { x <- tidy_coefs(fits[[m]], m, cause = T1, lookup); if (!is.null(x)) x[, trajectory := lab]; x }), fill = TRUE)
  cf[, is_matched := prs_role == "progression" & prs_T1 == T1]
  setnames(cf, "cause", "cohort_T1")
  coefs[[i]] <- cf
  mstats[[i]] <- rbindlist(lapply(names(fits), function(m) { x <- fit_stats_row(fits[[m]], m, T1, paste(spec[[m]], collapse = " + "), TRUE); x[, trajectory := lab]; x }))
  if (cohort_n_blank) mstats[[i]][, c("n", "n_events") := NA_integer_]
  ids_all[[lab]] <- D$IID
  tests <- list(list("S1_vs_S0", "S1", "S0", "outcome PRS beyond covariates (== M2 vs M0)", FALSE),
                list("S2_vs_S1", "S2", "S1", paste0("matched progression beyond outcome (== ", if (adjusted) "M5a" else "M5", " vs M2)"), FALSE),
                list("S3_vs_S1", "S3", "S1", "all progression PRS beyond outcome", FALSE),
                list("S3_vs_S4", "S3", "S4", "matched progression beyond cross progression (primary)", TRUE),
                list("S3_vs_S2", "S3", "S2", "cross progression beyond matched progression", FALSE),
                list("S4_vs_S1", "S4", "S1", "cross progression beyond outcome", FALSE))
  for (k in cross) tests[[length(tests) + 1]] <- list(paste0("S1_", k, "_vs_S1"), paste0("S1_", k), "S1", paste0("single cross PRS ", k, " beyond outcome"), FALSE)
  lrt[[i]] <- rbindlist(lapply(tests, function(tt) { r <- lrt_pair(fits[[tt[[3]]]], fits[[tt[[2]]]])
    data.table(trajectory = lab, cohort_T1 = T1, test = tt[[1]], model_full = tt[[2]], model_reduced = tt[[3]], description = tt[[4]],
               df = r$df, chisq = r$chisq, p = r$p, n = if (cohort_n_blank) NA_integer_ else nrow(D),
               n_events = if (cohort_n_blank) NA_integer_ else sum(D$PHENO == 1), is_primary = tt[[5]]) }))
  cl <- classify_matched_vs_cross(cf[model_id == "S3" & prs_role == "progression"], vcov(fits$S3), opt$alpha)
  cl[, `:=`(trajectory = lab, cohort_T1 = T1, alpha = opt$alpha,
            p_matched_beyond_cross = lrt[[i]][test == "S3_vs_S4", p], p_cross_beyond_matched = lrt[[i]][test == "S3_vs_S2", p])]
  classif[[i]] <- cl
  cohort_sum[[i]] <- data.table(trajectory = lab, T1 = T1, N = if (cohort_n_blank) NA_integer_ else nrow(D),
                                events = if (cohort_n_blank) NA_integer_ else sum(D$PHENO == 1), analysed = TRUE,
                                n_dropped_missing_prs = if (is_small_count(n_drop, T_cell)) NA_integer_ else n_drop,
                                C_S1 = mstats[[i]][model_id == "S1", concordance], C_S2 = mstats[[i]][model_id == "S2", concordance],
                                C_S3 = mstats[[i]][model_id == "S3", concordance], C_S4 = mstats[[i]][model_id == "S4", concordance])
  cr <- prs_correlation_table(D, c(rc$outcome, prog_labels)); cr[, trajectory := lab]
  if (cohort_n_blank) cr[, n := NA_integer_]
  cors[[i]] <- cr
  vf <- prs_vif_table(D, c(rc$outcome, prog_labels)); vf[, trajectory := lab]; vifs[[i]] <- vf
  cat(sprintf("  S3 vs S4 (matched beyond cross): chisq=%.2f p=%.3g | S3 vs S2 (cross beyond matched): chisq=%.2f p=%.3g | class: %s\n",
              lrt[[i]][test == "S3_vs_S4", chisq], lrt[[i]][test == "S3_vs_S4", p], lrt[[i]][test == "S3_vs_S2", chisq], lrt[[i]][test == "S3_vs_S2", p], cl$class))
}
coefs <- rbindlist(coefs, fill = TRUE); lrt <- rbindlist(lrt); mstats <- rbindlist(mstats); classif <- rbindlist(classif, fill = TRUE)
cohort_sum <- rbindlist(cohort_sum, fill = TRUE); consist <- rbindlist(consist)
if (!nrow(lrt)) stop("No cohort could be analysed")
setcolorder(coefs, c("trajectory", "cohort_T1", "model_id")); setcolorder(classif, c("trajectory", "cohort_T1"))
consist <- rbind(consist, setnames(copy(adj_check), "member", "trajectory"), fill = TRUE)
W(cohort_sum, "cohort_summary"); W(consist, "prs_consistency"); W(rbindlist(cors), "prs_correlation"); W(rbindlist(vifs), "prs_vif")
W(mstats, "models"); W(lrt, "lrt"); W(coefs, "all_coefficients"); W(classif, "matched_vs_cross_classification")

# --- matrix: rows = cohort, columns = progression PRS; joint (S3) and single-add (S2 / S1_k) entries
joint <- coefs[model_id == "S3" & prs_role == "progression", .(trajectory, cohort_T1, prs_T1, prs_id, entry = "joint", coef, se_coef, HR, CI_lower, CI_upper, p, is_matched)]
single <- coefs[(model_id == "S2" & is_matched) | (grepl("^S1_", model_id) & prs_role == "progression" & !is_matched),
                .(trajectory, cohort_T1, prs_T1, prs_id, entry = "single_add", coef, se_coef, HR, CI_lower, CI_upper, p, is_matched)]
mat <- rbind(joint, single); mat[, rank_within_cohort := frank(-coef, ties.method = "first"), by = .(trajectory, entry)]
W(mat, "matched_vs_cross_matrix")

# --- heterogeneity / pooling across cohorts ---------------------------------------
het <- rbind(
  { d <- coefs[model_id == "S2" & is_matched]; x <- dl_pool(d$coef, d$se_coef); x[, `:=`(quantity = "matched progression HR (S2, beyond outcome)", prs_T1 = "matched")]; x },
  { d <- coefs[model_id == "S3" & is_matched]; x <- dl_pool(d$coef, d$se_coef); x[, `:=`(quantity = "matched progression HR (S3, beyond outcome + cross)", prs_T1 = "matched")]; x },
  rbindlist(lapply(seq_len(K), function(k) {
    d <- coefs[model_id == "S3" & prs_role == "progression" & prs_T1 == t1s[k]]
    x <- dl_pool(d$coef, d$se_coef); x[, `:=`(quantity = paste0("PRS_T1T2[", t1s[k], "->", opt$hub, "] across all cohorts (S3)"), prs_T1 = t1s[k])]
    d2 <- d[is_matched == FALSE]; y <- dl_pool(d2$coef, d2$se_coef)
    y[, `:=`(quantity = paste0("PRS_T1T2[", t1s[k], "->", opt$hub, "] in cross cohorts only (S3)"), prs_T1 = t1s[k])]
    rbind(x, y, fill = TRUE) }), fill = TRUE), fill = TRUE)
setcolorder(het, c("quantity", "prs_T1", "k"))
# The same person can be in several T1 cohorts, so the cohort estimates are correlated. The
# random-effects CI / p (which assume independent cohorts) are withheld when cohorts overlap;
# the overlap-robust GLS pooled estimate (influence-based covariances) carries the inference.
an <- names(fits_all)
gls_row <- function(model, label) {
  x <- pooled_overlap(lapply(an, function(l) fits_all[[l]][[model]]), prog_labels[match(an, trajs)], ids_all[an])
  if (is.null(x)) return(NULL)
  x[, `:=`(quantity = label, prs_T1 = "matched")][]
}
gls <- rbind(gls_row("S2", "matched progression HR (S2, beyond outcome)"),
             gls_row("S3", "matched progression HR (S3, beyond outcome + cross)"), fill = TRUE)
overlap <- nrow(gls) > 0 && any(gls$cohorts_overlap)
if (nrow(gls)) het <- merge(het, gls[, !"k"], by = c("quantity", "prs_T1"), all.x = TRUE, sort = FALSE)
if (overlap) het[, intersect(c("CI_lower_RE", "CI_upper_RE", "p_RE", "se_RE", "se_FE"), names(het)) := NA_real_]
het[, note := if (overlap) "cohorts overlap (one person can carry several T1): RE/FE standard errors, CI and p withheld; use the GLS columns (overlap-robust); RE/FE point estimates, Q and I2 are descriptive"
              else "Q and I2 are descriptive"]
if (!same_covs) het[, note := paste0(note, "; members use different covariate terms")]
W(het, "heterogeneity")

# --- stage-01 cross-check ----------------------------------------------------------
cross <- rbindlist(lapply(seq_len(K), function(i) {
  p <- pairs[[i]]; ref <- stage01_reference(p, adjusted = adjusted); lab <- trajs[i]
  if (!lab %in% lrt$trajectory) return(NULL)
  data.table(trajectory = lab, stage01_N = ref$n, stage01_events = ref$n_events, shared_N = cohort_sum[trajectory == lab, N],
             stage01_M5_vs_M2_chisq = ref$M5_vs_M2_chisq, S2_vs_S1_chisq = lrt[trajectory == lab & test == "S2_vs_S1", chisq],
             stage01_M5_progression_coef = ref$M5_prog_coef, S2_progression_coef = coefs[trajectory == lab & model_id == "S2" & is_matched, coef],
             stage01_M2_outcome_coef = ref$M2_outc_coef, S1_outcome_coef = coefs[trajectory == lab & model_id == "S1" & prs_role == "outcome", coef],
             stage01_M2_cindex = ref$M2_cindex, S1_cindex = mstats[trajectory == lab & model_id == "S1", concordance])
}))
cross[, reproduces_stage01 := is.finite(stage01_M5_vs_M2_chisq) & abs(stage01_M5_vs_M2_chisq - S2_vs_S1_chisq) < 1e-6]
W(cross, "stage01_crosscheck")

run_status <- data.table(hub = opt$hub, analysis_mode = mode, progression_score = opt$progression_score,
                         same_covariate_terms = same_covs, n_members = K, n_cohorts_analysed = sum(cohort_sum$analysed),
                         cohorts_analysed = paste(cohort_sum[analysed == TRUE, trajectory], collapse = "+"),
                         S3_vs_S4_available = all(is.finite(lrt[test == "S3_vs_S4", p])),
                         S3_vs_S2_available = all(is.finite(lrt[test == "S3_vs_S2", p])),
                         matched_vs_cross_available = all(!is.na(classif$class)),
                         stage01_reproduced = all(cross$reproduces_stage01),
                         heterogeneity_available = nrow(het) > 0)
run_status[, run_complete := S3_vs_S4_available & matched_vs_cross_available & n_cohorts_analysed >= 2]
W(run_status, "run_status")
cat("\nClassification by cohort:\n"); print(classif[, .(trajectory, class, matched_coef, matched_p, strongest_cross, strongest_cross_coef, dominance_p)])
cat("\nPooled matched progression HR:\n"); print(het[prs_T1 == "matched", intersect(c("quantity", "k", "HR_RE", "HR_GLS", "CI_lower_GLS", "CI_upper_GLS", "p_GLS", "I2", "Q_p"), names(het)), with = FALSE])

if (opt$make_plots) {
  fmts <- csv_list(opt$plot_formats)
  th <- theme_bw(base_size = 12) + theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold"))
  jm <- mat[entry == "joint"]; jm[, stars := ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))]
  g <- ggplot(jm, aes(x = prs_T1, y = cohort_T1, fill = coef)) + geom_tile(colour = "white") +
    geom_tile(data = jm[is_matched == TRUE], fill = NA, colour = "black", linewidth = 1) +
    geom_text(aes(label = sprintf("%.2f%s", HR, stars)), size = 3) +
    scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, name = "log HR / SD") +
    labs(x = paste0("Progression PRS  (T1 -> ", opt$hub, ")"), y = "Cohort (index disease T1)",
         title = paste0(opt$hub, ": matched (boxed) vs cross progression PRS (S3)")) + th
  save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t2_hr_matrix.png")), 8, 5.5, 300, fmts)
  fd <- coefs[model_id == "S3" & is_matched, .(label = cohort_T1, HR, CI_lower, CI_upper, type = "cohort")]
  pooled <- het[quantity == "matched progression HR (S3, beyond outcome + cross)"]
  if (nrow(pooled) && "HR_GLS" %in% names(pooled) && is.finite(pooled$HR_GLS))   # overlap-robust pooled estimate
    fd <- rbind(fd, data.table(label = "Pooled (GLS)", HR = pooled$HR_GLS, CI_lower = pooled$CI_lower_GLS, CI_upper = pooled$CI_upper_GLS, type = "pooled"))
  fd[, label := factor(label, levels = rev(unique(label)))]
  g <- ggplot(fd, aes(x = HR, y = label, colour = type)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2) + geom_point(aes(shape = type), size = 3) +
    scale_x_log10() + scale_colour_manual(values = c(cohort = "#2c7fb8", pooled = "#d95f02")) +
    labs(x = "HR per SD of the matched progression PRS (S3)", y = NULL, title = paste0(opt$hub, ": matched progression effect by upstream disease")) + th
  save_plot_cairo(g, file.path(opt$outdir, paste0(prefix, "shared_t2_forest_matched.png")), 7, 5, 300, fmts)
  cat("  ✓ figures written\n")
}
saveRDS(list(fits = fits_all, options = opt, members = trajs, prog_labels = prog_labels, signs = signs, timestamp = Sys.time()),
        file.path(opt$outdir, paste0(prefix, "fitted_models.rds")))
cat("\nRUN COMPLETE:", if (run_status$run_complete) "yes" else "NO", "\nEnd:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
