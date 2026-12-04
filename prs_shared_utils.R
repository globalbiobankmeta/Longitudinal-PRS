# ==============================================================================
# prs_shared_utils.R - Helpers for the shared-T1 (07) and shared-T2 (08) designs
# ==============================================================================
# Sourced by 07_shared_t1_competing.R and 08_shared_t2_matrix.R. Both stages
# consume the stage-01 outputs of several trajectories (data_processed.rds +
# fitted_models.rds pairs) so that cohort construction, exclusions, timing QC,
# prospective indexing and covariate terms are exactly those of the main pipeline.
#
# Nothing in 00-06 or prs_risk_utils.R is modified; this file only ADDS helpers.
#
# Statistical notes
#   * z-scoring is affine-invariant, so re-scaling a stage-01 `<Role>_std` column
#     on a merged cohort equals standardising the raw score on that cohort, with
#     the stage-01 --prs_signs orientation preserved. Stage 07 therefore needs no
#     raw .sscore files. Stage 08 needs the raw progression files because a cross
#     score (T1_k -> T2) is absent from cohort i's processed data.
#   * Cause-specific Cox partial likelihoods factorise across causes, so the sum
#     of per-cause LRT chi-squares (and df) is a valid joint test.
#
# Author: Ying Wang (yiwang@broadinstitute.org)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table); library(survival); library(splines)
})

# ------------------------------------------------------------------------------
# Locate sibling helper (same idiom as test_prs_risk_utils.R / 04 / 05 / 06).
# ------------------------------------------------------------------------------
resolve_script_dir <- function() {
  env_dir <- Sys.getenv("PRS_SCRIPT_DIR", unset = "")
  if (nzchar(env_dir)) return(normalizePath(env_dir, winslash = "/", mustWork = TRUE))
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (!length(file_arg)) return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  script_path <- sub("^--file=", "", file_arg[[1]])
  script_path <- gsub("~+~", " ", script_path, fixed = TRUE)
  dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
}
.shared_dir <- resolve_script_dir()
.risk_utils <- file.path(.shared_dir, "prs_risk_utils.R")
if (!file.exists(.risk_utils))
  stop("Required helper not found: ", .risk_utils, "\nResolved script directory: ", .shared_dir)
source(.risk_utils)   # save_plot_cairo, suppress_small_cells, ipcw_weights, %||%

# ------------------------------------------------------------------------------
# Small utilities (ported verbatim from 01_fit_models.R where noted)
# ------------------------------------------------------------------------------
assert_unique_iid <- function(dt, id = "IID", what = "file") {          # 01:341
  if (!id %in% names(dt)) return(invisible(NULL))
  dups <- sum(duplicated(dt[[id]]))
  if (dups > 0) stop(what, " has ", dups, " duplicated ", id,
                     " value(s); de-duplicate before running (one row per individual).")
  invisible(NULL)
}

safe_formula <- function(response, predictors, strata = NULL) {          # 01:534
  pred_str <- if (length(predictors) > 1) paste(predictors, collapse = " + ") else predictors
  if (!length(predictors) || !nzchar(pred_str)) pred_str <- "1"
  if (!is.null(strata) && nchar(strata) > 0) as.formula(sprintf("%s ~ %s + strata(%s)", response, pred_str, strata))
  else as.formula(sprintf("%s ~ %s", response, pred_str))
}

suppress_partition_all_or_none <- function(x, count_cols, threshold = 10L) {   # 01:424
  count_cols <- intersect(count_cols, names(x))
  if (!length(count_cols) || !nrow(x)) { x[, minimum_cell_count_pass := TRUE]; return(x[]) }
  any_small <- any(unlist(lapply(count_cols, function(cc) {
    v <- suppressWarnings(as.numeric(x[[cc]])); any(is.finite(v) & v > 0 & v < threshold)
  })))
  x[, minimum_cell_count_pass := !any_small]
  if (any_small) for (cc in count_cols) x[, (cc) := NA]
  x[]
}

csv_list <- function(x) if (is.null(x) || !nzchar(x)) character(0) else trimws(strsplit(x, ",")[[1]])
num_list <- function(x) { v <- suppressWarnings(as.numeric(csv_list(x))); v[is.finite(v)] }

# Trajectory name -> T1/T2. Mirrors 00_run_pipeline_gbmi.sh:423-435 exactly:
# '_to_' if present, otherwise the FIRST lowercase 'to' starts the suffix and the
# LAST 'to' ends the prefix (uppercase disease names never contain 'to').
parse_trajectory_name <- function(x) {
  x <- trimws(x)
  if (grepl("_to_", x, fixed = TRUE)) {
    t1 <- sub("_to_.*$", "", x); t2 <- sub("^.*_to_", "", x)
  } else if (grepl("to", x, fixed = TRUE)) {
    t1 <- sub("to.*$", "", x); t2 <- sub("^.*to", "", x)
  } else stop("Cannot split trajectory '", x, "' into T1/T2 (needs 'to' or '_to_').")
  if (!nzchar(t1) || !nzchar(t2)) stop("Cannot split trajectory '", x, "' into T1/T2.")
  list(T1 = t1, T2 = t2, camel = paste0(t1, "to", t2), underscore = paste0(t1, "_to_", t2))
}

# ------------------------------------------------------------------------------
# load_stage01_pair(): read one trajectory's stage-01 outputs and the metadata the
# shared designs rely on. Refuses lag / left-truncated runs (START != 0): the
# competing-risk path uses Hist(TIME, EVENT) without delayed entry.
# ------------------------------------------------------------------------------
load_stage01_pair <- function(fitted_rds, data_rds, label) {
  if (!file.exists(fitted_rds)) stop(label, ": fitted_models file not found: ", fitted_rds)
  if (!file.exists(data_rds))   stop(label, ": data_processed file not found: ", data_rds)
  results <- readRDS(fitted_rds)
  DT <- as.data.table(readRDS(data_rds))
  meta <- results$metadata
  if (is.null(meta) || is.null(results$models)) stop(label, ": not a stage-01 fitted_models.rds")
  mm <- meta$model_map
  if (is.null(mm) || !all(paste0("M", 0:7) %in% mm$model_id))
    stop(label, ": stage-01 model_map is missing M0-M7; rerun stage 01 with the three-PRS configuration.")
  if (is.null(meta$prs_role_columns)) stop(label, ": stage-01 run has no prs_role_columns (multi-PRS mode required).")
  need <- c("IID", "PHENO", "START", "STOP", "TIME", unlist(meta$prs_role_columns))
  miss <- setdiff(need, names(DT))
  if (length(miss)) stop(label, ": data_processed.rds lacks column(s): ", paste(miss, collapse = ", "))
  if (any(!is.finite(DT$START)) || any(DT$START != 0))
    stop(label, ": START != 0 for some rows. Lag (--lag_days>0) / --time_entry designs are not ",
         "supported by the shared designs; use the lag-0 stage-01 outputs.")
  assert_unique_iid(DT, "IID", paste0(label, " data_processed"))
  traj <- parse_trajectory_name(label)
  info <- list(
    label = label, traj = traj,
    mode = meta$analysis_mode %||% "gwas_aligned",
    covs = meta$columns$basic_covariates %||% character(0),
    spline_df = as.integer(meta$options$age_spline_df %||% 3L),
    age_term = meta$age_term %||% NA_character_,
    strata_term = meta$strata_term %||% NA_character_,
    time_points_raw = meta$options$time_points %||% "",
    eval_time_points = meta$time_support$eval_time_points %||% numeric(0),
    prs_signs = meta$prs_info$prs_signs %||% character(0),
    role_cols = meta$prs_role_columns,
    model_map = as.data.table(mm),
    lrt_ladder = if (!is.null(meta$lrt_ladder)) as.data.table(meta$lrt_ladder) else NULL,
    options = meta$options,
    # Collider-bias-adjusted progression score (stage-01 --progression-adj-prs-file). People
    # lacking it were dropped from the member's stage-01 sample, hence from any shared cohort.
    has_progression_adj = isTRUE(meta$has_progression_adj) && !is.null(meta$prs_role_columns$progression_adj),
    n_dropped_progression_adj = as.integer(meta$n_dropped_progression_adj_prs %||% 0L),
    n_obs = nrow(DT), n_events = sum(DT$PHENO == 1)
  )
  list(results = results, DT = DT, meta = info)
}

# Progression role used by the shared designs: "progression" (original score, default) or
# "progression_adj" (--progression_score=adjusted). Stops if a member lacks the adjusted score.
progression_role <- function(pairs, which = c("original", "adjusted")) {
  which <- match.arg(which)
  if (which == "original") return("progression")
  lacking <- names(pairs)[!vapply(pairs, function(p) isTRUE(p$meta$has_progression_adj), logical(1))]
  if (length(lacking))
    stop("--progression_score=adjusted needs every member fitted with --progression-adj-prs-file; missing for: ",
         paste(lacking, collapse = ", "))
  "progression_adj"
}

# Members fitted with / without the adjusted score, and people each member lost for lacking it.
# Those people are absent from that member's stage-01 sample and hence from every shared cohort;
# warn so a mixed set of member runs is not mistaken for the full cohort. Returns a check table
# (no counts: the number dropped is printed to the private log only).
progression_adj_check <- function(pairs) {
  has <- vapply(pairs, function(p) isTRUE(p$meta$has_progression_adj), logical(1))
  ndrop <- vapply(pairs, function(p) p$meta$n_dropped_progression_adj %||% 0L, integer(1))
  if (any(ndrop > 0))
    cat("  ⚠ member(s) fitted with an adjusted progression PRS that does not cover everyone: ",
        paste(sprintf("%s (%d dropped)", names(pairs)[ndrop > 0], ndrop[ndrop > 0]), collapse = ", "),
        "\n    These people are missing from the shared cohort. Re-run those members without the adjusted score,\n",
        "    or with an adjusted score covering everyone, if the original-score analysis should use them.\n", sep = "")
  if (length(unique(has)) > 1)
    cat("  ⚠ members differ in whether they were fitted with the adjusted progression PRS: ",
        paste(names(pairs)[has], collapse = ", "), " (with) vs ", paste(names(pairs)[!has], collapse = ", "), " (without)\n", sep = "")
  data.table(check = "progression_adj_fitted", member = names(pairs), n_mismatch = NA_integer_, max_abs_diff = NA_real_,
             status = ifelse(!has, "not_fitted", ifelse(ndrop > 0, "fitted_people_dropped", "fitted_complete")))
}

# Stage-01 quantities used for the cross-check tables (M0 concordance, M2/M5 HRs, LRT).
stage01_reference <- function(pair, adjusted = FALSE) {
  st <- pair$results$stats; mm <- pair$meta$model_map
  # Core ladder only: with --clinical-covariates the map also has Clinical_* rows with the same
  # ids, fitted on the clinical complete-case sample with extra covariates.
  if ("ladder" %in% names(mm)) mm <- mm[is.na(ladder) | ladder == "core"]
  nm_of <- function(id) { r <- mm[model_id == id, model]; if (length(r)) r[1] else NA_character_ }
  m5 <- if (adjusted) "M5a" else "M5"
  prog_col <- if (adjusted) pair$meta$role_cols$progression_adj else pair$meta$role_cols$progression
  st_get <- function(nm) { if (is.na(nm)) return(NULL); if (!is.null(st[[nm]])) st[[nm]] else st[[tolower(nm)]] }
  get_hr <- function(model_nm, var) {
    s <- st_get(model_nm); if (is.null(s)) return(c(NA_real_, NA_real_, NA_real_))
    cf <- as.data.table(s$coefficients)
    r <- cf[variable == var]
    if (!nrow(r)) return(c(NA_real_, NA_real_, NA_real_))
    c(r$coef[1], r$se_coef[1], r$p[1])
  }
  # stage 01 stores the covariate-only fit under "base" while model_map calls it "Base" (st_get handles both)
  cidx <- function(model_nm) { s <- st_get(model_nm); if (is.null(s)) NA_real_ else as.numeric(s$fit_stats$concordance) }
  prog <- get_hr(nm_of(m5), prog_col)
  outc <- get_hr(nm_of(m5), pair$meta$role_cols$outcome)
  outc2 <- get_hr(nm_of("M2"), pair$meta$role_cols$outcome)
  lrt <- pair$meta$lrt_ladder
  key <- paste0(m5, "_vs_M2")
  if (!is.null(lrt) && "ladder" %in% names(lrt)) lrt <- lrt[ladder == "core"]
  m5m2 <- if (!is.null(lrt) && "test" %in% names(lrt) && any(lrt$test == key)) lrt[test == key][1] else NULL
  list(
    M0_cindex = cidx(nm_of("M0")), M2_cindex = cidx(nm_of("M2")), M5_cindex = cidx(nm_of(m5)),
    M5_prog_coef = prog[1], M5_prog_se = prog[2], M5_prog_p = prog[3],
    M5_outc_coef = outc[1], M5_outc_se = outc[2],
    M2_outc_coef = outc2[1], M2_outc_se = outc2[2],
    M5_vs_M2_chisq = if (!is.null(m5m2)) m5m2$chisq else NA_real_,
    M5_vs_M2_p     = if (!is.null(m5m2)) m5m2$p     else NA_real_,
    n = pair$meta$n_obs, n_events = pair$meta$n_events
  )
}

# ------------------------------------------------------------------------------
# check_identical_across(): columns that must agree for the same IID across the
# member trajectories (same T1 => same age at T1, index age, covariates ...).
# ------------------------------------------------------------------------------
check_identical_across <- function(dt_list, cols, tol = 1e-6, cor_cols = character(0), cor_min = 0.9999) {
  ref <- dt_list[[1]]; out <- list()
  for (k in seq_along(dt_list)[-1]) {
    d <- dt_list[[k]]
    common <- intersect(ref$IID, d$IID)
    a <- ref[match(common, ref$IID)]; b <- d[match(common, d$IID)]
    for (cc in cols) {
      if (!cc %in% names(a) || !cc %in% names(b)) {
        out[[length(out) + 1]] <- data.table(check = cc, member = k, n_checked = 0L, n_mismatch = NA_integer_,
                                             max_abs_diff = NA_real_, status = "column_absent"); next
      }
      va <- a[[cc]]; vb <- b[[cc]]
      if (is.numeric(va) && is.numeric(vb)) {
        dd <- abs(va - vb); nm <- sum(dd > tol, na.rm = TRUE); mx <- suppressWarnings(max(dd, na.rm = TRUE))
      } else {
        nm <- sum(as.character(va) != as.character(vb), na.rm = TRUE); mx <- NA_real_
      }
      out[[length(out) + 1]] <- data.table(check = cc, member = k, n_checked = length(common), n_mismatch = nm,
                                           max_abs_diff = if (is.finite(mx)) mx else NA_real_,
                                           status = if (nm == 0) "OK" else "MISMATCH")
    }
    for (cc in cor_cols) {
      if (!cc %in% names(a) || !cc %in% names(b)) next
      r <- suppressWarnings(cor(a[[cc]], b[[cc]], use = "complete.obs"))
      out[[length(out) + 1]] <- data.table(check = paste0("cor:", cc), member = k, n_checked = length(common),
                                           n_mismatch = NA_integer_, max_abs_diff = 1 - abs(r),
                                           status = if (is.finite(r) && r >= cor_min) "OK"
                                                    else if (is.finite(r) && r <= -cor_min) "SIGN_FLIPPED" else "MISMATCH")
    }
  }
  rbindlist(out)
}

# ------------------------------------------------------------------------------
# build_first_event(): intersection cohort (present in EVERY member = free of every
# member T2 at index) and the first downstream event.
#   TIME_j / PHENO_j from member j; event time of cause j = TIME_j when PHENO_j==1.
#   first event  = argmin over event times; ties (within tie_tol) dropped (default)
#                  or resolved by `priority` (a vector of cause labels).
#   censoring    = min of the member censoring times; members whose censoring times
#                  disagree by > censor_tol are counted as inconsistent.
#   censored-before-event: a member censors someone BEFORE another member records
#                  an event -> phenotype files disagree; counted, the event is kept.
# ------------------------------------------------------------------------------
build_first_event <- function(dt_list, causes, tie_rule = c("drop", "priority"), priority = NULL,
                              tie_tol_days = 1, censor_tol_days = 1, carry_cols = character(0)) {
  tie_rule <- match.arg(tie_rule)
  J <- length(dt_list); stopifnot(J == length(causes), J >= 2)
  tol_t <- tie_tol_days / 365.25; tol_c <- censor_tol_days / 365.25
  id_sets <- lapply(dt_list, function(d) d$IID)
  ids <- Reduce(intersect, id_sets); n_union <- length(Reduce(union, id_sets))
  if (!length(ids)) stop("No individual is present in every member trajectory; the shared-T1 cohort is empty.")
  Tm <- sapply(dt_list, function(d) as.numeric(d$TIME[match(ids, d$IID)]))
  Em <- sapply(dt_list, function(d) as.integer(d$PHENO[match(ids, d$IID)] == 1))
  if (!is.matrix(Tm)) { Tm <- matrix(Tm, ncol = J); Em <- matrix(Em, ncol = J) }
  Tev <- Tm; Tev[Em != 1L] <- Inf
  t_first <- apply(Tev, 1, min); has_ev <- is.finite(t_first)
  tied_mat <- is.finite(Tev) & (Tev - t_first) <= tol_t
  n_tied <- rowSums(tied_mat); n_tied[!has_ev] <- 0L
  cause_idx <- integer(length(ids)); cause_idx[] <- 0L
  single <- has_ev & n_tied == 1L
  cause_idx[single] <- apply(Tev[single, , drop = FALSE], 1, which.min)
  is_tie <- has_ev & n_tied > 1L
  tie_pairs <- NULL
  if (any(is_tie)) {
    tie_pairs <- rbindlist(lapply(which(is_tie), function(i) {
      cs <- causes[tied_mat[i, ]]; data.table(causes_tied = paste(sort(cs), collapse = "+"))
    }))[, .N, by = causes_tied]
    setnames(tie_pairs, "N", "n_ties")
    if (tie_rule == "priority") {
      if (is.null(priority) || !all(causes %in% priority))
        stop("--tie_rule=priority requires --cause_priority listing every cause: ", paste(causes, collapse = ","))
      rank <- match(causes, priority)
      for (i in which(is_tie)) {
        cand <- which(tied_mat[i, ]); cause_idx[i] <- cand[which.min(rank[cand])]
      }
    }
  }
  # censoring time and consistency
  Tc <- Tm; Tc[Em == 1L] <- Inf
  t_cens <- suppressWarnings(apply(Tc, 1, min)); t_cens_max <- suppressWarnings(apply(Tc, 1, function(v) max(v[is.finite(v)], -Inf)))
  no_ev <- !has_ev
  incons_cens <- no_ev & is.finite(t_cens_max) & (t_cens_max - t_cens) > tol_c
  cens_before_ev <- has_ev & rowSums((Em == 0L) & (Tm < (t_first - tol_c))) > 0
  D <- data.table(IID = ids,
                  TIME = ifelse(has_ev, t_first, t_cens),
                  EVENT = cause_idx)
  # Ties dropped (default) — removed from the cohort, not silently assigned.
  keep <- rep(TRUE, length(ids))
  if (tie_rule == "drop") keep <- !is_tie
  # per-cause member columns (needed for events_not_first and the cross-check)
  for (j in seq_len(J)) { D[[paste0("TIME_", causes[j])]] <- Tm[, j]; D[[paste0("PHENO_", causes[j])]] <- Em[, j] }
  # carry covariates / index columns from member 1, PRS from each member
  ref <- dt_list[[1]]
  for (cc in intersect(carry_cols, names(ref))) D[[cc]] <- ref[[cc]][match(ids, ref$IID)]
  summary <- data.table(
    n_union = n_union, n_intersection = length(ids),
    n_any_first_event = sum(has_ev), n_ties = sum(is_tie),
    n_inconsistent_censoring = sum(incons_cens), n_censored_before_event = sum(cens_before_ev),
    tie_rule = tie_rule)
  list(D = D[keep], keep = keep, summary = summary, tie_pairs = tie_pairs,
       n_dropped_ties = sum(!keep), member_n = vapply(dt_list, nrow, integer(1)))
}

# ------------------------------------------------------------------------------
# attach_death(): optional competing cause. Death is assigned only to people with
# NO observed T2 whose recorded age at death coincides with their exit age (within
# tol_days) — i.e. the exit in the phenotype file was the death. Deaths after exit
# are outside follow-up and stay censored; deaths before exit are inconsistencies.
# ------------------------------------------------------------------------------
attach_death <- function(D, death_file, id_col = "IID", age_col = "age_death", tol_days = 30,
                         index_age_col = "AGE_T1", death_code) {
  dd <- fread(death_file)
  if (!id_col %in% names(dd)) setnames(dd, names(dd)[1], id_col)
  if (!age_col %in% names(dd)) stop("--death_age_col '", age_col, "' not found in ", death_file)
  dd <- dd[!is.na(get(age_col))]
  assert_unique_iid(dd, id_col, "death file")
  ad <- as.numeric(dd[[age_col]][match(D$IID, dd[[id_col]])])
  exit_age <- D[[index_age_col]] + D$TIME
  tol <- tol_days / 365.25
  linked <- is.finite(ad)
  is_death <- linked & D$EVENT == 0L & abs(ad - exit_age) <= tol
  before_exit <- linked & D$EVENT == 0L & ad < exit_age - tol
  after_exit  <- linked & D$EVENT == 0L & ad > exit_age + tol
  after_event <- linked & D$EVENT != 0L
  D[is_death, EVENT := as.integer(death_code)]
  list(D = D, summary = data.table(n_linked = sum(linked), n_death_events = sum(is_death),
                                   n_death_before_exit = sum(before_exit), n_death_after_exit = sum(after_exit),
                                   n_death_after_T2 = sum(after_event)))
}

restandardise <- function(D, cols) {
  for (cc in cols) {
    v <- as.numeric(D[[cc]])
    if (sum(is.finite(v)) < 2 || sd(v, na.rm = TRUE) == 0) stop("Cannot standardise constant column: ", cc)
    D[[cc]] <- as.numeric(scale(v))
  }
  D
}

# read a plink2 .sscore (or any IID + score table); header fallback as 01:686-688
read_sscore <- function(path, id_col = "IID", score_col = "SCORE1_SUM") {
  dt <- fread(path)
  if (!id_col %in% names(dt)) {
    if (id_col == "IID" && "#IID" %in% names(dt)) setnames(dt, "#IID", "IID") else setnames(dt, names(dt)[1], id_col)
  }
  if (!score_col %in% names(dt)) {
    cand <- grep("SCORE.*SUM|SCORE1_SUM|SCORESUM", names(dt), value = TRUE, ignore.case = TRUE)
    if (!length(cand)) stop("Cannot find a score column in ", path, " (tried ", score_col, " and SCORE*SUM)")
    score_col <- cand[1]
  }
  dt[[id_col]] <- as.character(dt[[id_col]])
  assert_unique_iid(dt, id_col, basename(path))
  dt[, c(id_col, score_col), with = FALSE]
}

attach_sscore <- function(D, path, label, score_col = "SCORE1_SUM", id_col = "IID", sign = 1) {
  sc <- read_sscore(path, id_col, score_col)
  raw <- as.numeric(sc[[2]][match(as.character(D$IID), sc[[1]])])
  n_missing <- sum(!is.finite(raw))
  D[[label]] <- raw
  list(D = D, n_missing = n_missing, sign = sign)
}

# ------------------------------------------------------------------------------
# build_covariate_terms(): port of 01_fit_models.R spline_or_linear() (:1401-1446),
# applied ONCE on the merged cohort so every cause-specific model shares the terms.
# ------------------------------------------------------------------------------
build_covariate_terms <- function(D, mode, spline_df = 3L, verbose = TRUE) {
  spline_or_linear <- function(col, label) {
    x <- D[[col]][is.finite(D[[col]])]; nd <- length(unique(x))
    if (nd < 2) { if (verbose) cat("  ⚠ Covariate ", col, " is constant; dropped (", label, ")\n", sep = ""); return(character(0)) }
    spline_ok <- FALSE
    if (spline_df > 0 && nd >= 4) spline_ok <- tryCatch({ splines::ns(x, df = spline_df); TRUE }, error = function(e) FALSE)
    if (spline_ok) { t <- sprintf("ns(%s, df=%d)", col, spline_df); if (verbose) cat("  Covariate: ", t, " (", label, ")\n", sep = ""); t }
    else { if (verbose) cat("  Covariate: ", col, " entered linearly (", label, ")\n", sep = ""); col }
  }
  extra <- character(0); strata_term <- character(0)
  if (identical(mode, "prospective")) {
    if ("AGE_INDEX" %in% names(D))   extra <- c(extra, spline_or_linear("AGE_INDEX", "age at prediction index"))
    if ("T1_DURATION" %in% names(D)) extra <- c(extra, spline_or_linear("T1_DURATION", "T1 duration at index"))
    if ("T1_STATUS" %in% names(D)) {
      D[, T1_STATUS := factor(T1_STATUS)]
      if (nlevels(D$T1_STATUS) >= 2) strata_term <- "strata(T1_STATUS)"
      else if (verbose) cat("  ⚠ T1_STATUS has <2 levels; strata term dropped\n")
    }
  } else if ("AGE_T1" %in% names(D)) {
    extra <- spline_or_linear("AGE_T1", "age at T1")
  }
  list(extra_terms = extra, strata_term = strata_term)
}

# ------------------------------------------------------------------------------
# Model fitting / testing helpers
# ------------------------------------------------------------------------------
fit_cox <- function(formula, data, what = "model") {
  tryCatch(coxph(formula, data = data, x = TRUE, y = TRUE, model = TRUE),
           error = function(e) { cat("  ✗ ", what, " failed: ", conditionMessage(e), "\n", sep = ""); NULL })
}

# CSC needs one formula per cause, in cause-code order (1..K). `terms_by_cause` is a
# list (per cause) of predictor strings; covariate strings are shared.
fit_csc <- function(terms_by_cause, data, response = "Hist(TIME, EVENT)", what = "model") {
  fl <- lapply(terms_by_cause, function(tm) safe_formula(response, tm))
  tryCatch(riskRegression::CSC(fl, data = data, cause = 1),
           error = function(e) { cat("  ✗ ", what, " failed: ", conditionMessage(e), "\n", sep = ""); NULL })
}

n_est_coef <- function(fit) sum(is.finite(coef(fit)))

lrt_pair <- function(fit_reduced, fit_full) {
  if (is.null(fit_reduced) || is.null(fit_full)) return(data.table(df = NA_integer_, chisq = NA_real_, p = NA_real_))
  df <- n_est_coef(fit_full) - n_est_coef(fit_reduced)
  chisq <- 2 * (fit_full$loglik[2] - fit_reduced$loglik[2])
  p <- if (df > 0) pchisq(chisq, df, lower.tail = FALSE) else NA_real_
  data.table(df = as.integer(df), chisq = chisq, p = p)
}

# 01_fit_models.R:636 schema plus cause / PRS annotation
tidy_coefs <- function(fit, model_id, cause = NA_character_, prs_lookup = NULL) {
  if (is.null(fit)) return(NULL)
  smry <- summary(fit); cm <- smry$coefficients
  if (is.null(cm) || !nrow(cm)) return(NULL)
  out <- data.table(cause = cause, model_id = model_id, variable = rownames(cm),
                    coef = cm[, "coef"], exp_coef = cm[, "exp(coef)"], se_coef = cm[, "se(coef)"],
                    z = cm[, "z"], p = cm[, "Pr(>|z|)"], HR = cm[, "exp(coef)"],
                    CI_lower = exp(cm[, "coef"] - 1.96 * cm[, "se(coef)"]),
                    CI_upper = exp(cm[, "coef"] + 1.96 * cm[, "se(coef)"]))
  if (!is.null(prs_lookup)) {
    out <- merge(out, prs_lookup, by = "variable", all.x = TRUE, sort = FALSE)
    out[is.na(prs_role), prs_role := "covariate"]
    out[, is_matched := !is.na(prs_trajectory_T2) & !is.na(cause) & prs_trajectory_T2 == cause]
  }
  out
}

fit_stats_row <- function(fit, model_id, cause = NA_character_, formula_txt = NA_character_, prs_modelled = NA) {
  if (is.null(fit)) return(data.table(cause = cause, model_id = model_id, formula = formula_txt, n = NA_integer_,
                                      n_events = NA_integer_, loglik = NA_real_, AIC = NA_real_, concordance = NA_real_,
                                      n_parameters = NA_integer_, prs_modelled = prs_modelled))
  smry <- summary(fit)
  data.table(cause = cause, model_id = model_id, formula = formula_txt, n = fit$n, n_events = fit$nevent,
             loglik = fit$loglik[2], AIC = AIC(fit), concordance = as.numeric(smry$concordance[1]),
             n_parameters = n_est_coef(fit), prs_modelled = prs_modelled)
}

# ------------------------------------------------------------------------------
# classify_matched_vs_cross(): per outcome, in the model containing ALL progression
# PRS for that outcome family. `cf` has rows for the progression PRS terms
# (variable, coef, se_coef, p, is_matched); V is the fitted vcov (full).
#   sigM  matched PRS positive and p < alpha
#   sigX  any cross PRS positive and p < alpha
#   p_dom one-sided Wald p for  b_matched - max_k b_cross > 0  (uses covariance)
#   Outcome-specific : sigM & !sigX
#   Mixed            : sigM &  sigX & p_dom <  alpha (matched clearly strongest, cross remains)
#   Shared           : sigX & p_dom >= alpha           (matched not clearly strongest)
#   Null             : !sigM & !sigX
# ------------------------------------------------------------------------------
classify_matched_vs_cross <- function(cf, V, alpha = 0.05) {
  cf <- as.data.table(cf)
  m <- cf[is_matched == TRUE]; x <- cf[is_matched == FALSE]
  if (nrow(m) != 1L) return(data.table(class = NA_character_, note = "matched PRS not in model"))
  sigM <- is.finite(m$p) && m$p < alpha && m$coef > 0
  if (!nrow(x)) return(data.table(matched_variable = m$variable, matched_coef = m$coef, matched_p = m$p,
                                  strongest_cross = NA_character_, strongest_cross_coef = NA_real_, strongest_cross_p = NA_real_,
                                  n_cross = 0L, n_cross_significant = 0L, dominance_z = NA_real_, dominance_p = NA_real_,
                                  sigM = sigM, sigX = FALSE, class = if (sigM) "Outcome-specific" else "Null", note = "no cross PRS"))
  sigX <- any(is.finite(x$p) & x$p < alpha & x$coef > 0)
  k <- x[which.max(coef)]
  vm <- m$variable; vk <- k$variable
  var_d <- V[vm, vm] + V[vk, vk] - 2 * V[vm, vk]
  z <- if (is.finite(var_d) && var_d > 0) (m$coef - k$coef) / sqrt(var_d) else NA_real_
  p_dom <- if (is.finite(z)) pnorm(-z) else NA_real_
  cls <- if (sigM && !sigX) "Outcome-specific"
         else if (sigM && sigX && is.finite(p_dom) && p_dom < alpha) "Mixed"
         else if (sigX) "Shared"
         else "Null"
  data.table(matched_variable = vm, matched_coef = m$coef, matched_p = m$p,
             strongest_cross = vk, strongest_cross_coef = k$coef, strongest_cross_p = k$p,
             n_cross = nrow(x), n_cross_significant = sum(is.finite(x$p) & x$p < alpha & x$coef > 0),
             dominance_z = z, dominance_p = p_dom, sigM = sigM, sigX = sigX, class = cls, note = "")
}

# ------------------------------------------------------------------------------
# Horizon support on the merged cohort (per cause). G-hat = reverse-KM censoring
# survival with ANY event treated as the event (01_fit_models.R:446-468 logic).
# ------------------------------------------------------------------------------
ghat_fun <- function(TIME, EVENT) {
  kmC <- survfit(Surv(TIME, as.integer(EVENT == 0)) ~ 1)
  function(t) { idx <- findInterval(t, kmC$time); ifelse(idx == 0L, 1, kmC$surv[pmax(idx, 1L)]) }
}
horizon_audit_competing <- function(D, times, cause_codes, cause_labels, min_events = 10L, min_at_risk = 50L, ghat_threshold = 0.02) {
  G <- ghat_fun(D$TIME, D$EVENT)
  out <- rbindlist(lapply(seq_along(cause_codes), function(j) {
    rbindlist(lapply(times, function(t) {
      ne <- sum(D$EVENT == cause_codes[j] & D$TIME <= t); nr <- sum(D$TIME >= t); g <- G(t)
      status <- if (!is.finite(g) || g < ghat_threshold) "FAIL_ghat" else if (ne < min_events) "FAIL_events"
                else if (nr < min_at_risk) "FAIL_at_risk" else "PASS"
      data.table(cause = cause_labels[j], time_years = t, n_events_by_t = ne, n_at_risk = nr, ghat = g, status = status)
    }))
  }))
  common <- out[, .(all_pass = all(status == "PASS")), by = time_years][all_pass == TRUE, time_years]
  list(table = out, common_times = sort(common))
}

# ------------------------------------------------------------------------------
# Score() wrapper for one cause; returns tidy tables in the stage-03 column style.
# ------------------------------------------------------------------------------
score_by_cause <- function(models, D, cause_code, cause_label, times, cens_model = "km", conf_int = TRUE, B = 0L,
                           seed = 42L, key_pairs = character(0)) {
  set.seed(seed)
  sc <- tryCatch(
    riskRegression::Score(models, formula = Hist(TIME, EVENT) ~ 1, data = D, cause = cause_code, times = times,
                          metrics = c("AUC", "Brier"), summary = "ibs", cens.model = cens_model,
                          conf.int = conf_int, split.method = "none", B = B, null.model = TRUE, contrasts = TRUE),
    error = function(e) { cat("  ✗ Score() failed for cause ", cause_label, ": ", conditionMessage(e), "\n", sep = ""); NULL })
  if (is.null(sc)) return(NULL)
  tidy <- function(x) { x <- as.data.table(x); if ("times" %in% names(x)) setnames(x, "times", "time_years"); x[, cause := cause_label]; x }
  auc <- tidy(sc$AUC$score); brier <- tidy(sc$Brier$score)
  auc_c <- tryCatch(tidy(sc$AUC$contrasts), error = function(e) NULL)
  brier_c <- tryCatch(tidy(sc$Brier$contrasts), error = function(e) NULL)
  label_contrasts <- function(ct, delta_col) {
    if (is.null(ct) || !nrow(ct)) return(ct)
    ct[, model := as.character(model)]; ct[, reference := as.character(reference)]
    pid <- paste0(ct$model, ":", ct$reference); rpid <- paste0(ct$reference, ":", ct$model)
    swap <- !(pid %in% key_pairs) & (rpid %in% key_pairs)
    if (any(swap)) {
      if (delta_col %in% names(ct)) ct[swap, (delta_col) := -get(delta_col)]
      if (all(c("lower", "upper") %in% names(ct))) ct[swap, c("lower", "upper") := .(-upper, -lower)]
      ct[swap, c("model", "reference") := .(reference, model)]
    }
    ct[, contrast_label := paste0(model, ":", reference)]
    ct[, is_key_contrast := contrast_label %in% key_pairs]
    ct
  }
  list(auc = auc, brier = brier, auc_contrasts = label_contrasts(auc_c, "delta.AUC"),
       brier_contrasts = label_contrasts(brier_c, "delta.Brier"))
}

# Trapezoid integration from 0 (03_discrimination_metrics.R:633-660), grouped.
trapezoid_integrate <- function(curve_dt, value_col, start_value, group_cols = "model") {
  out <- list()
  keys <- unique(curve_dt[, ..group_cols])
  for (r in seq_len(nrow(keys))) {
    key <- keys[r]
    dd <- curve_dt[key, on = group_cols][, .(time_years, val = get(value_col))]
    dd <- dd[is.finite(time_years) & is.finite(val)]; setorder(dd, time_years)
    if (!nrow(dd)) next
    if (dd$time_years[1] > 0) dd <- rbind(data.table(time_years = 0, val = start_value), dd)
    area <- numeric(nrow(dd)); avg <- numeric(nrow(dd)); avg[1] <- start_value
    if (nrow(dd) > 1) for (i in 2:nrow(dd)) {
      area[i] <- area[i - 1] + 0.5 * (dd$time_years[i] - dd$time_years[i - 1]) * (dd$val[i] + dd$val[i - 1])
      avg[i] <- if (dd$time_years[i] > 0) area[i] / dd$time_years[i] else start_value
    }
    tmp <- cbind(key[rep(1, nrow(dd))], data.table(time_years = dd$time_years, integrated = avg))
    out[[r]] <- tmp[time_years > 0]
  }
  rbindlist(out)
}

# ------------------------------------------------------------------------------
# Aalen–Johansen cumulative incidence (survival's multi-state survfit).
# ------------------------------------------------------------------------------
aj_cif <- function(TIME, EVENT, times, cause_code) {
  ev <- factor(EVENT, levels = c(0, sort(unique(EVENT[EVENT != 0]))))
  if (nlevels(ev) < 2 || !cause_code %in% levels(ev))
    return(data.table(time_years = times, cif = 0, se = NA_real_))
  sf <- survfit(Surv(TIME, ev) ~ 1)
  st <- which(sf$states == as.character(cause_code))
  sm <- summary(sf, times = times, extend = TRUE)
  ps <- sm$pstate; se <- sm$std.err
  if (is.null(dim(ps))) { ps <- matrix(ps, ncol = length(sf$states)); se <- matrix(se, ncol = length(sf$states)) }
  data.table(time_years = times, cif = ps[, st], se = se[, st])
}

# Decile calibration of predicted cause-j CIFs against Aalen-Johansen observed CIFs.
# Disclosure (same rule as stage 05): adjacent risk deciles are merged until every
# published group has n >= T, D_j(t) >= T and n - D_j(t) >= T, where D_j(t) = cause-j
# first events by t in the group (merge_groups_for_disclosure, prs_risk_utils.R).
# Otherwise obs_cif x n would recover a group's event count. NULL if no grouping passes.
decile_calibration_cif <- function(pred, TIME, EVENT, cause_code, t, n_groups = 10L, min_cell = 10L) {
  ok <- is.finite(pred); pred <- pred[ok]; TIME <- TIME[ok]; EVENT <- EVENT[ok]
  probs <- seq(0, 1, length.out = n_groups + 1)
  brks <- unique(quantile(pred, probs = probs, na.rm = TRUE))
  if (length(brks) < 3) return(NULL)
  grp0 <- cut(pred, breaks = brks, include.lowest = TRUE, labels = FALSE)
  K0 <- max(grp0)
  n0 <- tabulate(grp0, K0); d0 <- tabulate(grp0[EVENT == cause_code & TIME <= t], K0)
  lab <- merge_groups_for_disclosure(n0, d0, min_cell)
  if (is.null(lab)) return(NULL)
  grp <- lab[grp0]
  rows <- list()
  for (g in sort(unique(grp))) {
    idx <- which(grp == g); orig <- which(lab == g)
    aj <- aj_cif(TIME[idx], EVENT[idx], t, cause_code)
    rows[[length(rows) + 1]] <- data.table(group = g, decile_from = min(orig), decile_to = max(orig), n = length(idx),
                                           pred_cif = mean(pred[idx]), obs_cif = aj$cif, obs_se = aj$se)
  }
  tab <- rbindlist(rows); if (!nrow(tab)) return(NULL)
  o_all <- aj_cif(TIME, EVENT, t, cause_code)$cif; e_all <- mean(pred)
  tab[, var_O := ifelse(is.finite(obs_se) & obs_se > 0, obs_se^2, NA_real_)]
  chisq <- sum((tab$obs_cif - tab$pred_cif)^2 / tab$var_O, na.rm = TRUE)
  dfc <- sum(is.finite(tab$var_O)) - 1L
  fitl <- tryCatch(lm(obs_cif ~ pred_cif, data = tab, weights = n), error = function(e) NULL)
  gor <- rep(NA_integer_, length(ok)); gor[ok] <- grp            # group of every input row (NA = no prediction)
  list(groups = tab, group_of_row = gor,
       metrics = data.table(time_years = t, ICI = mean(abs(tab$pred_cif - tab$obs_cif)),
                            E_statistic = sum((tab$pred_cif - tab$obs_cif)^2),
                            O_overall = o_all, E_overall = e_all, OE = o_all / e_all,
                            grouped_chisq = chisq, grouped_df = dfc,
                            grouped_p = if (dfc > 0) pchisq(chisq, dfc, lower.tail = FALSE) else NA_real_,
                            grouped_calibration_slope = if (!is.null(fitl)) unname(coef(fitl)[2]) else NA_real_,
                            grouped_calibration_intercept = if (!is.null(fitl)) unname(coef(fitl)[1]) else NA_real_,
                            n_groups = nrow(tab), n_deciles_merged = K0 - nrow(tab)))
}

# Rule G for the Aalen-Johansen table: a cause x time row is published only when the
# cumulative first events of that cause by t are 0 or >= T, and >= T people are still at
# risk at t and have not had that event (otherwise CIF x N recovers the count).
gate_aj_rows <- function(aj, D, cause_codes, thr) {
  aj <- copy(aj)
  aj[, `:=`(minimum_cell_count_pass = TRUE, suppression_reason = NA_character_)]
  N <- nrow(D)
  for (i in seq_len(nrow(aj))) {
    j <- cause_codes[[aj$cause[i]]]; t <- aj$time_years[i]
    d <- sum(D$EVENT == j & D$TIME <= t); nr <- sum(D$TIME >= t)
    reason <- if (is_small_count(d, thr)) "group_events" else if (is_small_count(N - d, thr)) "complement_counts"
              else if (nr < thr) "n_risk" else NA_character_
    if (!is.na(reason)) aj[i, `:=`(cif = NA_real_, se = NA_real_, minimum_cell_count_pass = FALSE, suppression_reason = reason)]
  }
  aj[]
}

# coarsen_attrition() lives in prs_risk_utils.R (shared with the main driver's publish step).

# Fixed-effect pooling of cohort-specific log-HRs when cohorts OVERLAP (the same person
# can be in several T1 cohorts of a shared-T2 hub). Covariances between cohort estimates
# come from the dfbeta (influence) residuals of the shared individuals, the diagonal from
# the robust (sandwich) variance, and the pooled estimate is the GLS mean. Inference is
# valid under overlap, unlike inverse-variance pooling that assumes independent cohorts.
pooled_overlap <- function(fits, vars, ids) {
  k0 <- length(fits); vars <- rep_len(vars, k0)
  ok <- vapply(seq_len(k0), function(a) !is.null(fits[[a]]) && vars[a] %in% names(coef(fits[[a]])), logical(1))
  fits <- fits[ok]; vars <- vars[ok]; ids <- ids[ok]; k <- length(fits)
  if (k == 0) return(NULL)
  b <- vapply(seq_len(k), function(a) unname(coef(fits[[a]])[vars[a]]), numeric(1))
  inf <- lapply(seq_len(k), function(a) { r <- residuals(fits[[a]], type = "dfbeta"); if (is.null(dim(r))) r <- matrix(r, ncol = 1)
    colnames(r) <- names(coef(fits[[a]])); r[, vars[a]] })
  if (!all(lengths(inf) == lengths(ids))) return(NULL)
  V <- matrix(0, k, k); overlap <- FALSE
  for (a in seq_len(k)) for (c in a:k) {
    common <- intersect(ids[[a]], ids[[c]]); if (c > a && length(common)) overlap <- TRUE
    V[a, c] <- V[c, a] <- if (length(common)) sum(inf[[a]][match(common, ids[[a]])] * inf[[c]][match(common, ids[[c]])]) else 0
  }
  Vi <- tryCatch(solve(V), error = function(e) NULL)
  if (is.null(Vi)) return(NULL)
  one <- rep(1, k); den <- as.numeric(t(one) %*% Vi %*% one)
  est <- as.numeric(t(one) %*% Vi %*% b) / den; se <- sqrt(1 / den)
  data.table(k = k, pooled_logHR_GLS = est, se_GLS = se, HR_GLS = exp(est), CI_lower_GLS = exp(est - 1.96 * se),
             CI_upper_GLS = exp(est + 1.96 * se), p_GLS = 2 * pnorm(-abs(est / se)), cohorts_overlap = overlap)
}

# ------------------------------------------------------------------------------
# Top-1 next-event accuracy. cif: n x K matrix (columns = T2 causes in code order).
# Definitions:
#   event_only       among first T2 events by t: argmax_j CIF_j(t) == observed cause
#   event_only_ipcw  same, weighted by 1/G(T_i-) (reverse-KM censoring survival)
#   with_event_free  classes = T2 causes + event-free; denominators = event by t OR
#                    event-free through t; censored / dead before t excluded
# Returns list(rows, correct = logical vector on the evaluation set, confusion)
# ------------------------------------------------------------------------------
top1_accuracy <- function(cif, surv_t, TIME, EVENT, t, t2_codes, t2_labels, definition = "event_only") {
  K <- length(t2_codes); pred_idx <- max.col(cif[, seq_len(K), drop = FALSE], ties.method = "first")
  if (definition %in% c("event_only", "event_only_ipcw")) {
    elig <- EVENT %in% t2_codes & TIME <= t
    obs <- match(EVENT, t2_codes)
    if (definition == "event_only_ipcw") {
      kmc <- survfit(Surv(TIME, as.integer(EVENT == 0)) ~ 1)
      Gm <- function(tt) { idx <- findInterval(tt - .Machine$double.eps^0.5, kmc$time); ifelse(idx == 0L, 1, kmc$surv[pmax(idx, 1L)]) }
      w <- ifelse(elig, 1 / pmax(Gm(TIME), 1e-8), 0)
    } else w <- as.numeric(elig)
    correct <- pred_idx == obs
    acc <- sum(w[elig] * correct[elig]) / sum(w[elig])
    base <- max(tapply(w[elig], obs[elig], sum)) / sum(w[elig])
    conf <- data.table(observed = t2_labels[obs[elig]], predicted = t2_labels[pred_idx[elig]])[, .N, by = .(observed, predicted)]
    return(list(row = data.table(time_years = t, definition = definition, n_eval = sum(elig), accuracy = acc, majority_baseline = base),
                correct = correct, elig = elig, confusion = conf))
  }
  # with_event_free
  elig <- (EVENT %in% t2_codes & TIME <= t) | (TIME > t)
  obs <- ifelse(TIME > t, K + 1L, match(EVENT, t2_codes))
  pmat <- cbind(cif[, seq_len(K), drop = FALSE], surv_t)
  pred <- max.col(pmat, ties.method = "first")
  correct <- pred == obs
  acc <- mean(correct[elig]); base <- max(table(obs[elig])) / sum(elig)
  labs <- c(t2_labels, "event-free")
  conf <- data.table(observed = labs[obs[elig]], predicted = labs[pred[elig]])[, .N, by = .(observed, predicted)]
  list(row = data.table(time_years = t, definition = definition, n_eval = sum(elig), accuracy = acc, majority_baseline = base),
       correct = correct, elig = elig, confusion = conf)
}

mcnemar_exact <- function(c1, c2, elig) {
  a <- sum(c1[elig] & !c2[elig]); b <- sum(!c1[elig] & c2[elig])
  if (a + b == 0) return(1)
  binom.test(b, a + b, 0.5)$p.value
}

# ------------------------------------------------------------------------------
# DerSimonian–Laird random-effects pooling (hand-coded; no extra dependency).
# ------------------------------------------------------------------------------
dl_pool <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- se[ok]; k <- length(y)
  if (k == 0) return(data.table(k = 0L))
  w <- 1 / se^2; fe <- sum(w * y) / sum(w); se_fe <- sqrt(1 / sum(w))
  Q <- sum(w * (y - fe)^2); dfq <- k - 1
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- if (k > 1 && C > 0) max(0, (Q - dfq) / C) else 0
  wr <- 1 / (se^2 + tau2); re <- sum(wr * y) / sum(wr); se_re <- sqrt(1 / sum(wr))
  I2 <- if (k > 1 && Q > 0) max(0, (Q - dfq) / Q) else 0
  data.table(k = k, pooled_logHR_RE = re, se_RE = se_re, HR_RE = exp(re), CI_lower_RE = exp(re - 1.96 * se_re),
             CI_upper_RE = exp(re + 1.96 * se_re), p_RE = 2 * pnorm(-abs(re / se_re)),
             pooled_logHR_FE = fe, se_FE = se_fe, HR_FE = exp(fe), tau2 = tau2, Q = Q, Q_df = dfq,
             Q_p = if (dfq > 0) pchisq(Q, dfq, lower.tail = FALSE) else NA_real_, I2 = I2)
}

# PRS correlation and VIF tables (stage-01 schema: prs_correlation / prs_vif)
prs_correlation_table <- function(D, cols) {
  if (length(cols) < 2) return(NULL)
  rbindlist(lapply(seq_len(length(cols) - 1), function(i) rbindlist(lapply((i + 1):length(cols), function(j) {
    ok <- is.finite(D[[cols[i]]]) & is.finite(D[[cols[j]]])
    data.table(prs_a = cols[i], prs_b = cols[j],
               pearson = cor(D[[cols[i]]][ok], D[[cols[j]]][ok]),
               spearman = cor(D[[cols[i]]][ok], D[[cols[j]]][ok], method = "spearman"), n = sum(ok))
  }))))
}
prs_vif_table <- function(D, cols) {
  if (length(cols) < 2) return(NULL)
  rbindlist(lapply(cols, function(cc) {
    others <- setdiff(cols, cc)
    f <- as.formula(paste(cc, "~", paste(others, collapse = " + ")))
    r2 <- tryCatch(summary(lm(f, data = D))$r.squared, error = function(e) NA_real_)
    data.table(prs = cc, r_squared_on_others = r2, VIF = if (is.finite(r2) && r2 < 1) 1 / (1 - r2) else NA_real_)
  }))
}

# Reference individual for illustrative predictions: medians / modes of the covariates.
reference_newdata <- function(D, cols) {
  nd <- list()
  for (cc in cols) {
    v <- D[[cc]]
    if (is.factor(v) || is.character(v) || is.logical(v)) {
      tb <- table(v); nd[[cc]] <- if (is.factor(v)) factor(names(tb)[which.max(tb)], levels = levels(v)) else names(tb)[which.max(tb)]
    } else if (length(unique(v[is.finite(v)])) <= 2) {
      tb <- table(v); nd[[cc]] <- as.numeric(names(tb)[which.max(tb)])
    } else nd[[cc]] <- median(v, na.rm = TRUE)
  }
  as.data.table(nd)
}

write_table <- function(dt, outdir, prefix, name, quiet = FALSE) {
  if (is.null(dt)) return(invisible(NULL))
  fn <- file.path(outdir, paste0(prefix, name, ".csv"))
  fwrite(dt, fn)
  if (!quiet) cat("  ✓", basename(fn), "\n")
  invisible(fn)
}
