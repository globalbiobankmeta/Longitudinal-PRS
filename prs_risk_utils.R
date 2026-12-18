# ==============================================================================
# prs_risk_utils.R - Shared risk-prediction helpers for the PRS evaluation pipeline
# ==============================================================================
# Sourced by 04_reclassification.R, 05_calibration.R and 06_cumulative_incidence.R.
#
# WHY THIS FILE EXISTS
#   Predicted absolute risk at a horizon was previously computed three different
#   ways, which could disagree on identical input:
#     04 : basehaz(fit)          + which.min(abs(t - .))   [nearest neighbour]
#     05 : survfit(fit)          + findInterval            [correct step lookup]
#     06 : survfit(fit, newdata) + which.min, indexing the wrong matrix axis
#
#   Two defects were present:
#
#   (1) TIME-SCALE MISMATCH. 01_fit_models.R fits start-stop models,
#       Surv(START, STOP, PHENO), so the baseline hazard is indexed on the
#       START/STOP scale (e.g. age). Evaluation horizons, however, are on the
#       follow-up scale TIME = STOP - START. Indexing the first with the second
#       silently returns the wrong risk whenever START != 0 - i.e. whenever
#       --time_entry is used for a landmark analysis.
#
#   (2) WRONG MATRIX AXIS. survfit(fit, newdata=)$surv is times x individuals.
#       Selecting S[, idx] with a *time* index returns one individual's whole
#       time-course instead of every individual's risk at t.
#
#   predict_risk_at_horizon() below fixes both. It returns risk conditional on
#   being event-free at entry:
#
#       r_i(h) = 1 - [ S0(START_i + h) / S0(START_i) ] ^ exp(lp_i)
#
#   When START = 0 this reduces exactly to 1 - S0(h)^exp(lp), so results from
#   runs without --time_entry are unchanged.
#
# Author: Ying Wang (yiwang@broadinstitute.org)
# ==============================================================================

suppressPackageStartupMessages(library(survival))
# Models fitted by 01 may contain ns(age) terms; splines must be attached wherever
# those models are predicted/re-evaluated (predict, basehaz, riskRegression::Score).
suppressPackageStartupMessages(library(splines))

# ------------------------------------------------------------------------------
# save_plot_cairo() — save a ggplot/base plot, preferring Cairo (nicer, needs
# X11/XQuartz) but falling back to base grDevices so headless machines still
# produce figures. Never aborts the caller. Shared by 04/05/06 (03 has its own
# copy since it does not source this helper).
# ------------------------------------------------------------------------------
save_plot_cairo <- function(plot_obj, filename, width, height, dpi = 300, formats = c("png")) {
  have_cairo <- requireNamespace("Cairo", quietly = TRUE)
  for (fmt in formats) {
    if (!fmt %in% c("png", "pdf")) { warning("Unsupported format: ", fmt); next }
    # Strip any existing extension, then append. Substituting only when the name
    # already ends in .png/.pdf meant an extensionless filename produced the same
    # path for every requested format (each overwriting the last).
    stem    <- sub("\\.(png|pdf)$", "", filename, ignore.case = TRUE)
    outfile <- paste0(stem, ".", fmt)
    ok <- FALSE
    if (have_cairo) ok <- tryCatch({
      if (fmt == "png") Cairo::CairoPNG(filename = outfile, width = width, height = height, units = "in", dpi = dpi)
      else              Cairo::CairoPDF(file = outfile, width = width, height = height)
      print(plot_obj); grDevices::dev.off(); TRUE
    }, error = function(e) { try(grDevices::dev.off(), silent = TRUE); FALSE })
    if (!ok) tryCatch({
      if (fmt == "png") grDevices::png(filename = outfile, width = width, height = height, units = "in", res = dpi)
      else              grDevices::pdf(file = outfile, width = width, height = height)
      print(plot_obj); grDevices::dev.off()
      if (!have_cairo) message("Cairo unavailable; wrote ", basename(outfile), " via grDevices fallback")
    }, error = function(e) warning("Could not save plot ", basename(outfile), ": ", conditionMessage(e)))
  }
}

# ------------------------------------------------------------------------------
# Baseline survival S0(t) for a fitted coxph model, as step function(s).
# Non-stratified: returns list(strata = FALSE, base = list(time, surv)).
# Stratified:     returns list(strata = TRUE, var = <strata variable name>,
#                              bases = named list of per-stratum list(time, surv)),
#                 keyed by the basehaz strata labels (e.g. "T1_STATUS=Incident").
# Returns NULL if unavailable.
# ------------------------------------------------------------------------------
.baseline_survival <- function(fit) {
  bh <- tryCatch(survival::basehaz(fit, centered = TRUE), error = function(e) NULL)
  if (is.null(bh) || !nrow(bh)) return(NULL)
  if (!"strata" %in% names(bh)) {
    ord <- order(bh$time)
    return(list(strata = FALSE, base = list(time = bh$time[ord], surv = exp(-bh$hazard[ord]))))
  }
  # Stratified: one baseline per stratum label.
  labs <- as.character(bh$strata)
  bases <- lapply(split(bh, labs), function(d) {
    ord <- order(d$time); list(time = d$time[ord], surv = exp(-d$hazard[ord]))
  })
  svar <- tryCatch(survival::untangle.specials(stats::terms(fit), "strata")$vars,
                   error = function(e) NULL)
  list(strata = TRUE, var = svar, bases = bases)
}

# ------------------------------------------------------------------------------
# Step-function lookup: value of S0 at each requested time.
# Uses findInterval (last observed time <= t), never a nearest-neighbour match,
# so a horizon can never be served by a LATER event time.
# S0(t) = 1 for t before the first event time.
#
# extrapolate = FALSE (default): times beyond the LAST baseline event time return
# NA rather than the carried-forward final value. Carrying forward makes
# S0(exit)/S0(entry) collapse to 1 once both fall past the observed range, which
# reports an UNSUPPORTED horizon as exactly zero risk — indistinguishable from a
# genuinely zero-risk person. Use horizon_support() to see which strata/horizons
# are affected.
# ------------------------------------------------------------------------------
.S0_at <- function(base, t, extrapolate = FALSE) {
  if (is.null(base)) return(rep(NA_real_, length(t)))
  idx <- findInterval(t, base$time)
  out <- ifelse(idx == 0L, 1, base$surv[pmax(idx, 1L)])
  if (!extrapolate) {
    tmax <- if (length(base$time)) max(base$time, na.rm = TRUE) else NA_real_
    out[is.finite(t) & t > tmax] <- NA_real_
  }
  as.numeric(out)
}

# ------------------------------------------------------------------------------
# horizon_support() — per-stratum diagnostics for a requested horizon, so an
# unsupported stratum is reported rather than silently returning zero risk.
# Returns a data.frame: stratum, n, n_at_risk_at_end, n_events_by_end,
# censoring_survival, max_baseline_time, supported.
# ------------------------------------------------------------------------------
horizon_support <- function(fit, newdata, horizon, start_col = "START",
                            time_col = "TIME", status_col = "PHENO") {
  base <- .baseline_survival(fit)
  n <- nrow(newdata)
  strat <- rep("(all)", n)
  if (!is.null(base) && isTRUE(base$strata)) {
    inner <- sub("^strata\\((.*)\\)$", "\\1",
                 if (is.null(base$var)) "" else base$var[1])
    if (nzchar(inner) && inner %in% names(newdata))
      strat <- as.character(newdata[[inner]])
  }
  start <- if (start_col %in% names(newdata)) as.numeric(newdata[[start_col]]) else rep(0, n)
  tt    <- if (time_col   %in% names(newdata)) as.numeric(newdata[[time_col]])  else rep(NA_real_, n)
  ev    <- if (status_col %in% names(newdata)) as.numeric(newdata[[status_col]]) else rep(NA_real_, n)

  do.call(rbind, lapply(sort(unique(strat)), function(s) {
    ix <- which(strat == s)
    b  <- if (!is.null(base) && isTRUE(base$strata)) {
            base$bases[[s]] %||% base$bases[[paste0(sub("^strata\\((.*)\\)$", "\\1", base$var[1]), "=", s)]]
          } else if (!is.null(base)) base$base else NULL
    tmax <- if (!is.null(b) && length(b$time)) max(b$time, na.rm = TRUE) else NA_real_
    # follow-up scale: horizon is measured from each person's own entry
    endpoint <- start[ix] + horizon
    cs <- tryCatch({
      kmc <- survival::survfit(survival::Surv(tt[ix], 1 - ev[ix]) ~ 1)
      .S0_at(list(time = kmc$time, surv = kmc$surv), horizon, extrapolate = TRUE)
    }, error = function(e) NA_real_)
    data.frame(
      stratum = s, n = length(ix),
      n_at_risk_at_end = sum(tt[ix] >= horizon, na.rm = TRUE),
      n_events_by_end  = sum(tt[ix] <= horizon & ev[ix] == 1, na.rm = TRUE),
      censoring_survival = as.numeric(cs)[1],
      max_baseline_time  = tmax,
      supported = isTRUE(is.finite(tmax) && all(endpoint <= tmax, na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
  }))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ------------------------------------------------------------------------------
# predict_risk_at_horizon()
#
#   fit      : coxph model (start-stop or single-time)
#   newdata  : data.frame / data.table of individuals
#   horizon  : scalar time, on the FOLLOW-UP scale (years since entry)
#   start_col: column in newdata holding entry time on the model's time scale.
#              Defaults to "START"; if absent or all zero, entry is treated as 0
#              and the result is the ordinary 1 - S0(h)^exp(lp).
#
#   Returns a numeric vector of length nrow(newdata): probability of the event
#   by `horizon` years after entry, conditional on being event-free at entry.
# ------------------------------------------------------------------------------
predict_risk_at_horizon <- function(fit, newdata, horizon,
                                    start_col = "START") {
  n <- nrow(newdata)
  if (is.null(n) || n == 0L) return(numeric(0))

  # -- horizon must be a single finite non-negative number. A vector would be
  #    silently recycled against the per-person START and produce nonsense.
  if (length(horizon) != 1L || !is.finite(horizon) || horizon < 0)
    stop("horizon must be one finite, non-negative number; got length ",
         length(horizon), ".")

  # A zero-length interval carries no risk, whatever the baseline support is.
  # Returned BEFORE the support check below by design.
  if (horizon == 0) return(rep(0, n))

  # -- CENTERING (critical). basehaz(centered=TRUE) is centered at the OVERALL
  #    fit$means, but predict(type="lp") defaults to reference="strata", which
  #    centers within each stratum. Combining them multiplies risk by a
  #    stratum-dependent constant (measured: 2.16x in one stratum, 0.52x in the
  #    other). reference="sample" puts the linear predictor on the same overall
  #    reference as basehaz. For an unstratified model the two are identical, so
  #    this cannot move non-stratified results.
  # Covariate-free models (e.g. ~ strata(X)) have no coefficients; lp is 0 for all.
  # Some survival builds error inside predict() for such a fit, which the tryCatch
  # below would turn into an all-NA risk vector; others return zeros. Branch first
  # so the result is the same either way.
  if (length(stats::coef(fit)) == 0L) {
    lp <- rep(0, n)
  } else {
    lp <- tryCatch(as.numeric(stats::predict(fit, newdata = newdata, type = "lp",
                                             reference = "sample")),
                   error = function(e) NULL)
    if (is.null(lp) || !length(lp)) return(rep(NA_real_, n))
  }

  base <- .baseline_survival(fit)
  if (is.null(base)) return(rep(NA_real_, n))

  # Entry time on the model's own time scale. A missing start_col means the model
  # has no delayed entry (entry at 0); a PRESENT but non-finite value is a data or
  # programming error and must not be silently reinterpreted as entry at time 0.
  start <- if (!is.null(start_col) && start_col %in% names(newdata)) {
    s <- as.numeric(newdata[[start_col]])
    if (any(!is.finite(s)))
      stop("Column '", start_col, "' contains ", sum(!is.finite(s)),
           " missing or non-finite entry time(s); cannot compute conditional risk.")
    s
  } else {
    rep(0, n)
  }

  # S0 at entry and at entry + horizon; the ratio is the conditional baseline.
  if (!isTRUE(base$strata)) {
    S0_entry <- .S0_at(base$base, start)
    S0_exit  <- .S0_at(base$base, start + horizon)
  } else {
    # Stratified model: use each individual's stratum baseline. Match basehaz
    # labels like "T1_STATUS=Incident" against the newdata factor column.
    # Only a SINGLE strata() term is supported: with two the basehaz labels are
    # interaction cells and base$var[1] would silently select the wrong baseline.
    if (length(base$var) != 1L)
      stop("Exactly one strata() term is supported; this model has ",
           length(base$var), " (", paste(base$var, collapse = ", "), ").")
    inner <- sub("^strata\\((.*)\\)$", "\\1", if (is.null(base$var)) "" else base$var[1])
    if (!nzchar(inner) || !inner %in% names(newdata))
      stop("Could not identify the model strata variable ('", inner,
           "') in newdata; cannot select the correct baseline hazard.")
    labels  <- names(base$bases)
    row_lab <- paste0(inner, "=", as.character(newdata[[inner]]))
    # Fall back: if labels don't carry "var=", match on the bare level.
    if (!any(row_lab %in% labels)) row_lab <- as.character(newdata[[inner]])
    unmatched <- !row_lab %in% labels
    if (any(unmatched))
      stop("Unmatched strata level(s) in newdata: ",
           paste(unique(row_lab[unmatched]), collapse = ", "),
           ". Baseline hazards are available for: ", paste(labels, collapse = ", "), ".")
    S0_entry <- rep(NA_real_, n); S0_exit <- rep(NA_real_, n)
    for (lb in unique(row_lab)) {
      b <- base$bases[[lb]]
      idx <- which(row_lab == lb)
      if (is.null(b)) next               # stays NA
      S0_entry[idx] <- .S0_at(b, start[idx])
      S0_exit[idx]  <- .S0_at(b, start[idx] + horizon)
    }
  }

  # NA denominator => entry outside baseline support; NA exit => horizon beyond
  # support (see .S0_at). Both propagate as NA rather than a fabricated 0 risk.
  ratio <- ifelse(is.finite(S0_entry) & S0_entry > 0 & is.finite(S0_exit),
                  S0_exit / S0_entry, NA_real_)
  ratio <- pmin(pmax(ratio, 0), 1)

  # risk = 1 - ratio^exp(lp), computed as -expm1(exp(lp)*log(ratio)) to avoid
  # cancellation when ratio is very close to 1 and overflow for large lp.
  risk <- rep(NA_real_, length(ratio))
  ok <- is.finite(ratio) & ratio > 0 & ratio < 1 & is.finite(lp)
  risk[ok] <- -expm1(exp(lp[ok]) * log(ratio[ok]))
  risk[is.finite(ratio) & ratio == 1] <- 0
  risk[is.finite(ratio) & ratio == 0 & is.finite(lp)] <- 1
  as.numeric(pmin(pmax(risk, 0), 1))
}

# ------------------------------------------------------------------------------
# predict_survival_at_horizon() - convenience complement, S(h) = 1 - risk(h).
# ------------------------------------------------------------------------------
predict_survival_at_horizon <- function(fit, newdata, horizon, start_col = "START") {
  1 - predict_risk_at_horizon(fit, newdata, horizon, start_col = start_col)
}

# ------------------------------------------------------------------------------
# ipcw_weights() — inverse-probability-of-censoring weights for reducing a
# censored survival outcome to a binary outcome AT A HORIZON.
#
# Evaluating "did the event happen by time h?" with the eventual status is wrong
# twice over: someone whose event occurs after h is counted as an event at h, and
# someone censored before h is counted as a non-event. IPCW fixes this by
# restricting to individuals whose status at h is KNOWN and up-weighting them by
# the probability of remaining uncensored:
#
#   event by h            -> D = 1, w = 1 / G(T_i-)
#   event-free through h  -> D = 0, w = 1 / G(h)
#   censored before h     -> status unknown, w = 0 (dropped)
#
# G is the Kaplan-Meier estimate of the CENSORING distribution (the "reverse KM"),
# the same quantity 03_discrimination_metrics.R computes for its G-hat guards.
#
# Returns list(D, w, keep, n_dropped, G_at_horizon).
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# suppress_small_cells() — consortium disclosure control for published subgroup
# tables. A row is suppressed when ANY of its count columns is a small non-zero
# integer (1..threshold-1): both the count columns AND the named estimate columns
# are set to NA, and a minimum_cell_count_pass flag records the outcome. Zero and
# NA counts are not themselves disclosive and pass. Modifies and returns a
# data.table. Defined once here (sourced by 05/06) and inlined identically in
# 01/02, which do not source this file.
# ------------------------------------------------------------------------------
suppress_small_cells <- function(x, count_cols, threshold = 10L, estimate_cols = character()) {
  count_cols    <- intersect(count_cols, names(x))
  estimate_cols <- intersect(estimate_cols, names(x))
  if (!length(count_cols)) { x[, minimum_cell_count_pass := TRUE]; return(x[]) }
  small <- Reduce(`|`, lapply(count_cols, function(cc) {
    v <- suppressWarnings(as.numeric(x[[cc]])); is.finite(v) & v > 0 & v < threshold
  }))
  small[is.na(small)] <- FALSE
  x[, minimum_cell_count_pass := !small]
  if (any(small)) for (cc in unique(c(count_cols, estimate_cols)))
    x[small, (cc) := NA]
  x[]
}

# TRUE where v is a count that may not be published (1..thr-1). 0 / NA / >= thr pass.
is_small_count <- function(v, thr) { v <- suppressWarnings(as.numeric(v)); is.finite(v) & v > 0 & v < thr }

# Disclosure: a table computed on a subset S of the cohort (people with a prediction, clinical
# complete cases) sits next to cohort-level counts, so cohort minus subset reveals the excluded
# set U; and a model's total events (stage 01) minus S's events by t give S's events after t.
# Subset-level observed risks at t are published only if, for U: size, events by t, non-events
# and number at risk at t, and for both U and S: events after t and events between t and every
# other horizon published from the same subset (other_t), are each 0 or >= thr.
excluded_set_ok <- function(time, status, excluded, t, thr, other_t = numeric(0)) {
  u <- which(excluded); if (!length(u)) return(TRUE)
  ev <- !is.na(status) & status != 0 & is.finite(time)
  D <- function(idx, h) sum(ev[idx] & time[idx] <= h)
  ot <- setdiff(other_t[is.finite(other_t)], t)
  chk <- function(idx) {
    Dt <- D(idx, t)
    c(sum(ev[idx]) - Dt, vapply(ot, function(h) abs(D(idx, h) - Dt), numeric(1)))
  }
  tu <- time[u]; Du <- D(u, t)
  !any(is_small_count(c(length(u), Du, length(u) - Du, sum(tu >= t, na.rm = TRUE), sum(tu > t, na.rm = TRUE),
                        chk(u), chk(which(!excluded))), thr))
}

# Disclosure (adaptive merging; replaces Rule G/P for calibration groups): start from
# the risk-ordered quantile groups and merge ADJACENT groups until every group has
# n >= T, D(t) >= T and n - D(t) >= T, where D(t) = events with time <= t. Otherwise
# obs_risk (1-KM) x n would recover a small group's event count. We require D(t) >= T
# (not "0 or >= T"): a zero-event decile is policy-safe, but merging it keeps every
# group's observed risk estimable (var > 0) and the calibration curve meaningful.
# Rule: repeatedly take the failing group with the fewest events and merge it with
# the neighbour that has fewer events (ties: fewer people). Because every published
# group then passes, no group is ever dropped and nothing leaks via n_analysed.
# Returns an integer vector mapping each original group (1..K) to a merged group
# (1..G), or NULL if even a single all-in-one group fails (total events < T etc.).
merge_groups_for_disclosure <- function(n, d, thr) {
  K <- length(n); lab <- seq_len(K)                 # lab[k] = merged-group id of original group k
  ok <- function(nn, dd) nn >= thr & dd >= thr & (nn - dd) >= thr
  repeat {
    gn <- as.numeric(tapply(n, lab, sum)); gd <- as.numeric(tapply(d, lab, sum)); G <- length(gn)
    bad <- which(!ok(gn, gd))
    if (!length(bad)) return(lab)
    if (G == 1L) return(NULL)
    f <- bad[order(gd[bad], gn[bad])][1]
    nb <- c(if (f > 1L) f - 1L, if (f < G) f + 1L)
    m <- nb[order(gd[nb], gn[nb])][1]
    lab[lab == max(f, m)] <- min(f, m)
    lab <- match(lab, sort(unique(lab)))           # renumber 1..G-1, order preserved
  }
}

# Rule D for an attrition table: every published step must remove 0 or >= T people, events
# and non-events (N - events). The first failing step is merged away by dropping a row (the later row of the
# pair, or the earlier one when the pair ends at the final row, which is always kept), and
# the check repeats. If only the first and final rows remain and still differ by 1..T-1,
# the first row's counts are blanked.
coarsen_attrition <- function(att, thr, cols = c("N_remaining", "events_remaining")) {
  att <- copy(att); cols <- intersect(cols, names(att))
  num <- function(cc, i) suppressWarnings(as.numeric(att[[cc]][i]))
  step_bad <- function(i) {
    d <- vapply(cols, function(cc) num(cc, i - 1) - num(cc, i), numeric(1))
    if (length(cols) == 2L) d <- c(d, d[1] - d[2])          # non-events removed
    any(is_small_count(d, thr))
  }
  repeat {
    n <- nrow(att); if (n < 2L) break
    bad <- Filter(step_bad, 2:n)
    if (!length(bad)) break
    i <- bad[1]
    if (n == 2L) { att[1, (cols) := NA]; break }
    att <- att[-(if (i < n) i else i - 1L)]
  }
  att[]
}

# ------------------------------------------------------------------------------
# scheme_horizon_gate(): one disclosure decision per PRS grouping scheme x horizon,
# computed identically by stages 02 and 06 (so cross-stage differences are covered).
#
#   time, status : follow-up and event indicator (one row per person)
#   schemes      : named list of group-label vectors (NA = not in the scheme), all on the
#                  same people. Pass every scheme that is published.
#   horizons     : the REQUESTED horizon grid (a superset of what any stage publishes);
#                  Inf is added and stands for whole-follow-up totals (N, events, rates).
#   thr          : T (--min-cell-count)
#   family       : named character vector scheme -> score family (schemes on the same score,
#                  e.g. progression_extreme_* and progression_Q5/Q10, whose groups are identical, nested or
#                  unions of each other). Default: every scheme is its own family.
#
# A scheme is published at horizon h only if, for every group g of the scheme AND every
# "band" B \ g where B is a group of another scheme strictly containing g:
#   G  n >= T, cumulative events D(h) = 0 or >= T, n - D(h) >= T, at risk R(h) = 0 or >= T;
#   I  for EVERY earlier horizon h' published by ANY scheme of the same family (and time 0):
#      events, censorings and risk-set exits in (h', h] are each 0 or >= T. (Identical or
#      union-equal groups occur in different schemes of a family, e.g. Top20% = quintile Q5,
#      so a difference can pair a horizon of one scheme with a horizon of another.)
# Failure of any group or band blanks the whole scheme at h (rule P). Horizons are decided in
# increasing order. Totals (Inf) are then checked against all published horizons of the
# family; if a scheme's totals fail only because of the intervals after the last horizons,
# the family's latest horizon is withdrawn (for all its schemes) until they pass, as long as
# that helps. Returns data.table(scheme, horizon, pass, reason, family).
# ------------------------------------------------------------------------------
scheme_horizon_gate <- function(time, status, schemes, horizons, thr, family = NULL) {
  H <- sort(unique(c(horizons[is.finite(horizons) & horizons > 0], Inf))); K <- length(H)
  if (is.null(family)) family <- setNames(names(schemes), names(schemes))
  family <- family[names(schemes)]; family[is.na(family)] <- names(schemes)[is.na(family)]
  ev <- as.integer(status) == 1L
  grp <- list()
  for (s in names(schemes)) {
    v <- as.character(schemes[[s]])
    for (l in sort(unique(v[!is.na(v)]))) grp[[length(grp) + 1L]] <- list(scheme = s, label = l, m = !is.na(v) & v == l)
  }
  counts <- function(m) {
    n <- sum(m)
    list(n = n, D = findInterval(H, sort(time[m & ev])), C = findInterval(H, sort(time[m & !ev])),
         R = n - findInterval(H, sort(time[m]), left.open = TRUE))
  }
  units <- lapply(grp, function(g) c(list(scheme = g$scheme, what = paste0("group ", g$label)), counts(g$m)))
  for (a in seq_along(grp)) for (b in seq_along(grp)) {        # bands B \ A, attached to A's scheme
    if (grp[[a]]$scheme == grp[[b]]$scheme) next
    A <- grp[[a]]$m; B <- grp[[b]]$m
    if (any(A & !B)) next                                     # A not inside B
    band <- B & !A; if (!any(band)) next                       # identical sets: covered by the family chain
    units[[length(units) + 1L]] <- c(list(scheme = grp[[a]]$scheme,
                                          what = paste0("band ", grp[[b]]$scheme, ":", grp[[b]]$label, " minus ", grp[[a]]$label)),
                                     counts(band))
  }
  small <- function(x) is_small_count(x, thr)
  # The groups of every scheme add up to the whole cohort, so each scheme also publishes the
  # cohort's D(h), C(h), R(h). That cohort unit is checked against the GLOBAL chain (horizons
  # published by any family) and against the cohort totals, which stage 01 always publishes.
  cohort <- c(list(scheme = NA_character_, what = "cohort", global = TRUE), counts(rep(TRUE, length(time))))
  # unit u at horizon index k against earlier published indices P (0 = time 0)
  fail_at <- function(u, k, P) {
    if (small(u$n) || u$n < thr) return("group_n")
    if (small(u$D[k]) || small(u$n - u$D[k])) return("group_events")
    if (small(u$R[k])) return("n_risk")
    for (p in c(0L, P[P < k])) {
      D0 <- if (p) u$D[p] else 0L; C0 <- if (p) u$C[p] else 0L; R0 <- if (p) u$R[p] else u$n
      if (small(u$D[k] - D0) || small(u$C[k] - C0) || small(R0 - u$R[k])) return("interval_counts")
    }
    # the cohort's totals are always published: the interval after k must pass as well
    if (isTRUE(u$global) && k < K && (small(u$D[K] - u$D[k]) || small(u$C[K] - u$C[k]) || small(u$R[k])))
      return("interval_counts_to_end")
    NA_character_
  }
  units_of <- split(units, vapply(units, `[[`, "", "scheme"))
  has_groups <- names(schemes) %in% names(units_of)
  scheme_fail <- function(s, k, Pf, Pg) {
    for (u in units_of[[s]]) { r <- fail_at(u, k, Pf)
      if (!is.na(r)) return(paste0(r, if (startsWith(u$what, "band")) "_nested_band" else "")) }
    r <- fail_at(cohort, k, Pg); if (!is.na(r)) return(paste0(r, "_cohort"))
    NA_character_
  }
  reason <- matrix(NA_character_, length(schemes), K, dimnames = list(names(schemes), NULL))
  reason[!has_groups, ] <- "no_groups"
  fams <- unique(family[has_groups]); Pf <- setNames(rep(list(integer(0)), length(fams)), fams); Pg <- integer(0)
  for (k in seq_len(K - 1L)) {                                 # finite horizons in increasing order, all families
    for (f in fams) {
      ss <- names(family)[family == f & has_groups]
      for (s in ss) reason[s, k] <- scheme_fail(s, k, Pf[[f]], Pg)
      if (any(is.na(reason[ss, k]))) Pf[[f]] <- c(Pf[[f]], k)
    }
    if (any(is.na(reason[has_groups, k]))) Pg <- c(Pg, k)
  }
  # Totals (Inf). Withdrawing a published horizon can only remove information, so it is safe.
  # Quantile schemes and the whole cohort may withdraw their family's latest horizon(s) to get
  # their totals published; extreme-tail schemes only lose their own totals (their totals are
  # far less useful than the main tables' horizons).
  for (f in fams) {
    ss <- names(family)[family == f & has_groups]
    repeat {
      for (s in ss) reason[s, K] <- scheme_fail(s, K, Pf[[f]], Pg)
      fixable <- ss[!is.na(reason[ss, K]) & !grepl("(^|_)extreme_", ss) &
                    is.na(vapply(ss, function(s) scheme_fail(s, K, integer(0), integer(0)), ""))]
      if (!length(fixable) || !length(Pf[[f]])) break
      last <- max(Pf[[f]]); Pf[[f]] <- setdiff(Pf[[f]], last)
      for (s in ss) if (is.na(reason[s, last])) reason[s, last] <- "interval_counts_to_end"
    }
  }
  data.table::rbindlist(lapply(names(schemes), function(s)
    data.table::data.table(scheme = s, horizon = H, pass = is.na(reason[s, ]), reason = reason[s, ], family = family[[s]])))
}

# Look up gate decisions for (scheme, time) pairs; a time not on the gate's grid fails, and
# without a gate everything fails (fail closed).
gate_lookup <- function(gate, scheme, time) {
  if (is.null(gate) || !nrow(gate)) return(rep(FALSE, length(time)))
  key <- paste(gate$scheme, signif(gate$horizon, 10)); val <- gate$pass
  hit <- match(paste(scheme, signif(time, 10)), key)
  ok <- val[hit]; ok[is.na(ok)] <- FALSE; ok
}

# Earlier/later published horizons of a FAMILY (any of its schemes), for data-determined times.
family_horizons <- function(gate, scheme) {
  f <- gate$family[gate$scheme == as.character(scheme)[1]][1]
  if (is.na(f)) f <- as.character(scheme)[1]
  sort(unique(gate$horizon[gate$family == f & gate$pass %in% TRUE]))
}

# Group-wise interval check across horizons for groupings that change with the horizon
# (calibration risk deciles merged differently per horizon; competing-risk CIFs by cause).
#   time, is_event : follow-up and the event of interest (other exits count as censorings)
#   members        : list (one per horizon, in increasing time order) of group ids per person,
#                    NA = not in a published group
#   times          : the horizons of `members`
# Walking the horizons in order, horizon k is kept only if, against EVERY earlier kept horizon
# p, each block of the coarsest common partition of the two groupings (people linked through
# shared groups) has 0 or >= T events and 0 or >= T other exits in (t_p, t_k]: differences of
# published group statistics across the two horizons can only resolve those blocks.
cross_horizon_keep <- function(time, is_event, members, times, thr) {
  keep <- logical(length(members)); kept <- integer(0)
  # blocks of the coarsest common partition: union-find on the distinct (g0, g1) label pairs,
  # then mapped back to people (fast at biobank scale).
  blocks <- function(g0, g1) {
    ok <- !is.na(g0) & !is.na(g1); if (!any(ok)) return(integer(0))
    a <- paste0("a", g0[ok]); b <- paste0("b", g1[ok])
    pr <- unique(data.table::data.table(a = a, b = b))
    nodes <- unique(c(pr$a, pr$b)); par <- setNames(nodes, nodes)
    find <- function(x) { while (par[[x]] != x) x <- par[[x]]; x }
    for (i in seq_len(nrow(pr))) { ra <- find(pr$a[i]); rb <- find(pr$b[i]); if (ra != rb) par[[ra]] <- rb }
    la <- unique(a); root <- vapply(la, find, "")
    out <- rep(NA_integer_, length(g0)); out[ok] <- match(root[match(a, la)], unique(root)); out
  }
  for (k in seq_along(members)) {
    ok <- TRUE
    for (p in kept) {
      bl <- blocks(members[[p]], members[[k]]); if (!length(bl)) next
      win <- time > times[p] & time <= times[k]
      for (b in unique(bl[!is.na(bl)])) {
        inb <- !is.na(bl) & bl == b
        if (is_small_count(sum(inb & win & is_event), thr) || is_small_count(sum(inb & win & !is_event), thr)) { ok <- FALSE; break }
      }
      if (!ok) break
      # Groups that are NEARLY the same people at the two horizons (risk deciles of a stratified
      # model re-rank slightly between horizons) are differenced as if they were the same: their
      # events by t_k minus events by t_p, and the same for people without the event, must not
      # be 1..T-1 either.
      g0 <- members[[p]]; g1 <- members[[k]]
      for (a in sort(unique(g0[!is.na(g0)]))) {
        S0 <- !is.na(g0) & g0 == a
        for (b in sort(unique(g1[S0 & !is.na(g1)]))) {
          S1 <- !is.na(g1) & g1 == b; ov <- sum(S0 & S1)
          if (ov < 0.9 * max(sum(S0), sum(S1))) next   # near-identical sets only
          d_ev  <- sum(S1 & is_event & time <= times[k]) - sum(S0 & is_event & time <= times[p])
          d_nev <- (sum(S1) - sum(S1 & is_event & time <= times[k])) - (sum(S0) - sum(S0 & is_event & time <= times[p]))
          if (is_small_count(abs(d_ev), thr) || is_small_count(abs(d_nev), thr)) { ok <- FALSE; break }
        }
        if (!ok) break
      }
      if (!ok) break
    }
    keep[k] <- ok; if (ok) kept <- c(kept, k)
  }
  keep
}

# Score family of a grouping scheme: the role prefix of <role>_Q<k> / <role>_extreme_<p>
# (onset, outcome, progression, progression_adj). Role-less names (Q5, extreme_5) come from
# older stage-01 output and are cut on the primary score, the onset PRS.
scheme_family <- function(scheme) {
  scheme <- as.character(scheme)
  fam <- sub("_(Q[0-9]+|extreme_[0-9.]+)$", "", scheme)
  fam[grepl("^(Q[0-9]+|extreme_[0-9.]+)$", scheme)] <- "onset"
  fam
}

# Families are named after the score, but two roles can be given the same (or a monotone
# equivalent) score, so that a group of one role's scheme is exactly a group of another's.
# Such schemes must share one horizon chain (rule I), whatever their names: merge the families
# of any two schemes with an identical group. Candidate groups are matched on size and index
# sums, then compared exactly.
merge_families_sharing_groups <- function(sch, fam) {
  sig <- list()
  for (s in names(sch)) {
    if (identical(s, ".all")) next
    v <- as.character(sch[[s]])
    for (l in unique(v[!is.na(v)])) { w <- which(!is.na(v) & v == l)
      sig[[length(sig) + 1L]] <- list(scheme = s, w = w, key = paste(length(w), sum(as.numeric(w)), sum(as.numeric(w)^2))) }
  }
  if (length(sig) < 2L) return(fam)
  keys <- vapply(sig, `[[`, "", "key")
  for (k in unique(keys[duplicated(keys)])) {
    ii <- which(keys == k)
    for (a in ii) for (b in ii) {
      if (a >= b) next
      fa <- fam[[sig[[a]]$scheme]]; fb <- fam[[sig[[b]]$scheme]]
      if (fa != fb && identical(sig[[a]]$w, sig[[b]]$w)) fam[fam == fb] <- fa
    }
  }
  fam
}

# Build the scheme gate for a stage: `schemes` = names of the published grouping schemes
# (columns PRS_<name> in DT); horizons = the requested grid recorded by stage 01 (so stages
# 02 and 06 decide identically), falling back to the stage's own horizons.
build_scheme_gate <- function(DT, scheme_names, metadata, fallback_horizons, thr,
                              time_col = "TIME", status_col = "PHENO") {
  scheme_names <- scheme_names[paste0("PRS_", scheme_names) %in% names(DT)]
  grid <- suppressWarnings(as.numeric(metadata$time_support$time_points_requested))
  if (!length(grid[is.finite(grid) & grid > 0]))      # older stage-01 output: the option it was run with
    grid <- suppressWarnings(as.numeric(trimws(strsplit(as.character(metadata$options$time_points %||% ""), ",")[[1]])))
  grid <- grid[is.finite(grid) & grid > 0]
  if (!length(grid)) grid <- fallback_horizons
  sch <- setNames(lapply(scheme_names, function(q) DT[[paste0("PRS_", q)]]), scheme_names)
  # The whole cohort is a scheme of its own (cohort-level risks at consecutive horizons).
  sch[[".all"]] <- rep("All", nrow(DT))
  fam <- setNames(scheme_family(names(sch)), names(sch))
  fam[[".all"]] <- ".all"
  fam <- merge_families_sharing_groups(sch, fam)
  g <- scheme_horizon_gate(DT[[time_col]], DT[[status_col]], sch, grid, thr, family = fam)
  g[, min_cell_count := thr][]
}

# The gate is decided once (stage 02 writes <prefix>scheme_horizon_gate.csv) and reused by
# stages 03-06, so every stage publishes from the same decisions. The file is reused when it
# covers every requested scheme (and the whole cohort) at the same threshold; if it exists but
# does not, the stage stops (stage 02 must be rerun with the same settings); only when stage 02
# never ran is the gate built here and written.
load_or_build_gate <- function(file, DT, scheme_names, metadata, fallback_horizons, thr,
                               time_col = "TIME", status_col = "PHENO") {
  want <- c(scheme_names[paste0("PRS_", scheme_names) %in% names(DT)], ".all")
  if (!is.null(file) && file.exists(file)) {
    g <- tryCatch(data.table::fread(file), error = function(e) NULL)
    if (!is.null(g) && all(c("scheme", "horizon", "pass", "family", "min_cell_count") %in% names(g)) &&
        all(want %in% g$scheme) && isTRUE(all(g$min_cell_count == thr))) {
      cat("  Disclosure gate: using", basename(file), "(decided by stage 02)\n")
      return(g)
    }
    # Stage 02 decided (and published from) a different gate: rebuilding here would let the two
    # stages publish from different decisions. Fail closed instead.
    stop(basename(file), " was written by stage 02 for other PRS schemes or another --min-cell-count.\n",
         "  Rerun stage 02 with the same --score-role / --role-quantiles / --min-cell-count as this stage ",
         "(e.g. --run-02=1), then rerun this stage.")
  }
  g <- build_scheme_gate(DT, scheme_names, metadata, fallback_horizons, thr, time_col, status_col)
  if (!is.null(file)) data.table::fwrite(g, file)
  g
}

# Blank rows of a long table whose (scheme, time) is not published by the gate.
# time = Inf means a whole-follow-up total. Adds/updates the disclosure flag columns.
apply_scheme_gate <- function(dt, gate, scheme, time, blank_cols, reason = "horizon_gate") {
  if (is.null(dt) || !nrow(dt)) return(dt)
  dt <- data.table::as.data.table(dt)
  if (length(scheme) == 1L) scheme <- rep(scheme, nrow(dt))
  if (length(time) == 1L) time <- rep(time, nrow(dt))
  ok <- gate_lookup(gate, scheme, as.numeric(time))
  if (all(ok)) return(dt)
  if (!"minimum_cell_count_pass" %in% names(dt)) dt[, minimum_cell_count_pass := TRUE]
  if (!"suppression_reason" %in% names(dt)) dt[, suppression_reason := NA_character_]
  bad <- which(!ok)
  for (cc in intersect(blank_cols, names(dt))) data.table::set(dt, i = bad, j = cc, value = NA)
  dt[bad, minimum_cell_count_pass := FALSE]
  dt[bad, suppression_reason := data.table::fifelse(is.na(suppression_reason), reason, suppression_reason)]
  dt[]
}

# Wide table (one column per horizon, e.g. stage-06 risk_table_<scheme>): blank horizon
# columns the gate does not publish for this scheme.
apply_scheme_gate_wide <- function(dt, gate, scheme) {
  if (is.null(dt) || !nrow(dt)) return(dt)
  dt <- data.table::as.data.table(dt)
  hc <- names(dt)[is.finite(suppressWarnings(as.numeric(names(dt))))]
  for (cc in hc) if (!gate_lookup(gate, scheme, as.numeric(cc))) dt[, (cc) := NA]
  dt[]
}

# A data-determined time t of one group (percentile / median survival time, RAP time):
# the group's events by t and non-events must be 0 or >= T (rule G at t), and events and
# censorings between t and the neighbouring PUBLISHED horizons of the scheme must each be
# 0 or >= T (otherwise S(h) - p, times the group N, recovers a small count).
time_point_ok <- function(time, status, member, t, gate, scheme, thr) {
  if (!is.finite(t)) return(TRUE)
  if (is.null(gate)) return(FALSE)
  P <- sort(unique(c(0, family_horizons(gate, scheme))))
  hp <- max(P[P <= t]); hn <- P[P > t]; hn <- if (length(hn)) min(hn) else NA_real_
  ev <- as.integer(status) == 1L
  cnt_ok <- function(a, b) { w <- member & time > a & time <= b
    !is_small_count(sum(w & ev), thr) && !is_small_count(sum(w & !ev), thr) }
  d_t <- sum(member & ev & time <= t); n <- sum(member)            # rule G at the time itself
  !is_small_count(d_t, thr) && !is_small_count(n - d_t, thr) &&
    cnt_ok(hp, t) && (is.na(hn) || cnt_ok(t, hn))
}

# Whole-cohort decisions of the gate decided by stage 02 (rows scheme == ".all"): TRUE where a
# cohort-level quantity at that horizon may be published. Without the file: FALSE (fail closed).
cohort_gate_pass <- function(gate_file, times, thr = NULL) {
  g <- if (!is.null(gate_file) && file.exists(gate_file)) tryCatch(data.table::fread(gate_file), error = function(e) NULL) else NULL
  if (is.null(g) || !".all" %in% g$scheme || (!is.null(thr) && "min_cell_count" %in% names(g) && !isTRUE(all(g$min_cell_count == thr))))
    return(rep(FALSE, length(times)))
  gate_lookup(g, ".all", as.numeric(times))
}

ipcw_weights <- function(time, status, horizon) {
  time <- as.numeric(time); status <- as.numeric(status)
  n <- length(time)
  if (length(horizon) != 1L || !is.finite(horizon) || horizon <= 0)
    stop("horizon must be one finite, positive number.")

  # KM of the censoring distribution: censoring is the "event" here.
  kmc <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  Gstep <- list(time = kmc$time, surv = kmc$surv)
  # G just BEFORE t (left limit): use the last censoring time strictly < t.
  G_minus <- function(t) {
    idx <- findInterval(t - .Machine$double.eps^0.5, Gstep$time)
    as.numeric(ifelse(idx == 0L, 1, Gstep$surv[pmax(idx, 1L)]))
  }
  G_h <- G_minus(horizon)

  event_by_h <- status == 1 & time <= horizon
  free_at_h  <- time > horizon
  cens_pre_h <- status == 0 & time <= horizon

  D <- ifelse(event_by_h, 1, 0)
  w <- rep(0, n)
  gi <- G_minus(time)
  w[event_by_h] <- ifelse(gi[event_by_h] > 0, 1 / gi[event_by_h], 0)
  w[free_at_h]  <- if (is.finite(G_h) && G_h > 0) 1 / G_h else 0
  # censored before the horizon keep weight 0 — status at h is unknowable

  list(D = D, w = w, keep = !cens_pre_h & is.finite(w) & w > 0,
       n_dropped = sum(cens_pre_h), G_at_horizon = G_h)
}

# ------------------------------------------------------------------------------
# source_prs_risk_utils() is not defined here; callers locate this file with:
#
#   .this_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "",
#                  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))),
#                  error = function(e) ".")
#   source(file.path(.this_dir, "prs_risk_utils.R"))
#
# so the helper is found next to the calling script regardless of working dir.
# ------------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Net benefit with frequency weights (stage 06 paired net-benefit bootstrap).
# km_sorted(time, status, t) sorts once and keeps the tie groups up to t; km_risk_w(k, w) is then
# 1 - S(t) for frequency weights w in that sorted order (equal to survfit() on the data with
# each row repeated w times); nb_w(k, w, pr, thr) is the KM-based (Vickers) net benefit of
# treating pr >= thr. pr must be in the same sorted order (pr[k$o]).
km_sorted <- function(time, status, t) {
  # survfit() merges times equal up to floating-point noise (timefix / aeqSurv); do the same.
  time <- as.numeric(survival::aeqSurv(survival::Surv(time, as.numeric(status != 0)))[, 1])
  o <- order(time); time <- time[o]; ev <- as.numeric(status[o] != 0)
  last <- which(c(diff(time) != 0, TRUE)); first <- c(1L, head(last, -1L) + 1L)
  keep <- time[last] <= t
  list(o = o, ev = ev, first = first[keep], last = last[keep])
}
km_risk_w <- function(k, w) {
  if (!length(k$last) || sum(w) <= 0) return(0)
  atrisk <- rev(cumsum(rev(w)))[k$first]
  ce <- cumsum(w * k$ev)[k$last]
  d <- ce - c(0, head(ce, -1L))
  1 - prod(1 - ifelse(atrisk > 0, d / atrisk, 0))
}
nb_w <- function(k, w, pr, thr) {
  wh <- w * (pr >= thr); ph <- sum(wh) / sum(w)
  if (ph == 0) return(0)
  r <- km_risk_w(k, wh); r * ph - (1 - r) * ph * thr / (1 - thr)
}

# usable_sets_conflict(masks, horizons, time, event, thr): masks[[i]] marks the people with a
# prediction for curve i (evaluated at horizons[i]). TRUE for every curve whose usable set differs
# from another curve's by 1..thr-1 people, or 1..thr-1 events / non-events by either horizon
# (an exact proportion with that denominator would reveal the difference).
usable_sets_conflict <- function(masks, horizons, time, event, thr) {
  bad <- logical(length(masks))
  ev <- !is.na(event) & event != 0
  for (i in seq_along(masks)) for (j in seq_along(masks)) if (i < j) {
    d <- xor(masks[[i]], masks[[j]]); nd <- sum(d)
    if (nd == 0) next
    e <- c(sum(d & ev & time <= horizons[i]), sum(d & ev & time <= horizons[j]))
    v <- c(nd, e, nd - e)
    if (any(is.finite(v) & v > 0 & v < thr)) bad[c(i, j)] <- TRUE
  }
  bad
}
