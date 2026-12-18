#!/usr/bin/env Rscript
# ==============================================================================
# test_prs_risk_utils.R - unit tests for the shared risk helper
# ==============================================================================
# Run standalone:  Rscript test_prs_risk_utils.R
#
# The oracle is survival's own native conditional prediction,
#   predict(fit, newdata = <START, START+h, status=0>, type = "survival"),
# which handles centering, strata, splines and delayed entry internally. Where
# the oracle can express a case, the helper must agree to < 1e-8.
#
# The oracle CANNOT express two cases (verified): horizon = 0 produces an invalid
# zero-length Surv interval, and a covariate-free model errors inside predict().
# Those are asserted on the helper alone.
#
# WHY THIS FILE EXISTS: the helper previously combined basehaz(centered = TRUE)
# (overall fit$means reference) with predict(type = "lp") (per-stratum reference
# by default). On stratified models that inflated risk in one stratum and
# shrank it in the other. Test 4 is the regression guard for that bug.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival); library(splines)
})

# Locate prs_risk_utils.R robustly. Prefer PRS_SCRIPT_DIR (exported by the driver) so
# we never parse --file, whose spaces some macOS/OneDrive setups encode as ~+~ (which
# breaks normalizePath()). Fall back to --file (with ~+~ decoded), then to getwd().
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
if (!file.exists(.utils))
  stop("Required helper not found: ", .utils, "\nResolved script directory: ", .this_dir)
source(.utils)

TOL <- 1e-8
pass <- 0L; fail <- 0L
ok <- function(label, cond, extra = "") {
  if (isTRUE(cond)) { pass <<- pass + 1L; cat(sprintf("  PASS  %s %s\n", label, extra)) }
  else              { fail <<- fail + 1L; cat(sprintf("  FAIL  %s %s\n", label, extra)) }
}

# Oracle: native conditional survival over [START, START + h].
native_risk <- function(fit, dd, h, start_col = "START",
                        stop_col = "STOP", status_col = "PHENO") {
  nd <- as.data.frame(dd)
  nd[[stop_col]]   <- nd[[start_col]] + h
  nd[[status_col]] <- 0L
  1 - as.numeric(predict(fit, newdata = nd, type = "survival"))
}
agree <- function(fit, dd, h, label) {
  a <- predict_risk_at_horizon(fit, dd, h)
  b <- native_risk(fit, dd, h)
  keep <- is.finite(a) & is.finite(b)
  d <- if (any(keep)) max(abs(a[keep] - b[keep])) else NA_real_
  ok(label, is.finite(d) && d < TOL, sprintf("(max|diff| = %.3g, n = %d)", d, sum(keep)))
}

# ------------------------------------------------------------------ fixtures --
mk <- function(seed = 11, n = 3000, delayed = c("none","constant","varying"),
               strat = FALSE) {
  delayed <- match.arg(delayed)
  set.seed(seed)
  g   <- factor(sample(c("Prevalent","Incident"), n, TRUE))
  # deliberately divergent per-stratum covariate means: this is what makes the
  # strata-vs-sample centering bug visible
  x   <- rnorm(n) + if (strat) ifelse(g == "Prevalent", 1.5, -1.5) else 0
  age <- rnorm(n, 60, 8)
  START <- switch(delayed,
                  none     = rep(0, n),
                  constant = rep(0.25, n),
                  varying  = runif(n, 0, 3))
  rate <- 0.05 * exp(0.5 * x) * if (strat) ifelse(g == "Prevalent", 2, 1) else 1
  d <- data.frame(START = START, STOP = START + rexp(n, rate),
                  PHENO = rbinom(n, 1, 0.6), x = x, AGE_INDEX = age, T1_STATUS = g)
  d$TIME <- d$STOP - d$START
  d[d$STOP > d$START, ]
}
fitm <- function(d, form) coxph(form, data = d, x = TRUE, y = TRUE, model = TRUE)

cat("\n=== prs_risk_utils.R unit tests ===\n\n")

# 1-3. non-stratified, three delayed-entry regimes
cat("Agreement with native oracle:\n")
for (dl in c("none","constant","varying")) {
  d <- mk(delayed = dl)
  f <- fitm(d, Surv(START, STOP, PHENO) ~ x)
  agree(f, d, 5, sprintf("1-3. non-stratified, delayed entry = %-8s", dl))
}

# 4. THE REGRESSION GUARD: stratified, both statuses present
d4 <- mk(delayed = "varying", strat = TRUE)
f4 <- fitm(d4, Surv(START, STOP, PHENO) ~ x + strata(T1_STATUS))
agree(f4, d4, 5, "4.   strata(T1_STATUS), both statuses  ")
# and per-stratum ratio must be 1 (the bug showed as 2.16x / 0.52x)
r_h <- predict_risk_at_horizon(f4, d4, 5); r_n <- native_risk(f4, d4, 5)
kp <- is.finite(r_h) & is.finite(r_n) & r_n > 0
rat <- tapply((r_h / r_n)[kp], d4$T1_STATUS[kp], median)
ok("4b.  per-stratum helper/native ratio == 1",
   all(abs(rat - 1) < 1e-6), sprintf("(%s)", paste(names(rat), round(rat, 6), collapse = ", ")))

# 5. spline term
d5 <- mk(delayed = "varying", strat = TRUE)
f5 <- fitm(d5, Surv(START, STOP, PHENO) ~ x + ns(AGE_INDEX, df = 3) + strata(T1_STATUS))
agree(f5, d5, 5, "5.   ns(AGE_INDEX, df=3) + strata     ")

# 12. equivalence also holds at a second horizon
agree(f5, d5, 10, "12.  same model, horizon = 10        ")

cat("\nCases the native oracle cannot express (helper-only assertions):\n")

# 7. horizon = 0 must be exactly zero risk
r0 <- predict_risk_at_horizon(f5, d5, 0)
ok("7.   horizon = 0 -> exactly 0 risk", all(r0 == 0), sprintf("(max = %g)", max(abs(r0))))
nat0 <- suppressWarnings(tryCatch(native_risk(f5, d5, 0), error = function(e) NA))
ok("7b.  (oracle indeed cannot: NA/error)", all(is.na(nat0)) || inherits(nat0, "try-error"))

# 6. covariate-free model (strata only)
d6 <- mk(delayed = "varying", strat = TRUE)
f6 <- fitm(d6, Surv(START, STOP, PHENO) ~ strata(T1_STATUS))
r6 <- tryCatch(predict_risk_at_horizon(f6, d6, 5), error = function(e) e)
ok("6.   covariate-free model returns risk",
   is.numeric(r6) && any(is.finite(r6)) && all(r6 >= 0 & r6 <= 1, na.rm = TRUE),
   if (is.numeric(r6)) sprintf("(median = %.4f)", median(r6, na.rm = TRUE)) else "(errored)")

cat("\nValidation and support semantics:\n")

# 8. missing START must stop(), not silently become 0
d8 <- d5; d8$START[1:5] <- NA
ok("8.   non-finite START -> stop()",
   inherits(tryCatch(predict_risk_at_horizon(f5, d8, 5), error = function(e) e), "error"))

# 9. unmatched stratum level must stop()
d9 <- d5; levels(d9$T1_STATUS) <- c(levels(d5$T1_STATUS), "Unseen")
d9$T1_STATUS[1:10] <- "Unseen"
ok("9.   unmatched strata level -> stop()",
   inherits(tryCatch(predict_risk_at_horizon(f5, d9, 5), error = function(e) e), "error"))

# 10. horizon beyond baseline support -> NA, never 0
tmax <- max(basehaz(f5, centered = TRUE)$time)
r10 <- predict_risk_at_horizon(f5, d5, ceiling(tmax) + 50)
ok("10.  unsupported horizon -> NA (not 0)",
   all(is.na(r10)), sprintf("(NA: %d/%d, zeros: %d)", sum(is.na(r10)), length(r10),
                            sum(r10 == 0, na.rm = TRUE)))
hs <- horizon_support(f5, d5, ceiling(tmax) + 50)
ok("10b. horizon_support flags unsupported", all(!hs$supported))
hs_ok <- horizon_support(f5, d5, 5)
ok("10c. horizon_support flags supported", all(hs_ok$supported),
   sprintf("(strata: %s)", paste(hs_ok$stratum, collapse = ", ")))

# 11. vector horizon must stop()
ok("11.  vector horizon -> stop()",
   inherits(tryCatch(predict_risk_at_horizon(f5, d5, c(5, 10)), error = function(e) e), "error"))

# 13. predictions survive a saveRDS/readRDS round trip
tmp <- tempfile(fileext = ".rds"); saveRDS(f5, tmp); f5b <- readRDS(tmp); unlink(tmp)
ok("13.  stable across saveRDS/readRDS",
   isTRUE(all.equal(predict_risk_at_horizon(f5, d5, 5),
                    predict_risk_at_horizon(f5b, d5, 5))))

cat("\nIPCW weights:\n")
# with no censoring before the horizon, IPCW must collapse to the plain counts
d14 <- mk(delayed = "none"); h <- 5
d14$PHENO[d14$TIME <= h & d14$PHENO == 0] <- 1        # remove pre-horizon censoring
w <- ipcw_weights(d14$TIME, d14$PHENO, h)
ok("14.  no pre-horizon censoring -> none dropped", w$n_dropped == 0,
   sprintf("(dropped = %d)", w$n_dropped))
ok("14b. weighted event count ~ naive count",
   abs(sum(w$D * w$w) - sum(d14$TIME <= h & d14$PHENO == 1)) /
     max(1, sum(d14$TIME <= h & d14$PHENO == 1)) < 0.05)
d15 <- mk(delayed = "none")
w15 <- ipcw_weights(d15$TIME, d15$PHENO, h)
ok("15.  censored-before-horizon are dropped", w15$n_dropped > 0 &&
     all(w15$w[d15$PHENO == 0 & d15$TIME <= h] == 0),
   sprintf("(dropped = %d, G(h) = %.4f)", w15$n_dropped, w15$G_at_horizon))

# ------------------------------------------------------------------------------
# Disclosure helpers (rules I / D): scheme_horizon_gate, cross_horizon_keep,
# coarsen_attrition, merge_groups_for_disclosure.
# ------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table))
# 16. Randomised search: five nested schemes on one score (quintiles, deciles, 5/10/20% tails),
#     tied integer times. From everything the gate publishes (group N; D(h) and n_risk(h) at
#     published horizons; totals), no count 1..T-1 of a contiguous score range x time span x
#     status may be a linear combination of published counts.
leak_free <- function(seed, thr = 5, H = c(1, 2, 3, 5, 8)) {
  set.seed(seed); N <- sample(c(200, 300, 400), 1)
  r <- rank(rnorm(N), ties.method = "first") / N
  ev <- rbinom(N, 1, runif(1, .1, .6)); tt <- sample(1:10, N, TRUE)
  qcut <- function(k) paste0("Q", pmin(k, ceiling(r * k)))
  ext <- function(p) ifelse(r <= p / 100, "Bot", ifelse(r > 1 - p / 100, "Top", "Mid"))
  sch <- list(Q5 = qcut(5), Q10 = qcut(10), e5 = ext(5), e10 = ext(10), e20 = ext(20))
  g <- scheme_horizon_gate(tt, ev, sch, H, thr, family = setNames(rep("score", 5), names(sch)))
  cell <- do.call(paste, sch); Hs <- c(H, Inf)
  tb <- vapply(tt, function(t) { b <- 0; for (h in H) { if (t > h) b <- b + 2 else if (t == h) { b <- b + 1; break } else break }; b }, 0)
  atom <- paste(cell, tb, ev); ua <- sort(unique(atom)); A <- match(atom, ua); acnt <- tabulate(A, length(ua))
  rows <- list(); add <- function(m) { v <- numeric(length(ua)); v[unique(A[m])] <- 1; rows[[length(rows) + 1]] <<- v }
  add(rep(TRUE, N)); add(ev == 1)
  for (s in names(sch)) for (gl in unique(sch[[s]])) { m <- sch[[s]] == gl; add(m)
    for (h in Hs) if (g[scheme == s & horizon == h, pass]) { add(m & ev == 1 & tt <= h); if (is.finite(h)) add(m & tt >= h) } }
  Q <- qr.Q(qr(t(do.call(rbind, rows)))); Q <- Q[, seq_len(qr(t(do.call(rbind, rows)))$rank), drop = FALSE]
  inspan <- function(v) sum((v - Q %*% crossprod(Q, v))^2) < 1e-8
  ucell <- sub(" [0-9]+ [01]$", "", ua); utb <- as.integer(sub("^.* ([0-9]+) [01]$", "\\1", ua)); uev <- as.integer(sub("^.* ", "", ua))
  cells <- unique(cell[order(r)])
  for (i in seq_along(cells)) for (j in i:length(cells)) for (b1 in 0:max(tb)) for (b2 in b1:max(tb)) for (st in c("ev", "ce", "all")) {
    sel <- ucell %in% cells[i:j] & utb >= b1 & utb <= b2 & (st == "all" | (st == "ev" & uev == 1) | (st == "ce" & uev == 0))
    cnt <- sum(acnt[sel]); if (cnt < 1 || cnt >= thr) next
    if (inspan(as.numeric(sel))) return(FALSE)
  }
  TRUE
}
# Seeds 4, 8, 11, 25, 26, 40 leaked under a per-scheme horizon chain (Top20% = Q5 published at
# different horizons by the two schemes); the family-wide chain must close them.
ok("16.  scheme_horizon_gate: no derivable count 1..T-1 (random datasets, nested schemes)",
   all(vapply(c(4, 8, 11, 25, 26, 40, 1, 2), leak_free, logical(1))))
# 17. cross_horizon_keep: deciles 1+2 merged at t0 (59 events), split at t1 (50 / 10): the
#     union gains 1 event in (t0, t1] -> t1 withheld; with 20 more events it is kept.
mk17 <- function(extra2) { dec <- rep(1:10, each = 100); a <- c(50, 9, rep(60, 8)); b <- c(0, extra2, rep(20, 8))
  tm <- rep(20, 1000); e <- rep(FALSE, 1000)
  for (k in 1:10) { i <- which(dec == k); tm[i[1:a[k]]] <- 0.5; e[i[1:a[k]]] <- TRUE
    if (b[k]) { tm[i[a[k] + 1:b[k]]] <- 1.5; e[i[a[k] + 1:b[k]]] <- TRUE } }
  l0 <- merge_groups_for_disclosure(rep(100, 10), tabulate(dec[e & tm <= 1], 10), 10)
  l1 <- merge_groups_for_disclosure(rep(100, 10), tabulate(dec[e & tm <= 2], 10), 10)
  cross_horizon_keep(tm, e, list(l0[dec], l1[dec]), c(1, 2), 10) }
ok("17.  cross_horizon_keep withholds a merged/split decile with 1 event in between",
   identical(mk17(1), c(TRUE, FALSE)) && identical(mk17(20), c(TRUE, TRUE)))
# 18. coarsen_attrition: a step removing 12 events but only 3 non-events is merged away.
a18 <- coarsen_attrition(data.table(stage = c("a", "b", "c"), N_remaining = c(3000, 2985, 2900),
                                    events_remaining = c(1212, 1200, 1150)), 10)
ok("18.  coarsen_attrition merges a step that removes 1..T-1 non-events", identical(a18$stage, c("a", "c")))
# 19. merge_groups_for_disclosure: a decile with 3 events is merged with its neighbour.
ok("19.  merge_groups_for_disclosure merges a small decile",
   identical(merge_groups_for_disclosure(c(100, 100, 100), c(3, 30, 40), 21), c(1L, 1L, 2L)))

# 20. Two score families: quintiles of score A published at 1 y, of score B at 2 y; both sum to the
#     cohort, so cohort events in (1,2] (here 5 < T) must be checked across families.
local({
  N <- 1000; i <- 0:(N - 1); A <- paste0("Q", (i %% 5) + 1); B <- paste0("Q", (i %/% 200) + 1)
  tt <- rep(7, N); ev <- rep(0L, N)
  s1 <- c(0:4, unlist(lapply(1:4, function(b) b * 200 + 0:14))); tt[s1 + 1] <- 0.5; ev[s1 + 1] <- 1L
  tt[5 + 5 * (1:10) + 1] <- 0.5; tt[100:104 + 1] <- 2; ev[100:104 + 1] <- 1L
  tt[300:399 + 1] <- 5; ev[300:399 + 1] <- 1L
  g <- scheme_horizon_gate(tt, ev, list(A_Q5 = A, B_Q5 = B, .all = rep("All", N)), c(1, 2), 10,
                           family = c(A_Q5 = "A", B_Q5 = "B", .all = ".all"))
  pub <- g[pass == TRUE & is.finite(horizon)]
  ok("20.  cohort interval checked across score families",
     !(any(pub$horizon == 1) && any(pub$horizon == 2)))
})

# 21. excluded_set_ok: an excluded set of 300 with 17 events by t is withheld at T=21, passes at T=10.
local({
  tt <- c(rep(1, 17), rep(3, 283), rep(4, 2700)); ev <- c(rep(1L, 17), rep(0L, 2983))
  ex <- c(rep(TRUE, 300), rep(FALSE, 2700))
  ok("21.  excluded_set_ok gates the events of the excluded subset",
     !excluded_set_ok(tt, ev, ex, 2, 21) && excluded_set_ok(tt, ev, ex, 2, 10) && excluded_set_ok(tt, ev, !ex & FALSE, 2, 21))
})

# 22. excluded_set_ok: U passes at t=2 (25 events by t) but has 5 events after t (and between 1 and 2).
local({
  tt <- c(rep(0.5, 25), rep(3, 5), rep(9, 270), rep(9, 2700)); ev <- c(rep(1L, 30), rep(0L, 2970))
  ex <- c(rep(TRUE, 300), rep(FALSE, 2700))
  t2 <- tt; t2[26:30] <- 1.5
  ok("22.  excluded_set_ok checks events after t and between horizons",
     !excluded_set_ok(tt, ev, ex, 2, 21) && excluded_set_ok(t2, ev, ex, 2, 21) &&
     !excluded_set_ok(t2, ev, ex, 2, 21, other_t = c(1, 2, 5)))
})

# 23. km_risk_w / nb_w: frequency weights equal survfit() on the data with rows repeated (ties,
#     censoring at event times, a subgroup, and weight 0 included).
local({
  set.seed(7); n <- 400
  tt <- round(rexp(n, 0.1), 1); ev <- rbinom(n, 1, 0.6); pr <- runif(n); t <- 6
  w <- tabulate(sample.int(n, n, replace = TRUE), n)
  k <- km_sorted(tt, ev, t); ws <- w[k$o]; ps <- pr[k$o]
  rep_i <- rep(seq_len(n), w)
  km_ref <- function(i) { s <- survival::survfit(survival::Surv(tt[i], ev[i]) ~ 1)
    j <- findInterval(t, s$time); 1 - if (j == 0) 1 else s$surv[j] }
  hi <- rep_i[pr[rep_i] >= 0.3]; ph <- length(hi) / length(rep_i); r <- km_ref(hi)
  ok("23.  weighted KM and net benefit match survfit on repeated rows",
     abs(km_risk_w(k, ws) - km_ref(rep_i)) < 1e-12 &&
     abs(nb_w(k, ws, ps, 0.3) - (r * ph - (1 - r) * ph * 0.3 / 0.7)) < 1e-12 &&
     nb_w(k, ws, ps, 1.5) == 0)
})

# 24. usable_sets_conflict: curves whose usable sets differ by 5 people (T=21) are flagged; a
#     difference of 0 or of 300 people with 30 events is not.
local({
  n <- 1000; tt <- rep(5, n); ev <- rep(0L, n); ev[1:200] <- 1L; tt[1:200] <- 1
  m1 <- rep(TRUE, n); m2 <- m1; m2[996:1000] <- FALSE; m3 <- m1; m3[c(1:30, 701:970)] <- FALSE
  ok("24.  usable_sets_conflict flags a 1..T-1 difference between curves",
     identical(usable_sets_conflict(list(m1, m2, m1), c(2, 2, 5), tt, ev, 21), c(TRUE, TRUE, TRUE)) &&
     identical(usable_sets_conflict(list(m1, m1, m3), c(2, 5, 5), tt, ev, 21), c(FALSE, FALSE, FALSE)))
})

# 25. scheme_family: per-role extreme tails share their score's family (Top20% of a score is
#     its quintile Q5, so the two schemes must be checked together across horizons, rule I);
#     role-less names from older stage-01 output belong to the onset score.
local({
  f <- scheme_family(c("progression_Q5", "progression_extreme_20", "progression_adj_extreme_5",
                       "outcome_Q10", "onset_extreme_1", "extreme_5", "Q5"))
  ok("25.  scheme_family maps <role>_Q<k> and <role>_extreme_<p> to the role",
     identical(f, c("progression", "progression", "progression_adj", "outcome", "onset", "onset", "onset")))
  set.seed(25); n <- 600; x <- rnorm(n); tt <- rexp(n, 0.1); ev <- rbinom(n, 1, 0.5)
  DT <- data.frame(TIME = tt, PHENO = ev,
                   PRS_progression_Q5 = paste0("Q", cut(rank(x), 5, labels = FALSE)),
                   PRS_progression_extreme_20 = ifelse(rank(x) > 0.8 * n, "Top20%", ifelse(rank(x) <= 0.2 * n, "Bottom20%", "Middle")))
  g <- build_scheme_gate(DT, c("progression_Q5", "progression_extreme_20"),
                         list(time_support = list(time_points_requested = c(1, 2, 5))), c(1, 2, 5), 10)
  ok("25b. build_scheme_gate puts a role's extreme tails in that role's family",
     all(g$family[g$scheme != ".all"] == "progression"))
})

# 26. Two roles given the same score: their identical groups put the schemes in one family.
local({
  set.seed(26); n <- 500; x <- rnorm(n); y <- rnorm(n)
  q5 <- function(z) paste0("Q", cut(rank(z), 5, labels = FALSE))
  e20 <- function(z) ifelse(rank(z) > 0.8 * n, "Top20%", ifelse(rank(z) <= 0.2 * n, "Bottom20%", "Middle"))
  sch <- list(onset_Q5 = q5(x), outcome_extreme_20 = e20(x), progression_Q5 = q5(y), .all = rep("All", n))
  f <- merge_families_sharing_groups(sch, setNames(c(scheme_family(names(sch)[1:3]), ".all"), names(sch)))
  ok("26.  families merged when two roles share a group, kept apart otherwise",
     f[["onset_Q5"]] == f[["outcome_extreme_20"]] && f[["progression_Q5"]] == "progression" && f[[".all"]] == ".all")
})

cat(sprintf("\n=== %d passed, %d failed ===\n", pass, fail))
if (fail > 0) quit(status = 1)
