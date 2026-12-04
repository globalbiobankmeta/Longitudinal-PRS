#!/usr/bin/env bash
# ==============================================================================
# smoke_test_shared.sh - functional smoke test for the shared-T1 / shared-T2 designs
# ==============================================================================
# Generates a synthetic hub with three competing downstream events (true matched
# progression effect for cause A, a cross effect of the A-progression score on
# cause B, ~1% engineered same-day ties, a few prevalent-T2 exclusions per
# trajectory) and a second fixture with three upstream cohorts converging on one
# outcome. Runs both designs through 00_run_shared_designs.sh with --run-01=auto
# (member fits go through the unmodified main driver) and asserts the outputs.
# This is a functional smoke test, NOT a scientific validation.
#
# Usage:  bash smoke_test_shared.sh [work_dir]
# ==============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${1:-$(mktemp -d "${TMPDIR:-/tmp}/prs_shared_smoke.XXXXXX")}"
DATA="$WORK/data"; RES="$WORK/results"; mkdir -p "$DATA" "$RES"
echo "Smoke test work dir: $WORK"
fail() { echo "❌ SMOKE TEST FAILED: $*" >&2; exit 1; }

# ------------------------------ synthetic data ---------------------------------
DATA="$DATA" Rscript --vanilla - <<'RGEN'
set.seed(42); D <- Sys.getenv("DATA")
w <- function(df, f) write.table(df, file.path(D, f), sep = "\t", quote = FALSE, row.names = FALSE)
sscore <- function(id, x, f) w(data.frame(IID = id, SCORE1_SUM = x), f)
N <- 4000; id <- 1e6 + seq_len(N)
pcs <- matrix(rnorm(N * 5, 0, 0.01), N); colnames(pcs) <- paste0("PC", 1:5)
sex <- rbinom(N, 1, 0.5); by <- sample(1935:1975, N, TRUE); diagAge <- runif(N, 40, 70)
recruit <- diagAge + runif(N, -8, 8)
# ---- fixture 1: hub HUB -> A, B, C (competing) ----
onset <- rnorm(N); oA <- rnorm(N); oB <- rnorm(N); oC <- rnorm(N); pA <- rnorm(N); pB <- rnorm(N); pC <- rnorm(N)
tA <- rexp(N, exp(-2.9 + 0.30 * pA + 0.20 * oA)); tB <- rexp(N, exp(-3.1 + 0.20 * oB + 0.15 * pA + 0.05 * pB)); tC <- rexp(N, exp(-3.5 + 0.20 * oC))
cens <- runif(N, 1, 25)
tie <- sample(N, 40); tB[tie] <- tA[tie]                       # engineered same-day ties A+B
for (x in list(list("A", tA), list("B", tB), list("C", tC))) {
  ev <- as.integer(x[[2]] < cens); tt <- pmin(x[[2]], cens)
  prev <- sample(N, 60)                                          # prevalent T2 excluded from this trajectory
  ph <- data.frame(IID = id, secondEvent = ev, diagAge = diagAge, secondTime = tt, sex = sex, pcs, birthyear = by)[-prev, ]
  dir.create(file.path(D, paste0("HUBto", x[[1]])), showWarnings = FALSE)
  w(ph, file.path(paste0("HUBto", x[[1]]), paste0("EUR_pheno_HUBto", x[[1]], ".txt")))
}
sscore(id, onset, "HUB.sscore"); sscore(id, oA, "A.sscore"); sscore(id, oB, "B.sscore"); sscore(id, oC, "C.sscore")
sscore(id, pA, "HUBtoA.sscore"); sscore(id, pB, "HUBtoB.sscore"); sscore(id, pC, "HUBtoC.sscore")
# death file: 30 people who died at exit without an event
dead <- sample(which(tA >= cens & tB >= cens & tC >= cens), 30)
w(data.frame(IID = id[dead], age_death = diagAge[dead] + cens[dead]), "death.txt")
w(data.frame(IID = id, age_at_recruitment = round(recruit, 2)), "recruit.txt")
# ---- fixture 2: X, Y, Z -> OUT (shared T2) ----
oOUT <- rnorm(N); pX <- rnorm(N); pY <- rnorm(N); pZ <- rnorm(N); onX <- rnorm(N); onY <- rnorm(N); onZ <- rnorm(N)
cohorts <- list(X = sample(N, 2500), Y = sample(N, 2500), Z = sample(N, 2500))
lp <- list(X = 0.30 * pX + 0.20 * oOUT, Y = 0.15 * pY + 0.12 * pX + 0.20 * oOUT, Z = 0.20 * oOUT)
for (nm in names(cohorts)) {
  idx <- cohorts[[nm]]; t <- rexp(length(idx), exp(-3 + lp[[nm]][idx])); c2 <- runif(length(idx), 1, 25)
  ph <- data.frame(IID = id[idx], secondEvent = as.integer(t < c2), diagAge = diagAge[idx], secondTime = pmin(t, c2),
                   sex = sex[idx], pcs[idx, ], birthyear = by[idx])
  dir.create(file.path(D, paste0(nm, "toOUT")), showWarnings = FALSE)
  w(ph, file.path(paste0(nm, "toOUT"), paste0("EUR_pheno_", nm, "toOUT.txt")))
}
sscore(id, oOUT, "OUT.sscore"); sscore(id, onX, "X.sscore"); sscore(id, onY, "Y.sscore"); sscore(id, onZ, "Z.sscore")
sscore(id, pX, "XtoOUT.sscore"); sscore(id, pY, "YtoOUT.sscore"); sscore(id, pZ, "ZtoOUT.sscore")
cat("synthetic data written\n")
RGEN

S01ARGS="--age-t1-col=diagAge --time-exit=secondTime --covariates=sex,PC1,PC2,PC3,PC4,PC5,birthyear --recruit-file=$DATA/recruit.txt --recruit-age-col=age_at_recruitment --time-points=1,2,5,10,15"
COMMON=(--results-root="$RES" --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR"
        --prs-template="$DATA/{NAME}.sscore" --pheno-template="$DATA/{TRAJ}/{ANC}_pheno_{TRAJ}.txt" --stage01-args="$S01ARGS"
        --run-01=auto --run-tests=1 --min-events-per-cause=30 --time-points=1,2,5,10,15)

echo "=== shared_t1 (HUB -> A,B,C) ==="
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --trajectories=HUBtoA,HUBtoB,HUBtoC \
  --death-file="$DATA/death.txt" --min-events-death=20 --with-onset "${COMMON[@]}" > "$WORK/shared_t1.log" 2>&1 \
  || { tail -40 "$WORK/shared_t1.log"; fail "shared_t1 driver failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/shared_t1.log" || fail "shared_t1 did not report RUN COMPLETE: yes"
grep -q "matched no allowlist entry" "$WORK/shared_t1.log" && fail "shared_t1: unpublished outputs (allowlist incomplete)"
F1="$RES/shared_t1/HUB/EUR/PRScs/gwas_aligned/final"; P1="SMOKE_EUR_PRScs_sharedT1_HUB_07_shared_t1_"
for f in run_status cause_lrt matched_vs_cross_classification rr_auc_contrasts rr_brier_contrasts calibration_metrics_by_cause top1_accuracy attrition first_event_distribution stage01_crosscheck session_manifest death_linkage tie_pairs; do
  [[ -f "$F1/${P1}${f}.csv" ]] || fail "missing $F1/${P1}${f}.csv"
done
cp "$F1/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv"
echo "=== shared_t2 (X,Y,Z -> OUT) ==="
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t2 --hub=OUT --trajectories=XtoOUT,YtoOUT,ZtoOUT "${COMMON[@]}" > "$WORK/shared_t2.log" 2>&1 \
  || { tail -40 "$WORK/shared_t2.log"; fail "shared_t2 driver failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/shared_t2.log" || fail "shared_t2 did not report RUN COMPLETE: yes"
grep -q "matched no allowlist entry" "$WORK/shared_t2.log" && fail "shared_t2: unpublished outputs (allowlist incomplete)"
F2="$RES/shared_t2/OUT/EUR/PRScs/gwas_aligned/final"; P2="SMOKE_EUR_PRScs_sharedT2_OUT_08_shared_t2_"
for f in run_status lrt matched_vs_cross_classification heterogeneity stage01_crosscheck session_manifest; do
  [[ -f "$F2/${P2}${f}.csv" ]] || fail "missing $F2/${P2}${f}.csv"
done

# ------------------------------ assertions in R ----------------------------------
F1="$F1" P1="$P1" F2="$F2" P2="$P2" MIN=10 Rscript --vanilla - <<'RCHK' || fail "R assertions failed"
suppressPackageStartupMessages(library(data.table))
rd <- function(dir, p, f) fread(file.path(dir, paste0(p, f, ".csv")))
F1 <- Sys.getenv("F1"); P1 <- Sys.getenv("P1"); F2 <- Sys.getenv("F2"); P2 <- Sys.getenv("P2")
ok <- TRUE; chk <- function(cond, msg) { if (isTRUE(cond)) cat("  ✓", msg, "\n") else { cat("  ✗", msg, "\n"); ok <<- FALSE } }
rs <- rd(F1, P1, "run_status"); chk(isTRUE(rs$run_complete), "shared_t1 run_complete")
chk(isTRUE(rs$death_modelled), "DEATH modelled as competing cause (30 linked deaths >= 20)")
lrt <- rd(F1, P1, "cause_lrt")
chk(lrt[cause == "A" & test == "C4_vs_C3", p] < 1e-3, "C4 vs C3 significant for cause A (true matched effect)")
chk(lrt[cause == "ALL_joint" & test == "C4_vs_C3", p] < 1e-3, "joint C4 vs C3 significant")
chk(lrt[cause == "A" & test == "C2_vs_C1", p] < 1e-3, "C2 vs C1 significant for cause A")
chk(all(is.finite(lrt[test == "C5_vs_C4", p])), "C5 (onset) fitted with --with_onset")
cf <- rd(F1, P1, "all_coefficients")
a <- cf[model_id == "C2" & cause == "A" & variable == "Progression_std_A"]
chk(abs(a$coef - 0.30) < 2.5 * a$se_coef, sprintf("simulated matched effect 0.30 within C2 CI (est %.3f, se %.3f)", a$coef, a$se_coef))
cl <- rd(F1, P1, "matched_vs_cross_classification")
chk(cl[cause == "A", class] == "Outcome-specific", paste0("cause A classified Outcome-specific (", cl[cause == "A", class], ")"))
chk(cl[cause == "B", class] %in% c("Shared", "Mixed"), paste0("cause B (cross effect of A-score) classified Shared/Mixed (", cl[cause == "B", class], ")"))
ac <- rd(F1, P1, "rr_auc_contrasts"); chk(nrow(ac[contrast_label == "C4:C3" & cause == "A"]) >= 2, "AUC contrasts C4:C3 present")
at <- rd(F1, P1, "attrition"); chk("ties_resolved" %in% at$stage, "tie attrition row present")
tp <- rd(F1, P1, "tie_pairs"); chk(any(grepl("A\\+B", tp$causes_tied)), "A+B ties detected")
t1 <- rd(F1, P1, "top1_accuracy"); chk(all(c("event_only", "event_only_ipcw", "with_event_free") %in% t1$definition), "three top-1 definitions")
cal <- rd(F1, P1, "calibration_metrics_by_cause"); chk(all(is.finite(cal$ICI)), "calibration metrics finite")
cc <- rd(F1, P1, "stage01_crosscheck"); chk(all(is.finite(cc[modelled == TRUE, C2_progression_coef])), "stage-01 cross-check populated")
hz <- rd(F1, P1, "horizon_audit"); chk(!any(c("n_events_by_t", "n_at_risk") %in% names(hz)), "horizon_audit count columns stripped on publish")
# small-cell scan over every published CSV of both runs
small <- character(0)
for (d in list(list(F1, P1), list(F2, P2))) for (f in list.files(d[[1]], pattern = paste0("^", d[[2]], ".*\\.csv$"), full.names = TRUE)) {
  # person-count columns only: n_cross / n_members / n_causes_* / n_cohorts_* count PRS, members or causes, not people
  x <- fread(f); cnt <- setdiff(grep("^(n|N|n_|N_|events|first_events|n_ties|n_eval)", names(x), value = TRUE),
                                c("n_cross", "n_cross_significant", "n_members", "n_causes_total", "n_causes_modelled", "n_cohorts_analysed", "n_groups", "n_parameters", "events_per_parameter",
                                  "n_deciles_merged", "decile_from", "decile_to"))   # group indices, not people
  for (cn in cnt) {
    v <- suppressWarnings(as.numeric(x[[cn]])); if (any(is.finite(v) & v > 0 & v < 10)) small <- c(small, paste0(basename(f), ":", cn)) } }
chk(!length(small), paste("no count below 10 in published tables", if (length(small)) paste0("(", paste(unique(small), collapse = "; "), ")") else ""))
# shared_t2
rs2 <- rd(F2, P2, "run_status"); chk(isTRUE(rs2$run_complete), "shared_t2 run_complete")
chk(isTRUE(rs2$stage01_reproduced), "S2 vs S1 reproduces stage-01 M5 vs M2 in every cohort")
l2 <- rd(F2, P2, "lrt"); chk(l2[trajectory == "XtoOUT" & test == "S3_vs_S4", p] < 1e-3, "X cohort: matched beyond cross significant")
c2 <- rd(F2, P2, "matched_vs_cross_classification")
chk(c2[trajectory == "XtoOUT", class] == "Outcome-specific", paste0("X cohort Outcome-specific (", c2[trajectory == "XtoOUT", class], ")"))
chk(c2[trajectory == "YtoOUT", class] %in% c("Shared", "Mixed"), paste0("Y cohort Shared/Mixed (", c2[trajectory == "YtoOUT", class], ")"))
het <- rd(F2, P2, "heterogeneity"); chk(all(is.finite(het[prs_T1 == "matched", HR_RE])), "pooled matched HR present")
if (!ok) quit(status = 1)
RCHK

# ------------------ deleted intermediate/ scenario (site kept only final/) --------------
# Simulate a site that returned the per-trajectory run with intermediate/ deleted: copy one member's
# final/ into the original tree, remove every stage-01 RDS, and re-run. The driver must re-fit into
# members/, leave the original final/ untouched and reproduce the shared-T1 results exactly.
echo "=== shared_t1 after deleting one member's intermediate/ ==="
M1_mem="$RES/shared_t1/HUB/EUR/PRScs/gwas_aligned/members/HUBtoA/EUR/PRScs/gwas_aligned"
M1_orig="$RES/HUBtoA/EUR/PRScs/gwas_aligned"
[[ -d "$M1_mem/final" ]] || fail "expected member fit under members/ ($M1_mem)"
mkdir -p "$M1_orig"; cp -R "$M1_mem/final" "$M1_orig/final"; rm -rf "$M1_mem"
n_final_before=$(ls "$M1_orig/final" | wc -l | tr -d ' '); sha_before=$(cat "$M1_orig/final"/*run_status.csv | shasum | cut -c1-12)
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --trajectories=HUBtoA,HUBtoB,HUBtoC \
  --death-file="$DATA/death.txt" --min-events-death=20 --with-onset "${COMMON[@]}" --run-tests=0 > "$WORK/shared_t1_refit.log" 2>&1 \
  || { tail -40 "$WORK/shared_t1_refit.log"; fail "shared_t1 re-fit run failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/shared_t1_refit.log" || fail "shared_t1 re-fit did not complete"
grep -q "re-fitting stage 01" "$WORK/shared_t1_refit.log" || fail "member re-fit was not triggered"
[[ -f "$M1_mem/intermediate/SMOKE_EUR_PRScs_HUBtoA_01_fit_models_fitted_models.rds" ]] || fail "re-fit did not land in members/"
[[ ! -d "$M1_orig/intermediate" ]] || fail "re-fit wrote into the original member tree"
n_final_after=$(ls "$M1_orig/final" | wc -l | tr -d ' '); sha_after=$(cat "$M1_orig/final"/*run_status.csv | shasum | cut -c1-12)
[[ "$n_final_before" == "$n_final_after" && "$sha_before" == "$sha_after" ]] || fail "original member final/ changed"
cmp -s "$F1/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv" || fail "re-fit changed the shared-T1 results"
grep -q "members_refitted,\"HUBtoA\"" "$F1/${P1}session_manifest.csv" || fail "manifest does not list the re-fitted member"
echo "  ✓ member re-fitted into members/, original final/ untouched, results identical"

# ------------------ members file with non-standard (local) file names ---------------
# Sites whose PRS files use local GWAS terms (Birth_to_X, I9_X_Y_0, phecodes ...) list the paths in a
# members file. Copy the fixtures under local-style names, draft the file with make_members_file.sh from
# a mini trajectory table, run both designs from an EMPTY results root (every member re-fitted from the
# listed files) and check that the results equal the standard-named runs.
echo "=== members file with local PRS file names ==="
LOC="$WORK/local"; RES3="$WORK/results_local"; mkdir -p "$LOC" "$RES3"
cp "$DATA/HUB.sscore" "$LOC/Birth_to_HUB.sscore"; cp "$DATA/OUT.sscore" "$LOC/Birth_to_OUT.sscore"
for x in A B C; do cp "$DATA/$x.sscore" "$LOC/I9_$x.sscore"; cp "$DATA/HUBto$x.sscore" "$LOC/I9_HUB_${x}_0.sscore"; done
for x in X Y Z; do cp "$DATA/$x.sscore" "$LOC/Birth_to_$x.sscore"; cp "$DATA/${x}toOUT.sscore" "$LOC/${x}_to_OUT.sscore"; done
{ printf 'trajectory_id\tT1_standard_name\tT2_standard_name\tSMOKE_T1_local_GWAS_term\tSMOKE_T2_local_GWAS_term\tSMOKE_T1toT2_local_GWAS_term\n'
  for x in A B C; do printf 'HUBto%s\tHUB\t%s\tBirth_to_HUB\tI9_%s\tI9_HUB_%s_0; HUB_to_%s\n' "$x" "$x" "$x" "$x" "$x"; done
  for x in X Y Z; do printf '%stoOUT\t%s\tOUT\tBirth_to_%s\tBirth_to_OUT\t%s_to_OUT\n' "$x" "$x" "$x" "$x"; done
  printf 'QtoOUT\tQ\tOUT\t\t\t\n'; } > "$LOC/mini_table.tsv"
bash "$SCRIPT_DIR/make_members_file.sh" --design=shared_t1 --hub=HUB --biobank=SMOKE --naming=local --table="$LOC/mini_table.tsv" \
  --prs-template="$LOC/{NAME}.sscore" --pheno-template="$DATA/{TRAJ}/EUR_pheno_{TRAJ}.txt" --out="$LOC/members_t1.tsv" 2> "$LOC/mk_t1.log" || { cat "$LOC/mk_t1.log"; fail "make_members_file.sh (shared_t1) failed"; }
bash "$SCRIPT_DIR/make_members_file.sh" --design=shared_t2 --hub=OUT --biobank=SMOKE --naming=local --table="$LOC/mini_table.tsv" \
  --prs-template="$LOC/{NAME}.sscore" --pheno-template="$DATA/{TRAJ}/EUR_pheno_{TRAJ}.txt" --out="$LOC/members_t2.tsv" 2> "$LOC/mk_t2.log" || { cat "$LOC/mk_t2.log"; fail "make_members_file.sh (shared_t2) failed"; }
[[ "$(tail -n +2 "$LOC/members_t1.tsv" | wc -l | tr -d ' ')" == "3" ]] || fail "members_t1.tsv should list 3 members"
grep -q "I9_HUB_A_0.sscore" "$LOC/members_t1.tsv" || fail "members file did not use the local progression name (first spelling)"
grep -q "skipped QtoOUT" "$LOC/mk_t2.log" || fail "member without local terms was not reported as skipped"
grep -q "12 of 12 listed files exist" "$LOC/mk_t2.log" || { cat "$LOC/mk_t2.log"; fail "file-existence summary wrong for shared_t2 members"; }
COMMON_LOC=(--results-root="$RES3" --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR"
            --stage01-args="$S01ARGS" --run-01=auto --run-tests=0 --min-events-per-cause=30 --time-points=1,2,5,10,15)
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --members-file="$LOC/members_t1.tsv" \
  --death-file="$DATA/death.txt" --min-events-death=20 --with-onset "${COMMON_LOC[@]}" > "$WORK/shared_t1_local.log" 2>&1 \
  || { tail -40 "$WORK/shared_t1_local.log"; fail "shared_t1 with members file failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/shared_t1_local.log" || fail "shared_t1 (members file) did not complete"
[[ "$(grep -c "re-fitting stage 01" "$WORK/shared_t1_local.log")" == "3" ]] || fail "expected all 3 members re-fitted from the members file"
F3="$RES3/shared_t1/HUB/EUR/PRScs/gwas_aligned/final"
cmp -s "$F3/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv" || fail "members-file run (local names) differs from the standard-named run"
grep -q "members_file,members_t1.tsv" "$F3/${P1}session_manifest.csv" || fail "manifest does not record the members file"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t2 --hub=OUT --members-file="$LOC/members_t2.tsv" "${COMMON_LOC[@]}" > "$WORK/shared_t2_local.log" 2>&1 \
  || { tail -40 "$WORK/shared_t2_local.log"; fail "shared_t2 with members file failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/shared_t2_local.log" || fail "shared_t2 (members file) did not complete"
F4="$RES3/shared_t2/OUT/EUR/PRScs/gwas_aligned/final"
cmp -s "$F4/${P2}lrt.csv" "$F2/${P2}lrt.csv" || fail "shared_t2 members-file run differs from the standard-named run"
grep -q "sha256:progression_prs:X_to_OUT.sscore" "$F4/${P2}session_manifest.csv" || fail "manifest lacks the cross-score checksums"
# a members file with a wrong-hub member must be flagged, and --run-01=0 must refuse missing members
printf 'trajectory\tonset_prs\tprogression_prs\toutcome_prs\tpheno\nHUBtoA\t\t\t\t\nXtoOUT\t\t\t\t\n' > "$LOC/bad.tsv"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --members-file="$LOC/bad.tsv" "${COMMON_LOC[@]}" --run-01=0 --dry-run > "$WORK/bad.log" 2>&1 && fail "wrong members file should fail with --run-01=0"
grep -q "T1 'X' differs from --hub=HUB" "$WORK/bad.log" || fail "wrong-hub member not flagged"
grep -q "Stage-01 outputs missing for XtoOUT" "$WORK/bad.log" || fail "--run-01=0 did not stop on the missing member"
echo "  ✓ members file with local names: drafted, validated, both designs reproduce the standard-named results"

# ------------------------------ determinism ------------------------------------
echo "=== rerun determinism (shared_t2, stage only) ==="
cp "$F2/${P2}lrt.csv" "$WORK/lrt_first.csv"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t2 --hub=OUT --trajectories=XtoOUT,YtoOUT,ZtoOUT "${COMMON[@]}" --run-tests=0 > "$WORK/shared_t2_rerun.log" 2>&1 || fail "rerun failed"
cmp -s "$WORK/lrt_first.csv" "$F2/${P2}lrt.csv" || fail "rerun is not byte-identical"
echo "  ✓ byte-identical on rerun"

# ------------- strict disclosure (T=21), adjusted progression PRS, Layer 2 incident lag -------------
# A rare fourth cause D (15 first events), collider-bias-adjusted progression scores passed through
# the members-file column progression_adj_prs (with an EMPTY 'trait' field, which used to shift the
# later columns), --progression-score=adjusted and --publish-figures=0, at --min-cell-count=21.
echo "=== strict disclosure: T=21, rare cause, adjusted progression PRS ==="
STR="$WORK/strict"; RES4="$WORK/results_strict"; mkdir -p "$STR" "$RES4"
DATA="$DATA" STR="$STR" Rscript --vanilla - <<'RGEN2'
suppressPackageStartupMessages(library(data.table)); set.seed(7)
D <- Sys.getenv("DATA"); O <- Sys.getenv("STR")
rd <- function(x) fread(file.path(D, paste0("HUBto", x), paste0("EUR_pheno_HUBto", x, ".txt")))
A <- rd("A"); B <- rd("B"); C <- rd("C")
ev <- Reduce(function(a, b) merge(a, b, by = "IID", all = TRUE),
             list(A[, .(IID, tA = secondTime, eA = secondEvent)], B[, .(IID, tB = secondTime, eB = secondEvent)], C[, .(IID, tC = secondTime, eC = secondEvent)]))
base <- unique(rbind(A, B, C)[, !c("secondEvent", "secondTime")], by = "IID")
all <- merge(ev, base, by = "IID")
anyev <- with(all, (eA %in% 1) | (eB %in% 1) | (eC %in% 1))
all[, tmax := pmax(tA, tB, tC, na.rm = TRUE)][, `:=`(secondTime = tmax, secondEvent = 0L)]
i1 <- sample(which(anyev), 50); all[i1, `:=`(secondEvent = 1L, secondTime = tmax + 0.01)]          # D after another T2
i2 <- sample(which(!anyev), 15); all[i2, `:=`(secondEvent = 1L, secondTime = runif(15, 0.5, tmax))] # D first: 15
dir.create(file.path(O, "HUBtoD"), showWarnings = FALSE)
fwrite(all[, c("IID", "secondEvent", "diagAge", "secondTime", "sex", paste0("PC", 1:5), "birthyear"), with = FALSE],
       file.path(O, "HUBtoD", "EUR_pheno_HUBtoD.txt"), sep = "\t")
ids <- all$IID
fwrite(data.table(IID = ids, SCORE1_SUM = rnorm(length(ids))), file.path(O, "D.sscore"), sep = "\t")
fwrite(data.table(IID = ids, SCORE1_SUM = rnorm(length(ids))), file.path(O, "HUBtoD.sscore"), sep = "\t")
adj <- function(src, dst) { p <- fread(src); p[, SCORE1_SUM := 0.8 * SCORE1_SUM + 0.6 * rnorm(.N)]; fwrite(p, dst, sep = "\t") }
for (x in c("A", "B", "C")) adj(file.path(D, paste0("HUBto", x, ".sscore")), file.path(O, paste0("HUBto", x, "_adj.sscore")))
adj(file.path(O, "HUBtoD.sscore"), file.path(O, "HUBtoD_adj.sscore"))
for (x in c("X", "Y", "Z")) adj(file.path(D, paste0(x, "toOUT.sscore")), file.path(O, paste0(x, "toOUT_adj.sscore")))
RGEN2
{ printf 'trajectory\ttrait\tonset_prs\tprogression_prs\toutcome_prs\tpheno\tprogression_adj_prs\n'
  for x in A B C; do printf 'HUBto%s\t\t%s\t%s\t%s\t%s\t%s\n' "$x" "$DATA/HUB.sscore" "$DATA/HUBto$x.sscore" "$DATA/$x.sscore" "$DATA/HUBto$x/EUR_pheno_HUBto$x.txt" "$STR/HUBto${x}_adj.sscore"; done
  printf 'HUBtoD\t\t%s\t%s\t%s\t%s\t%s\n' "$DATA/HUB.sscore" "$STR/HUBtoD.sscore" "$STR/D.sscore" "$STR/HUBtoD/EUR_pheno_HUBtoD.txt" "$STR/HUBtoD_adj.sscore"; } > "$STR/members_t1.tsv"
{ printf 'trajectory\ttrait\tonset_prs\tprogression_prs\toutcome_prs\tpheno\tprogression_adj_prs\n'
  for x in X Y Z; do printf '%stoOUT\t\t%s\t%s\t%s\t%s\t%s\n' "$x" "$DATA/$x.sscore" "$DATA/${x}toOUT.sscore" "$DATA/OUT.sscore" "$DATA/${x}toOUT/EUR_pheno_${x}toOUT.txt" "$STR/${x}toOUT_adj.sscore"; done; } > "$STR/members_t2.tsv"
COMMON_STR=(--results-root="$RES4" --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --stage01-args="$S01ARGS"
            --run-01=auto --run-tests=0 --min-events-per-cause=30 --time-points=1,2,5,10,15 --min-cell-count=21 --publish-figures=0
            --progression-score=adjusted)
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --members-file="$STR/members_t1.tsv" \
  --death-file="$DATA/death.txt" --min-events-death=20 "${COMMON_STR[@]}" > "$WORK/strict_t1.log" 2>&1 \
  || { tail -40 "$WORK/strict_t1.log"; fail "strict shared_t1 failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/strict_t1.log" || fail "strict shared_t1 did not complete"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t2 --hub=OUT --members-file="$STR/members_t2.tsv" "${COMMON_STR[@]}" > "$WORK/strict_t2.log" 2>&1 \
  || { tail -40 "$WORK/strict_t2.log"; fail "strict shared_t2 failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/strict_t2.log" || fail "strict shared_t2 did not complete"
F5="$RES4/shared_t1/HUB/EUR/PRScs/gwas_aligned/final"; P5="SMOKE_EUR_PRScs_sharedT1_HUB_progadj_07_shared_t1_"
F6="$RES4/shared_t2/OUT/EUR/PRScs/gwas_aligned/final"; P6="SMOKE_EUR_PRScs_sharedT2_OUT_progadj_08_shared_t2_"
[[ -f "$F5/${P5}run_status.csv" && -f "$F6/${P6}run_status.csv" ]] || fail "adjusted-score outputs missing or misnamed (_progadj)"
ls "$F5" "$F6" | grep -qE '\.(png|pdf)$' && fail "--publish-figures=0 still published figures"
F5="$F5" P5="$P5" F6="$F6" P6="$P6" Rscript --vanilla - <<'RCHK2' || fail "strict-disclosure assertions failed"
suppressPackageStartupMessages(library(data.table)); T <- 21
rd <- function(F, P, n) fread(file.path(Sys.getenv(F), paste0(Sys.getenv(P), n, ".csv")))
ok <- TRUE; chk <- function(cond, msg) { cat(if (isTRUE(cond)) "  ✓" else "  ✗", msg, "\n"); if (!isTRUE(cond)) ok <<- FALSE }
skip <- c("n_cross","n_cross_significant","n_members","n_causes_total","n_causes_modelled","n_cohorts_analysed","n_groups",
          "n_parameters","events_per_parameter","n_deciles_merged","decile_from","decile_to")
small <- character(0)
for (d in c("F5", "F6")) for (f in list.files(Sys.getenv(d), pattern = "[.]csv$", full.names = TRUE)) {
  x <- fread(f); if (!nrow(x)) next
  for (cn in setdiff(grep("^(n|N|n_|N_|events|first_events|n_ties|n_eval|n_cell)", names(x), value = TRUE), skip)) {
    v <- suppressWarnings(as.numeric(x[[cn]])); if (any(is.finite(v) & v > 0 & v < T)) small <- c(small, paste0(basename(f), ":", cn)) } }
chk(!length(small), paste("no count 1..20 published", if (length(small)) paste0("(", paste(unique(small), collapse = "; "), ")") else ""))
fed <- rd("F5", "P5", "first_event_distribution")
chk(fed[cause == "D", is.na(n_first_events) && is.na(pct_cohort)] && all(is.na(fed$pct_of_events)) && fed[type == "censored", is.na(n_first_events)],
    "rare cause D: count, percentages, censored count and pct_of_events withheld")
rs <- rd("F5", "P5", "run_status"); chk(is.na(rs$n_first_events) && rs$progression_score == "adjusted", "total first events withheld; progression_score=adjusted")
cm <- rd("F5", "P5", "cause_models"); chk(all(is.na(cm[cause == "D", concordance])) && all(is.na(cm[cause == "D", n_events])), "cause D model statistics withheld")
aj <- rd("F5", "P5", "cif_aalen_johansen"); chk(all(is.na(aj[cause == "D" & cif > 0, cif])), "no positive AJ CIF published for cause D")
cs <- rd("F5", "P5", "cohort_summary"); chk(!any(c("N_trajectory", "events_trajectory", "median_time_first_event") %in% names(cs)), "member N/events and median event time not published")
t1 <- rd("F5", "P5", "top1_accuracy"); chk(all(is.na(t1$n_eval) | t1$n_eval >= T), "top-1 evaluation sets 0 or >= T")
cc <- rd("F5", "P5", "consistency_checks"); chk(!"n_checked" %in% names(cc) && any(cc$check == "progression_adj_fitted"), "consistency_checks: no n_checked; adjusted-score check present")
rs2 <- rd("F6", "P6", "run_status"); chk(isTRUE(rs2$stage01_reproduced), "shared_t2 adjusted: S2 vs S1 reproduces stage-01 M5a vs M2")
het <- rd("F6", "P6", "heterogeneity"); chk(any(is.finite(het$HR_GLS)) && all(is.na(het$p_RE)), "overlap-robust pooled HR present; RE CI/p withheld (cohorts overlap)")
if (!ok) quit(status = 1)
RCHK2
echo "=== rare cause merged into OTHER_T2 (T=21) ==="
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --members-file="$STR/members_t1.tsv" \
  --out-dir="$WORK/strict_merge" --rare-cause-action=merge "${COMMON_STR[@]}" > "$WORK/strict_merge.log" 2>&1 \
  || { tail -40 "$WORK/strict_merge.log"; fail "shared_t1 with --rare-cause-action=merge failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/strict_merge.log" || fail "merge run did not complete"
MF="$WORK/strict_merge/final" MP="SMOKE_EUR_PRScs_sharedT1_HUB_progadj_07_shared_t1_" Rscript --vanilla - <<'RCHK3' || fail "merge-run assertions failed"
suppressPackageStartupMessages(library(data.table))
cs <- fread(file.path(Sys.getenv("MF"), paste0(Sys.getenv("MP"), "cohort_summary.csv")))
fe <- fread(file.path(Sys.getenv("MF"), paste0(Sys.getenv("MP"), "first_event_distribution.csv")))
ok <- is.na(cs[cause == "D", events_not_first]) && "OTHER_T2" %in% fe$cause &&
      !any(is.finite(fe$n_first_events) & fe$n_first_events > 0 & fe$n_first_events < 21)
cat(if (ok) "  ✓" else "  ✗", "merged rare cause: events_not_first withheld, OTHER_T2 gated\n"); if (!ok) quit(status = 1)
RCHK3
echo "=== Layer 2 with a 30-day incident lag (prefix _incidentLag30d) ==="
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --trajectories=HUBtoA,HUBtoB,HUBtoC --analysis-mode=prospective \
  --results-root="$RES4" --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --run-01=auto --run-tests=0 \
  --prs-template="$DATA/{NAME}.sscore" --pheno-template="$DATA/{TRAJ}/{ANC}_pheno_{TRAJ}.txt" --min-events-per-cause=30 \
  --stage01-args="$S01ARGS --incident-lag-days=30" --time-points=1,2,5,10 > "$WORK/inclag_t1.log" 2>&1 \
  || { tail -40 "$WORK/inclag_t1.log"; fail "Layer 2 incident-lag shared_t1 failed"; }
grep -q "RUN COMPLETE: yes" "$WORK/inclag_t1.log" || fail "Layer 2 incident-lag shared_t1 did not complete"
ls "$RES4/shared_t1/HUB/EUR/PRScs/prospective/final/" | grep -q "_prospective_incidentLag30d_07_shared_t1_run_status.csv" || fail "incident-lag prefix missing"
echo "  ✓ strict disclosure, adjusted progression PRS (both designs) and Layer 2 incident lag"

# ------- default use: members found under --results-root, adjusted score run automatically -------
# The guide's workflow: every member has its own per-trajectory run (here stage 01 only, with the
# adjusted progression PRS); the shared driver is given no member list and no input files.
echo "=== members found under --results-root; original + adjusted passes ==="
RES5="$WORK/results_auto"; mkdir -p "$RES5"
for m in HUBtoA HUBtoB HUBtoC XtoOUT YtoOUT ZtoOUT; do
  t1="${m%%to*}"; t2="${m##*to}"
  # shellcheck disable=SC2086
  bash "$SCRIPT_DIR/00_run_pipeline_gbmi.sh" --trait="$m" --out-dir="$RES5/$m/EUR/PRScs/gwas_aligned" --script-dir="$SCRIPT_DIR" \
    --onset-prs-file="$DATA/$t1.sscore" --progression-prs-file="$DATA/$m.sscore" --outcome-prs-file="$DATA/$t2.sscore" \
    --progression-adj-prs-file="$STR/${m}_adj.sscore" --pheno-file="$DATA/$m/EUR_pheno_$m.txt" \
    --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --analysis-mode=gwas_aligned --lag-days=0 \
    --run-02=0 --run-03=0 --run-04=0 --run-05=0 --run-06=0 --run-tests=0 $S01ARGS > "$WORK/auto_member_$m.log" 2>&1 \
    || { tail -30 "$WORK/auto_member_$m.log"; fail "per-trajectory run of $m failed"; }
done
mkdir -p "$RES5/shared_t1"   # an unrelated folder without 'to' must be ignored
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --layer=1 --results-root="$RES5" \
  --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --run-tests=0 \
  --death-file="$DATA/death.txt" --min-events-death=20 --min-events-per-cause=30 --time-points=1,2,5,10,15 > "$WORK/auto_t1.log" 2>&1 \
  || { tail -40 "$WORK/auto_t1.log"; fail "shared_t1 with members found under --results-root failed"; }
grep -q "found under --results-root" "$WORK/auto_t1.log" || fail "members were not discovered under --results-root"
grep -q "re-fitting stage 01" "$WORK/auto_t1.log" && fail "discovered members must not be re-fitted"
grep -q "original, then collider-bias-adjusted" "$WORK/auto_t1.log" || fail "adjusted pass not scheduled"
[[ "$(tail -3 "$WORK/auto_t1.log" | grep -c "RUN COMPLETE: yes")" == "1" ]] || { tail -12 "$WORK/auto_t1.log"; fail "auto shared_t1 did not end with RUN COMPLETE: yes"; }
F7="$RES5/shared_t1/HUB/EUR/PRScs/gwas_aligned/final"
[[ -f "$F7/${P1}run_status.csv" && -f "$F7/SMOKE_EUR_PRScs_sharedT1_HUB_progadj_07_shared_t1_run_status.csv" ]] || fail "auto shared_t1: original or _progadj outputs missing"
cmp -s "$F7/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv" || fail "discovered members give different shared-T1 results than the re-fitted members"
grep -q "members_source,results_root" "$F7/${P1}session_manifest.csv" || fail "manifest does not record members_source"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t2 --hub=OUT --layer=1 --results-root="$RES5" \
  --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --run-tests=0 > "$WORK/auto_t2.log" 2>&1 \
  || { tail -40 "$WORK/auto_t2.log"; fail "shared_t2 with members found under --results-root failed"; }
[[ "$(tail -3 "$WORK/auto_t2.log" | grep -c "RUN COMPLETE: yes")" == "1" ]] || fail "auto shared_t2 did not complete"
F8="$RES5/shared_t2/OUT/EUR/PRScs/gwas_aligned/final"; P8A="SMOKE_EUR_PRScs_sharedT2_OUT_progadj_08_shared_t2_"
cmp -s "$F8/${P2}lrt.csv" "$F2/${P2}lrt.csv" || fail "shared_t2: discovered members (PRS paths read from the member runs) differ from the listed members"
grep -q "sha256:progression_prs:XtoOUT_adj.sscore" "$F8/${P8A}session_manifest.csv" || fail "adjusted pass did not read the adjusted cross scores from the member runs"
F8="$F8" P8A="$P8A" Rscript --vanilla -e 'suppressPackageStartupMessages(library(data.table)); r <- fread(file.path(Sys.getenv("F8"), paste0(Sys.getenv("P8A"), "run_status.csv"))); if (!isTRUE(r$stage01_reproduced) || r$progression_score != "adjusted") quit(status = 1)' \
  || fail "auto shared_t2 adjusted pass: S2 vs S1 does not reproduce M5a vs M2"
# a member run without the adjusted score: original pass only, and stale _progadj outputs are removed
rm -rf "$RES5/HUBtoC"
bash "$SCRIPT_DIR/00_run_pipeline_gbmi.sh" --trait=HUBtoC --out-dir="$RES5/HUBtoC/EUR/PRScs/gwas_aligned" --script-dir="$SCRIPT_DIR" \
  --onset-prs-file="$DATA/HUB.sscore" --progression-prs-file="$DATA/HUBtoC.sscore" --outcome-prs-file="$DATA/C.sscore" \
  --pheno-file="$DATA/HUBtoC/EUR_pheno_HUBtoC.txt" --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --analysis-mode=gwas_aligned --lag-days=0 \
  --run-02=0 --run-03=0 --run-04=0 --run-05=0 --run-06=0 --run-tests=0 $S01ARGS > "$WORK/auto_member_HUBtoC_noadj.log" 2>&1 || fail "HUBtoC rerun without adjusted PRS failed"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --layer=1 --results-root="$RES5" \
  --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --run-tests=0 \
  --death-file="$DATA/death.txt" --min-events-death=20 --min-events-per-cause=30 --time-points=1,2,5,10,15 > "$WORK/auto_t1_noadj.log" 2>&1 \
  || { tail -40 "$WORK/auto_t1_noadj.log"; fail "shared_t1 (one member without adjusted PRS) failed"; }
grep -q "original only (no adjusted progression PRS for: HUBtoC" "$WORK/auto_t1_noadj.log" || fail "missing adjusted score was not reported"
ls "$F7" | grep -q "_progadj_" && fail "stale _progadj outputs were left in final/"
cmp -s "$F7/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv" || fail "original-score results changed"
echo "  ✓ members discovered, PRS paths read from member runs, adjusted pass automatic, stale adjusted outputs removed"
cp -R "$RES5/HUBtoA" "$RES5/HUB_to_A"
for f in "$RES5/HUB_to_A/EUR/PRScs/gwas_aligned/intermediate/"*_HUBtoA_*; do mv "$f" "${f/_HUBtoA_/_HUB_to_A_}"; done
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --layer=1 --results-root="$RES5" \
  --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --dry-run > "$WORK/auto_dup.log" 2>&1 && fail "two runs of one trajectory were accepted"
grep -q "Two runs of the same trajectory" "$WORK/auto_dup.log" || fail "duplicate trajectory runs not reported"
rm -rf "$RES5/HUB_to_A"
# auto mode with re-fitted members: both passes must use ONE set of re-fits (made with the adjusted
# score, like a per-trajectory run), so the original pass equals the discovered-member result.
echo "=== auto mode with members re-fitted from a members file ==="
RES6="$WORK/results_refit_auto"; mkdir -p "$RES6"; head -4 "$STR/members_t1.tsv" > "$STR/members_t1_abc.tsv"
bash "$SCRIPT_DIR/00_run_shared_designs.sh" --design=shared_t1 --hub=HUB --members-file="$STR/members_t1_abc.tsv" --results-root="$RES6" \
  --cohort=SMOKE --ancestry=EUR --prs-method=PRScs --script-dir="$SCRIPT_DIR" --stage01-args="$S01ARGS" --run-tests=0 \
  --death-file="$DATA/death.txt" --min-events-death=20 --min-events-per-cause=30 --time-points=1,2,5,10,15 > "$WORK/auto_refit.log" 2>&1 \
  || { tail -40 "$WORK/auto_refit.log"; fail "auto mode with re-fitted members failed"; }
[[ "$(tail -3 "$WORK/auto_refit.log" | grep -c "RUN COMPLETE: yes")" == "1" ]] || fail "auto re-fit run did not complete"
[[ "$(grep -c "re-fitting stage 01" "$WORK/auto_refit.log")" == "3" ]] || fail "expected 3 re-fits (once, shared by both passes)"
[[ ! -d "$RES6/shared_t1/HUB/EUR/PRScs/gwas_aligned/members_progadj" ]] || fail "auto mode used separate re-fits for the adjusted pass"
cmp -s "$RES6/shared_t1/HUB/EUR/PRScs/gwas_aligned/final/${P1}cause_lrt.csv" "$WORK/cause_lrt_first.csv" || fail "re-fitted original pass differs from the discovered-member result"
echo "  ✓ duplicate runs refused; auto re-fits shared by both passes"
echo "✅ SHARED-DESIGN SMOKE TEST PASSED  (work dir: $WORK)"
