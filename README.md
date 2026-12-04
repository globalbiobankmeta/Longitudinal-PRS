# Calculate PRS metrics for disease-progression trajectories

This is a shareable pipeline for evaluating polygenic scores derived from **time-to-event GWAS**
(e.g. GATE) across clinically ordered disease trajectories `T0 → T1 → T2`. 

Example — the `T2D_to_CAD` trajectory: T1 = type-2 diabetes, T2 = coronary artery disease.

This pipeline uses **three** PRS, one for each step of the sequence:

- **onset PRS** (`PRS_T0T1`) — genetic risk of reaching T1;
- **outcome PRS** (`PRS_T0T2`) — genetic risk of the final condition T2 in the general population;
- **progression PRS** (`PRS_T1T2`) — genetic risk of moving from T1 to T2, learned among people who
  already have T1.

**The question this answers** (two sides of it): among people who already have T1, does the
*progression* PRS add information about who will go on to T2 — **beyond the onset PRS** and **beyond
the general outcome PRS**? To answer it, the pipeline fits a ladder of eight models (M0–M7, below)
that add the three scores in different combinations and compares them. The two matching comparisons —
**M4-M1** (progression beyond onset) and **M5-M2** (progression beyond outcome) — are the two
**co-primary** tests; **M7−M6** (progression beyond onset *and* outcome) is the stronger fully-adjusted
confirmation.

**Clinical utility** (stage 06, on by default): decision curves for M0, M2 and M5, paired net-benefit
differences M5−M2 and M2−M0 with bootstrap standard errors, operating characteristics, PAF and number
needed to screen. All are apparent (same-sample) estimates.

**Optional collider-bias-adjusted progression PRS** (`--progression-adj-prs-file`, the only switch):
the models that contain the progression PRS are also fitted with the adjusted score in its place (M3a,
M4a, M5a, M7a), with the matching tests M4a−M1, M5a−M2 and M7a−M6, the M5a decision curve and the
M5a−M2 net-benefit difference; the shared designs then run a second pass on it automatically. M0–M7 are
reported unchanged. Adding it to completed runs means resubmitting the same jobs; see guide §4.1.

**Disclosure control.** Every published table applies the threshold `--min-cell-count` (use 21 for a
"no count of 1 to 20" rule) to counts and to statistics that would reveal them, including differences
between horizons, between nested PRS groups, and between the whole cohort and a subset analysis
(guide §8). Strict sites (e.g. All of Us, BBJ) run with
`--min-cell-count=21 --publish-figures=0` (shared designs: the same two options).

**Two separate analyses ("layers"), each run as its own job:**

- **Layer 1 — association (GWAS-aligned).** Looks back over recorded T1→T2 times among people with
  T1. Asks: *is genetic burden associated with a shorter recorded time from T1 to T2?*
- **Layer 2 — prospective prediction.** Starts the clock at a defined index (recruitment, or the T1
  date) among people who are T2-free at that point. Asks: *does the score predict future T2?*
  
  
  Note **Layer 2** analysis requires information regarding age at recruitment/consent in your biobank
  

**Optional shared designs (after the per-trajectory runs).** Trajectories that share one index disease
(`T2DtoCAD`, `T2DtoHEARTFAIL`, ...) or one downstream outcome (`CADtoHEARTFAIL`, `MItoHEARTFAIL`, ...)
can be analysed jointly with `00_run_shared_designs.sh`:

- **shared T1** (`07_shared_t1_competing.R`): among people with the same T1, do the outcome and
  progression PRS predict *which* downstream event occurs first? Cause-specific Cox models over all
  T2 (competing events, optional death), competing-risk AUC/Brier, calibration, next-event accuracy
  and a matched-vs-cross progression-PRS matrix.
- **shared T2** (`08_shared_t2_matrix.R`): within each upstream cohort, does the matched progression
  PRS (T1_i → T2) add to the cross progression PRSs (T1_k → T2) for the same outcome, and how
  homogeneous is the matched effect across index diseases?

Both read the members' stage-01 outputs, so cohorts and covariate terms are exactly those of the
main pipeline. One job = one design × one hub × one layer: the driver finds the hub's per-trajectory
runs under the results root (`--design --hub --layer --results-root`) and reads each member's PRS file
paths from its run, so no member list or file paths are needed. Shared T1 needs a death file (age at
death); with fewer than 50 linked deaths, death stays censoring. See Section 6.3 of
`RUN_PRS_METRICS_GBMI.md`; test with `bash smoke_test_shared.sh`.
