# Calculate PRS metrics for disease-progression trajectories

This pipeline evaluates polygenic risk scores derived from time-to-event GWAS across clinically ordered disease trajectories:

`T0 → T1 → T2`

For example, in the `T2D_to_CAD` trajectory, T1 is type 2 diabetes and T2 is coronary artery disease.

The pipeline uses three PRS:

- **Onset PRS (`PRS_T0T1`)**: genetic risk of reaching T1
- **Outcome PRS (`PRS_T0T2`)**: genetic risk of reaching T2 in the broader population
- **Progression PRS (`PRS_T1T2`)**: genetic risk of progressing from T1 to T2 among people with T1


<a id="top"></a>

<details open>
<summary><strong>Contents</strong></summary>

- [1. Quick start](#section-1)
- [2. Models](#section-2)
- [3. Prerequisites](#section-3)
  - [3.1 Software](#section-3-1)
  - [3.2 Download the pipeline](#section-3-2)
  - [3.3 Test the installation](#section-3-3)
- [4. Input files](#section-4)
  - [4.1 Three PRS files](#section-4-1)
  - [4.2 Progression phenotype file](#section-4-2)
  - [4.3 Covariate file](#section-4-3)
  - [4.4 Recruitment-age file](#section-4-4)
  - [4.5 Population keep-list (optional)](#section-4-5)
  - [4.6 Death file (shared-T1 design)](#section-4-6)
- [5. Set variables](#section-5)
- [6. Run the pipeline](#section-6)
  - [6.1 Layer 1: GWAS-aligned analysis](#section-6-1)
  - [6.2 Layer 2: prospective validation](#section-6-2)
  - [6.3 Shared-T1 and shared-T2 designs (after the per-trajectory runs)](#section-6-3)
- [7. Confirm the run succeeded](#section-7)
- [8. What to share](#section-8)
  - [8.1 Consolidating results into a single export](#section-8-1)
- [9. Troubleshooting](#section-9)
- [10. Important interpretation note](#section-10)

</details>

---

<a id="section-1"></a>

# 1. Quick start

For each assigned **trajectory × target ancestry**:

1. Run **Layer 1** for the GWAS-aligned analysis.
2. Run **Layer 2** for prospective validation when recruitment age is available.
3. Run one trajectory first as a pilot.
4. Confirm all input files have a unique `IID`.
5. Run `bash smoke_test.sh` once after installing the pipeline.
6. Edit the variables in Section 5.
7. Put the variable block and pipeline command into your site's job script, or run them within an allocated compute-node session.
8. Confirm the job output contains, near the end:

   ```text
   RUN COMPLETE: yes
   ```

9. When the coordinating team asks for them, run the shared-T1 / shared-T2 designs after all
   trajectories have finished (§6.3).
10. After local disclosure review, share the corresponding **`final/` folders** with the coordinating team.
11. Do **not** share `intermediate/`, phenotype files, individual-level data, or local log files.

**Only full trajectories using all three PRS are required.**

---

<a id="section-2"></a>

# 2. Models

The pipeline fits the following models:

| Model | PRSs |
|---|---|
| M0 | Covariates only |
| M1 | Onset PRS |
| M2 | Outcome PRS |
| M3 | Progression PRS |
| M4 | Onset + progression PRS |
| M5 | Outcome + progression PRS |
| M6 | Onset + outcome PRS |
| M7 | All three PRS |

The main comparisons are:

- **M4 vs M1**: progression PRS beyond onset PRS (co-primary)
- **M5 vs M2**: progression PRS beyond outcome PRS (co-primary)
- **M7 vs M6**: progression PRS beyond both onset and outcome PRS (the stronger, fully adjusted confirmation)

Each comparison in `model_lrt_ladder.csv` gives the likelihood-ratio test, the change in Harrell's C
(`delta_cindex`) with its paired standard error (`delta_cindex_se`, from the joint variance of the two
C-indices on the same people), so ΔC can be pooled across sites. Stage 03 gives ΔAUC and ΔBrier by
horizon, stage 04 IDI/NRI, and stage 06 the paired net-benefit difference (`delta_net_benefit.csv`).

**Optional: collider-bias-adjusted progression PRS.** When the adjusted progression score is
supplied (`--progression-adj-prs-file`, §4.1), the four models that contain the progression PRS are
also fitted with the adjusted score in its place, and the clinical-utility outputs and the shared designs
are repeated for it (§4.1). M0–M7 are fitted and reported as before.

| Model | PRSs |
|---|---|
| M3a | Adjusted progression PRS |
| M4a | Onset + adjusted progression PRS |
| M5a | Outcome + adjusted progression PRS |
| M7a | Onset + outcome + adjusted progression PRS |

The matching comparisons are **M4a vs M1**, **M5a vs M2** and **M7a vs M6** (likelihood-ratio tests in
`model_lrt_ladder.csv`; ΔAUC/ΔBrier with `report_tier = progression_adj` in the stage-03 contrast
tables, which also compare each adjusted model with its unadjusted counterpart, e.g. M5a vs M5).
Kaplan–Meier and cumulative-incidence tables are added for the adjusted score's quantiles
(`progression_adj_Q5`, `progression_adj_Q10`).

---

<a id="section-3"></a>

# 3. Prerequisites

<a id="section-3-1"></a>

## 3.1 Software

- R ≥ 4.1
- Bash
- Access to your biobank's batch-compute environment or an allocated compute node
- Required R packages:

```r
install.packages(c(
  "optparse", "data.table", "survival", "riskRegression",
  "ggplot2", "survminer", "scales", "RColorBrewer",
  "rms", "pec", "boot", "rlang", "gridExtra",
  "ggpubr", "timeROC", "survAUC", "prodlim"
))
```

The pipeline checks package availability and minimum versions before running.

<a id="section-3-2"></a>

## 3.2 Download the pipeline

The GBMI longitudinal PRS github repository: https://github.com/globalbiobankmeta/Longitudinal-PRS

```bash
git clone https://github.com/globalbiobankmeta/Longitudinal-PRS.git
cd Longitudinal-PRS
```

Keep all scripts together in the same directory:

```text
00_run_pipeline_gbmi.sh
01_fit_models.R
02_kaplan_meier.R
03_discrimination_metrics.R
04_reclassification.R
05_calibration.R
06_cumulative_incidence.R
prs_risk_utils.R
test_prs_risk_utils.R
smoke_test.sh
# shared-T1 / shared-T2 designs (§6.3)
00_run_shared_designs.sh
07_shared_t1_competing.R
08_shared_t2_matrix.R
prs_shared_utils.R
make_members_file.sh      # optional (members without a run, §6.3 Notes)
smoke_test_shared.sh
gbmi_trajectory_biobank_gwas_names.tsv
# exporting results (§8.1)
consolidate_results.sh
extract_results.sh
```

Use the exact filenames shown above.

<a id="section-3-3"></a>

## 3.3 Test the installation

Run the installation test once after installing the pipeline. Run it in an allocated compute environment when required by your site:

```bash
bash smoke_test.sh
```

A successful test ends with:

```text
SMOKE TEST PASSED
```

When the smoke test fails, run the helper test for additional diagnosis:

```bash
Rscript --vanilla test_prs_risk_utils.R
```

Repeat the smoke test after updating the pipeline, R, or major package versions.

If you will also run the shared-T1 / shared-T2 designs (§6.3), test them with:

```bash
bash smoke_test_shared.sh
```

which ends with `SHARED-DESIGN SMOKE TEST PASSED`.

---

<a id="section-4"></a>

# 4. Input files

<a id="section-4-1"></a>

## 4.1 Three PRS files

The weights for per-biobank using LOBO multi-ancestry meta GWAS will be distributed to each biobank analyst.

All three PRS files are required:

| PRS | Description |
|---|---|
| `PRS_T0T1` | Onset PRS |
| `PRS_T1T2` | Progression PRS |
| `PRS_T0T2` | Outcome PRS |

Each file must contain:

- `IID`
- a PRS score column, usually `SCORE1_SUM`

Individuals missing any one of the three scores are excluded from all models.

**Optional fourth file: collider-bias-adjusted progression PRS** (`PRS_T1T2adj`), passed with
`--progression-adj-prs-file` (§5, `PROG_ADJ_PRS`). Same format as the other three, same score column.
It adds models M3a–M7a (§2). It should cover the same individuals as the other three scores:
anyone without it is dropped from **every** model, so M0–M7 would no longer match a run without it
(stage 01 prints a warning with the count, and `trajectory_attrition.csv` has a separate
`complete_progression_adj_PRS` row, merged into the next step when fewer than `MIN_CELL_COUNT` people
are dropped). Its sign follows the progression score unless `PRS_SIGNS` gives a fourth value.

Setting `PROG_ADJ_PRS` is the only switch: the same jobs (§6.1–6.3) then also run every analysis of the
adjusted score, including its clinical-utility outputs and a second pass of the shared designs. If you
receive it after your runs, set it and resubmit the same jobs in the same order and output
directories; each job reruns only what depends on the new file. Return the new `final/` folders in
place of the earlier ones, never both (if 1 to `MIN_CELL_COUNT`−1 people lack the adjusted score, the
difference between the two runs' N would disclose that count).



<span style="color:red;">**Note: Use unrelated individuals for PRS calculation.**</span>

The **survival models likewise assume independent observations**, so the analysis should also be run
on unrelated individuals — see [4.5 Population keep-list](#section-4-5) for the optional `--pop-file`
that enforces this (and/or restricts to one target ancestry).

For PRS calculation and chromosome merging, see:

- https://github.com/globalbiobankmeta/PRS
- https://github.com/globalbiobankmeta/PRS/blob/main/run_prscs_auto_pipe.md

<span style="color:red;">
<strong>Note:</strong> To ensure compatibility with the pipeline, please use the following naming conventions for PRS outputs: <code>T1</code> for onset PRS, <code>T1toT2</code> or <code>T1_to_T2</code> for progression PRS, and <code>T2</code> for outcome PRS. Please refer to the <a href="https://github.com/globalbiobankmeta/Longitudinal-PRS/blob/main/gbmi_trajectory_biobank_gwas_names.tsv">trajectory definition file</a> for the complete trajectory definitions for each biobank.
</span>

**PRS direction (check the sign).** A correctly aligned PRS is **positively** associated with its
outcome. The pipeline reports each score's coefficient sign (`all_coefficients.csv`,
`model_comparison.csv`) and stage 01 prints a loud warning if a PRS's *adjusted* association with the
outcome is **significantly negative** (a reverse-orientation signal; a truly-null score stays quiet).
If your biobank's score is reverse-oriented — a known allele/strand/sign-convention
difference, confirmed against the discovery GWAS / other biobanks and **not** this sample's outcome
— correct it by setting **`PRS_SIGNS`** in the [Section 5](#section-5) config block (it is passed to
both Layer 1 and Layer 2 as `--prs-signs`) and re-running:

- `PRS_SIGNS` / `--prs-signs` takes three comma-separated multipliers, `+1` or `-1`, in **onset,
  progression, outcome** order (plus an optional fourth for the adjusted progression PRS, which
  otherwise takes the progression sign). **`-1` flips that score; `+1` keeps it.** Leave it empty for a
  correctly-oriented score (the normal case).
- `--prs-signs=-1,-1,-1` — flips all three (the usual case: a whole-biobank reversed convention).
- `--prs-signs=1,-1,1` — flips only progression; `--prs-signs=-1,1,1` — flips only onset.

This flips the score **before quantile binning** (and equivalently orients the standardised score), so the HR direction **and**
the Top/Bottom quantile groups reorient together and consistently.

Do **not** just flip the HR in the final report: the quantile-keyed outputs (Top1%/Bottom1% risk
tables, KM curves, absolute risks, percentile survival, RMST by group) are built from the score's
orientation and would be left mislabelled. And do **not** choose the sign because the score is
negatively correlated with the outcome *in your sample* — that is target-outcome leakage; direction
must be prespecified from allele harmonisation. Re-running with the flip leaves the LRT p-values,
c-index/AUC, calibration and per-individual absolute risks **unchanged** — only the sign and the
quantile orientation change.

<a id="section-4-2"></a>

## 4.2 Progression phenotype file

The phenotype file should contain one row per person with T1.

Required columns for the recommended age-derived analysis:

| Column | Description |
|---|---|
| `IID` | Participant identifier |
| `secondEvent` | 1 if T2 occurred after T1, otherwise 0 |
| `diagAge` | Age at T1 |
| `ageExit` | Age at T2 for events, or age at censoring for non-events |
| `sex` | Binary numeric variable coded 0/1 |
| `PC1`-`PC10` | Genetic principal components |
| `birthyear` | Birth year |

The recommended approach calculates:

```text
time since T1 = ageExit - diagAge
```

A validated precomputed time-since-T1 column may instead be supplied with `--time-exit`.

Use exactly one of these time definitions:

```bash
--age-t1-col=diagAge --age-exit-col=ageExit
```

or:

```bash
--age-t1-col=diagAge --time-exit=secondTime
```

The `--time-exit` column must already contain elapsed time from T1 to T2 or censoring, in years. It must not contain absolute age.

### Phenotype requirements

- `IID` must be unique.
- Age and follow-up variables must be numeric and measured in years.
- Fractional age is preferred.
- For events, use the first qualifying T2 after T1.
- For non-events, use the agreed consortium censoring definition.
- Use `NA` or an empty value for missing data.
- Recode sex to numeric 0/1.
- Covariate names must match the names supplied to `--covariates`.

**Same-age T1/T2 transitions are excluded.** A person contributes only if T2 occurs
*strictly after* T1, so anyone whose follow-up is zero is dropped. Note that this test is
applied at the time resolution the survival model can actually represent: when T1 and T2
ages are both derived from the *same date*, floating-point subtraction can leave a
difference of ~1e-13 years (microseconds) rather than exactly 0, and those rows are
excluded too. Genuinely short transitions are unaffected — a one-day interval is roughly
0.0027 years, some nine orders of magnitude above the threshold.

Stage 01 prints the counts, and you should read them:

```text
Same-age T1/T2 (strict-order excluded): 2 (of which 2 collapse only at survival's time resolution)
  ...of which events: 0
  smallest RETAINED follow-up (STOP - START): 0.002737851
```

The `...of which events` line matters for GWAS comparability: the progression GWAS counted
same-day T1→T2 as **cases**, whereas this pipeline excludes them. If that number is large
for your cohort, report it to the coordinating team — it quantifies a real definitional
difference between the GWAS and these metrics, not a data error. A large count usually
means integer-valued ages (see the `INTEGER-VALUED` warning stage 01 emits).

Example:

```text
IID    secondEvent    diagAge    ageExit    sex    PC1      PC2      birthyear
1001   1              52.41      61.27      0      0.0031   -0.012   1962
1002   0              48.10      65.32      1     -0.0088    0.004   1958
1003   1              67.03      72.14      1      0.0015   -0.021   1949
```

<a id="section-4-3"></a>

## 4.3 Covariate file

The covariate file may be the same as the phenotype file. 

**Recommended: Use the same covariates as used in GWAS.**

Required columns:

- `IID`
- `sex`
- genetic PCs
- `birthyear`
- optional `batch` or other biobanks-specific covariates

Do not include age at T1 in `--covariates`; it is added automatically.

<a id="section-4-4"></a>

## 4.4 Recruitment-age file

Required for Layer 2 and recommended for Layer 1.

It should contain:

- `IID`
- age at recruitment or consent

**It must cover the individuals in your phenotype file.** This is the single most common
cause of a Layer 2 run that aborts or silently shrinks. The join is on `IID`; anyone
present in the phenotype file but absent from the recruitment file has no prospective
index and is **excluded from Layer 2** (they are unaffected in Layer 1, where recruitment
age is descriptive only). Before running, check the overlap yourself — a recruitment file
exported for a different release or a different ID space will match only a fraction:

```bash
# how many phenotype IIDs have a recruitment age?
awk 'NR>1{print $1}' "$PHENO"   | sort -u > /tmp/pheno_ids
awk 'NR>1{print $1}' "$RECRUIT" | sort -u > /tmp/recruit_ids
comm -12 /tmp/pheno_ids /tmp/recruit_ids | wc -l   # compare with: wc -l < /tmp/pheno_ids
```

Stage 01 also reports it, in both layers, and publishes it as `recruit_coverage_pct` in
`final_analysis_timing_qc.csv`:

```text
Recruitment-age coverage: 1125 of 20736 (5.4%)
⚠ 19611 individual(s) have NO recruitment age.
  In prospective mode these CANNOT be indexed and are excluded below.
```

Anything below ~90% should be investigated before you trust or share the Layer 2 result:
the analysis is then describing a subset of your cohort, selected by which individuals
happen to appear in the recruitment file.

Example:

```text
IID    age_at_recruitment
1001   54.2
1002   51.6
1003   63.8
```

**What the recruitment age is (important for register / birth-start cohorts).** Layer 2 is a
*prospective* analysis, so the recruitment age must be the age at the **prospective baseline** — i.e.
when the participant **enters the biobank cohort** (DNA-sample collection / enrollment / consent), when
the genotype and covariates are measured and prospective observation begins. This is the age relative
to which the pipeline splits **prevalent** (T1 before the baseline) from **incident** (T1 at/after the
baseline).

Do **not** use the register / birth start of follow-up as the recruitment age. If the recruitment age
is at (or before) everyone's T1 — e.g. a register cohort like FinnGen whose follow-up starts at birth —
then *everyone* becomes incident, the analysis collapses toward Layer 1, and it introduces
immortal-time bias. For such cohorts, set `--recruit-age-col` to the **age at biobank sample /
enrollment**, not the register start.

---

<a id="section-4-5"></a>

## 4.5 Population keep-list (optional)

An **optional** input file that restricts the analysis to a chosen set of individuals. Leave it unset
(`POP_FILE=""`) to use the whole phenotype file — most sites, who already supply a per-ancestry,
unrelated phenotype, do **not** need it.

Use it when your phenotype file still contains individuals you want to drop, most commonly to keep only:

- **unrelated individuals** — the survival models assume independent observations (the same reason
  unrelated individuals are required for PRS calculation); and/or
- a single **target ancestry**, when you run from a shared multi-ancestry input.

Format: a **headerless PLINK keep-list** with two whitespace-separated columns, `FID IID`; matching is
on the second column (IID). Example:

```text
1001   1001
1002   1002
1005   1005
```

It is an **IID subset only** — it does not change your covariates or scores, so you are still
responsible for supplying ancestry-appropriate covariates/PCs and PRS. Pass it with `--pop-file`
(variable `POP_FILE` in Section 5); it is applied in stage 01 before every downstream stage, so both
Layer 1 (including the lag re-fits) and Layer 2 (prospective re-indexing) run on the restricted sample.

---

<a id="section-4-6"></a>

## 4.6 Death file (shared-T1 design)

**Required for the shared-T1 design (§6.3)**; not used by Sections 6.1–6.2, where death is censoring.
In the shared-T1 design the first downstream event is one of several competing T2 diagnoses, and
death before any of them is a further competing event that must not be treated as censoring.

It should contain:

- `IID`
- age at death (years, same age scale as `diagAge` / `ageExit` in the phenotype file)

One row per deceased participant, tab- or space-separated, with a header. People who are alive are simply
absent. Example:

```text
IID    age_death
1001   72.4
1007   68.9
```

**How it is used and what happens with limited information.** Stage 07 joins the file on `IID` to the
intersection cohort of the hub. A linked death counts as the DEATH event only when the person had no T2
event and the age at death lies within 30 days of the exit age recorded by stage 01 (a death after a T2
diagnosis is ignored, because T2 came first; a death before the exit age indicates inconsistent follow-up
and is reported in `n_death_before_exit` but not used as an event; a death more than 30 days after the exit
age is outside follow-up and is reported in `n_death_after_exit`, also not used). The published table `death_linkage.csv` reports `n_linked`, `n_death_events`,
`n_death_before_exit`, `n_death_after_exit`, `n_death_after_T2` and `modelled`. Death is modelled as a
competing cause **only when at least `MIN_EVENTS_DEATH` (default 50) linked deaths qualify**; with fewer
— including a file that links to nobody, or a biobank whose follow-up ends before most deaths — the run
does not stop: death remains censoring exactly as in the main pipeline, the log says so, and
`run_status.csv` records `death_modelled = FALSE`. A modelled DEATH cause gets a covariates-only hazard
(no PRS terms), so it changes the competing-risk cumulative incidences but adds no PRS coefficients.

If your biobank has **no** mortality data at all, tell the coordinating team before running, then run
with `DEATH_FILE=""` (see §6.3); the result is then labelled `death_modelled = FALSE` like any low-count run.

---

<a id="section-5"></a>

# 5. Set variables

Copy this block into the batch job script for each trajectory and target ancestry. Edit the values in this section rather than changing the pipeline commands in Section 6.

```bash
#!/usr/bin/env bash
set -euo pipefail

# ------------------------------------------------------------------
# Trajectory, cohort, ancestry and PRS method
# ------------------------------------------------------------------
TRAIT="T1DtoCAD"        # the GBMI trajectory_id (column 1 of gbmi_trajectory_biobank_gwas_names.tsv),
                        # NOT a local phenotype name: the shared designs (§6.3) look for runs under this id
COHORT="MYBIOBANK"      #e.g, UKBB
ANCESTRY="EUR"          # Target ancestry

PRS_METHOD="PRScs"      #PRScs or PT
DISCOVERY_ANCESTRY="MULTI"

# ------------------------------------------------------------------
# Pipeline and output locations
# ------------------------------------------------------------------
SCRIPT_DIR="/path/to/Longitudinal-PRS"  # where you downloaded the github repo

RESULTS_ROOT="/path/to/results"  #Update: one root for ALL trajectories; the shared designs (§6.3) read from it
OUT_ROOT="${RESULTS_ROOT}/${TRAIT}/${ANCESTRY}/${PRS_METHOD}" #default: keep this layout
LAYER1_OUT_DIR="${OUT_ROOT}/gwas_aligned" #default
LAYER2_OUT_DIR="${OUT_ROOT}/prospective" #default

# ------------------------------------------------------------------
# Input files
# ------------------------------------------------------------------

# --- Derive onset (T1) and outcome (T2) names from TRAIT (split on 'to' / '_to_') ---
# Assumes your PRS .sscore files use the standard trajectory naming. If your files use
# other local names (e.g. AOU Birth_to_<T1>, FinnGen endpoint codes, phecodes), just edit
# the three *_PRS paths below directly.

read -r ONSET_NAME OUTCOME_NAME <<< "$(awk -v t="$TRAIT" \
  'BEGIN{ s=(t ~ /_to_/) ? "_to_" : "to"; n=split(t,a,s); print a[1], a[n] }')"
if [[ -z "$ONSET_NAME" || -z "$OUTCOME_NAME" || "$ONSET_NAME" == "$TRAIT" ]]; then
  echo "ERROR: TRAIT must contain 'to' or '_to_' (e.g. T2DtoCAD or T2D_to_CAD)." >&2
  exit 1
fi

ONSET_PRS="/path/to/prs/${ONSET_NAME}.sscore" ##note to update prefix or suffix for the onset PRS file (T0T1)
PROG_PRS="/path/to/prs/${TRAIT}.sscore" ##note to update prefix or suffix for the progression PRS file (T1T2)
OUTCOME_PRS="/path/to/prs/${OUTCOME_NAME}.sscore" ##note to update prefix or suffix for the outcome PRS file (T0T2)

# Optional collider-bias-adjusted progression PRS (§4.1). Leave empty if you have not been sent it.
# Setting it is the only switch needed: every analysis of the adjusted score then runs (§6.1-6.3).
PROG_ADJ_PRS="" # e.g. "/path/to/prs/${TRAIT}_adj.sscore"

PHENO="/path/to/pheno/pheno.txt" # full path to your phenotype file

# Leave empty when the covariates are stored in PHENO.
COV_FILE="" # full path to your covariate file

# Required for Layer 2 and recommended for Layer 1.
# Leave empty only when Layer 1 will be run without recruitment-timing QC.
RECRUIT="/path/to/recruit/recruit.txt" #note to update as empty when there is no recruitement age file in your biobank

# Optional keep-list (headerless PLINK "FID IID"); restricts the run to these individuals —
# unrelated set and/or one target ancestry. See section 4.5. Leave empty to use the whole input.
POP_FILE="" 

# PRS direction (§4.1). Leave EMPTY for correctly-oriented scores (the normal case). Only set this
# if the coordinating team tells you your biobank's score is reverse-coded: three +1/-1 values in
# ONSET,PROGRESSION,OUTCOME order (optional 4th: the adjusted progression PRS), where -1 flips that score. e.g. "-1,-1,-1" flips all three,
# "1,-1,1" flips only progression. This is a PRESPECIFIED correction — do NOT set it from your own
# sample's PRS–outcome correlation (leakage).
PRS_SIGNS=""

# ------------------------------------------------------------------------------
# Input column names [update to reflect the names used in your biobank]
# ------------------------------------------------------------------------------
STATUS_COL="secondEvent"            #status of T2 (0/1)
SEX_COL="sex"                     
PRS_SCORE_COL="SCORE1_SUM"
RECRUIT_AGE_COL="age_at_recruitment" # an AGE (years), not a date

COVARIATES="sex,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,birthyear"  #same as GWAS; don't include age at T1 here

# ------------------------------------------------------------------
# Time definition: [choose exactly one approach]
# ------------------------------------------------------------------
AGE_SPLINE_DF="3"    #age at T1 enters as ns(diagAge, df=3); keep 3 (harmonized default). 0 = linear.

AGE_T1_COL="diagAge" #age at T1

# Recommended: derive time since T1 from ageExit - diagAge.
AGE_EXIT_COL="ageExit" #age at T2 or censored
TIME_EXIT_COL=""  

# Alternative: use a validated precomputed time-since-T1 column.
# To use this approach, comment out the two lines above and use:
# AGE_EXIT_COL=""
# TIME_EXIT_COL="secondTime" #time since T1 (in years)

if [[ -n "$AGE_EXIT_COL" && -z "$TIME_EXIT_COL" ]]; then
  TIME_ARGS=(
    --age-t1-col="$AGE_T1_COL"
    --age-exit-col="$AGE_EXIT_COL"
    --age-spline-df="$AGE_SPLINE_DF"
  )
elif [[ -z "$AGE_EXIT_COL" && -n "$TIME_EXIT_COL" ]]; then
  TIME_ARGS=(
    --age-t1-col="$AGE_T1_COL"
    --time-exit="$TIME_EXIT_COL"
    --age-spline-df="$AGE_SPLINE_DF"
  )
else
  echo "ERROR: set exactly one of AGE_EXIT_COL or TIME_EXIT_COL." >&2
  exit 1
fi

# ------------------------------------------------------------------
# Analysis layers and lag settings [keep as default]
# ------------------------------------------------------------------
LAYER1_ANALYSIS_MODE="gwas_aligned"
LAYER2_ANALYSIS_MODE="prospective"

# Layer 1 washout sensitivity.
LAYER1_LAG_DAYS="0,30,90,365"

# Keep this at 0 for Layer 2. Prospective mode defines its own prediction
# index and must not be combined with the Layer-1 lag sweep.
LAYER2_LAG_DAYS="0"

# Optional delay applied only to incident T1 cases in Layer 2.
# Keep 0 for the primary prospective analysis.
INCIDENT_LAG_DAYS="0"   # a non-zero value (or PROSPECTIVE_T1="incident") makes a sensitivity run: see §8 "Combining runs"

# Which T1 states enter Layer 2. KEEP "both" for the primary prospective analysis.
#   both     - (default) prevalent T1 (T1 before recruitment) is kept alongside incident
#              T1. Prevalent people are indexed at recruitment, and the two groups get
#              separate baseline hazards via strata(T1_STATUS) plus a T1-duration term.
#              Only the OUTCOME (T2) is required to be incident.
#   incident - additionally require T1 itself to occur after recruitment. One clean
#              time-since-T1 clock and no prevalent-case duration adjustment, at the cost
#              of the prevalent sample — often the majority of the cohort.
# Use "incident" only as a sensitivity analysis, and report it as such.
PROSPECTIVE_T1="both"

# ------------------------------------------------------------------
# Evaluation and disclosure settings [keep as default, except MIN_CELL_COUNT]
# ------------------------------------------------------------------
TIME_POINTS="1,2,5,10,15,20,25,30,35"

MIN_EVENTS_TOTAL="50"
# Smallest non-zero count that may be published or derived (counts 1..MIN_CELL_COUNT-1 are
# suppressed). Set it to your biobank's rule: "no count of 1 to 20" (All of Us, BBJ) => 21.
MIN_CELL_COUNT="10"
# 0 keeps every figure private (strict sites, e.g. All of Us / BBJ: MIN_CELL_COUNT="21", PUBLISH_FIGURES="0").
PUBLISH_FIGURES="1"
# 1 = a resubmitted job skips stages already completed with identical inputs, scripts and settings.
SKIP_EXISTING="1"

PRS_QUANTILES="5,10"
PRS_EXTREMES="1,2,5,10,20"

USE_SUPPORTED_TIMES="1"
RUN_TESTS="1"

# ------------------------------------------------------------------
# Optional argument arrays [keep as default]
# ------------------------------------------------------------------
COV_FILE_ARGS=()
if [[ -n "$COV_FILE" ]]; then
  COV_FILE_ARGS=(--cov-file="$COV_FILE")
fi

POP_FILE_ARGS=()
if [[ -n "$POP_FILE" ]]; then
  POP_FILE_ARGS=(--pop-file="$POP_FILE")
fi

PRS_SIGNS_ARGS=()
if [[ -n "$PRS_SIGNS" ]]; then
  PRS_SIGNS_ARGS=(--prs-signs="$PRS_SIGNS")
fi

PROG_ADJ_ARGS=()
if [[ -n "$PROG_ADJ_PRS" ]]; then
  PROG_ADJ_ARGS=(--progression-adj-prs-file="$PROG_ADJ_PRS")
fi

LAYER1_RECRUIT_ARGS=()
if [[ -n "$RECRUIT" ]]; then
  LAYER1_RECRUIT_ARGS=(
    --recruit-file="$RECRUIT"
    --recruit-age-col="$RECRUIT_AGE_COL"
  )
fi
```

For the precomputed-time approach, set:

```bash
AGE_EXIT_COL=""
TIME_EXIT_COL="secondTime"
```

Do not set both.

---

<a id="section-6"></a>

# 6. Run the pipeline

<a id="section-6-1"></a>

## 6.1 Layer 1: GWAS-aligned analysis

```bash
bash "$SCRIPT_DIR/00_run_pipeline_gbmi.sh" \
  --trait="$TRAIT" \
  --out-dir="$LAYER1_OUT_DIR" \
  --script-dir="$SCRIPT_DIR" \
  --onset-prs-file="$ONSET_PRS" \
  --progression-prs-file="$PROG_PRS" \
  --outcome-prs-file="$OUTCOME_PRS" \
  ${PROG_ADJ_ARGS[@]+"${PROG_ADJ_ARGS[@]}"} \
  --pheno-file="$PHENO" \
  ${COV_FILE_ARGS[@]+"${COV_FILE_ARGS[@]}"} \
  ${POP_FILE_ARGS[@]+"${POP_FILE_ARGS[@]}"} \
  ${PRS_SIGNS_ARGS[@]+"${PRS_SIGNS_ARGS[@]}"} \
  --cohort="$COHORT" \
  --ancestry="$ANCESTRY" \
  --status-col="$STATUS_COL" \
  --sex-col="$SEX_COL" \
  --prs-score-col="$PRS_SCORE_COL" \
  --covariates="$COVARIATES" \
  ${TIME_ARGS[@]+"${TIME_ARGS[@]}"} \
  ${LAYER1_RECRUIT_ARGS[@]+"${LAYER1_RECRUIT_ARGS[@]}"} \
  --analysis-mode="$LAYER1_ANALYSIS_MODE" \
  --prs-method="$PRS_METHOD" \
  --discovery-ancestry="$DISCOVERY_ANCESTRY" \
  --time-points="$TIME_POINTS" \
  --lag-days="$LAYER1_LAG_DAYS" \
  --min-events-total="$MIN_EVENTS_TOTAL" \
  --min-cell-count="$MIN_CELL_COUNT" \
  --prs-quantiles="$PRS_QUANTILES" \
  --prs-extremes="$PRS_EXTREMES" \
  --use_supported_times="$USE_SUPPORTED_TIMES" \
  --publish-figures="$PUBLISH_FIGURES" \
  --skip-existing="$SKIP_EXISTING" \
  --run-tests="$RUN_TESTS"
```

Layer 1 is the primary GWAS-aligned analysis and includes the requested washout sensitivity analyses.


<a id="section-6-2"></a>

## 6.2 Layer 2: prospective validation

Layer 2 requires the recruitment-age file:

```bash
if [[ -z "$RECRUIT" ]]; then
  echo "ERROR: RECRUIT is required for Layer 2." >&2
  exit 1
fi
```

Then run:

```bash
bash "$SCRIPT_DIR/00_run_pipeline_gbmi.sh" \
  --trait="$TRAIT" \
  --out-dir="$LAYER2_OUT_DIR" \
  --script-dir="$SCRIPT_DIR" \
  --onset-prs-file="$ONSET_PRS" \
  --progression-prs-file="$PROG_PRS" \
  --outcome-prs-file="$OUTCOME_PRS" \
  ${PROG_ADJ_ARGS[@]+"${PROG_ADJ_ARGS[@]}"} \
  --pheno-file="$PHENO" \
  ${COV_FILE_ARGS[@]+"${COV_FILE_ARGS[@]}"} \
  ${POP_FILE_ARGS[@]+"${POP_FILE_ARGS[@]}"} \
  ${PRS_SIGNS_ARGS[@]+"${PRS_SIGNS_ARGS[@]}"} \
  --cohort="$COHORT" \
  --ancestry="$ANCESTRY" \
  --status-col="$STATUS_COL" \
  --sex-col="$SEX_COL" \
  --prs-score-col="$PRS_SCORE_COL" \
  --covariates="$COVARIATES" \
  ${TIME_ARGS[@]+"${TIME_ARGS[@]}"} \
  --analysis-mode="$LAYER2_ANALYSIS_MODE" \
  --recruit-file="$RECRUIT" \
  --recruit-age-col="$RECRUIT_AGE_COL" \
  --lag-days="$LAYER2_LAG_DAYS" \
  --incident-lag-days="$INCIDENT_LAG_DAYS" \
  --prospective-t1="$PROSPECTIVE_T1" \
  --prs-method="$PRS_METHOD" \
  --discovery-ancestry="$DISCOVERY_ANCESTRY" \
  --time-points="$TIME_POINTS" \
  --min-events-total="$MIN_EVENTS_TOTAL" \
  --min-cell-count="$MIN_CELL_COUNT" \
  --prs-quantiles="$PRS_QUANTILES" \
  --prs-extremes="$PRS_EXTREMES" \
  --use_supported_times="$USE_SUPPORTED_TIMES" \
  --publish-figures="$PUBLISH_FIGURES" \
  --skip-existing="$SKIP_EXISTING" \
  --run-tests="$RUN_TESTS"
```

If `RECRUIT` is empty, leave this section out of the job script: the check above stops the job with
an error by design, which would mark the whole job (including a finished Layer 1) as failed.

Layer 1 and Layer 2 must be run separately and returned as separate folders.

When recruitment age is unavailable, run Layer 1 only and notify the coordinating team.

---

<a id="section-6-3"></a>

## 6.3 Shared-T1 and shared-T2 designs (after the per-trajectory runs)

These two designs combine the runs of several trajectories that share one disease. They need **no
extra input files**: the driver finds the member runs of Sections 6.1 / 6.2 under `$RESULTS_ROOT` and
reads each member's fitted models, analysis data and PRS files from that run. Run them after
Sections 6.1 and 6.2 have finished for the trajectories of the hub, and keep the members'
`intermediate/` folders until then.

| design | hub = the shared disease | members found under `$RESULTS_ROOT` | question |
|---|---|---|---|
| `shared_t1` | one index disease T1: `T2D`, `HYPTENSESS`, `T1D`, `COPD`, `ASTHMA` | every run `<HUB>to<T2>` (e.g. `T2DtoCAD`, `T2DtoHEARTFAIL`, ...) | among people with T1, do the outcome and progression PRS predict **which** downstream event comes first? |
| `shared_t2` | one outcome T2: `HEARTFAIL`, `CAD`, `CARDARR`, `NEUROPATHY`, `RETINOPATHY` | every run `<T1>to<HUB>` (e.g. `CADtoHEARTFAIL`, `T2DtoHEARTFAIL`, ...) | does the **matched** progression PRS (T1 → T2) add to the progression PRSs of the other T1s for the same T2? |

These hubs are every T1 / T2 with at least two trajectories in
[`gbmi_trajectory_biobank_gwas_names.tsv`](gbmi_trajectory_biobank_gwas_names.tsv). Run a hub only if
you ran at least two of its trajectories, and only the hubs the coordinating team asks for. Each hub is
run once per layer: one job = one design × one hub × one layer.

**Job script.** Copy the Section 5 block, then append the block below and change the first three
lines per job.

```bash
# ------------------------------------------------------------------
# Shared design: which job to run  [CHANGE THESE THREE LINES PER JOB]
# ------------------------------------------------------------------
SHARED_DESIGN="shared_t1"   # shared_t1 (one T1 -> several T2) or shared_t2 (several T1 -> one T2)
SHARED_HUB="T2D"            # the shared disease: a T1 for shared_t1, a T2 for shared_t2 (table above)
SHARED_LAYER="1"            # 1 = the Layer 1 runs of §6.1, 2 = the Layer 2 runs of §6.2

# Death file (§4.6; used by shared_t1 only). Set DEATH_FILE="" only if your biobank has no
# mortality data and the coordinating team has been told.
DEATH_FILE="/path/to/death/death.txt"
DEATH_AGE_COL="age_death"   # age at death, same age scale as the phenotype file

bash "$SCRIPT_DIR/00_run_shared_designs.sh" \
  --design="$SHARED_DESIGN" \
  --hub="$SHARED_HUB" \
  --layer="$SHARED_LAYER" \
  --incident-lag-days="$INCIDENT_LAG_DAYS" \
  --results-root="$RESULTS_ROOT" \
  --script-dir="$SCRIPT_DIR" \
  --cohort="$COHORT" \
  --ancestry="$ANCESTRY" \
  --prs-method="$PRS_METHOD" \
  --prs-score-col="$PRS_SCORE_COL" \
  --death-file="$DEATH_FILE" \
  --death-age-col="$DEATH_AGE_COL" \
  --min-cell-count="$MIN_CELL_COUNT" \
  --publish-figures="$PUBLISH_FIGURES" \
  --run-tests="$RUN_TESTS"
```

To submit every job at once, loop over `design:hub:layer` triples and set the three variables before
the command, e.g. `for job in shared_t1:T2D:1 shared_t1:T2D:2 shared_t2:HEARTFAIL:1 shared_t2:HEARTFAIL:2; do IFS=: read -r SHARED_DESIGN SHARED_HUB SHARED_LAYER <<< "$job"; bash ...; done`.

**What the job prints and writes.** It lists the members it found and which progression scores it
will use, runs the design on the original progression PRS and then, when every member was run with
`PROG_ADJ_PRS` (§4.1), again on the collider-bias-adjusted progression PRS. The last line is
`RUN COMPLETE: yes`. Outputs go to
`$RESULTS_ROOT/<SHARED_DESIGN>/<SHARED_HUB>/$ANCESTRY/$PRS_METHOD/gwas_aligned/` (Layer 1) or
`.../prospective/` (Layer 2), with `final/` (shareable) and `intermediate/` (private). File prefix:
`<COHORT>_<ANCESTRY>_<PRS_METHOD>_sharedT1_<HUB>[_prospective]_07_shared_t1_` (shared T2:
`..._sharedT2_<HUB>..._08_shared_t2_`); the adjusted-score files have `_progadj` before the stage
number.

**What each design reports.**

- `shared_t1`: the cohort is the people with T1 who are free of **every** member T2 at the index (the
  intersection of the member cohorts); the first T2 to occur is the event type, the others compete
  (same-day ties between two T2 types are dropped and counted). One cause-specific Cox model per T2 for
  a ladder of models: C0 covariates; C1/C2 the matched outcome and progression PRS of that T2; C3 all
  outcome PRS; **C4 all outcome + all progression PRS (primary comparison C4 vs C3)**; C5 adds the onset
  PRS. Outputs: per-cause and joint likelihood-ratio tests, the matched-vs-cross coefficient matrix with
  an Outcome-specific / Mixed / Shared / Null classification, competing-risk AUC and Brier score with
  paired contrasts, calibration against Aalen–Johansen cumulative incidence, top-1 next-event accuracy,
  and how each progression PRS shifts the relative probabilities of the next event. A T2 with fewer
  than 50 first events keeps its competing role with a covariates-only hazard. Death is a competing
  cause when at least 50 linked deaths qualify (§4.6); otherwise it stays censoring and
  `death_modelled = FALSE` is recorded.
- `shared_t2`: within each T1 cohort (that member's own analysis data) it fits S0 covariates, S1 +
  outcome PRS (= M2), S2 + matched progression PRS (= M5; S2 vs S1 reproduces M5 vs M2 exactly), S3 +
  all progression PRSs of the hub, S4 + the other T1s' (cross) progression PRSs only, and each cross PRS
  alone. Primary test: S3 vs S4 (matched beyond cross); S3 vs S2 is cross beyond matched. It also pools
  the matched effect across T1 cohorts; because one person can be in several cohorts, `heterogeneity.csv`
  gives an overlap-robust pooled estimate (`*_GLS` columns) and withholds the random-effects interval and
  p-value. The cross scores are read from the members' progression `.sscore` files, at the paths recorded
  in their runs.

**Notes.**

- **Which runs are members.** A trajectory counts when
  `$RESULTS_ROOT/<trajectory>/$ANCESTRY/$PRS_METHOD/<gwas_aligned|prospective>/intermediate/` holds its
  stage-01 files `*_01_fit_models_{fitted_models,data_processed}.rds`, i.e. a run of §6.1 / §6.2 made
  with `TRAIT` = the GBMI trajectory id. The published `final/` tables are not enough. To leave a member
  out, or when a member was run under another `TRAIT` name, list the members yourself in a
  tab-separated file with a header line `trajectory` (plus a column `trait` for the other name) and add
  `--members-file=FILE`.
- **PRS files.** `shared_t2` reads every member's progression `.sscore` (and, for the adjusted pass,
  the adjusted `.sscore`) from the path recorded in the member's run; if the files have moved since,
  the job stops and names them. Directions follow each member's run (`PRS_SIGNS`).
- **Layer 2 sensitivity runs.** `--incident-lag-days` selects the Layer 2 member runs made with the same
  `INCIDENT_LAG_DAYS` (0 = the primary runs; with a lag the files carry `_incidentLag<N>d`); Layer 1 jobs
  ignore it. The Layer 1 lag sweep is not used: the competing-risk models have no delayed entry.
- **Original and adjusted passes describe the same people.** In `shared_t2` both passes drop anyone
  lacking either progression score of any member, so their cohort sizes cannot differ by a small count.
- `stage01_crosscheck.csv` compares the estimates with the members' own stage-01 results (`shared_t2`:
  S2 vs S1 equals M5 vs M2 whenever every member has all cross scores, reported in
  `prs_consistency.csv`; `shared_t1`: matched effects are close, differing only because the shared
  cohort counts first events). `run_status.csv` also lists causes with fewer than 5 events per
  parameter, whose estimates are low-powered.
- **Disclosure.** `final/` is allowlisted and controlled with the rules of §8 at `MIN_CELL_COUNT`: a
  cause with 1 to T-1 first events has every statistic and count withheld (and so do the totals it could
  be recovered from), the cohort N is withheld if it differs from a member's own N by 1 to T-1,
  calibration deciles are merged, cumulative incidences, top-1 tables and attrition are gated, and
  `PUBLISH_FIGURES="0"` keeps the figures private.
- **Members without a run (advanced).** The driver can fit stage 01 itself for a member whose run is
  missing, from that member's input files (columns `onset_prs progression_prs outcome_prs pheno` in the
  members file, drafted with `make_members_file.sh`) and the stage-01 settings in `--stage01-args`; the
  fits go to `<out-dir>/members/`, never into the per-trajectory tree. See
  `bash 00_run_shared_designs.sh --help`. Do not share `members/`.
- The installation test for these designs is `bash smoke_test_shared.sh` (ends with
  `SHARED-DESIGN SMOKE TEST PASSED`).

---

<a id="section-7"></a>

# 7. Confirm the run succeeded

Before sharing results, confirm:

- the compute job exit status is 0;
- the job output contains `RUN COMPLETE: yes` near the end (with the adjusted progression PRS, the line above
  it reads `Adjusted progression PRS: M4avsM1 ✓  M5avsM2 ✓  M7avsM6 ✓`);
- the `final/` folder exists;
- no error is reported in the job output;
- the requested Layer 1 lag analyses completed: `lag_sensitivity_summary.csv` has a row for each lag
  (a lag whose refit failed, e.g. too few events after the washout, is reported in the job output and
  left out);
- for Layer 2, `recruit_coverage_pct` in `final_analysis_timing_qc.csv` is high (§4.4) —
  a low value means the results describe only the individuals who had a recruitment age;
- the same-age exclusion counts in the stage-01 log are as expected for your data (§4.2);
- the local disclosure review approves the contents of `final/`.

When a job fails, keep its output directory and scheduler/job log for troubleshooting. Do not send phenotype or individual-level files by email.

---

<a id="section-8"></a>

# 8. What to share

Each run creates:

```text
final/
intermediate/
```

Share only:

```text
final/
```

Keep private:

```text
intermediate/
```

For Layer 1, share:

```text
$LAYER1_OUT_DIR/final/
```

For Layer 2, share:

```text
$LAYER2_OUT_DIR/final/
```

If shared-T1 / shared-T2 designs were run (§6.3), also share each design's `final/` folder:

```text
$RESULTS_ROOT/shared_t1/<HUB>/<ANCESTRY>/<PRS_METHOD>/<mode>/final/
$RESULTS_ROOT/shared_t2/<HUB>/<ANCESTRY>/<PRS_METHOD>/<mode>/final/
```

Send the folders separately to the coordinating team after local disclosure review.

Do not share:

- `intermediate/`
- `members/` and `members_progadj/` under a shared-design output folder (the driver's own stage-01 re-fits)
- phenotype files
- PRS files
- participant-level data
- individual-level predictions
- local scheduler or analysis logs unless specifically requested for troubleshooting

The `final/` folder contains the aggregate outputs and run information needed by the coordinating team.

Tables by PRS group (Kaplan–Meier, absolute risks, risk differences, number needed to screen, PAF)
are given for each score: quintiles, deciles and the Bottom/Top 1–20% tails versus the middle, each
cut on that score and named `<score>_<scheme>`, e.g. `risk_differences_progression_extreme_5.csv`.
`ROLE_QUANTILES` (driver option `--role-quantiles`, default `all`) restricts the schemes, e.g.
`Q5,Q10,extreme_5`; the default adds about 10 seconds per layer on MGB Biobank. Runs before v1.0.1-rc6
cut the extreme tails (`*_extreme_<p>.csv`, no score in the name) on the onset PRS only and slightly
understated the PAF; resubmitting the same jobs with rc6 removes those files and writes the new ones.

### Disclosure control in `final/` (v1.0.1-rc6; shared designs v1.3.0)

`MIN_CELL_COUNT` (T) is the smallest non-zero count that may appear in, or be derived from, `final/`.
Counts of 1 to T-1 are suppressed and 0 is allowed. If your rule is "no count of 1 to 20", set
`MIN_CELL_COUNT="21"`, not 20.

Stages 01–06 and the shared-design stages 07–08 apply these rules before anything is copied to `final/`:

| Rule | What it does |
|---|---|
| G — group gate | No statistic is published for a subgroup (PRS quantile or extreme group, calibration group, stratum, high- or low-risk group) unless the group has at least T people and its cumulative events up to the reported time are 0 or at least T. For a median or percentile time, the reported time and its confidence limits are checked too. This stops risk × N, (1 − survival) × N or a standard error from revealing a small event count. |
| P — partition | The groups of one scheme add up to the cohort, so if one group fails at a time point, every group of that scheme is blanked at that time point. Calibration instead merges adjacent risk groups until each passes. |
| D — differences | A published count may not differ from a neighbouring published count by 1 to T-1. This covers consecutive time points, neighbouring published decision-curve thresholds (per model and horizon) and any two nested decision-curve groups of different horizons or models (a person's predicted risk rises with the horizon, and each row gives its group size exactly), attrition steps (people, events and non-events), lag-sensitivity rows, and the clinical model's sample against the core model's. |
| I — intervals and nested groups | A PRS grouping scheme is published at a horizon only if, for every group, the events, censorings and risk-set exits since **every** earlier horizon published by any scheme on the same score are each 0 or at least T; otherwise risk(h) − risk(h₀) times N would recover a small count (Top 20% and quintile Q5 are the same people, so a difference can pair two schemes). The same check is applied to the band between nested groups on one score (e.g. Bottom 5% inside Bottom 10%, the 5–10% band), and the whole cohort is checked as one group. Whole-follow-up totals (log-rank tests, incidence rates) count as a final horizon. Stage 02 takes the decisions once (`scheme_horizon_gate.csv`, published) and stages 03–06 reuse them, so differences across stages are covered. At a horizon where the whole cohort is withheld, stage 03 scores nothing (no AUC, Brier score or integrated metric uses it), stage 04 publishes no IDI/NRI, stage 05 blanks the observed and mean predicted risk (O, E, O/E, CIL), and the QC tables blank censoring survival and decision-curve "treat all": with no censoring before the horizon, AUC × cases × controls, the null-model Brier score F(1 − F) and mean predicted risks split by event status each give the cohort's events back. Calibration deciles (stages 05, 07) and the Aalen–Johansen CIFs (stage 07) get the same check across horizons, on the blocks of people that two horizons' groupings share (and on deciles that are nearly the same people). In stage 07 the whole-follow-up totals per cause (first-event distribution, cohort summary) count as a final horizon, so a cause's CIF is withdrawn at its last horizons while its later events, or everyone else's later exits, are 1 to T-1. Stage 07 scores and reports per-decile probabilities only at horizons where every modelled cause's CIF is published, and evaluates top-1 prediction only where every T2 cause's CIF is published and the people censored by and after the horizon are 0 or at least T (otherwise the top-1 tables are a one-row `horizon_gate` placeholder); its top-1 tables are also checked across horizons and between the event-only and event-free definitions (a cell of one minus the same cell of the other counts people). Censoring survival in `horizon_audit.csv` is shown only where the censored by the horizon, between shown horizons and after the last are 0 or at least T. |
| E — excluded people | When a table is computed on part of the cohort (people missing a clinical covariate, or a T1-status stratum without follow-up to the horizon), the cohort's counts minus the table's would describe the people left out. Their number, events by the horizon, non-events, number still at risk, events after the horizon and events between published horizons must each be 0 or at least T, for them and for the analysed part; otherwise the subset-based results at that horizon (stage 04 IDI/NRI, stage 05 observed risk and groups, stage 06 decision curves and paired net-benefit differences) are withheld (`excluded_set`), and the up/down reclassification counts are never published for a subset. |
| F — figures | The main pipeline publishes only two whole-cohort figures (stage-03 AUC over time and prediction error) and no group curves. The shared designs draw group figures from the gated tables only. `PUBLISH_FIGURES="0"` keeps every figure private. The per-person reclassification scatter is never published. |

Suppressed values are left blank. Rows are kept, with `minimum_cell_count_pass = FALSE` and a
`suppression_reason` (`group_n`, `group_events`, `partition`, `n_risk`, `threshold_difference`,
`horizon_gate`, `time_vs_horizons`, …; see the table below). A table whose every row is suppressed
is published as a one-row placeholder (`all_rows_suppressed`).

Expect a lot of blanks, more so at `MIN_CELL_COUNT="21"`: the 1%, 2% and usually the 5% extreme groups;
the earliest horizons (1–2 years, where few events and few censorings have accumulated) and the late
ones (≥20 years, sparse follow-up); and occasionally a scheme at a single middle horizon
(`interval_counts`). On MGB Biobank T2D→CAD (6,648 people, 1,081 events): at `MIN_CELL_COUNT="10"` the
quintile tables are published at about 5–15 years (some also at 1 or 2 years) and the decile tables at
5–15 years for most scores; at `MIN_CELL_COUNT="21"` the quintiles at 5 (and 10) years and the deciles
at no more than one horizon. Whole-follow-up totals (log-rank tests, incidence rates) are published for
every quintile and decile scheme. Stage 03 AUC and Brier score cover the horizons where the whole
cohort passes (on MGB Biobank 1–20 years; 25 years is dropped). With clinical covariates, the stage 04
and 06 results of a clinical model can be withheld at horizons where the people missing a covariate
have few events (rule E). Smaller cohorts lose more. `scheme_horizon_gate.csv`
lists every scheme × horizon decision (`horizon = Inf` stands for the whole follow-up: log-rank tests,
incidence rates; `pass = TRUE` at a horizon beyond follow-up only means "not blocked" — there is no
estimate there). In the wide `risk_table_<scheme>.csv` of stage 06, `minimum_cell_count_pass = FALSE`
on a row means that at least one horizon of that row is withheld; the other horizons keep their values.

| `suppression_reason` | Meaning |
|---|---|
| `group_n` | a group has fewer than T people |
| `group_events` | a group has 1 to T-1 events (or non-events) by the reported time |
| `partition` | another group of the same scheme failed at that time (rule P) |
| `n_risk` | fewer than T people still at risk |
| `time_events` | the events by a reported median/percentile time (or its CI limit) are 1 to T-1 |
| `horizon_gate` | rule I: the scheme is not published at this horizon (see `scheme_horizon_gate.csv`) |
| `time_vs_horizons` | a reported time sits 1 to T-1 events or censorings away from a published horizon |
| `threshold_difference` | the high-risk group at this decision-curve threshold differs from a neighbouring published threshold's by 1 to T-1 people, events or non-events |
| `horizon_difference` | decision curves: this threshold's high-risk group contains, or is contained in, a published group of another horizon or another model, and the band between them has 1 to T-1 people, events or non-events |
| `net_benefit_row_withheld` | `clinical_utility_metrics.csv`: the `net_benefit.csv` row of the same model, horizon and threshold is withheld |
| `model_row_withheld` | `delta_net_benefit.csv`: one of the two models' `net_benefit.csv` rows at this horizon and threshold is withheld |
| `reclass_cell`, `unsupported`, `complement_counts` | a reclassification cell, the number without a supported prediction, or a complement (e.g. N minus the shown groups) would be 1 to T-1 |
| `excluded_set` | rule E: the people left out of a subset-based table (no prediction, missing clinical covariate) have 1 to T-1 events, non-events or people at risk by, after or between horizons |
| `small_cell`, `difference_to_member_run` | shared designs: a per-cause count, or its difference to the member's own stage-01 count, is 1 to T-1 |
| `all_rows_suppressed` | the whole table was withheld |
| in `scheme_horizon_gate.csv`: `interval_counts`, `interval_counts_to_end`, `*_nested_band` | events, censorings or exits since the previous published horizon (or after the last one, for the totals), or in the band between two nested groups, are 1 to T-1 |

**Combining runs.** The rules work within one run. A Layer 2 run with `INCIDENT_LAG_DAYS` > 0 or
`PROSPECTIVE_T1="incident"` is a *sensitivity* run of the primary Layer 2 run (`run_type,sensitivity` in
`run_configuration.csv`; the job output warns): its tables differ from the primary run's by the people it
leaves out, which can be fewer than T and is not checked across runs. Return it only if the coordinating
team asks for it, after checking those differences (strict sites: do not return it). The same applies to
returning both an adjusted-score run and an earlier run without it (§4.1). Remaining approximate
differences (Kaplan–Meier-based calibration and risks of groups that are not nested) give only
approximations, not exact counts.

`consistency_checks.csv` / `prs_consistency.csv` of the shared designs report, per member,
`progression_adj_fitted`: `not_fitted`, `fitted_complete`, or `fitted_people_dropped` (some people
lacked the adjusted score and are missing from the shared cohort).

<a id="section-8-1"></a>

## 8.1 Consolidating results into a single export (optional)

If your environment reviews every exported file by hand (e.g. a FinnGen-style sandbox), bundle
all of a site's shareable outputs into **one** file with `consolidate_results.sh`, so you make a
single export request instead of shepherding hundreds of CSVs through review. It reads **only**
the `final/` directories under a results root — never `intermediate/` — and refuses to write if
any table still carries a per-individual ID column.

Point `--results-root` at the top-level folder that holds all your run output directories (it
finds every `final/` at any depth, so all trajectories × both layers collapse into one file; the
shared designs' `members/` re-fit folders are skipped):

```bash
# one compressed archive of every run's final/ outputs
bash "$SCRIPT_DIR/consolidate_results.sh" --results-root="$RESULTS_ROOT" --cohort="$COHORT"
#   -> $RESULTS_ROOT/consolidated_prs_results_<COHORT>.tar.gz   (export just this one file)

# if the sandbox only allows plain-text exports, produce one readable .txt instead:
bash "$SCRIPT_DIR/consolidate_results.sh" --results-root="$RESULTS_ROOT" --cohort="$COHORT" --format=text
```

The artifact carries a `README.txt` and a `MANIFEST.tsv` (per-table sha256, size, row count)
inside it. Figures (`.png`) are excluded by default; add `--include-figures` to keep them.

The coordinating team unpacks and integrity-checks the download with `extract_results.sh`, which
auto-detects either format, restores the `<trajectory>/<ancestry>/<method>/<layer>/` tree, and
verifies every table against the manifest:

```bash
bash "$SCRIPT_DIR/extract_results.sh" --input=consolidated_prs_results_<COHORT>.tar.gz
#   -> <folder of the input file>/consolidated_prs_results_<COHORT>_extracted/   (reports "N OK, 0 mismatched, 0 missing")
```

Run `--help` on either script for all options.

---

<a id="section-9"></a>

# 9. Troubleshooting

| Problem | Suggested action |
|---|---|
| Smoke test fails | Run `Rscript --vanilla test_prs_risk_utils.R` and review the first error |
| Missing R package | Install the package named in the error and rerun |
| Duplicate `IID` error | De-duplicate the corresponding input file |
| Missing PRS score column | Check `PRS_SCORE_COL` |
| Missing covariate | Confirm the column exists and is listed correctly in `COVARIATES` |
| Time-definition error | Set exactly one of `AGE_EXIT_COL` or `TIME_EXIT_COL` |
| `Insufficient data after QC: N = ..., T2 events = ...` | The message prints the cohort-flow table directly beneath it. Read down the `N_remaining` column and find the step that lost the rows — that is the cause, not the sample size itself. `recruit_age_available` dropping sharply means partial recruitment-age coverage (§4.4); `valid_timing` means the strict-order/timing filters; `complete_covariates` means missing covariates |
| Too few events | Notify the coordinating team that the trajectory cannot be analyzed |
| Many people are dropped | Check overlap among the three PRS files and the phenotype file, then check `Recruitment-age coverage` in the stage-01 log (§4.4) |
| Layer 2 fails | Confirm `RECRUIT` and `RECRUIT_AGE_COL`, then check the `Recruitment-age coverage` line — a recruitment file that covers only part of the phenotype file silently reduces Layer 2 to that subset (§4.4) |
| Many rows excluded as same-age T1/T2 | Expected when ages are integer-valued: sub-year T1→T2 intervals collapse to zero and cannot enter a survival model. Use fractional ages derived from dates. See §4.2 for how this differs from the progression GWAS, which counted same-day transitions as cases |
| A stage fails with no message | Fixed: the driver now prints the last 40 lines of the failing stage's log and its full path. If you see only `ERROR: stage NN failed`, the stage died before opening a log — check the arguments passed to it |
| Layer 2 stops with `predictCox ... 'NA'` after fitting | A model covariate is constant — usually `T1_DURATION`, because the sample is all-*incident* (recruitment age set to the register/birth start, so every T1 is "after recruitment"). Set `--recruit-age-col` to the biobank sample/enrollment age (§4.4). The pipeline now also drops the constant term automatically. |
| Layer 2 stops with `Error in ns(T1_DURATION, df = 3) : all interior knots match left boundary knot` | Most of the sample is *incident*, so `T1_DURATION` (time in the T1 state at the index) is 0 for the majority and its spline knots collapse. Not a data error — the pipeline now enters `T1_DURATION` linearly automatically when the spline is not estimable, and the run completes. |
| Path with spaces fails | Quote all paths; when needed, move the pipeline to a path without special characters |
| A PRS looks protective (HR<1) / stage 01 warns of a **significantly negative adjusted association with the outcome** | The score is reverse-oriented for this biobank. Re-run with a **prespecified** sign via `--prs-signs` (three `+1`/`-1` values in onset,progression,outcome order; `-1` flips). All three reversed → `--prs-signs=-1,-1,-1`; only one → e.g. `--prs-signs=1,-1,1`. It reorients the HR and the Top/Bottom quantiles together; LRT/c-index/AUC/calibration are unchanged. Do **not** post-hoc flip only the HR, and do **not** flip based on the in-sample outcome correlation (leakage). See §4.1. |
| Job crashed or was killed (time limit, node failure) | Resubmit the identical job. Stages that already finished are skipped (`↷ stage NN … skipped`) and the rest rerun; keep `intermediate/`. Use `SKIP_EXISTING="0"` to force a full rerun. |
| A lag-sensitivity refit fails | Reported as `⚠ lag N run failed` with the tail of its log; the run continues and that lag is left out of `lag_sensitivity_summary.csv`. Usually too few events after the washout. |
| `RUN COMPLETE: NO` | Keep the job output and contact the coordinating team |

---

<a id="section-10"></a>

# 10. Important interpretation note

Layer 1 and Layer 2 answer different questions:

- **Layer 1** evaluates association with recorded time from T1 to T2.
- **Layer 2** evaluates prediction of future T2 from a defined prediction index.

Do not combine or pool Layer 1 and Layer 2 results.

The clinical-utility outputs (stage 06: decision curves, net-benefit differences, PAF, number needed
to screen) are **apparent** estimates (models fitted and evaluated in the same people), and PAF and
NNS treat the score group as if it were a modifiable exposure.

Please contact Ying Wang (yiwang@broadinstitute.org) if you have any questions, and share the results with her upon completion.
