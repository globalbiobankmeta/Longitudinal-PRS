#!/usr/bin/env bash
# ==============================================================================
# 00_run_shared_designs.sh - Driver for the shared-T1 / shared-T2 designs
# ==============================================================================
# Companion to 00_run_pipeline_gbmi.sh (which is NOT modified). For a group of
# trajectories that share one index disease (shared_t1: T1 -> T2_1..T2_J) or one
# downstream outcome (shared_t2: T1_1..T1_K -> T2), this driver
#   1. locates each member's stage-01 outputs under --results-root (and, with
#      --run-01=auto, runs the main driver with --run-02..06=0 for any missing one,
#      so member fits are exactly the main pipeline's);
#   2. runs 07_shared_t1_competing.R or 08_shared_t2_matrix.R;
#   3. publishes aggregate outputs to <out-dir>/final/ (allowlist; stages 07/08 apply the
#      rc4 disclosure rules at --min-cell-count: per-cause / per-group counts and the
#      statistics they would reveal are withheld, calibration deciles merged, attrition
#      coarsened, count columns stripped from audits); individual-level .rds and logs stay
#      in intermediate/; member re-fits stay under <out-dir>/members/ (never share it);
#   4. writes a session manifest (versions, checksums, options) and prints
#      "RUN COMPLETE: yes|NO" from the stage's run_status.csv.
#
# Usage (after the per-trajectory Layer 1 / Layer 2 runs, all under one results root):
#   bash 00_run_shared_designs.sh --design=shared_t1 --hub=T2D --layer=1 \
#     --results-root=/path/results --cohort=MGBB --ancestry=EUR --prs-method=PRScs \
#     --death-file=/path/death.txt --min-cell-count=21
#   Members: every per-trajectory run of the hub found under --results-root
#   (<root>/<HUB>to*/... for shared_t1, <root>/*to<HUB>/... for shared_t2) with this layer's stage-01
#   outputs; each member's PRS files are read from its own run. Progression score: the original one,
#   then (automatically) the collider-bias-adjusted one when every member was fitted with it.
#   Optional members file (tab-separated, header; see make_members_file.sh) to choose the members
#   yourself, or to re-fit members without a run (--run-01=auto with --stage01-args):
#     trajectory  onset_prs  progression_prs  outcome_prs  pheno  [trait]  [progression_adj_prs]
#   'trajectory' is the standard GBMI id (T1toT2, as used for --trait in the per-trajectory runs);
#   'trait' is only needed when the per-trajectory run used a different --trait than that id.
#   Alternatives: --trajectories=CSV / --auto-trajectories with --prs-template / --pheno-template.
#
# Author: Ying Wang (yiwang@broadinstitute.org)
# ==============================================================================
set -eo pipefail
SHARED_VERSION="1.3.0"
info() { echo; echo "==> $*"; }
die()  { echo "ERROR: $*" >&2; exit 1; }

# ---------------------------------- defaults ----------------------------------
DESIGN=""; HUB=""; TRAJECTORIES=""; AUTO_TRAJ=0; MEMBERS_FILE=""
RESULTS_ROOT=""; OUT_DIR=""; ANALYSIS_MODE="gwas_aligned"; LAYER=""; INCIDENT_LAG_ARG=""
COHORT="MGBB"; ANCESTRY="EUR"; PRS_METHOD="PRScs"
RUN_01="auto"; PRS_TEMPLATE=""; PHENO_TEMPLATE=""; STAGE01_ARGS=""; MEMBER_ROOT=""
DEATH_FILE=""; DEATH_ID_COL="IID"; DEATH_AGE_COL="age_death"; MIN_EVENTS_DEATH="50"
TIME_POINTS=""; MIN_CELL_COUNT="10"; MIN_EVENTS_PER_CAUSE="50"; MIN_EPV="5"; RARE_CAUSE_ACTION="reduced"
TIE_RULE="drop"; CAUSE_PRIORITY=""; WITH_ONSET=1; N_BOOT="0"; SEED="42"; CENS_MODEL="km"
MIN_EVENTS_PER_COHORT="50"; PRS_SCORE_COL="SCORE1_SUM"; PRS_SIGNS=""
MAKE_PLOTS=1; RUN_TESTS=1; DRY_RUN=0; PROGRESSION_SCORE="auto"; PUBLISH_FIGURES=1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  sed -n '2,/^# Author/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'
  cat <<'USAGE'

Options
  --design=shared_t1|shared_t2   (required)
  --hub=NAME                     shared T1 (shared_t1) or shared T2 (shared_t2)  (required)
  --layer=1|2                    1 = Layer-1 members (gwas_aligned, default), 2 = Layer-2 members (prospective)
  --results-root=DIR             root of per-trajectory runs: <root>/<TRAJ>/<ANC>/<METHOD>/<mode>/  (required)
                                 Without a member list, the members are the runs of the hub found there.
  --members-file=TSV             optional member table: trajectory [, onset_prs, progression_prs, outcome_prs, pheno,
                                 trait, progression_adj_prs]; file columns are needed only to re-fit a member
  --trajectories=CSV             alternative: member trajectories (T1toT2 or T1_to_T2) resolved through the templates
  --auto-trajectories            alternative: derive members from --prs-template ({NAME} = HUBto* or *toHUB)
  --out-dir=DIR                  default <root>/<design>/<HUB>/<ANC>/<METHOD>/<mode>
  --analysis-mode=STR            gwas_aligned (default) | prospective (same as --layer)
  --incident-lag-days=N          Layer 2 members run with --incident-lag-days=N (sensitivity runs; default 0)
  --cohort= --ancestry= --prs-method=
  --run-01=auto|0|1              auto (default): run stage 01 for members whose RDS pair is missing
  --member-out-root=DIR          where such re-fits are written (default <out-dir>/members; members_progadj for
                                 --progression-score=adjusted on its own; auto uses one root for both passes); the original
                                 per-trajectory tree under --results-root is never written to
  --prs-template=PATH            (with --trajectories/--auto-trajectories) e.g. '/data/PRS/{ANC}/{NAME}.sscore'
                                 ({NAME}: T1, T2 or T1toT2 of the trajectory name)
  --pheno-template=PATH          (with --trajectories/--auto-trajectories) e.g. '/data/Pheno/{ANC}/{TRAJ}/{ANC}_pheno_{TRAJ}.txt'
  --stage01-args="..."           verbatim extra arguments for 00_run_pipeline_gbmi.sh member runs
                                 (time scale, --pop-file, --recruit-file, --covariates ...)
  --death-file= --death-id-col= --death-age-col= --min-events-death=N   DEATH competing cause (shared_t1; IID + age at
                                 death). Modelled only when >= N linked deaths (default 50), otherwise death = censoring
  --time-points=CSV --min-cell-count=N --min-events-per-cause=N --min-epv=N --rare-cause-action=reduced|merge|exclude
  --tie-rule=drop|priority --cause-priority=CSV --n-boot=N --seed=N --cens-model=km|cox
  --with-onset=0|1               shared_t1: also fit C5 = C4 + onset PRS (default 1)
  --min-events-per-cohort=N --prs-score-col=NAME --prs-signs=CSV        (shared_t2)
  --progression-score=auto|original|adjusted   auto (default): original, then adjusted when every member was fitted
                                 with --progression-adj-prs-file. adjusted alone needs that too; its outputs carry _progadj
  --make-plots=0|1 (1)  --publish-figures=0|1 (1; 0 keeps every figure private, as for strict-disclosure sites)
  --run-tests=0|1 (1)  --script-dir=DIR  --dry-run  -h|--help
  Member re-fits (--run-01=auto) are always checked through the main driver's --skip-existing fingerprint, so a
  re-fit made with other --stage01-args or older scripts is redone; --run-01=1 forces a full re-fit.
USAGE
}

for arg in "$@"; do
  case "$arg" in
    --design=*) DESIGN="${arg#*=}" ;;
    --hub=*) HUB="${arg#*=}" ;;
    --members-file=*) MEMBERS_FILE="${arg#*=}" ;;
    --trajectories=*) TRAJECTORIES="${arg#*=}" ;;
    --auto-trajectories) AUTO_TRAJ=1 ;;
    --results-root=*) RESULTS_ROOT="${arg#*=}" ;;
    --out-dir=*) OUT_DIR="${arg#*=}" ;;
    --analysis-mode=*) ANALYSIS_MODE="${arg#*=}" ;;
    --layer=*) LAYER="${arg#*=}" ;;
    --incident-lag-days=*) INCIDENT_LAG_ARG="${arg#*=}" ;;
    --cohort=*) COHORT="${arg#*=}" ;;
    --ancestry=*) ANCESTRY="${arg#*=}" ;;
    --prs-method=*) PRS_METHOD="${arg#*=}" ;;
    --run-01=*) RUN_01="${arg#*=}" ;;
    --member-out-root=*) MEMBER_ROOT="${arg#*=}" ;;
    --prs-template=*) PRS_TEMPLATE="${arg#*=}" ;;
    --pheno-template=*) PHENO_TEMPLATE="${arg#*=}" ;;
    --stage01-args=*) STAGE01_ARGS="${arg#*=}" ;;
    --death-file=*) DEATH_FILE="${arg#*=}" ;;
    --death-id-col=*) DEATH_ID_COL="${arg#*=}" ;;
    --death-age-col=*) DEATH_AGE_COL="${arg#*=}" ;;
    --min-events-death=*) MIN_EVENTS_DEATH="${arg#*=}" ;;
    --time-points=*) TIME_POINTS="${arg#*=}" ;;
    --min-cell-count=*) MIN_CELL_COUNT="${arg#*=}" ;;
    --min-events-per-cause=*) MIN_EVENTS_PER_CAUSE="${arg#*=}" ;;
    --min-epv=*) MIN_EPV="${arg#*=}" ;;
    --rare-cause-action=*) RARE_CAUSE_ACTION="${arg#*=}" ;;
    --tie-rule=*) TIE_RULE="${arg#*=}" ;;
    --cause-priority=*) CAUSE_PRIORITY="${arg#*=}" ;;
    --with-onset) WITH_ONSET=1 ;;
    --with-onset=*) WITH_ONSET="${arg#*=}" ;;
    --n-boot=*) N_BOOT="${arg#*=}" ;;
    --seed=*) SEED="${arg#*=}" ;;
    --cens-model=*) CENS_MODEL="${arg#*=}" ;;
    --min-events-per-cohort=*) MIN_EVENTS_PER_COHORT="${arg#*=}" ;;
    --prs-score-col=*) PRS_SCORE_COL="${arg#*=}" ;;
    --prs-signs=*) PRS_SIGNS="${arg#*=}" ;;
    --make-plots=*) MAKE_PLOTS="${arg#*=}" ;;
    --publish-figures=*) PUBLISH_FIGURES="${arg#*=}" ;;
    --progression-score=*) PROGRESSION_SCORE="${arg#*=}" ;;
    --run-tests=*) RUN_TESTS="${arg#*=}" ;;
    --script-dir=*) SCRIPT_DIR="${arg#*=}" ;;
    --dry-run) DRY_RUN=1 ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $arg (see --help)" ;;
  esac
done

[[ "$DESIGN" == "shared_t1" || "$DESIGN" == "shared_t2" ]] || die "--design must be shared_t1 or shared_t2"
[[ -n "$HUB" ]] || die "--hub is required"
[[ -n "$RESULTS_ROOT" ]] || die "--results-root is required"
case "$LAYER" in
  "") ;;
  1) ANALYSIS_MODE="gwas_aligned" ;;
  2) ANALYSIS_MODE="prospective" ;;
  *) die "--layer must be 1 (gwas_aligned) or 2 (prospective)" ;;
esac
[[ "$ANALYSIS_MODE" == "gwas_aligned" || "$ANALYSIS_MODE" == "prospective" ]] || die "--analysis-mode must be gwas_aligned or prospective"
[[ -d "$SCRIPT_DIR" ]] || die "--script-dir not found: $SCRIPT_DIR"
[[ "$PROGRESSION_SCORE" == "auto" || "$PROGRESSION_SCORE" == "original" || "$PROGRESSION_SCORE" == "adjusted" ]] || die "--progression-score must be auto, original or adjusted"
[[ "$RUN_01" == "auto" || "$RUN_01" == "0" || "$RUN_01" == "1" ]] || die "--run-01 must be auto, 0 or 1"
[[ "$WITH_ONSET" == "0" || "$WITH_ONSET" == "1" ]] || die "--with-onset must be 0 or 1"
if [[ "$DESIGN" == "shared_t1" && -n "$DEATH_FILE" ]]; then [[ -f "$DEATH_FILE" ]] || die "--death-file not found: $DEATH_FILE"; fi
if [[ "$RUN_01" == "1" && -z "$MEMBERS_FILE" && -z "$TRAJECTORIES" && "$AUTO_TRAJ" == "0" ]]; then
  die "--run-01=1 re-fits every member from its input files: give them in --members-file (or --trajectories with --prs-template/--pheno-template) together with --stage01-args"
fi
# Layer 2 with an incident lag: the main driver adds _incidentLag<N>d to every member prefix.
INCIDENT_LAG=""
if [[ "$ANALYSIS_MODE" == "prospective" ]]; then
  for a in $STAGE01_ARGS; do case "$a" in --incident-lag-days=*) INCIDENT_LAG="$(awk -v x="${a#*=}" 'BEGIN{print x+0}')" ;; esac; done
  if [[ -n "$INCIDENT_LAG_ARG" ]]; then
    [[ "$INCIDENT_LAG_ARG" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--incident-lag-days must be a non-negative number (got '$INCIDENT_LAG_ARG')"
    INCIDENT_LAG="$(awk -v x="$INCIDENT_LAG_ARG" 'BEGIN{print x+0}')"
    # Member re-fits use the same lag as the member runs looked for (the main driver's parsing is last-wins).
    STAGE01_ARGS="$STAGE01_ARGS --incident-lag-days=$INCIDENT_LAG"
  fi
  awk -v x="${INCIDENT_LAG:-0}" 'BEGIN{exit !(x>0)}' || INCIDENT_LAG=""
elif [[ -n "$INCIDENT_LAG_ARG" ]] && awk -v x="$INCIDENT_LAG_ARG" 'BEGIN{exit !(x+0>0)}'; then
  [[ -n "${SHARED_PASS_LABEL:-}" ]] || echo "  note: --incident-lag-days applies to Layer 2 only; ignored for Layer 1"
fi
MAIN_DRIVER="$SCRIPT_DIR/00_run_pipeline_gbmi.sh"
S07="$SCRIPT_DIR/07_shared_t1_competing.R"; S08="$SCRIPT_DIR/08_shared_t2_matrix.R"
for f in "$MAIN_DRIVER" "$S07" "$S08" "$SCRIPT_DIR/prs_shared_utils.R" "$SCRIPT_DIR/prs_risk_utils.R"; do
  [[ -f "$f" ]] || die "Missing pipeline file: $f"
done
export PRS_SCRIPT_DIR="$SCRIPT_DIR"

render() {   # render a template: {ANC} {TRAJ} {NAME}
  local t="$1" traj="$2" name="$3"
  t="${t//\{ANC\}/$ANCESTRY}"; t="${t//\{ANCESTRY\}/$ANCESTRY}"; t="${t//\{TRAJ\}/$traj}"; t="${t//\{NAME\}/$name}"
  echo "$t"
}
member_stem() { local t="$1"; local s="${COHORT}_${ANCESTRY}_${PRS_METHOD}_${t}"; [[ "$ANALYSIS_MODE" != "gwas_aligned" ]] && s="${s}_${ANALYSIS_MODE}"
  [[ -n "$INCIDENT_LAG" ]] && s="${s}_incidentLag${INCIDENT_LAG}d"; echo "$s"; }
member_dir() { echo "${RESULTS_ROOT}/$1/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}/intermediate"; }   # the member's §6.1/§6.2 run
split_traj() {   # sets T1 T2 (same rule as the main driver)
  local t="$1"
  if [[ "$t" == *_to_* ]]; then T1="${t%%_to_*}"; T2="${t##*_to_}"
  elif [[ "$t" == *to* ]]; then T1="${t%%to*}"; T2="${t##*to}"
  else die "Cannot split trajectory '$t' into T1/T2"; fi
}

# ---------------------------- member trajectories ------------------------------
# Parallel arrays, one entry per member (same order everywhere, including --trajectories passed to R):
#   TRAJS   standard trajectory id (T1toT2) -> hub check, cause / cohort labels
#   TRAITS  --trait used by the per-trajectory run (directory + file stem under --results-root); = TRAJS unless
#           the members file has a 'trait' column
#   ONSET_F PROG_F OUTC_F PHENO_F  input files (needed for re-fits; PROG_F always needed by shared_t2)
TRAJS=(); TRAITS=(); ONSET_F=(); PROG_F=(); OUTC_F=(); PHENO_F=(); ADJ_F=(); MEMBERS_SOURCE="list"
strip_cr() { printf '%s' "${1//$'\r'/}"; }
if [[ -n "$MEMBERS_FILE" ]]; then
  [[ -f "$MEMBERS_FILE" ]] || die "--members-file not found: $MEMBERS_FILE"
  [[ -z "$TRAJECTORIES" && "$AUTO_TRAJ" == "0" ]] || die "--members-file cannot be combined with --trajectories / --auto-trajectories"
  # Tabs are whitespace to `read`, so consecutive tabs (an empty field) would collapse and shift
  # every later column. Split on a non-whitespace separator (\x1f) instead.
  US=$'\x1f'
  IFS="$US" read -r -a HDR < <(head -1 "$MEMBERS_FILE" | tr '\t' "$US") || die "Cannot read header of $MEMBERS_FILE"
  col_index() { local i; for i in "${!HDR[@]}"; do [[ "$(strip_cr "${HDR[$i]}")" == "$1" ]] && { echo "$i"; return; }; done; echo -1; }
  CI_TRAJ=$(col_index trajectory); CI_TRAIT=$(col_index trait); CI_ON=$(col_index onset_prs)
  CI_PR=$(col_index progression_prs); CI_OU=$(col_index outcome_prs); CI_PH=$(col_index pheno); CI_ADJ=$(col_index progression_adj_prs)
  (( CI_TRAJ >= 0 )) || die "$MEMBERS_FILE: header must contain a 'trajectory' column (tab-separated)"
  field() { local i="$1"; if (( i >= 0 )); then printf '%s' "$(strip_cr "${ROW[$i]:-}")"; fi; return 0; }   # return 0: set -e
  while IFS="$US" read -r -a ROW || (( ${#ROW[@]} )); do
    (( ${#ROW[@]} )) || continue; [[ "${ROW[0]}" == \#* || -z "$(strip_cr "${ROW[0]}")" ]] && continue
    t="$(field "$CI_TRAJ")"; tr="$(field "$CI_TRAIT")"; [[ -n "$tr" ]] || tr="$t"
    TRAJS+=("$t"); TRAITS+=("$tr"); ONSET_F+=("$(field "$CI_ON")"); PROG_F+=("$(field "$CI_PR")")
    OUTC_F+=("$(field "$CI_OU")"); PHENO_F+=("$(field "$CI_PH")"); ADJ_F+=("$(field "$CI_ADJ")")
  done < <(tail -n +2 "$MEMBERS_FILE" | tr '\t' "$US")
  (( ${#TRAJS[@]} )) || die "$MEMBERS_FILE lists no members"
else
  if [[ "$AUTO_TRAJ" == "1" ]]; then
    [[ -n "$PRS_TEMPLATE" && "$PRS_TEMPLATE" == *"{NAME}"* ]] || die "--auto-trajectories needs --prs-template containing {NAME}"
    glob="$(render "$PRS_TEMPLATE" "" "__NAME__")"
    if [[ "$DESIGN" == "shared_t1" ]]; then glob="${glob//__NAME__/${HUB}to*}"; else glob="${glob//__NAME__/*to${HUB}}"; fi
    found=()
    # compgen -G expands the glob one path per line, so paths containing spaces survive
    while IFS= read -r f; do [[ -f "$f" ]] || continue
      b="$(basename "$f")"; suffix="${PRS_TEMPLATE##*\{NAME\}}"; b="${b%"$suffix"}"
      if [[ "$DESIGN" == "shared_t1" ]]; then [[ "$b" == "${HUB}to"* && "$b" != *_to_* ]] && found+=("$b")
      else [[ "$b" == *"to${HUB}" ]] && found+=("$b"); fi
    done < <(compgen -G "$glob" || true)
    (( ${#found[@]} )) || die "No member trajectory found with $glob"
    TRAJECTORIES="$(IFS=,; echo "${found[*]}")"
  fi
  if [[ -z "$TRAJECTORIES" ]]; then
    # Default: the members are the per-trajectory runs of this hub found under --results-root, i.e. every
    # <root>/<HUB>to<T2> (shared_t1) or <root>/<T1>to<HUB> (shared_t2) with this layer's stage-01 RDS pair.
    found=()
    for d in "$RESULTS_ROOT"/*/; do
      t="$(basename "$d")"
      if [[ "$t" == *_to_* ]]; then a="${t%%_to_*}"; b="${t##*_to_}"; elif [[ "$t" == *to* ]]; then a="${t%%to*}"; b="${t##*to}"; else continue; fi
      if [[ "$DESIGN" == "shared_t1" ]]; then [[ "$a" == "$HUB" ]] || continue; else [[ "$b" == "$HUB" ]] || continue; fi
      ms="$(member_stem "$t")"; md="$(member_dir "$t")"
      [[ -f "$md/${ms}_01_fit_models_fitted_models.rds" && -f "$md/${ms}_01_fit_models_data_processed.rds" ]] || continue
      for f in "${found[@]}"; do   # T2DtoCAD and T2D_to_CAD are the same trajectory
        if [[ "$f" == *_to_* ]]; then fa="${f%%_to_*}"; fb="${f##*_to_}"; else fa="${f%%to*}"; fb="${f##*to}"; fi
        [[ "$fa" == "$a" && "$fb" == "$b" ]] && die "Two runs of the same trajectory under $RESULTS_ROOT: $f and $t. Keep one, or list the members with --members-file."
      done
      if [[ -z "${SHARED_PASS_LABEL:-}" && -f "$SCRIPT_DIR/gbmi_trajectory_biobank_gwas_names.tsv" ]] \
         && ! awk -F'\t' -v t="${a}to${b}" 'NR>1 && $1==t {f=1} END{exit !f}' "$SCRIPT_DIR/gbmi_trajectory_biobank_gwas_names.tsv"; then
        echo "  ⚠ $t is not a trajectory id of gbmi_trajectory_biobank_gwas_names.tsv (a pilot or renamed run?); included as a member. Use --members-file to leave it out." >&2
      fi
      found+=("$t")
    done
    (( ${#found[@]} )) || die "No per-trajectory run of hub $HUB found under $RESULTS_ROOT for $ANALYSIS_MODE (looked for <root>/$([[ "$DESIGN" == "shared_t1" ]] && echo "${HUB}to*" || echo "*to${HUB}")/$ANCESTRY/$PRS_METHOD/$ANALYSIS_MODE/intermediate/). Run Sections 6.1/6.2 first, or list the members with --members-file."
    TRAJECTORIES="$(IFS=,; echo "${found[*]}")"
    MEMBERS_SOURCE="results_root"
  fi
  IFS=',' read -r -a TRAJS <<< "$TRAJECTORIES"
  for t in "${TRAJS[@]}"; do   # standard naming: files follow from the trajectory name via the templates
    TRAITS+=("$t")
    if [[ -n "$PRS_TEMPLATE" ]]; then split_traj "$t"
      ONSET_F+=("$(render "$PRS_TEMPLATE" "$t" "$T1")"); PROG_F+=("$(render "$PRS_TEMPLATE" "$t" "$t")"); OUTC_F+=("$(render "$PRS_TEMPLATE" "$t" "$T2")")
    else ONSET_F+=(""); PROG_F+=(""); OUTC_F+=(""); fi
    if [[ -n "$PHENO_TEMPLATE" ]]; then PHENO_F+=("$(render "$PHENO_TEMPLATE" "$t" "$t")"); else PHENO_F+=(""); fi
    ADJ_F+=("")
  done
fi
TRAJECTORIES="$(IFS=,; echo "${TRAJS[*]}")"
(( ${#TRAJS[@]} >= 2 )) || die "At least two member trajectories are required"
# hub check on the standard ids (the R stage repeats it); duplicates are an error
for i in "${!TRAJS[@]}"; do
  split_traj "${TRAJS[$i]}"
  if [[ "$DESIGN" == "shared_t1" && "$T1" != "$HUB" ]]; then echo "  ⚠ member ${TRAJS[$i]}: T1 '$T1' differs from --hub=$HUB" >&2; fi
  if [[ "$DESIGN" == "shared_t2" && "$T2" != "$HUB" ]]; then echo "  ⚠ member ${TRAJS[$i]}: T2 '$T2' differs from --hub=$HUB" >&2; fi
  for j in "${!TRAJS[@]}"; do (( j > i )) && [[ "${TRAJS[$j]}" == "${TRAJS[$i]}" ]] && die "Duplicate member trajectory: ${TRAJS[$i]}"; done
done

# Each member's own run records the PRS files it was fitted with (stage-01 model_metadata.rds) and
# whether it included the adjusted progression PRS. Fill in progression / adjusted files that the members
# file (or template) left empty, so shared_t2 needs no members file when the member runs exist.
HAS_ADJ=(); MD_OUT=""
MD_LIST=""; for i in "${!TRAJS[@]}"; do
  _md="$(member_dir "${TRAITS[$i]}")/$(member_stem "${TRAITS[$i]}")_01_fit_models_model_metadata.rds"
  if [[ ! -f "$_md" && "$RUN_01" == "0" ]]; then   # --run-01=0 uses an earlier re-fit as is: judge that one
    _od="${OUT_DIR:-${RESULTS_ROOT}/${DESIGN}/${HUB}/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}}"
    _mr="${_od}/members"; [[ "$PROGRESSION_SCORE" == "adjusted" && "${SHARED_AUTO_ADJ:-0}" != "1" ]] && _mr="${_mr}_progadj"
    _md="${MEMBER_ROOT:-$_mr}/${TRAITS[$i]}/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}/intermediate/$(member_stem "${TRAITS[$i]}")_01_fit_models_model_metadata.rds"
  fi
  MD_LIST="${MD_LIST}"$'\n'"$_md"; done
MD_OUT="$(MD_LIST="${MD_LIST#$'\n'}" Rscript --vanilla -e '
  f <- strsplit(Sys.getenv("MD_LIST"), "\n", fixed = TRUE)[[1]]
  for (i in seq_along(f)) { h <- "NA"; pf <- ""; af <- ""
    if (file.exists(f[i])) { m <- tryCatch(readRDS(f[i]), error = function(e) NULL); h <- "UNREADABLE"
      if (!is.null(m)) { h <- if (isTRUE(m$has_progression_adj)) "TRUE" else "FALSE"
        p <- if (is.null(m$options$prs_files)) character(0) else trimws(strsplit(as.character(m$options$prs_files), ",", fixed = TRUE)[[1]])
        if (length(p) >= 1L) pf <- p[1]; if (h == "TRUE" && length(p) >= 3L) af <- p[3] } }
    cat(i - 1L, h, pf, af, sep = "\t"); cat("\n") }')" || die "Could not read the members' stage-01 model_metadata.rds files (R failed)"
while IFS=$'\t' read -r idx hadj pf af; do
  [[ -n "$idx" ]] || continue
  HAS_ADJ[$idx]="$hadj"
  [[ -z "${PROG_F[$idx]}" && -n "$pf" ]] && PROG_F[$idx]="$pf"
  [[ -z "${ADJ_F[$idx]:-}" && -n "$af" ]] && ADJ_F[$idx]="$af"
done <<< "$MD_OUT"
if [[ "$DESIGN" == "shared_t2" && "$PROGRESSION_SCORE" != "auto" ]]; then   # cross scores are read from the raw progression files for every member
  for i in "${!TRAJS[@]}"; do
    if [[ "$PROGRESSION_SCORE" == "adjusted" ]]; then
      [[ -n "${ADJ_F[$i]:-}" ]] || die "shared_t2 with the adjusted progression PRS needs the adjusted .sscore of every member (recorded in the member's run, or the members-file column progression_adj_prs): missing for ${TRAJS[$i]}"
      [[ -f "${ADJ_F[$i]}" ]] || die "Adjusted progression PRS file for ${TRAJS[$i]} not found: ${ADJ_F[$i]} (moved since the member run, or a relative path from another directory? give it in the members-file column progression_adj_prs)"
    else
      [[ -n "${PROG_F[$i]}" ]] || die "shared_t2 needs the progression .sscore file of every member (recorded in the member's run, or the members-file column progression_prs): missing for ${TRAJS[$i]}"
      [[ -f "${PROG_F[$i]}" ]] || die "Progression PRS file for ${TRAJS[$i]} not found: ${PROG_F[$i]} (moved since the member run, or a relative path from another directory? give it in the members-file column progression_prs)"
    fi
  done
fi

if [[ -z "$OUT_DIR" ]]; then OUT_DIR="${RESULTS_ROOT}/${DESIGN}/${HUB}/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}"; fi
WORK_DIR="${OUT_DIR}/intermediate"; FINAL_DIR="${OUT_DIR}/final"
mkdir -p "$WORK_DIR" "$FINAL_DIR"
STEM="${COHORT}_${ANCESTRY}_${PRS_METHOD}_${DESIGN/shared_t/sharedT}_${HUB}"
[[ "$ANALYSIS_MODE" != "gwas_aligned" ]] && STEM="${STEM}_${ANALYSIS_MODE}"
[[ -n "$INCIDENT_LAG" ]] && STEM="${STEM}_incidentLag${INCIDENT_LAG}d"
[[ "$PROGRESSION_SCORE" == "adjusted" ]] && STEM="${STEM}_progadj"
STAGE_TAG=$([[ "$DESIGN" == "shared_t1" ]] && echo "07_shared_t1" || echo "08_shared_t2")
# Re-fits for the adjusted score include --progression-adj-prs-file (and so may drop people who
# lack it); keep them apart from the original-score re-fits so neither overwrites the other.
# Under --progression-score=auto with an adjusted pass (SHARED_AUTO_ADJ=1), both passes use the SAME
# re-fits, made with the adjusted score as the per-trajectory runs are, so the two passes describe one cohort.
if [[ -z "$MEMBER_ROOT" ]]; then
  MEMBER_ROOT="${OUT_DIR}/members"
  if [[ "$PROGRESSION_SCORE" == "adjusted" && "${SHARED_AUTO_ADJ:-0}" != "1" ]]; then MEMBER_ROOT="${MEMBER_ROOT}_progadj"; fi
fi
PREFIX="${STEM}_${STAGE_TAG}_"

# --progression-score=auto (default): run the design on the original progression PRS and, when every
# member was fitted with the collider-bias-adjusted progression PRS (or a member to be re-fitted has
# it listed in the members file), run it again on the adjusted score (outputs carry _progadj). Each
# pass is this driver with --progression-score=original / adjusted.
if [[ "$PROGRESSION_SCORE" == "auto" ]]; then
  ADJ_OK=1; ADJ_WHY=""
  for i in "${!TRAJS[@]}"; do
    h="${HAS_ADJ[$i]:-NA}"; [[ "$RUN_01" == "1" ]] && h="NA"   # --run-01=1 re-fits every member from its files
    case "$h" in
      TRUE) ;;
      FALSE) ADJ_OK=0; ADJ_WHY="${ADJ_WHY} ${TRAJS[$i]} (fitted without it)" ;;
      UNREADABLE) die "model_metadata.rds of ${TRAJS[$i]} cannot be read; rerun that trajectory (§6.1/§6.2)" ;;
      *) [[ -n "${ADJ_F[$i]:-}" ]] || { ADJ_OK=0; ADJ_WHY="${ADJ_WHY} ${TRAJS[$i]} ($([[ "$RUN_01" == "1" ]] && echo "re-fitted" || echo "no stage-01 model_metadata.rds"), no progression_adj_prs)"; } ;;
    esac
    # shared_t2 reads every adjusted score itself: check it now, not after the original pass.
    if [[ "$ADJ_OK" == "1" && "$DESIGN" == "shared_t2" && ! -f "${PROG_F[$i]:-}" ]]; then
      die "Progression PRS of ${TRAJS[$i]} not found: '${PROG_F[$i]:-}' (moved since the member run?). Give it in a members file (column progression_prs)."
    fi
    if [[ "$ADJ_OK" == "1" && "$DESIGN" == "shared_t2" && ! -f "${ADJ_F[$i]:-}" ]]; then
      die "Adjusted progression PRS of ${TRAJS[$i]} not found: '${ADJ_F[$i]:-}' (moved since the member run, or a relative path from another directory?). Give it in a members file (column progression_adj_prs)."
    fi
  done
  info "Shared-design run  (v$SHARED_VERSION): $DESIGN / $HUB / $ANALYSIS_MODE"
  echo "  members           : ${TRAJS[*]}$([[ "$MEMBERS_SOURCE" == "results_root" ]] && echo "   (found under --results-root)")"
  if [[ "$ADJ_OK" == "1" ]]; then echo "  progression scores: original, then collider-bias-adjusted (every member has it)"
  else echo "  progression scores: original only (no adjusted progression PRS for:${ADJ_WHY})"; fi
  ADJ_PREFIX="${STEM}_progadj_${STAGE_TAG}_"
  # final/ must describe the current member runs: drop adjusted-score outputs of an earlier run first
  # (the adjusted pass, if any, writes them again).
  if [[ "$DRY_RUN" != "1" ]]; then
    shopt -s nullglob; _old=("$FINAL_DIR/${ADJ_PREFIX}"*); shopt -u nullglob
    if (( ${#_old[@]} )); then rm -f "${_old[@]}"; [[ "$ADJ_OK" == "1" ]] || echo "  removed ${#_old[@]} adjusted-score file(s) of an earlier run from final/"; fi
  fi
  export SHARED_AUTO_ADJ="$ADJ_OK"
  SHARED_PASS_LABEL="original score" bash "${BASH_SOURCE[0]}" "$@" --progression-score=original \
    || die "Pass with the original progression PRS failed"
  SHARED_UNIT_TESTS_PASSED="$(awk -F, '$1=="unit_tests_passed"{print $2}' "$WORK_DIR/${PREFIX}session_manifest.csv" 2>/dev/null)"
  export SHARED_UNIT_TESTS_PASSED
  if [[ "$ADJ_OK" == "1" ]]; then
    # (With --run-01=1 the adjusted pass re-fits the members again: slower, but both passes then
    # certainly use the same fresh fits rather than the per-trajectory runs.)
    SHARED_PASS_LABEL="adjusted score" bash "${BASH_SOURCE[0]}" "$@" --progression-score=adjusted --run-tests=0 \
      || die "Pass with the adjusted progression PRS failed"
  fi
  [[ "$DRY_RUN" == "1" ]] && exit 0
  info "Summary"
  rc=yes
  for pf in "$PREFIX" $([[ "$ADJ_OK" == "1" ]] && echo "$ADJ_PREFIX"); do
    rs="$FINAL_DIR/${pf}run_status.csv"
    v="$(RS="$rs" Rscript -e 'd <- read.csv(Sys.getenv("RS")); cat(if (isTRUE(as.logical(d$run_complete[1]))) "yes" else "NO")' 2>/dev/null || echo NO)"
    echo "  ${pf}: run_complete=$v"; [[ "$v" == "yes" ]] || rc=NO
  done
  echo "  RUN COMPLETE: $rc"
  exit 0
fi

info "Shared-design run  (v$SHARED_VERSION)"
echo "  design        : $DESIGN   hub: $HUB   mode: $ANALYSIS_MODE"
echo "  members       : ${TRAJS[*]}"
echo "  results root  : $RESULTS_ROOT"
echo "  output        : $OUT_DIR"
echo "  prefix        : $PREFIX"

# ------------------------------ unit tests -------------------------------------
UNIT_TESTS_PASSED="${SHARED_UNIT_TESTS_PASSED:-not_run}"   # the adjusted auto pass inherits the original pass's result
if [[ "$RUN_TESTS" == "1" && "$DRY_RUN" == "0" ]]; then
  info "Helper unit tests"
  if Rscript "$SCRIPT_DIR/test_prs_risk_utils.R" > "$WORK_DIR/${PREFIX}unit_tests.log" 2>&1 \
     && Rscript -e 'source(file.path(Sys.getenv("PRS_SCRIPT_DIR"), "prs_shared_utils.R")); invisible(parse_trajectory_name("AtoB"))' >> "$WORK_DIR/${PREFIX}unit_tests.log" 2>&1; then
    UNIT_TESTS_PASSED="TRUE"; echo "  ✓ passed"
  else UNIT_TESTS_PASSED="FALSE"; tail -20 "$WORK_DIR/${PREFIX}unit_tests.log"; die "Helper unit tests failed (set --run-tests=0 to skip)"; fi
fi

# ------------------------- member stage-01 outputs -----------------------------
info "Member stage-01 outputs"
FM_LIST=""; DP_LIST=""; PROG_LIST=""; MISSING=()
# A member's stage-01 pair is looked for (1) in the per-trajectory run made in Section 6.1 / 6.2 of the guide,
# i.e. <results-root>/<trait>/<ancestry>/<prs-method>/<gwas_aligned|prospective>/intermediate/, and (2) in
# --member-out-root (earlier re-fits). If neither exists (e.g. the site deleted intermediate/ and kept only
# final/, which cannot be used because the shared designs need the fitted models and processed data), stage 01
# is re-run INTO --member-out-root from the member's input files. The original tree is never written to:
# re-running the main driver there with --run-02..06=0 would clear the site's published stage-02..06 final/ tables.
for i in "${!TRAJS[@]}"; do
  t="${TRAJS[$i]}"; tr="${TRAITS[$i]}"; ms="$(member_stem "$tr")"
  mdir_orig="$(member_dir "$tr")"
  mdir_refit="${MEMBER_ROOT}/${tr}/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}/intermediate"
  fm=""; dp=""
  # (1) the site's own per-trajectory run is used as is (it is never re-run from here);
  # (2) an earlier re-fit under --member-out-root is NOT trusted blindly: with --run-01=auto it goes
  #     back through the main driver, whose --skip-existing fingerprint skips it in seconds when the
  #     inputs, scripts and --stage01-args are unchanged, and re-fits it otherwise.
  f1="${mdir_orig}/${ms}_01_fit_models_fitted_models.rds"; f2="${mdir_orig}/${ms}_01_fit_models_data_processed.rds"
  if [[ -f "$f1" && -f "$f2" && "$RUN_01" != "1" ]]; then fm="$f1"; dp="$f2"; fi
  r1="${mdir_refit}/${ms}_01_fit_models_fitted_models.rds"; r2="${mdir_refit}/${ms}_01_fit_models_data_processed.rds"
  if [[ -n "$fm" ]]; then echo "  ✓ $t  (found: per-trajectory run, $mdir_orig)"
  elif [[ "$RUN_01" == "0" && -f "$r1" && -f "$r2" ]]; then fm="$r1"; dp="$r2"; echo "  ✓ $t  (earlier re-fit, $mdir_refit; --run-01=0: used as is)"
  else
    [[ "$RUN_01" == "0" ]] && die "Stage-01 outputs missing for $t (looked in $mdir_orig and $mdir_refit); run stage 01 first or use --run-01=auto"
    if [[ -f "$r1" && -f "$r2" && "$RUN_01" == "auto" ]]; then echo "  ↻ $t  earlier re-fit in $mdir_refit: re-checked against the current inputs and --stage01-args"
    else echo "  ✗ $t  stage-01 RDS pair not found in $mdir_orig$([[ "$RUN_01" == "1" ]] && echo " (or --run-01=1)")"; fi
    MISSING+=("$i"); fm="$r1"; dp="$r2"
  fi
  FM_LIST="${FM_LIST},${fm}"; DP_LIST="${DP_LIST},${dp}"
  if [[ "$PROGRESSION_SCORE" == "adjusted" ]]; then PROG_LIST="${PROG_LIST},${ADJ_F[$i]:-}"; else PROG_LIST="${PROG_LIST},${PROG_F[$i]}"; fi
done
FM_LIST="${FM_LIST#,}"; DP_LIST="${DP_LIST#,}"; PROG_LIST="${PROG_LIST#,}"
REFITTED=(); REUSED=()
if (( ${#MISSING[@]} )); then
  for i in "${MISSING[@]}"; do
    t="${TRAJS[$i]}"; tr="${TRAITS[$i]}"
    onset="${ONSET_F[$i]}"; prog="${PROG_F[$i]}"; outc="${OUTC_F[$i]}"; pheno="${PHENO_F[$i]}"; adj="${ADJ_F[$i]:-}"
    [[ -n "$onset" && -n "$prog" && -n "$outc" && -n "$pheno" ]] || die "Member $t needs stage 01 but its input files are not known: give onset_prs, progression_prs, outcome_prs and pheno in --members-file (or --prs-template / --pheno-template)"
    for f in "$onset" "$prog" "$outc" "$pheno" ${adj:+"$adj"}; do [[ -f "$f" ]] || die "Input for $t not found: $f"; done
    [[ "$PROGRESSION_SCORE" == "adjusted" && -z "$adj" ]] && die "Member $t needs a re-fit with the adjusted progression PRS: give its file in the members-file column progression_adj_prs"
    # Only an adjusted-score design re-fits with the adjusted PRS: with the original score it would
    # silently drop people who lack the adjusted score from the original-score cohort.
    ADJ_ARGS=(); [[ -n "$adj" && ( "$PROGRESSION_SCORE" == "adjusted" || "${SHARED_AUTO_ADJ:-0}" == "1" ) ]] && ADJ_ARGS=(--progression-adj-prs-file="$adj")
    SKIP_ARG="--skip-existing=1"; [[ "$RUN_01" == "1" ]] && SKIP_ARG="--skip-existing=0"
    mout="${MEMBER_ROOT}/${tr}/${ANCESTRY}/${PRS_METHOD}/${ANALYSIS_MODE}"
    if [[ -f "${mout}/intermediate/$(member_stem "$tr")_01_fit_models_fitted_models.rds" && "$RUN_01" == "auto" ]]; then
      echo "  ▸ re-checking stage 01 for $t -> $mout  (earlier re-fit; redone only if inputs/settings changed)"
    else
      echo "  ▸ re-fitting stage 01 for $t -> $mout  (original tree untouched)"
    fi
    echo "      onset=$onset"; echo "      progression=$prog"; echo "      outcome=$outc"; echo "      pheno=$pheno"
    [[ -n "$adj" ]] && echo "      progression_adj=$adj"
    if [[ "$DRY_RUN" == "1" ]]; then echo "    (dry run)"; REFITTED+=("$t"); continue; fi
    split_traj "$t"
    # shellcheck disable=SC2086
    bash "$MAIN_DRIVER" --trait="$tr" --onset-name="$T1" --outcome-name="$T2" --out-dir="$mout" --script-dir="$SCRIPT_DIR" \
      --onset-prs-file="$onset" --progression-prs-file="$prog" --outcome-prs-file="$outc" --pheno-file="$pheno" \
      ${ADJ_ARGS[@]+"${ADJ_ARGS[@]}"} "$SKIP_ARG" \
      --cohort="$COHORT" --ancestry="$ANCESTRY" --prs-method="$PRS_METHOD" --analysis-mode="$ANALYSIS_MODE" \
      --prs-score-col="$PRS_SCORE_COL" --lag-days=0 --min-cell-count="$MIN_CELL_COUNT" \
      --run-02=0 --run-03=0 --run-04=0 --run-05=0 --run-06=0 --run-tests=0 $STAGE01_ARGS \
      > "${WORK_DIR}/${PREFIX}member_${t}_stage01.log" 2>&1 \
      || { tail -30 "${WORK_DIR}/${PREFIX}member_${t}_stage01.log"; die "Stage 01 failed for member $t (log: ${WORK_DIR}/${PREFIX}member_${t}_stage01.log)"; }
    grep -q "RUN COMPLETE: yes" "${WORK_DIR}/${PREFIX}member_${t}_stage01.log" || echo "    ⚠ member run did not report RUN COMPLETE: yes"
    if grep -q "↷ stage 01:" "${WORK_DIR}/${PREFIX}member_${t}_stage01.log"; then REUSED+=("$t"); echo "    ✓ unchanged since the earlier re-fit (reused)"
    else REFITTED+=("$t"); fi
  done
fi
[[ "$DRY_RUN" == "1" ]] && { info "Dry run finished"; exit 0; }

# --------------------------------- run stage -----------------------------------
run_stage() {
  local name="$1"; shift; local script="$1"; shift
  info "Running $name"
  if ! Rscript "$script" "$@"; then
    local log; log="$(ls -t "$WORK_DIR"/*log.txt 2>/dev/null | head -1)"
    [[ -n "$log" ]] && { echo "----- last 40 lines of $(basename "$log") -----"; tail -40 "$log"; }
    die "$name failed"
  fi
}
# Outputs of an earlier run with this prefix must not be republished: stages 07/08 write some files only
# under conditions (tie pairs, death linkage, per-cause figures). Logs are kept.
shopt -s nullglob
for f in "$WORK_DIR/${PREFIX}"*; do case "$f" in *.log|*log.txt) ;; *) rm -f "$f" ;; esac; done
shopt -u nullglob
COMMON=(--hub="$HUB" --trajectories="$TRAJECTORIES" --fitted_models="$FM_LIST" --data_processed="$DP_LIST"
        --cohort="$COHORT" --ancestry="$ANCESTRY" --prs_method="$PRS_METHOD" --prefix="$STEM"
        --outdir="$WORK_DIR" --min_cell_count="$MIN_CELL_COUNT" --seed="$SEED" --progression_score="$PROGRESSION_SCORE")
[[ "$MAKE_PLOTS" == "1" ]] && COMMON+=(--make_plots)
if [[ "$DESIGN" == "shared_t1" ]]; then
  ARGS=("${COMMON[@]}" --min_events_per_cause="$MIN_EVENTS_PER_CAUSE" --min_epv="$MIN_EPV" --rare_cause_action="$RARE_CAUSE_ACTION"
        --tie_rule="$TIE_RULE" --n_boot="$N_BOOT" --cens_model="$CENS_MODEL")
  [[ -n "$TIME_POINTS" ]] && ARGS+=(--time_points="$TIME_POINTS")
  [[ -n "$CAUSE_PRIORITY" ]] && ARGS+=(--cause_priority="$CAUSE_PRIORITY")
  [[ "$WITH_ONSET" == "1" ]] && ARGS+=(--with_onset)
  [[ -n "$DEATH_FILE" ]] || echo "  ⚠ no --death-file: death stays censoring (death_modelled = FALSE); only if the coordinating team agreed"
  [[ -n "$DEATH_FILE" ]] && ARGS+=(--death_file="$DEATH_FILE" --death_id_col="$DEATH_ID_COL" --death_age_col="$DEATH_AGE_COL" --min_events_death="$MIN_EVENTS_DEATH")
  run_stage "07_shared_t1_competing" "$S07" "${ARGS[@]}"
else
  ARGS=("${COMMON[@]}" --progression_prs_files="$PROG_LIST" --prs_score_col="$PRS_SCORE_COL" --min_events_per_cohort="$MIN_EVENTS_PER_COHORT")
  # Auto mode with both passes: each pass also drops people lacking the OTHER progression score, so
  # the original and adjusted tables describe the same people (no small N difference between them).
  if [[ "${SHARED_AUTO_ADJ:-0}" == "1" ]]; then
    OTHER=""; for i in "${!TRAJS[@]}"; do
      if [[ "$PROGRESSION_SCORE" == "adjusted" ]]; then OTHER="${OTHER},${PROG_F[$i]}"; else OTHER="${OTHER},${ADJ_F[$i]:-}"; fi; done
    ARGS+=(--also_require_prs_files="${OTHER#,}")
  fi
  [[ -n "$PRS_SIGNS" ]] && ARGS+=(--prs_signs="$PRS_SIGNS")
  run_stage "08_shared_t2_matrix" "$S08" "${ARGS[@]}"
fi

# ---------------------------------- manifest -----------------------------------
info "Session manifest"
sha() { if command -v shasum >/dev/null 2>&1; then shasum -a 256 "$1" | cut -d' ' -f1; elif command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else echo unavailable; fi; }
MANIFEST="${WORK_DIR}/${PREFIX}session_manifest.csv"
{
  echo "component,value"
  echo "shared_designs_version,$SHARED_VERSION"
  echo "design,$DESIGN"; echo "hub,$HUB"; echo "members,\"$TRAJECTORIES\""; echo "analysis_mode,$ANALYSIS_MODE"
  echo "cohort,$COHORT"; echo "ancestry,$ANCESTRY"; echo "prs_method,$PRS_METHOD"
  echo "min_cell_count,$MIN_CELL_COUNT"; echo "min_events_per_cause,$MIN_EVENTS_PER_CAUSE"; echo "min_epv,$MIN_EPV"; echo "rare_cause_action,$RARE_CAUSE_ACTION"
  echo "tie_rule,$TIE_RULE"; echo "with_onset,$WITH_ONSET"; echo "n_boot,$N_BOOT"; echo "seed,$SEED"; echo "cens_model,$CENS_MODEL"
  echo "death_file_provided,$([[ "$DESIGN" != "shared_t1" ]] && echo "not_used" || { [[ -n "$DEATH_FILE" ]] && echo yes || echo no; })"
  echo "progression_score,$PROGRESSION_SCORE"; echo "publish_figures,$PUBLISH_FIGURES"; echo "incident_lag_days,${INCIDENT_LAG:-0}"
  # Published: local paths are reduced to file names (the checksums below identify the files).
  echo "stage01_args,\"$(sed -E 's#=[^ ]*/([^/ ]+)#=\1#g' <<< "$STAGE01_ARGS")\""
  echo "members_source,$([[ -n "$MEMBERS_FILE" ]] && echo members_file || echo "$MEMBERS_SOURCE")"
  echo "members_file,$([[ -n "$MEMBERS_FILE" ]] && basename "$MEMBERS_FILE")"; echo "member_traits,\"$(IFS=,; echo "${TRAITS[*]}")\""
  echo "members_refitted,\"${REFITTED[*]:-}\""; echo "members_refit_reused,\"${REUSED[*]:-}\""
  echo "unit_tests_passed,$UNIT_TESTS_PASSED"
  Rscript -e 'for (p in c("R","survival","riskRegression","prodlim","data.table","ggplot2","optparse")) cat(sprintf("version:%s,%s\n", p, if (p=="R") paste(R.version$major, R.version$minor, sep=".") else as.character(packageVersion(p))))' 2>/dev/null
  for f in 00_run_shared_designs.sh 07_shared_t1_competing.R 08_shared_t2_matrix.R prs_shared_utils.R prs_risk_utils.R 00_run_pipeline_gbmi.sh 01_fit_models.R; do
    echo "sha256:script:$f,$(sha "$SCRIPT_DIR/$f")"
  done
  IFS=',' read -r -a fms <<< "$FM_LIST"; for f in "${fms[@]}"; do echo "sha256:member:$(basename "$f"),$(sha "$f")"; done
  [[ "$DESIGN" == "shared_t1" && -n "$DEATH_FILE" ]] && echo "sha256:death_file,$(sha "$DEATH_FILE")"
  [[ -n "$MEMBERS_FILE" ]] && echo "sha256:members_file,$(sha "$MEMBERS_FILE")"
  if [[ "$DESIGN" == "shared_t2" ]]; then IFS=',' read -r -a pfs <<< "$PROG_LIST"; for f in "${pfs[@]}"; do echo "sha256:progression_prs:$(basename "$f"),$(sha "$f")"; done; fi
} > "$MANIFEST"
echo "  ✓ $(basename "$MANIFEST")"

# ---------------------------------- publish ------------------------------------
info "Publishing shareable summaries to: $FINAL_DIR"
shopt -s nullglob
stale=("$FINAL_DIR/${PREFIX}"*); (( ${#stale[@]} )) && rm -f "${stale[@]}"
is_publishable() {
  case "$1" in *.rds|*log.txt|*.log) return 1 ;; esac
  if [[ "$PUBLISH_FIGURES" == "0" ]]; then case "$1" in *.png|*.pdf) return 1 ;; esac; fi
  case "$1" in
    # shared_t1 (07)
    *cohort_summary.csv|*first_event_distribution.csv|*attrition.csv|*consistency_checks.csv|*horizon_audit.csv) return 0 ;;
    *cause_models.csv|*cause_lrt.csv|*all_coefficients.csv|*matched_vs_cross_matrix.csv|*matched_vs_cross_classification.csv) return 0 ;;
    *prs_correlation.csv|*prs_vif.csv|*rr_auc_by_time.csv|*rr_auc_contrasts.csv|*rr_brier_curve.csv|*rr_brier_contrasts.csv) return 0 ;;
    *rr_iauc_by_time.csv|*rr_ibs_by_time.csv|*calibration_by_cause.csv|*calibration_metrics_by_cause.csv|*cif_aalen_johansen.csv) return 0 ;;
    *top1_accuracy.csv|*top1_confusion.csv|*relative_probability_profiles.csv|*relative_probability_by_decile.csv) return 0 ;;
    *stage01_crosscheck.csv|*run_status.csv|*tie_pairs.csv|*death_linkage.csv|*timing_qc.csv|*session_manifest.csv) return 0 ;;
    # shared_t2 (08)
    *prs_consistency.csv|*models.csv|*lrt.csv|*heterogeneity.csv) return 0 ;;
    # figures by name
    *shared_t1_*.png|*shared_t1_*.pdf|*shared_t2_*.png|*shared_t2_*.pdf) return 0 ;;
  esac
  return 1
}
published=0; withheld=()
for f in "$WORK_DIR"/${PREFIX}*; do
  [[ -f "$f" ]] || continue; base="$(basename "$f")"
  if is_publishable "$base"; then
    case "$base" in
      *horizon_audit.csv)
        PRS_IN="$f" PRS_OUT="$FINAL_DIR/$base" Rscript -e 'suppressPackageStartupMessages(library(data.table)); d <- fread(Sys.getenv("PRS_IN")); drop <- intersect(c("n_events_by_t","n_at_risk"), names(d)); if (length(drop)) d[, (drop) := NULL]; fwrite(d, Sys.getenv("PRS_OUT"))' && published=$((published+1)) ;;
      *attrition.csv)
        PRS_IN="$f" PRS_OUT="$FINAL_DIR/$base" MIN_CELL_COUNT="$MIN_CELL_COUNT" Rscript -e 'suppressPackageStartupMessages(library(data.table)); d <- fread(Sys.getenv("PRS_IN")); thr <- as.integer(Sys.getenv("MIN_CELL_COUNT")); n <- nrow(d); if (n >= 3L) { small <- FALSE; for (col in intersect(c("N_remaining","events_remaining"), names(d))) { v <- suppressWarnings(as.numeric(d[[col]])); rem <- -diff(v); if (any(is.finite(rem) & rem > 0 & rem < thr)) small <- TRUE }; if (small) for (col in intersect(c("N_remaining","events_remaining"), names(d))) d[2:(n-1L), (col) := NA_integer_] }; fwrite(d, Sys.getenv("PRS_OUT"))' && published=$((published+1)) ;;
      *) if [[ "$base" == *.csv && ! -s "$f" ]]; then   # every row suppressed: explicit placeholder, not an empty file
           printf 'minimum_cell_count_pass,suppression_reason\nFALSE,all_rows_suppressed\n' > "$FINAL_DIR/$base" && published=$((published+1))
         else cp -f "$f" "$FINAL_DIR/" && published=$((published+1)); fi ;;
    esac
  else
    case "$base" in *.rds|*log.txt|*.log) ;; *.png|*.pdf) [[ "$PUBLISH_FIGURES" == "0" ]] || withheld+=("$base") ;; *) withheld+=("$base") ;; esac
  fi
done
shopt -u nullglob
echo "  Published $published shareable file(s). Individual-level files remain in $WORK_DIR"
if (( ${#withheld[@]} )); then echo "  ⚠ ${#withheld[@]} file(s) matched no allowlist entry and were NOT published:"; printf '      %s\n' "${withheld[@]}"; fi

RS="${FINAL_DIR}/${PREFIX}run_status.csv"
if [[ -f "$RS" ]]; then
  rc="$(RS="$RS" Rscript -e 'd <- read.csv(Sys.getenv("RS")); cat(if (isTRUE(as.logical(d$run_complete[1]))) "yes" else "NO")' 2>/dev/null || echo NO)"
  if [[ -n "${SHARED_PASS_LABEL:-}" ]]; then echo "  Pass complete ($SHARED_PASS_LABEL): ${rc:-NO}"; else echo "  RUN COMPLETE: ${rc:-NO}"; fi
else
  if [[ -n "${SHARED_PASS_LABEL:-}" ]]; then echo "  Pass complete ($SHARED_PASS_LABEL): NO (run_status.csv missing)"; else echo "  RUN COMPLETE: NO (run_status.csv missing)"; fi
fi
info "Shared-design run finished: $PREFIX"
