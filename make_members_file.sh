#!/usr/bin/env bash
# ==============================================================================
# make_members_file.sh - draft the members file for 00_run_shared_designs.sh
# ==============================================================================
# Lists the member trajectories of one hub from the GBMI trajectory table
# (gbmi_trajectory_biobank_gwas_names.tsv) and fills in the input-file paths of
# your biobank. Column 'trajectory' is the standard GBMI id (trajectory_id), the
# same name used as TRAIT in the per-trajectory runs; the file paths use either
#   --naming=standard   <T1>.sscore, <T1toT2>.sscore, <T2>.sscore   (Section 4.1 names)
#   --naming=local      your biobank's local GWAS terms from the table
#                       (<BIOBANK>_T1_local_GWAS_term etc.; first spelling if several)
# The output is a DRAFT: check every path (a summary of existing files is printed)
# and edit the file by hand where your PRS / phenotype names differ.
#
# Usage:
#   bash make_members_file.sh --design=shared_t1 --hub=T2D --biobank=MGBB \
#     --prs-template='/path/to/prs/{NAME}.sscore' \
#     --pheno-template='/path/to/pheno/{TRAJ}/pheno_{TRAJ}.txt' \
#     [--naming=standard|local] [--table=gbmi_trajectory_biobank_gwas_names.tsv] \
#     [--ancestry=EUR] [--out=members_T2D.tsv] [--adj-prs-template='/path/{TRAJ}_adj.sscore']
#
# --adj-prs-template adds the column progression_adj_prs (the member's collider-bias-adjusted
# progression PRS; {TRAJ} = trajectory id, {NAME} = its progression PRS name). It is needed only for a
# member that has to be re-fitted (members with a per-trajectory run record their files themselves).
# --biobank must match a column prefix of the table exactly (AOU, BBJ, MGBB, UKBB, ...).
# ==============================================================================
set -eo pipefail
die() { echo "ERROR: $*" >&2; exit 1; }
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DESIGN=""; HUB=""; BIOBANK=""; PRS_TEMPLATE=""; PHENO_TEMPLATE=""; NAMING="standard"; ADJ_TEMPLATE=""
TABLE="$SCRIPT_DIR/gbmi_trajectory_biobank_gwas_names.tsv"; OUT=""; ANCESTRY=""
for arg in "$@"; do
  case "$arg" in
    --design=*) DESIGN="${arg#*=}" ;;
    --hub=*) HUB="${arg#*=}" ;;
    --biobank=*) BIOBANK="${arg#*=}" ;;
    --prs-template=*) PRS_TEMPLATE="${arg#*=}" ;;
    --pheno-template=*) PHENO_TEMPLATE="${arg#*=}" ;;
    --naming=*) NAMING="${arg#*=}" ;;
    --table=*) TABLE="${arg#*=}" ;;
    --ancestry=*) ANCESTRY="${arg#*=}" ;;
    --out=*) OUT="${arg#*=}" ;;
    --adj-prs-template=*) ADJ_TEMPLATE="${arg#*=}" ;;
    -h|--help) awk 'NR > 1 && !/^#/ { exit } NR > 1 { sub(/^# ?/, ""); print }' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) die "Unknown argument: $arg" ;;
  esac
done
[[ "$DESIGN" == "shared_t1" || "$DESIGN" == "shared_t2" ]] || die "--design must be shared_t1 or shared_t2"
[[ -n "$HUB" ]] || die "--hub is required"
[[ -n "$PRS_TEMPLATE" && "$PRS_TEMPLATE" == *"{NAME}"* ]] || die "--prs-template must contain {NAME}"
[[ -n "$PHENO_TEMPLATE" && "$PHENO_TEMPLATE" == *"{TRAJ}"* ]] || die "--pheno-template must contain {TRAJ}"
[[ "$NAMING" == "standard" || "$NAMING" == "local" ]] || die "--naming must be standard or local"
[[ "$NAMING" == "local" && -z "$BIOBANK" ]] && die "--naming=local needs --biobank (column prefix in the table, e.g. MGBB, FinnGen, AOU)"
[[ -f "$TABLE" ]] || die "trajectory table not found: $TABLE"
[[ -n "$OUT" ]] || OUT="members_${DESIGN}_${HUB}.tsv"

render() { local t="$1" traj="$2" name="$3"
  t="${t//\{ANC\}/$ANCESTRY}"; t="${t//\{ANCESTRY\}/$ANCESTRY}"; t="${t//\{TRAJ\}/$traj}"; t="${t//\{NAME\}/$name}"; printf '%s' "$t"; }

# A misspelled --biobank would make awk read column "" (= the whole line) as the file name.
if [[ "$NAMING" == "local" ]]; then
  hdr="$(head -1 "$TABLE" | tr -d '\r')"
  [[ $'\t'"$hdr"$'\t' == *$'\t'"${BIOBANK}_T1_local_GWAS_term"$'\t'* ]] || \
    die "--biobank=$BIOBANK: column ${BIOBANK}_T1_local_GWAS_term not in $TABLE. Biobanks in the table: $(tr '\t' '\n' <<< "$hdr" | sed -n 's/_T1_local_GWAS_term$//p' | tr '\n' ' ')"
fi
rows="$(awk -F'\t' -v design="$DESIGN" -v hub="$HUB" -v bb="$BIOBANK" -v naming="$NAMING" '
  NR == 1 { for (i = 1; i <= NF; i++) { gsub(/\r/, "", $i); c[$i] = i }; next }
  { t1 = $(c["T1_standard_name"]); t2 = $(c["T2_standard_name"]); id = $(c["trajectory_id"])
    if ((design == "shared_t1" && t1 != hub) || (design == "shared_t2" && t2 != hub)) next
    if (naming == "standard") { o = t1; p = id; u = t2 }
    else {
      o = $(c[bb "_T1_local_GWAS_term"]); p = $(c[bb "_T1toT2_local_GWAS_term"]); u = $(c[bb "_T2_local_GWAS_term"])
      if (o == "" || p == "" || u == "") { printf "SKIP\t%s\tno %s local term in the table\n", id, bb; next }
      sub(/;.*$/, "", o); sub(/;.*$/, "", p); sub(/;.*$/, "", u); gsub(/^ +| +$/, "", o); gsub(/^ +| +$/, "", p); gsub(/^ +| +$/, "", u)
    }
    printf "ROW\t%s\t%s\t%s\t%s\n", id, o, p, u }' "$TABLE")"
[[ -n "$rows" ]] || die "No trajectory with $([[ "$DESIGN" == "shared_t1" ]] && echo T1 || echo T2)=$HUB in $TABLE"

n=0; exist=0; total=0
{
  if [[ -n "$ADJ_TEMPLATE" ]]; then printf 'trajectory\tonset_prs\tprogression_prs\toutcome_prs\tpheno\tprogression_adj_prs\n'
  else printf 'trajectory\tonset_prs\tprogression_prs\toutcome_prs\tpheno\n'; fi
  while IFS=$'\t' read -r kind id o p u; do
    if [[ "$kind" == "SKIP" ]]; then echo "  skipped $id: $o" >&2; continue; fi
    on="$(render "$PRS_TEMPLATE" "$id" "$o")"; pr="$(render "$PRS_TEMPLATE" "$id" "$p")"; ou="$(render "$PRS_TEMPLATE" "$id" "$u")"
    ph="$(render "$PHENO_TEMPLATE" "$id" "$id")"
    ad=""; [[ -n "$ADJ_TEMPLATE" ]] && ad="$(render "$ADJ_TEMPLATE" "$id" "$p")"
    if [[ -n "$ADJ_TEMPLATE" ]]; then printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$on" "$pr" "$ou" "$ph" "$ad"
    else printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$on" "$pr" "$ou" "$ph"; fi
    n=$((n + 1))
    for f in "$on" "$pr" "$ou" "$ph" ${ad:+"$ad"}; do total=$((total + 1)); [[ -f "$f" ]] && exist=$((exist + 1)) || echo "  not found: $f" >&2; done
  done <<< "$rows"
  echo "  $n member(s) written to $OUT; $exist of $total listed files exist" >&2
} > "$OUT"
(( n >= 2 )) || die "Fewer than two members for hub $HUB; a shared design needs at least two"
