#!/usr/bin/env bash
# run_all.sh — rebuild every MARCS Haematologica figure (v3 set: main 1-6, supplementary S1-S22; numbering in fig_ids.R)
# and check every printed number.
#
# Inputs are configurable through environment variables (defaults = v3 labels / v3 tables / v3 display names):
#   MARCS_SETUP          label setup sourced by every script   (default class_analyses/C0v3_setup_labels.R)
#   MARCS_TABLES         label-dependent reference tables      (default class_analyses/tables)
#   MARCS_TABLE_PREFIX   file-name prefix of those tables      (default "v3_"; "" for label_analyses/tables)
#   MARCS_TABLES_D       REPORT_D tables (D*_ files)           (default class_analyses/tables)
#   MARCS_LABELS_TABLE   patient-level label table             (default class_analyses/tables/C0v3_labels_patient_level.csv)
#   MARCS_TABLES_LI      label-independent tables              (default core_analyses/tables)
#   MARCS_FROZEN_LI      label-independent frozen numbers      (default core_analyses/frozen_numbers.json)
#   MARCS_CLASS_NAMES    CSV (internal_level, display_v3|display) with class display names (default docs/class_names.csv; "" = internal names)
#   MARCS_FIG6           "supp" (default; treatment figure = Supplementary Figure S18) or "main" (written as main/Figure6_treatment)
#   MARCS_FIG_OUT        output root for main/, supp/, numbers/ (default: this figures folder)
#   MARCS_RESAMPLE=1     re-run the BiDAG network sampling even if cache/networks/*.rds exist (~15 min on 2 cores)
set -euo pipefail
CODE="$(cd "$(dirname "$0")" && pwd)"; FIGS="$(dirname "$CODE")"
RS="${RSCRIPT:-Rscript}"
export MARCS_ROOT="${MARCS_ROOT:-$(cd "$CODE/../.." && pwd)}"
export MARCS_SETUP=${MARCS_SETUP:-$MARCS_ROOT/pipeline/class_analyses/C0v3_setup_labels.R}
export MARCS_TABLES=${MARCS_TABLES:-$MARCS_ROOT/pipeline/class_analyses/tables}
export MARCS_TABLE_PREFIX=${MARCS_TABLE_PREFIX-v3_}
export MARCS_LABELS_TABLE=${MARCS_LABELS_TABLE:-$MARCS_ROOT/pipeline/class_analyses/tables/C0v3_labels_patient_level.csv}
export MARCS_CLASS_NAMES=${MARCS_CLASS_NAMES-$MARCS_ROOT/docs/class_names.csv}
export MARCS_FIG6=${MARCS_FIG6:-supp}
OUT="${MARCS_FIG_OUT:-$FIGS}"; mkdir -p "$OUT/logs" "$OUT/numbers"
echo "run_all.sh $(date -Is)  MARCS_SETUP=$MARCS_SETUP  MARCS_TABLES=$MARCS_TABLES  prefix=$MARCS_TABLE_PREFIX  names=$MARCS_CLASS_NAMES" | tee "$OUT/logs/run_all.log"
if [ "${MARCS_RESAMPLE:-0}" = "1" ]; then rm -f "$FIGS"/cache/networks/cluster_*_it100000.rds; fi
if [ "$(ls "$FIGS"/cache/networks/cluster_*_it100000.rds 2>/dev/null | wc -l)" -lt 9 ]; then
  echo "network sampling (two parallel processes)..." | tee -a "$OUT/logs/run_all.log"
  $RS "$CODE/01_sample_networks.R" 7,9,3,4,2 100000 > "$OUT/logs/sample_networks_A.log" 2>&1 &
  $RS "$CODE/01_sample_networks.R" 5,8,1,6 100000 > "$OUT/logs/sample_networks_B.log" 2>&1 &
  wait
fi
if [ ! -f "$FIGS"/cache/density/density_embedding_k9.rds ]; then
  echo "density embedding for Figure 1A (a few minutes)..." | tee -a "$OUT/logs/run_all.log"
  $RS "$CODE/01b_density_embedding.R" > "$OUT/logs/density_embedding.log" 2>&1
fi
rm -f "$OUT"/numbers/*_numbers.csv "$OUT"/main/Figure* "$OUT"/supp/Figure*
for s in 10_fig1_density_features.R S_class_networks.R 20_fig2_risk_sankey_diagnoses.R 30_fig3_os_lfs_cif.R 40_fig4_within_strata.R 50_fig5_cause_specific_forest.R \
         60_fig6_subgroup_delta_c.R S_model_selection_stability.R S_k10_key_results.R S_architecture_risk.R S_labels_mdsaml_tp53.R \
         S_subsets_strata.R S_blast_tier_by_cohort.R S_added_value.R S_treatment_figure.R S_treatment_validation_quartiles.R S_calibration.R S_feature_carriers.R; do
  echo "== $s" | tee -a "$OUT/logs/run_all.log"
  $RS "$CODE/$s" > "$OUT/logs/${s%.R}.log" 2>&1 || { echo "FAILED: $s (see logs/${s%.R}.log)" | tee -a "$OUT/logs/run_all.log"; exit 1; }
  grep -E "^saved|^numbers" "$OUT/logs/${s%.R}.log" | tee -a "$OUT/logs/run_all.log"
done
echo "== check_numbers.R" | tee -a "$OUT/logs/run_all.log"
set +e; $RS "$CODE/check_numbers.R" 2>&1 | tee "$OUT/logs/check_numbers.log" | tail -30; rc=${PIPESTATUS[0]}; set -e
$RS -e 'suppressMessages({library(survival); library(ggplot2); library(patchwork); library(ggalluvial); library(ggrepel); library(ggtext); library(cmprsk); library(BiDAG); library(survminer)}); writeLines(capture.output(sessionInfo()), "'"$CODE"'/sessionInfo.txt")'
echo "number check exit status $rc (0 = no mismatch); see numbers/CHECK_SUMMARY.md" | tee -a "$OUT/logs/run_all.log"
exit $rc
