#!/usr/bin/env bash
# MARCS analyses. Run from the repository root:  bash run_all.sh <step>
set -euo pipefail
cd "$(dirname "$0")"
export MARCS_ROOT="$PWD"
export LANG="${LANG:-en_US.UTF-8}" LC_ALL="${LC_ALL:-en_US.UTF-8}"   # class names contain non-ASCII characters
case "${1:-}" in
  --cohorts)            # harmonised per-cohort tables (data/cohorts/)
    Rscript scripts/build_cohort_tables.R ;;
  --prepare)            # analysis table, diagnoses and risk scores (data/curated/master_v3.*)
    Rscript --vanilla scripts/reproduce.R --full ;;
  --external-stability) # projection of the MD Anderson cohort, restart stability, refits (results/external_and_stability/)
    export MARCS_FIG_OUT="${MARCS_FIG_OUT:-$PWD/results/external_and_stability/figures}"
    Rscript --vanilla scripts/13_external_projection.R
    Rscript --vanilla scripts/14_stability_external_analyses.R
    Rscript --vanilla scripts/15_stability_external_figures.R ;;
  --taxonomies)         # MARCS versus IWG-PM, Tazi and Kewan taxonomies
    bash analyses/taxonomy_comparison/run_taxonomy_comparison.sh ;;
  --risk-scores)        # MARCS versus IPSS-M, ELN2022 and ELN2024
    bash analyses/risk_score_comparison/run_risk_score_comparison.sh
    (cd analyses/ipssm_continuous_comparison && Rscript code/compare_marcs_ipssm.R && Rscript code/build_report.R) ;;
  --eln2027)            # MARCS versus ELN2027 and ELN2027-LI
    (cd analyses/eln2027_comparison && B=500 Rscript code/15_eln2027_vs_MARCS.R && Rscript code/16_sankey_eln2022_marcs_eln2027.R && B=500 Rscript code/17_eln2027_LI_vs_ELN2024_MARCS.R) ;;
  --flt3-hb)            # FLT3-ITD/TKD and hemoglobin-unit sensitivity
    (cd analyses/sensitivity_flt3_haemoglobin && Rscript code/hbfix.R && Rscript code/14_flt3_hb.R && Rscript code/14b_tazi_hb.R) ;;
  --class-analyses)     # class profiles, MDS/CMML versus AML within classes, CAM 2026 diagnoses, external survival
    Rscript analyses/class_profiles/fig_S2.R
    Rscript analyses/class_profiles/srsf2_dominant/srsf2_evidence.R > analyses/class_profiles/srsf2_dominant/evidence_out.txt
    Rscript analyses/mds_aml_within_class/analysis.R
    Rscript analyses/mds_aml_within_class/analysis_treatment.R
    Rscript analyses/mds_aml_within_class/analysis_all_models.R
    Rscript analyses/mds_aml_within_class/fig_S5.R
    Rscript analyses/mds_aml_within_class/fig_S6.R
    Rscript analyses/cam2026_diagnoses/cam_classify.R
    Rscript analyses/cam2026_diagnoses/fig_S20.R
    Rscript analyses/external_validation/compare.R
    python3 analyses/srsf2_dominant/00_flatten_cbioportal.py .
    R=analyses/srsf2_dominant/results
    Rscript analyses/srsf2_dominant/01_characterisation.R > $R/01_characterisation_out.txt
    Rscript analyses/srsf2_dominant/02_prognosis.R > $R/02_prognosis_out.txt
    Rscript analyses/srsf2_dominant/03_vaf_clonal_order.R > $R/03_vaf_out.txt
    Rscript analyses/srsf2_dominant/04_subcharacterisation.R > $R/04_subcharacterisation_out.txt
    python3 analyses/srsf2_dominant/05_public_validation.py .
    Rscript analyses/srsf2_dominant/06_public_validation.R > $R/06_public_validation_out.txt
    Rscript analyses/srsf2_dominant/07_subgroup_figure.R ;;
  --tests)              # diagnostic-rule boundary tests
    Rscript tests/test_taxonomy.R
    Rscript tests/test_taxonomy_adapted.R ;;
  --all)
    for s in --cohorts --prepare --external-stability --taxonomies --risk-scores --eln2027 --flt3-hb --class-analyses --tests; do bash run_all.sh "$s"; done ;;
  *) echo 'Usage: bash run_all.sh --cohorts|--prepare|--external-stability|--taxonomies|--risk-scores|--eln2027|--flt3-hb|--class-analyses|--tests|--all' >&2; exit 2 ;;
esac
