#!/usr/bin/env bash
# run_taxonomy_comparison.sh — taxonomy comparisons (Tazi et al. 2022, Kewan et al. 2023, IWG-PM), from this folder.
# Prerequisites (see README.md):
#   data/master_v3.csv                         <- ../../data/curated/master_v3.csv (copied automatically if present)
#   data/source_external/aml_prognosis_updated.tsv, full_data_validation.tsv   <- github.com/papaemmelab/Tazi_NatureC_AML, data/
#   data/source_external/kewan_mds_final.csv   <- github.com/ardadurmaz/mds_latent, data/mds_final.csv
#   data/kewan_app_classification.csv          <- INCLUDED (complete, 1,418 profiles); 04c_kewan_app_console_runner_v2.js only to redo it
#   data/kewan_adapted/              <- ../../results/kewan_adapted (IWG-PM reconstruction in Kewan)
set -euo pipefail
cd "$(dirname "$0")"; export TAXCOMP_ROOT="$PWD"; export LANG=C.UTF-8
mkdir -p data
[ -f data/master_v3.csv ] || cp ../../data/curated/master_v3.csv data/
[ -d data/kewan_adapted ] || cp -r ../../results/kewan_adapted data/
B=${TAXCOMP_B:-500}; export TAXCOMP_B=$B
Rscript code/02_tazi_prepare.R
Rscript code/03_tazi_compare.R
Rscript code/03b_tazi_blast_defined_AML.R
Rscript code/03c_tazi_alternatives.R
Rscript code/03d_tazi_heterogeneity.R
python3 code/01_kewan_profiles.py data/source_external/kewan_mds_final.csv data/kewan_profiles_all3971.csv
Rscript code/05_kewan_prepare.R
Rscript code/05b_kewan_reconstruction_check.R
Rscript code/06_kewan_compare.R
Rscript code/07_iwgpm_cohort_OS.R
Rscript code/08_figures.R
TAXCOMP_KEWAN_FINAL=1 Rscript code/11_main_figure3.R
# Euler refit without genetically defined AML (euler_refit_noGenAML/): returned results are in results/refit_noGenAML/euler/,
# labels for k = 7 (primary), 8 and 9 (sensitivity) in data/N6_k*_labels_retained.csv
Rscript code/10_refit_tazi_compare.R
for k in 8 9; do TAXCOMP_REFIT_LABELS=data/N6_k${k}_labels_retained.csv TAXCOMP_REFIT_TAG=_k$k Rscript code/10_refit_tazi_compare.R; done
