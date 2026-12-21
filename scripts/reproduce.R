#!/usr/bin/env Rscript
# Rebuild the model input and the analysis table and recheck the principal models.
# --full also runs the computationally expensive pipeline analyses (many hours).
args=commandArgs(TRUE);full='--full' %in% args
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()))
stopifnot(file.exists(file.path(ROOT,'MARCS_REPOSITORY')))
Sys.setenv(LANG='en_US.UTF-8', LC_ALL='en_US.UTF-8', MARCS_ROOT=ROOT,
           MARCS_FIG_OUT=Sys.getenv('MARCS_FIG_OUT', file.path(ROOT,'results/figure_builds')),   # figures/ keeps the published set
           XDG_CACHE_HOME=file.path(tempdir(),'marcs_font_cache'))
dir.create(Sys.getenv('XDG_CACHE_HOME'),recursive=TRUE,showWarnings=FALSE)
setwd(ROOT);dir.create('results/run_logs',recursive=TRUE,showWarnings=FALSE)
run=function(path){
  log=file.path('results/run_logs',paste0(basename(path),'.log'))
  cat('Running',path,'\n')
  code=system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(path)),stdout=log,stderr=log)
  if(code!=0)stop('Failed: ',path,'; see ',log)
}
# Rebuild all 50 learning inputs from the initial release and compare to the
# model's input. The frozen fit itself is not overwritten.
Sys.setenv(MARCS_BASE=file.path(ROOT,'pipeline/class_learning'))
run('pipeline/class_learning/00_build_input.R')
run('scripts/00_prepare_analysis.R')
for(s in c('D2_audit_sample_and_class_names.R','D3_item01_lunn_mcneil.R','D12_item14_classifiers.R','D15_key_conditional.R'))run(file.path('pipeline/class_analyses',s))
for(s in c('01_kewan_taxonomy.R','02_class_resolution.R','04_verify_original_iwg.R'))run(file.path('scripts',s))
run('tests/test_taxonomy.R')
run('scripts/05_kewan_figure.R')
for(s in c('30_fig3_os_lfs_cif.R','40_fig4_within_strata.R','50_fig5_cause_specific_forest.R'))run(file.path('pipeline/figure_code',s))
if(full){
  # Precomputed results of these analyses are in results/frozen and pipeline/*/tables.
  for(s in c('C1_label_validation.R','C2_crosswalks.R','C3_mdsaml_interface.R','C4_lfs_cif.R','C4b_cause_specific_within_IPSSM.R','C5_tp53.R','C6_added_value_adjusted.R','C7_cohort_confounding.R','C8_validation_flt3.R'))run(file.path('pipeline/label_analyses',s))
  for(s in c('D0_labels_v3_changes.R','D1_rerun_v3_C1_label_validation.R','D1_rerun_v3_C2_crosswalks.R','D1_rerun_v3_C3_mdsaml_interface.R','D1_rerun_v3_C4_lfs_cif.R','D1_rerun_v3_C4b_cause_specific_within_IPSSM.R','D1_rerun_v3_C5_tp53.R','D4_item02_ipssm_adjusted.R','D4b_item02_optimism_bootstrap.R','D5_item03_sf3b1.R','D6_item04_hsct_treatment.R','D7_item07_k10.R','D8_item10_blast_tier.R','D9_items11_12_13_added_value.R','D10_item09_posterior_MI.R','D10b_key_conditional_MI.R','D11_items26_27_dichotomization_dataquality.R','D13_item22_del5q.R','D14_items24_28_29.R','D16_items12_30_31_provenance.R','D17_items18_23_sensitivity.R','D_k_selection.R'))run(file.path('pipeline/class_analyses',s))
  for(s in c('A_standardized_probabilities.R','B_taxonomy_headtohead.R','C_illness_death.R','D_refits_post.R','T2B_absolute_risks.R'))run(file.path('pipeline/outcome_analyses',s))
}
capture.output(sessionInfo(),file='results/run_logs/sessionInfo.txt')
cat('Reproduction and verification completed.\n')
