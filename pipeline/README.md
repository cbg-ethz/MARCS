# Analysis pipeline

Code underlying the class learning, the core survival and competing-event analyses and most figures. Run from the
repository root (scripts find it through the `MARCS_REPOSITORY` file or `MARCS_ROOT`). Inputs are in `data/`.

| Folder | Contents |
|---|---|
| `scripts/` | Base pipeline: harmonized one-row-per-patient table (`generate_master_patient_table.R`), class summaries, external validation (`validate_marcs_external.R`), assignment of new patients (`get_classification.R`), added-value summaries |
| `class_learning/` | Model input matrix, clustNet fit, leave-one-cohort-out and blast-free refits on a SLURM cluster (see its README) |
| `core_analyses/` | `00_setup.R` (analysis cohort, class factor, treatment coding, denominators); `A*` cohort reconciliation, added value (bootstrap, time-dependent AUC), within-stratum analyses, treatment, external validation, survival; `B*` genotypes, IDH subgroup, TP53 allelic state, k = 9 versus k = 10, IWG-PM concordance, class architecture, MDS/AML interface, restart stability, cohort consistency. Outputs in `tables/`, `figures/`, `frozen_numbers.json` |
| `label_analyses/` | Label validation, WHO/ICC crosswalks, MDS/AML interface, leukemia-free survival and cumulative incidence, TP53, adjusted added value, cohort confounding, FLT3 |
| `class_analyses/` | Final class labels (`C0v3_setup_labels.R`) and the analyses on them: Lunn–McNeil class × cause test, IPSS-M-adjusted transformation, SF3B1, HSCT and treatment, k = 10, blast tiers, added value, posterior multiple imputation, dichotomization and data quality, classifier comparison, del(5q), information criteria |
| `outcome_analyses/` | Standardized first-event probabilities (Supplementary Figure S23), calibration and IWG-PM head-to-head (Supplementary Figure S9, Table S10), illness–death analysis, refit post-processing; outputs in `../outcome_outputs/` |
| `model_diagnostics/` | Assignment ambiguity, k selection evidence, IWG-PM concordance, ELN2022/IPSS-M reconciliation |
| `figure_code/` | Plotting pipeline (`run_all.sh`); class names from `MARCS_CLASS_NAMES` (`docs/class_names.csv`) |
