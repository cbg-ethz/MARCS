# Data

## Cohorts

| Cohort | Role | Patients | Source |
|---|---|---|---|
| Tazi et al. 2022 (Nat Commun) | discovery (AML) | 3,542 | https://github.com/papaemmelab/Tazi_NatureC_AML |
| IWG-PM (Bernard et al. 2022, NEJM Evid; 2024, Blood) | discovery (MDS, CMML, MDS/MPN) | 2,281 | https://github.com/papaemmelab/IPSSMstudy |
| Kewan et al. 2023 (Nat Commun) | discovery (MDS, secondary AML) | 1,357 | https://github.com/ardadurmaz/mds_latent |
| MD Anderson (Bayer et al. 2025, Nat Commun) | external validation | 1,153 (+170 MPN, not analyzed) | data of Bayer et al. 2025 |

Discovery numbers are after excluding acute promyelocytic leukemia (84) and MDS with isolated del(5q) without
co-occurring mutations (216). Source data remain governed by the original publications and licences.

## `cohorts/` — the four cohorts in one format

`tazi.csv`, `iwgpm.csv`, `kewan.csv` and `mdanderson.csv` have the same 72 columns with the same names, units and codes
(`data_dictionary.csv`): identifiers and diagnoses, age, sex, marrow and blood blasts, hemoglobin (g/dL), platelets and
white-cell count (10^9/L), the 32 genes and 12 cytogenetic lesions of the model, overall survival in years, AML
transformation (IWG-PM), treatment, ELN2022, ELN2024, IPSS-M and the MARCS class. `feature_availability.csv` states, for
every column and cohort, whether it is recorded, partly recorded, not available (NA) or, in the discovery cohorts,
not measured and coded 0 as in the model input (for example AML-defining translocations in Kewan). Built by
`scripts/build_cohort_tables.R` from `curated/master_v3.rds` and `source/validation/`; no value is recomputed.

Harmonization choices: hemoglobin values above 25 (recorded in g/L) are divided by 10 and flagged in
`hb_unit_corrected`; MD Anderson survival is converted from months to years; MD Anderson cytogenetic lesions not in the
release (complex karyotype, −17/del(17p), inv(3), t(6;9), t(9;11), t(9;22), t(v;11)) are NA, not 0.

## Other folders

| Path | Contents |
|---|---|
| `source/` | Source releases as obtained: `undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv` (model input matrix with annotations), `raw_values.csv` (unbinarized clinical values), `binarized_corrected_data.csv` (diagnoses and risk), `IPSSM_df_clinical.tsv`, `IPSSM_df_mut.tsv`, `Bernard_IWG-PM_MDS.csv`, `iwgpm_mds.csv`, `iwg_completedata.csv` (IWG-PM), `Tazi_NCRIUK_AML.csv`, `list_intensively_treated.rds`, `patients_3scores.csv` (Tazi), `mds_final.csv` (Kewan), `validation/` (MD Anderson: mutation and covariate matrix, clinical table, overall survival, ELN2022/IPSS-M); `marcs_9k.rds` (frozen nine-class model) and `marcs_k10.rds` (ten-class fit) |
| `curated/` | `master_v3.rds`/`.csv`: one row per discovery patient with class, harmonized variables, rule-based diagnoses, risk scores and outcomes (the analysis table), and derived summary tables |
| `validation_assignments/` | Class assignment and added-value results of the MD Anderson projection |
| `bic_aic/` | Information criteria over k and the clustering penalty (Supplementary Figure S1) |
| `figure_inputs/` | Frozen inputs of the figure builders (class flows, Figure 2 diagnostic matrices, Figure 4 taxonomy estimates, k = 9 / k = 10 tables) |
