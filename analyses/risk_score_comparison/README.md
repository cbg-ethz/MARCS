# MARCS versus IPSS-M, ELN2022 and ELN2024

Is MARCS better than the established risk scores in any setting? Same patients, overall survival (and leukemia-free survival in the IWG-PM cohort), Cox models, optimism-corrected Harrell C and five-year IPA with shifted-percentile 95% intervals.

- **Scores:** IPSS-M continuous (linear and natural spline, 3 df) and six categories; ELN2022 three categories and ordinal trend; ELN2024 (less-intensive therapy) in the 352 patients with the published score, plus an exploratory ELN2024 proxy in intensively treated AML.
- **Adjustment levels:** L0 none; L1 age (spline, 3 df); L2 age + sex; L3 + marrow blasts; L4 + hemoglobin, log platelets, log WBC. Pooled IWG-PM + Kewan analyses add a cohort term to every model.
- **Questions at each level:** MARCS instead of the score; MARCS added to the score; MARCS added to the covariates.
- **Populations (31):** M1–M17 and M7b IPSS-M (IWG-PM and Kewan cohorts, risk strata, blast bands, age, untreated, leukemia-free survival); E1–E10 ELN2022 (Tazi, intensively treated: all, blast-defined, AML-MR, genetically defined, age, each ELN category, blasts 20–29%); L1–L3 ELN2024.
- **Resamples:** 500 for E1, E2, E3, E5, E9, M7 and M7b (higher-risk IPSS-M restricted to MDS) (the populations quoted in the Abstract); 200 for the others. Rare groups (<20 patients or <5 events) pooled before resampling. Subgroups are exploratory; no multiplicity correction.

## Main findings (fully adjusted, 500 resamples)

| Population | Comparison | ΔC (95% CI) |
|---|---|---|
| Blast-defined AML (n=1,556) | MARCS instead of ELN2022 | +0.039 (0.028–0.051) |
| AML-MR (n=844) | MARCS instead of ELN2022 | +0.072 (0.054–0.093) |
| AML, age ≥60 (n=838) | MARCS instead of ELN2022 | +0.034 (0.020–0.050) |
| All AML (n=3,096) | MARCS instead of ELN2022 | +0.005 (−0.004 to 0.014) |
| All AML | MARCS added to ELN2022 | +0.016 (0.011–0.021) |
| ELN2022 adverse (n=1,172) | MARCS added to covariates | +0.064 (0.048–0.082) |
| Higher-risk IPSS-M, MDS only (n=1,364) | MARCS added to continuous IPSS-M | +0.009 (0.003–0.020) |
| Higher-risk IPSS-M incl. Kewan secondary AML (n=1,606) | MARCS added to continuous IPSS-M | +0.009 (0.003–0.020) |

IPSS-M is never outperformed head-to-head; ELN2022 is better in genetically defined AML. Full tables: `results/score_vs_MARCS/`.

## Files

| Path | Contents |
|---|---|
| `code/13_score_vs_MARCS.R` | All models and bootstraps (uses `../taxonomy_comparison/code/R/compare_engine.R`) |
| `code/13b_summarise_score_vs_MARCS.py` | SV5–SV7 summaries |
| `results/score_vs_MARCS/SV1–SV4` | Model performance, paired differences, likelihood-ratio tests, pooling maps (final: 500 resamples for the six populations above) |
| `results/score_vs_MARCS/*_E1-E2-E3-E5-E9-M7.csv` | The 500-resample run on its own |
| `results/score_vs_MARCS/SV5–SV7` | Annotated differences, wide C table, settings where MARCS is better or adds |
| `run_risk_score_comparison.sh` | Full rerun (about 1.5 h on 2 cores) |

Inputs: `../../data/curated/master_v3.csv` (frozen assignments and scores) and `../taxonomy_comparison/data/` (WHO 2022 labels in the Tazi file; WHO 2022 MDS flag in the Kewan file). Paths can be changed with `MARCS_MASTER` and `TAXCOMP_DIR`.

A separate analysis restricted to WHO 2022 MDS with linear covariates is in `../ipssm_continuous_comparison/`; its conclusions agree (IPSS-M ahead head-to-head; MARCS adds little to continuous IPSS-M, most in the Kewan cohort).
