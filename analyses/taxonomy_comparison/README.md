# MARCS versus disease-specific molecular taxonomies

Same-patient comparisons of MARCS with the **Tazi et al. 2022** AML taxonomy (16 classes), the **Kewan et al. 2023**
clusters (14 clusters, 5 risk groups) and the **IWG-PM** molecular taxonomy (original labels in the IWG-PM cohort;
available-feature reconstruction in Kewan), and the refit of MARCS without genetically defined AML
(Supplementary Methods S-M9–S-M11, S-M15 and S-M17; Supplementary Tables S8 and S11–S13; Figure 4).

## Run

```sh
bash run_taxonomy_comparison.sh        # TAXCOMP_B=500 bootstrap resamples by default; about 1 h on 2 cores
```

R ≥ 4.3 with `survival`, `splines`, `ggplot2`, `patchwork`, `scales`; Python 3 with `pandas`. The run script lists the
external inputs and where to obtain them.

## Methods in brief

- **Same patients, same models.** Overall survival with the classification, age (natural spline, 3 df) and sex, with and
  without the disease-specific score (continuous IPSS-M in MDS, ELN2022 in AML).
- **Metrics.** Harrell's C and five-year IPA (IPCW) optimism-corrected over 500 bootstrap resamples (refit in the resample,
  evaluate in the original data); paired differences with shifted-percentile 95% intervals; nested likelihood-ratio tests in
  both directions. Engine: `code/R/compare_engine.R`, checked against `survival::coxph`/`basehaz`.
- **Pooling.** Groups with fewer than 20 patients or 5 deaths are pooled for estimation only; the map is fixed before resampling.

## Comparator labels

| Taxonomy | Per-patient labels | Script |
|---|---|---|
| Tazi et al. 2022 | Original `princ_comp` from the authors' repository; all 3,542 MARCS Tazi patients matched | `02_tazi_prepare.R` |
| Kewan et al. 2023 | Predictions of the authors' random-forest web classifier for each distinct 39-feature profile (original cluster labels are not deposited). `data/kewan_app_classification.csv` holds all 1,418 profiles of the 3,971 patients of the public release with vote shares; 119 profiles re-queried, all identical. `data/kewan_marcs_assignments.csv` gives cluster and risk group for the 1,357 MARCS patients; the browser runner `04c_…_v2.js` is needed only to redo the classification. | `01_kewan_profiles.py`, `05_kewan_prepare.R`, `05b_kewan_reconstruction_check.R` |
| IWG-PM taxonomy | Original labels (IWG-PM cohort); available-feature reconstruction in Kewan | `07_iwgpm_cohort_OS.R`, `06_kewan_compare.R` |

## Scripts and outputs

| Script | Question | Output |
|---|---|---|
| `03_tazi_compare.R` | MARCS vs Tazi, ELN2022-scored (n=3,096) and all Tazi (n=3,542) | `results/tazi/` |
| `03b_tazi_blast_defined_AML.R` | Same, excluding WHO 2022 entities without blast threshold (n=1,556); AML-MR (n=844) | `results/tazi_blast_defined/` |
| `03c_tazi_alternatives.R` | Genetic-AML share per class, posterior certainty, MARCS + WHO label, fusion-enriched split | `results/tazi_alternatives/` |
| `03d_tazi_heterogeneity.R` | Residual OS heterogeneity within classes | `results/tazi/T7a–b` |
| `05b`, `06_kewan_compare.R` | Kewan reconstruction check; MARCS vs 14 clusters, 5 groups, IWG-PM reconstruction | `results/kewan/` |
| `07_iwgpm_cohort_OS.R` | OS comparison with the original IWG-PM labels (n=2,239) | `results/iwgpm/` |
| `08_figures.R` | Supplementary Figures S4 and S10 | `figures/` |
| `euler_refit_noGenAML/` | Refit without the 1,683 genetically defined AML (k=7 primary, 100 restarts; k=8–9 sensitivity) on a cluster | `results/refit_noGenAML/euler/` |
| `10_refit_tazi_compare.R` | Blast-defined AML comparison with the refit labels (`TAXCOMP_REFIT_LABELS`, `TAXCOMP_REFIT_TAG` for k=8/9) | `results/refit_noGenAML/` |

Source data remain governed by the original licenses; external files are not redistributed here (download instructions in
`run_taxonomy_comparison.sh`).
