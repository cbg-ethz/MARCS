# Figures

`main/Figure1–6` and `supplementary/FigureS1–S23` are the figures of the manuscript and of the Supplementary Appendix,
numbered as in the submitted version. Main figures are 16 cm wide (3,840 pixels, 600 dpi, RGB PNG); vector PDFs are
included for Figures 1, 3, 4 and 5. Supplementary Figure S18 has two images (panels A–C and panel D).

Several analysis folders and the plotting pipeline write files under the working numbering used while the analyses were
run (for example `pipeline/figure_code/fig_ids.R`); the table below gives the published number of every figure and the
code that produces it.

| Figure | Content | Code and inputs |
|---|---|---|
| 1 | Two-dimensional map of the nine classes (A) and their genetic and clinical profile (B) | `pipeline/figure_code/01b_density_embedding.R` (cached embedding in `figures/cache/density/`), `pipeline/figure_code/10_fig1_density_features.R` |
| 2 | Crosswalk of taxonomies, MARCS and risk systems; diagnostic matrices | `scripts/export_figure_inputs.R`, `scripts/refine_figure2_taxonomies_risk.py`; inputs in `data/figure_inputs/` |
| 3 | Overall survival, leukemia-free survival, cumulative incidence of AML | `pipeline/figure_code/30_fig3_os_lfs_cif.R` |
| 4 | ΔC and ΔBrier versus taxonomies and ELN2022/ELN2027 | `scripts/make_figure4_eln2027.py`; inputs `data/figure_inputs/Figure4_taxonomy_source.csv`, `analyses/eln2027_comparison/results/E27_8_paired_differences.csv` |
| 5 | Cause-specific hazards of transformation and of death without transformation | `pipeline/figure_code/50_fig5_cause_specific_forest.R` |
| 6 | SRSF2-mutated myeloid neoplasms | `analyses/srsf2_dominant/` (`01`–`04`, `10_panels.R`; panels in `analyses/srsf2_dominant/panels/`) |
| S1 | Number of classes (BIC/AIC) | `pipeline/figure_code/S_model_selection_stability.R` (table from `pipeline/class_analyses/D_k_selection.R`); `data/bic_aic/` |
| S2 | Bayesian network of each class | `pipeline/figure_code/S_class_networks.R`, `pipeline/figure_code/01_sample_networks.R`; edge posteriors in `figures/cache/networks/`; `scripts/export_class_network_readability.R`, `scripts/refine_class_network_readability.py`, `scripts/12_restore_circular_networks.R` |
| S3 | Genetic and clinical profile and ICC 2022 groups by class | `analyses/class_profiles/fig_S2.R` |
| S4 | Marrow blasts and mutation burden | `pipeline/figure_code/S_architecture_risk.R` |
| S5 | Patients carrying each genetic feature, by class | `pipeline/figure_code/S_feature_carriers.R` |
| S6 | Kewan et al. clusters by class | `analyses/taxonomy_comparison/code/08_figures.R` |
| S7, S8 | MDS/CMML versus AML within classes, without and with treatment | `analyses/mds_aml_within_class/fig_S5.R`, `fig_S6.R` |
| S9 | Overall survival by class with and without a source AML diagnosis | `pipeline/figure_code/S_subsets_strata.R` |
| S10 | Overall survival, leukemia-free survival and AML incidence by class within treatment groups (IWG-PM) | `pipeline/figure_code/S_treatment_figure.R` (working name `FigureS18`) |
| S11 | Calibration (IWG-PM) | `pipeline/outcome_analyses/B_figure_calibration.R` (deciles in `pipeline/outcome_outputs/B_outputs/`) |
| S12 | Overall survival within fusion-enriched AML by Tazi et al. class | `pipeline/figure_code/S_fusion_tazi_km.R` (input `analyses/taxonomy_comparison/data/tazi_marcs_assignments.csv`) |
| S13 | Risk categories within class | `pipeline/figure_code/S_architecture_risk.R` |
| S14 | Overall survival by class within ELN2022 strata and higher-risk IPSS-M | `pipeline/figure_code/40_fig4_within_strata.R` |
| S15 | Δc by subgroup | `pipeline/figure_code/60_fig6_subgroup_delta_c.R` (tables from `pipeline/class_analyses/D9_items11_12_13_added_value.R`) |
| S16 | ELN2022 – MARCS – ELN2027 crosswalk | `analyses/eln2027_comparison/code/16_sankey_eln2022_marcs_eln2027.R` |
| S17 | Survival within ICC MDS/AML | `pipeline/figure_code/S_labels_mdsaml_tp53.R` |
| S18 | Nine versus ten classes | panels A–C: archived image (`data/source/marcs_k10.rds`); panel D: `scripts/render_k10_profile.R` (input `data/figure_inputs/k10_class_profiles.csv`) |
| S19 | Leave-one-cohort-out and blast-free refits | `scripts/render_refit_confusion.R`; refits in `pipeline/class_learning/return/` |
| S20 | External versus discovery mutation prevalence | `scripts/15_stability_external_figures.R` |
| S21 | Standardized first-event probabilities | `scripts/10_readability_panels.R`; estimates in `results/readability/` |
| S22 | Leukemia-free survival and AML incidence within IPSS-M strata | `pipeline/figure_code/40_fig4_within_strata.R` (first figure of the script, working name `main/Figure4`) |
| S23 | Diagnoses under the 2026 CAM proposal | `analyses/cam2026_diagnoses/fig_S20.R` |

`numbers/` holds the values logged by the scripts of Figures 1, 3, 4 and 5. The plotting pipeline takes the class names
from `docs/class_names.csv`. Rerunning the listed scripts reproduces the figures (set `MARCS_ROOT` to the repository root and, optionally,
`MARCS_FIG_OUT` to an output folder; run with a UTF-8 locale). All supplementary figures are 16 cm wide at 600 dpi with
7–8 pt type, and no class is drawn with an outline. Supplementary Figures S2, S6, S18 (A–C), S20 and S21 are the
submitted images of their scripts (not re-rendered for the final layout); the submitted Figure 2 includes typographic
adjustments (American spelling, class names in the legend) and its light-colored swatches without outline.
