# MARCS

MARCS (Myeloid Aggregative Revised Classification System) classifies myelodysplastic neoplasms (MDS), chronic
myelomonocytic leukemia (CMML) and acute myeloid leukemia (AML), including de novo AML, into nine molecular
clinicopathologic classes. The classes were learned by covariate-aware Bayesian-network clustering (clustNet) of 32 genes,
12 cytogenetic lesions, marrow blasts and blood counts in 7,180 patients from three public cohorts, with age and sex as
background covariates, and were applied to 1,153 patients from MD Anderson. This repository contains the data, code and
results of the article

> Roncador M, Bayer F, Deuel JW, Boettcher S, Manz MG, Kuipers J, Beerenwinkel N, Balabanov S. *A unified molecular
> classification across MDS, CMML and AML identifies a distinct SRSF2-dominant class with adverse prognosis.*


Web classifier: https://marcs.ethz.ch (not intended for acute promyelocytic leukemia or MDS with isolated del(5q)).

## Layout

| Path | Contents |
|---|---|
| `data/` | Source releases of the four cohorts, the four cohorts in one harmonized format (`data/cohorts/`), the analysis table (`data/curated/master_v3.*`), the frozen model (`data/source/marcs_9k.rds`) and figure inputs (see `data/README.md`) |
| `R/` | Shared functions: WHO 2022 / ICC 2022 rules (`taxonomy.R`, `taxonomy_adapted.R`), ELN2027 reconstruction (`eln2027.R`), crosswalk plots |
| `scripts/` | Analysis table, Kewan clusters, class resolution, external projection, stability, figure builders, cohort tables |
| `pipeline/` | Class learning, core survival and competing-event analyses, plotting pipeline (see `pipeline/README.md`) |
| `analyses/taxonomy_comparison/` | Same-patient comparisons with the IWG-PM, Tazi et al. and Kewan et al. taxonomies; refit without genetically defined AML |
| `analyses/risk_score_comparison/` | MARCS versus IPSS-M, ELN2022 and ELN2024 |
| `analyses/ipssm_continuous_comparison/` | MARCS versus the continuous IPSS-M score in WHO 2022 MDS |
| `analyses/eln2027_comparison/` | MARCS versus ELN2027 and ELN2027 for less-intensive therapy |
| `analyses/sensitivity_flt3_haemoglobin/` | FLT3-ITD/TKD and hemoglobin-unit sensitivity analyses |
| `analyses/class_profiles/` | Genetic and clinical class profiles; composition of SRSF2-dominant disease |
| `analyses/mds_aml_within_class/` | MDS/CMML versus AML within the same class |
| `analyses/cam2026_diagnoses/` | Diagnoses under the 2026 Classification Advancement Meeting proposal |
| `analyses/external_validation/` | Survival by class in the MD Anderson and discovery cohorts |
| `analyses/srsf2_dominant/` | SRSF2-mutated patients: SRSF2-dominant disease versus other classes, CMML by class, relative allele fractions from public data (`data/public_vaf/`), survival (Figure 6; Supplementary Tables S22 and S23); sub-structure of SRSF2-mutated disease tested in two further public cohorts (`SUBGROUPS.md`) |
| `results/` | Frozen outputs: external projection and stability (`external_and_stability/`), class resolution and summary, Kewan taxonomy and its available-feature IWG-PM reconstruction, Supplementary Figure S21 estimates (`readability/`), stored per-analysis results (`frozen/`), run logs |
| `figures/` | Main Figures 1–6 and Supplementary Figures S1–S23 as submitted, numbered as in the manuscript, with their sources (`figures/README.md`) |
| `docs/class_names.csv` | Class names of the frozen model identifiers |
| `tests/`, `environment/` | Tests of the diagnostic rules; R and Python package lists and session information |

## Reproduce

Requirements: R ≥ 4.3 with the packages in `environment/R_packages.csv` (survival, cmprsk, clustNet, BiDAG, data.table,
ggplot2, patchwork, ggtext, …); Python 3 with pandas, python-docx, Pillow, pypdf, pypdfium2, pdfplumber, reportlab and
matplotlib. Run from the repository root:

| Step | Command | Output |
|---|---|---|
| Harmonized cohort tables | `bash run_all.sh --cohorts` | `data/cohorts/` |
| Model input and analysis table (the frozen model is never overwritten) | `bash run_all.sh --prepare` | `data/curated/`, `results/run_logs/` |
| External projection, restart stability, refits | `bash run_all.sh --external-stability` | `results/external_and_stability/` |
| Taxonomy comparisons | `bash run_all.sh --taxonomies` | `analyses/taxonomy_comparison/results/` |
| Risk-score comparisons | `bash run_all.sh --risk-scores` | `analyses/risk_score_comparison/`, `analyses/ipssm_continuous_comparison/` |
| ELN2027 | `bash run_all.sh --eln2027` | `analyses/eln2027_comparison/` |
| FLT3 and hemoglobin sensitivity | `bash run_all.sh --flt3-hb` | `analyses/sensitivity_flt3_haemoglobin/` |
| Class profiles, MDS/AML within classes, CAM 2026, external survival | `bash run_all.sh --class-analyses` | `analyses/`, `figures/supplementary/` |
| Diagnostic-rule tests | `bash run_all.sh --tests` | console |

`bash run_all.sh --all` runs every step (many hours). Figures rebuilt by the pipeline are written to
`results/figure_builds/` (or `MARCS_FIG_OUT`); `figures/` holds the submitted set. New class learning (`scripts/train_classes.R`,
`pipeline/class_learning/`) needs a computing cluster. Bootstrap analyses use fixed seeds; class learning with parallel
restarts is not bit-reproducible, so `data/source/marcs_9k.rds` defines the reference classes. Kewan clusters are
predictions of the authors' published classifier (all predictions are included); Tazi label reconstruction needs
`aml_prognosis_updated.tsv` and `full_data_validation.tsv` from the authors' repository.
