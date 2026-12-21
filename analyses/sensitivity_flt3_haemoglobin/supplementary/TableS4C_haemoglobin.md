# Hemoglobin unit correction (28 Nov 2026; Table 1 footnote and Supplementary Table S4C)

Hemoglobin was recorded in g/L for 145 patients (144 NCRI patients of the Tazi cohort; 1 Kewan). Values >25 were divided by 10 and the class-learning input re-dichotomised at the published cut-point (9.445 g/dL). Classes were re-assigned with the frozen model (published networks and mixture weights; no refit). The scoring code reproduces all 7,180 published assignments. Conversion changed the input for 90 patients (all Tazi-NCRI) and the class of 5; no patient in the IWG-PM or Kewan cohort changed class, so the MDS, IPSS-M and competing-risk analyses are unchanged.

**A. Patients changing class**

| Patient | Hemoglobin recorded → corrected (g/dL) | Published class | Corrected class (posterior) | WHO 2022 | ELN2022 |
|---|---|---|---|---|---|
| PD22680c | 91 → 9.1 | SRSF2-dominant | secondary-type AML (0.62) | AML-MR | adverse |
| PD25133c | 67 → 6.7 | SRSF2-dominant | secondary-type AML (0.68) | AML-MR | adverse |
| PD25157c | 42 → 4.2 | fusion-enriched AML | secondary-type AML (0.57) | AML-DD | intermediate |
| PD25322a | 82 → 8.2 | SRSF2-dominant | secondary-type AML (0.50) | AML-MR | adverse |
| PD25465c | 91 → 9.1 | SRSF2-dominant | secondary-type AML (0.61) | AML-MR | adverse |

**B. Primary AML comparisons with published and corrected classes** (same patients, models and bootstrap resamples; 500 resamples; ΔC, optimism-corrected)

| Comparison | Population | n (class changed) | Published classes | Corrected classes | Corrected minus published |
|---|---|---|---|---|---|
| MARCS + ELN2022 vs ELN2022 | All ELN2022-scored AML | 3,096 (5) | +0.016 (0.011 to 0.021) | +0.015 (0.011 to 0.021) | 0.000 (−0.001 to 0.001) |
| MARCS vs ELN2022 | All ELN2022-scored AML | 3,096 (5) | +0.005 (−0.004 to 0.014) | +0.005 (−0.004 to 0.014) | 0.000 (−0.001 to 0.001) |
| MARCS vs ELN2022 | Blast-defined AML | 1,556 (5) | +0.039 (0.028 to 0.051) | +0.039 (0.028 to 0.051) | +0.000 (−0.001 to 0.002) |
| MARCS vs ELN2022 | AML, myelodysplasia-related | 844 (4) | +0.072 (0.054 to 0.093) | +0.071 (0.054 to 0.092) | +0.000 (−0.002 to 0.003) |
| MARCS vs ELN2022 | Age ≥60 years | 838 (4) | +0.034 (0.020 to 0.050) | +0.035 (0.020 to 0.050) | 0.000 (−0.003 to 0.003) |
| MARCS added to covariates | ELN2022 adverse risk | 1,172 (4) | +0.064 (0.048 to 0.082) | +0.065 (0.049 to 0.082) | +0.000 (−0.001 to 0.003) |
| MARCS vs Tazi 2022 (age, sex) | All ELN2022-scored AML | 3,096 | −0.020 (−0.029 to −0.014) | −0.020 (−0.029 to −0.014) | — |
| MARCS vs Tazi 2022 (age, sex, ELN2022) | All ELN2022-scored AML | 3,096 | −0.009 (−0.017 to −0.003) | −0.009 (−0.017 to −0.003) | — |
| MARCS vs Tazi 2022 (age, sex) | Blast-defined AML | 1,556 | −0.004 (−0.016 to 0.006) | −0.004 (−0.016 to 0.006) | — |
| MARCS vs Tazi 2022 (age, sex, ELN2022) | Blast-defined AML | 1,556 | −0.004 (−0.017 to 0.006) | −0.004 (−0.017 to 0.006) | — |
| MARCS vs Tazi 2022 (age, sex) | AML, myelodysplasia-related | 844 | +0.005 (−0.010 to 0.018) | +0.005 (−0.010 to 0.018) | — |
| MARCS vs Tazi 2022 (age, sex, ELN2022) | AML, myelodysplasia-related | 844 | +0.005 (−0.010 to 0.017) | +0.005 (−0.010 to 0.018) | — |

Largest change in any reported ΔC: 0.001. Table 1 hemoglobin medians after conversion: total 9.4 (8.1–10.8), Tazi cohort 9.1 (7.8–10.4) g/dL (recorded: 9.5 [8.2–11.0] and 9.2 [7.9–10.6]).
