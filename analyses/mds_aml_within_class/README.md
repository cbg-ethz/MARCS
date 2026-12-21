# MDS/CMML and AML within the same MARCS class

Are MDS/CMML of a class closer in overall survival to the AML of the same class than to MDS/CMML of other classes (and vice
versa)? Supplementary Figures S5 and S6, Supplementary Table S21.

- Data: `data/curated/master_v3.csv`; diagnosis groups AML, MDS/CMML (MDS, CMML, MDS/MPN) and ICC MDS/AML (10–19% blasts).
- Primary: MDS/CMML versus AML, MDS/AML excluded; classes with ≥30 patients in both groups (six classes).
- Distance: |log HR| between class-by-diagnosis cells, Cox model with age (penalised spline) and sex; 500 bootstrap
  resamples within cells. Δ = mean distance to the same diagnosis in other classes − distance to the same class with the
  other diagnosis (> 0: the same-class cell is closer).
- Treatment (intensive / non-intensive / untreated, with a level for not recorded) added in `analysis_treatment.R` and
  `analysis_all_models.R`; further sensitivity models (blasts <20% including MDS/AML, cohort-stratified, Kewan only,
  intensively treated only).

| Script | Output |
|---|---|
| `analysis.R` | `MA1`–`MA3`, `results.RData` |
| `analysis_treatment.R` | `MA4`, `MA5`, `results_treatment.RData` |
| `analysis_all_models.R` | `MA6`, `MA7` (Supplementary Table S21), `results_all_models.RData` |
| `fig_S5.R`, `fig_S6.R` | `figures/supplementary/FigureS5.png`, `FigureS6.png` |
