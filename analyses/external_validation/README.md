# External validation: survival by class

`compare.R` compares overall survival by MARCS class between the 7,180 discovery patients and the 1,153 MD Anderson patients
(2-year OS; Cox hazard ratio MD Anderson versus discovery stratified by diagnosis): Supplementary Table S20G
(`external_vs_development_by_class.csv`; by diagnosis in `external_vs_development_by_class_dx.csv`; adjusted for age and sex,
using continuous age from `data/source/validation/aml_data.rds`, in `external_vs_development_by_class_age_sex_adjusted.csv`).
The projection of the MD Anderson patients onto the frozen model is in `scripts/13_external_projection.R`
(outputs in `results/external_and_stability/`).
