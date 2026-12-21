# SRSF2-mutated patients and SRSF2-dominant disease

Supplementary Methods S-M6 and Supplementary Table S23. Run from the repository root, in order:

| Script | Content | Outputs (`results/`) |
|---|---|---|
| `00_flatten_cbioportal.py` | Converts the public IWG-PM release (cBioPortal `mds_iwg_2022`, JSON in `data/public_vaf/`) to CSV | `data/public_vaf/*.csv` |
| `01_characterisation.R` | SRSF2-mutated patients by class and diagnosis; SRSF2-dominant versus other classes (genotype, clinical features); CMML by class; IWG-PM and Tazi groups of class members | `C0`–`C5`, `01_characterisation_out.txt` |
| `02_prognosis.R` | Class membership within SRSF2-mutated MDS/CMML (with IPSS-M) and intensively treated AML (with ELN2022); diagnosis within the class | `P1_P3`, `P4`, `P4b`, `P5`, `02_prognosis_out.txt` |
| `03_vaf_clonal_order.R` | Clonal order of SRSF2 and co-mutated genes from IWG-PM allele fractions (X-linked genes halved in men; tolerance 0.05) | `V1`–`V3`, `03_vaf_out.txt` |
| `04_subcharacterisation.R` | Sub-structure within SRSF2-mutated disease: survival by co-mutation, presentation by co-mutation within cohort, co-occurrence, candidate subgroups, transformation | `S1`–`S5`, `04_subcharacterisation_out.txt` |
| `05_public_validation.py` | Downloads and flattens two independent public cBioPortal cohorts (`mds_mskcc_2020`, `aml_ohsu_2022`) | `data/public_vaf/*.csv` |
| `06_public_validation.R` | Tests the clonal order, the survival effects and the monocytic axis in those cohorts | `E1`–`E3`, `06_public_validation_out.txt` |
| `07_subgroup_figure.R` | Summary figure | `figures/SRSF2_subgroups.pdf` |

Findings and the proposed mechanism: [SUBGROUPS.md](SUBGROUPS.md).

```
python3 analyses/srsf2_dominant/00_flatten_cbioportal.py .
for s in 01_characterisation 02_prognosis 03_vaf_clonal_order 04_subcharacterisation; do MARCS_ROOT=$PWD Rscript analyses/srsf2_dominant/$s.R; done
python3 analyses/srsf2_dominant/05_public_validation.py .
MARCS_ROOT=$PWD Rscript analyses/srsf2_dominant/06_public_validation.R
MARCS_ROOT=$PWD Rscript analyses/srsf2_dominant/07_subgroup_figure.R
```

| `08_revision_checks.R` | Revision checks: composition of the composite RAS-pathway variable, overall survival of SRSF2-mutated CMML by class, IDH2-TET2 contingency overall and by cohort, marrow blasts by IDH2 status, and co-mutation survival repeated in the SRSF2-mutated members only (`R5_comutation_OS_*.csv`) |
| `10_panels.R` | Eleven standalone panels characterizing SRSF2-dominant disease, in `panels/` as PDF, PNG (600 dpi), EPS and CSV, with `panels/PANEL_INDEX.csv` giving the question, population and method of each |
