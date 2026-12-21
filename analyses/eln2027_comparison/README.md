# MARCS versus the 2027 ELN classification

Comparison of MARCS with the 2027 ELN genetic risk classification for intensive chemotherapy (ELN2027-IC; Döhner et al., Blood 2026, Table 5) and with the ELN2022 reconstruction, in the 3,096 intensively treated, ELN-scored Tazi patients.

## How to run

From `analyses/eln2027_comparison/` (about 1 minute on 14 cores):

```sh
B=500 Rscript code/15_eln2027_vs_MARCS.R
Rscript code/16_sankey_eln2022_marcs_eln2027.R
B=500 Rscript code/17_eln2027_LI_vs_ELN2024_MARCS.R
```

or `bash run_all.sh --eln2027` from the repository root.

## Reconstruction (`R/eln2027.R`)

Same harmonized variables and conventions as the ELN2022 reconstruction (any *FLT3* mutation scored as ITD; any *TP53* mutation adverse; *CEBPA* not scored favorable; *DDX41* and *UBTF*-TD unavailable). Hierarchy: CBF favorable → adverse cytogenetics (also with *NPM1*) → *NPM1* without FLT3 favorable / with FLT3 intermediate, irrespective of MR-gene, *RUNX1* or *TP53* mutations (footnotes d, j) → t(9;11) intermediate (footnote f) → *TP53*/MR genes/*RUNX1* adverse → all others, including t(9;22) (TKI not recorded), intermediate.

The ELN2022 reconstruction (`pipeline/core_analyses/00_setup.R::eln2022_proxy_fun`) applies the ELN2022 hierarchy rules that ELN2027 retains (MR genes not adverse in *NPM1*-mutated AML without FLT3-ITD; t(9;11) precedence over adverse-risk gene mutations), so differences between the two reflect the 2027 revisions.

## Main results (fully adjusted, 500 resamples)

| | ΔC (95% interval) |
|---|---|
| Reclassified ELN2022 → ELN2027 | 79 adverse → 2 favorable, 77 intermediate (75 *NPM1*-mutated, 4 t(9;22)) |
| ELN2027 vs ELN2022, all AML | +0.002 (0.000 to 0.005); C 0.661 vs 0.659 |
| ELN2027 vs ELN2022, age ≥60 | +0.007 (0.001 to 0.014) |
| MARCS vs ELN2027, all / blast-defined / AML-MR / genetic / ≥60 | +0.003 / +0.038 / +0.072 / −0.028 / +0.028 |
| MARCS + ELN2027 vs ELN2027, all AML | +0.014 (0.009 to 0.019) |
| MARCS within ELN2027 adverse risk | +0.061 (0.047 to 0.079) |

The MARCS-versus-ELN2022 differences of `../risk_score_comparison` are reproduced to machine precision (`results/E27_9_reproduction_check_ELN2022.csv`).

## Files

| File | Contents |
|---|---|
| `code/15_eln2027_vs_MARCS.R` | Reconstruction, reclassification tables, paired bootstrap comparisons, reproduction check |
| `code/16_sankey_eln2022_marcs_eln2027.R` | Supplementary Figure S14 (Sankey ELN2022 → MARCS → ELN2027) |
| `code/17_eln2027_LI_vs_ELN2024_MARCS.R` | Less-intensive therapy: ELN2027-LI versus the published ELN2024 and MARCS (Supplementary Table S14D) |
| `results/LI27_0` … `LI27_9` | Less-intensive analysis: patient level, transitions, reasons, MARCS by ELN2027-LI, median OS, log-rank, model performance, paired differences (`run_LI_B500.log`) |
| `results/E27_0` | Patient-level ELN2022, ELN2027 and MARCS class (contains patient IDs from the source releases) |
| `results/E27_1`, `E27_2`, `E27_3`, `E27_4` | Transitions, reasons for reclassification, MARCS by ELN2027, three-way flows |
| `results/E27_5`, `E27_6` | Median OS and log-rank by category |
| `results/E27_7`, `E27_8` | Model performance and paired differences (L2 age+sex; L4 fully adjusted) |
| `results/E27_9` | Reproduction of the published ELN2022 comparisons |
| `results/E27_10`, `E27_11` | Compact L4 summaries |
| `figures/` | Figure S14 (PDF, PNG) and the numbers behind it |

## Less-intensive therapy (Supplementary Table S14D)

Patients: the 352 ELN2024-scored, less-intensively treated NCRI-UK patients of the Tazi cohort; primary set the 324 with a source
AML diagnosis. ELN2024 = published categories of the release (reproduced exactly by `R/eln2027.R::eln2024_li_rule`: TP53 adverse;
FLT3-ITD, NRAS or KRAS intermediate; others favorable). ELN2027-LI (`eln2027_li_proxy`): TP53, complex karyotype, inv(3)/t(3;3)
or AML with MECOM rearrangement adverse; NPM1 or IDH2 without FLT3-ITD/NRAS/KRAS/PTPN11 favorable; others intermediate (IDH1:
favorable only with ivosidenib, not given). Not available: DDX41, TP53 VAF, monosomal karyotype outside complex karyotype.
IPA horizon 2 years (median OS about 4 months); C is the reported metric.

Results (n=324, 315 deaths; fully adjusted): ELN2027-LI moved 113 patients (100 favorable → intermediate, 13 → adverse);
ELN2027-LI vs ELN2024 ΔC −0.009 (−0.024 to 0.008); MARCS vs ELN2024 −0.010 (−0.028 to 0.015); MARCS vs ELN2027-LI −0.001
(−0.017 to 0.022); MARCS added nothing to either. The cohort was treated before venetoclax-based regimens.
