# FLT3-ITD/TKD and hemoglobin-unit sensitivity analyses

Sensitivity of the ELN2022 comparisons to the FLT3-ITD/TKD simplification and to the hemoglobin values recorded in g/L, and the ten-class comparison table. Everything was run in R with `survival`, using the engine of the taxonomy comparison (`../taxonomy_comparison/code/R/compare_engine.R`): Cox models fully adjusted (L4), optimism-corrected Harrell C and 5-year IPA, B = 500, seeds as in 13_score_vs_MARCS.R.

## How to run
From `analyses/sensitivity_flt3_haemoglobin/`: `Rscript code/hbfix.R` → `Rscript code/14_flt3_hb.R` → `Rscript code/14b_tazi_hb.R`. `MARCS_ROOT` defaults to the repository root (`../..`).

| File | Contents |
|---|---|
| `code/score.R` | Frozen-model assignment: BDe predictive scoring against the published DAGs and weights of `marcs_9k.rds`. Reproduces 7,180/7,180 published assignments without clustNet/BiDAG. |
| `code/hbfix.R` | Converts Hb > 25 (g/L) to g/dL and reassigns: 90 inputs change, 5 classes change; computes Table 1 medians. |
| `code/14_flt3_hb.R` | ELN2022 comparisons E1, E2, E3, E5, E9 with published and corrected classes (paired); FLT3 analyses F1 (excluding NPM1+FLT3) and F2 (FLT3-wt). |
| `code/14b_tazi_hb.R` | MARCS vs Tazi 2022 with corrected classes (all ELN2022-scored AML, blast-defined AML, AML-MR). |
| `results/HB1_class_changes.csv` | The 5 reassigned patients. |
| `results/HB2_corrected_assignments_7180.csv` | Published and corrected class for every patient. |
| `results/R1_*`, `R2_*`, `R3_*` | Performance and paired differences. |
| `supplementary/TableS4C_haemoglobin.md` | Hemoglobin-unit correction (Table 1 footnote, Supplementary Table S4C). |
| `supplementary/TableS13E_FLT3.md` | FLT3-ITD/TKD simplification (Supplementary Table S13E). |
| `supplementary/TableS19_k10_vs_k9.md` | k=10 versus k=9 (Supplementary Table S19). |

## Results
- **FLT3.** The ELN2022 rule scores any FLT3 mutation as ITD. Among the 603 NPM1- and FLT3-mutated patients, 521 are intermediate, 80 adverse and 2 favourable.

  | Population | MARCS + ELN2022 vs ELN2022 |
  |---|---|
  | All (n=3,096) | +0.016 (0.011–0.021) |
  | Excluding the 603 (n=2,493) | +0.018 (0.013–0.025) |
  | FLT3-wt (n=2,016) | +0.018 (0.013–0.026) |

  In FLT3-wt patients, MARCS vs ELN2022 is +0.010 (0.001–0.019). Blast-defined AML and AML-MR exclude NPM1-mutated AML by definition.
- **Hemoglobin.** Five Tazi patients change class (4 SRSF2-dominant and 1 fusion-enriched → secondary-type AML); none is in IWG-PM or Kewan. The largest change in any reported ΔC is 0.001. Published assignments are kept, and the analysis is reported in the Table 1 footnote and Supplementary Table S4C.
- **TP53**: every TP53 mutation is scored adverse in ELN2022.
- **k=10**: TET2-dominant dissolves; new clusters IDH2 (n=249) and −7/RAS (n=296); ARI 0.69 (Supplementary Table S19).
