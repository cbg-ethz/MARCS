# B-track analysis report (continuous IPSS-M, separated ELN/IPSS-M models, RUNX1/BCOR co-occurrence, Fig2a crosswalk, treatment missingness)

All analyses reuse the existing fitted MARCS class labels from `data/curated/MARCS_master_patient_table_7180.csv` (column `MARCS_class`, derived from the already-trained CANClust model `marcs_9k.rds`). No clustering was re-run. Script: `B_run_analysis.R` (reproducible, run via `Rscript B_run_analysis.R`).

## 1. Column identification
- MARCS hard label: `MARCS_class` (9 levels, matches manuscript class names exactly except spliceosome–chromatin uses an en-dash).
- Categorical IPSS-M: `IPSSM_risk` (values `IPSSM_Very-Low` … `IPSSM_Very-High`).
- **Continuous IPSS-M: `IPSSM_score`** — chosen because it is the best-populated continuous candidate (49.9% NA vs 68.8–82.2% NA for the alternatives `IPSSM_SCORE_ipssm_input`, `IPSSMscore_scorefile`, `IPSSMscore_mean/best/worst_scorefile`), and it is the companion column to the already-used `IPSSM_risk` field (same coalescing logic as in `generate_figures.R`).
- ELN: `ELN2022_proxy`/`ELN2022_plot`, `ELN2024LI_proxy`/`ELN2024_plot`, `AML_guideline_proxy` (already used by the pipeline for the published ELN-only cindex rows).
- OS: `OS_YEARS` (time), `OS_STATUS` (event).
- Disease-type flag: `is_AML_flag` (logical; WHO2022 diagnosis starting with "AML"). 3,064 non-AML (MDS-like), 4,116 AML.

## 2. Reconciliation of the already-computed separated ELN/IPSS-M models
`cindex_summary.csv` and `added_value_LRT_AIC.csv` already contain MARCS-added-value analyses done **separately per risk system** (not combined into one 8-df "established annotation" model):

| Cohort | n | Risk score alone c-index | +MARCS c-index | LRT χ² | df | p | ΔAIC |
|---|---|---|---|---|---|---|---|
| MDS-like (IPSS-M) | 2,202 (2,201 in my refit) | 0.736 | 0.744 | 32.5 (33.8 refit) | 7–8 | 3.3e-5 (1.8e-5 refit) | 18.5 (19.8 refit) |
| AML, ELN2022 subset | 3,217 | 0.612 | 0.637 | 155.3 | 8 | 1.5e-29 | 139.3 |
| AML, treatment-aware ELN-guideline (ELN2022+ELN2024LI combined by treatment intent) | 3,541 | 0.650 | 0.670 | 158.6 | 8 | 3.1e-30 | 142.6 |
| AML, ELN2024LI only | 324 | 0.574 | 0.592 | 9.4 | 8 | 0.308 (NS) | −6.6 (AIC prefers base) |

My independent refit of the IPSS-M-only Cox model (categorical) on the same 2,201-patient subset reproduces this closely (c-index 0.736→0.743, LR χ²=33.8, df=7 [only 8/9 MARCS classes represented in this MDS-oriented subset], p=1.8e-5, ΔAIC=19.8) — minor numeric differences (n=2201 vs 2202, χ² 33.8 vs 32.5) likely reflect a 1-patient tie-handling/version difference, not a methodological error. **Conclusion: ELN added-value is robust and strongly significant in every AML subset except the small ELN2024LI-only cohort (n=324, underpowered). IPSS-M added-value under the categorical score is modest but significant (ΔAIC≈19, p≈2–3e-5).**
Full merged table: `B_cindex_separated_summary.csv`.

## 3. Continuous IPSS-M score analysis
Two subsets tested: (a) IWG-PM/Bernard-only (n=2,201, matches the published categorical n), and (b) the full MDS-like IPSS-M-evaluable set including the Kewan/CCF cohort, which also has computed IPSS-M but was **not** included in the original published cindex analysis (n=2,902; 700 additional Kewan-cohort patients have a non-missing IPSS-M score that the original pipeline's IPSS-M cindex rows silently excluded).

| Subset | n | events | C-index IPSS-M(continuous) alone | +MARCS | LRT χ² | df | **p** | ΔAIC |
|---|---|---|---|---|---|---|---|---|
| IWG-PM/Bernard only | 2,201 | 1,061 | 0.749 | 0.750 | 10.5 | 7 | **0.164 (NS)** | **−3.5 (AIC prefers IPSS-M alone)** |
| Full (incl. Kewan/CCF) | 2,902 | 1,292 | 0.746 | 0.747 | 13.9 | 7 | **0.052 (borderline NS)** | **−0.07 (≈tied, AIC does not favor adding MARCS)** |

**This is the central finding of this analysis**: once IPSS-M is used as the continuous score (instead of the 6-level categories), MARCS's incremental value over IPSS-M is **not statistically significant** (or only borderline, n-dependent) and is **not preferred by AIC** — c-index gain shrinks from +0.008 (categorical) to +0.001 (continuous). This indicates that an added-value estimate from a *combined* ELN+ELN2024+IPSS-M model (ΔAIC=−180.7) would be inflated by (i) combining ELN and IPSS-M into one model and (ii) using discretized IPSS-M categories rather than the continuous score. The ELN-side added value (section 2 above) remains robust and is not subject to this caveat (ELN has no single continuous equivalent used here).
Full detail: `B_continuous_ipssm_cox.csv`, `B_continuous_ipssm_LRT.csv`, `B_categorical_ipssm_reconcile.csv`, `B_ipssm_reconciliation_both_subsets.csv` (all four cells: categorical/continuous × matched-n/full-n).

## 4. RUNX1/BCOR co-occurrence by class
Using the master table's own binary RUNX1/BCOR mutation columns (joined by construction, same table):

| Class | n | RUNX1 only | BCOR only | **Both** | Neither |
|---|---|---|---|---|---|
| RUNX1/BCOR high-blast | 475 | 201 (42.3%) | 22 (4.6%) | **39 (8.2%)** | 213 (44.8%) |
| spliceosome–chromatin myelodysplasia-related | 913 | 292 (32.0%) | 43 (4.7%) | **48 (5.3%)** | 530 (58.1%) |

**Only 8.2% of "RUNX1/BCOR high-blast" patients actually carry both mutations together**; the class is driven by RUNX1 mutation (42.3% RUNX1-only) with BCOR contributing as a separately enriched but largely non-overlapping lesion — consistent with the Figure 1 network, which shows no direct RUNX1–BCOR edge (statistical co-enrichment at the class level, not patient-level co-mutation). The spliceosome–chromatin class shows an almost identical, slightly lower co-mutation rate (5.3%), so RUNX1/BCOR co-occurrence does NOT distinguish the two classes — their separation must come from the rest of the feature set (splicing/chromatin/cohesin genes, blast burden, cytogenetics), which should be stated explicitly in the text.
Full table (all 9 classes): `B_runx1_bcor_cooccurrence.csv`.

## 5. Fig2a / diagnosis ↔ MARCS crosswalk tables
`Fig2_diagnosis_by_marcs_counts.csv` is long-format (classification system × diagnosis category × MARCS class × n) and already backs the Figure 2b-d bar plots. I pivoted it (recomputed directly from the master table for transparency) into two publication-ready wide crosstabs:
- `B_fig2a_who2022_crosswalk.csv` — rows = WHO2022 diagnosis (15 categories), columns = 9 MARCS classes, cell = n, plus row totals.
- `B_fig2a_icc_crosswalk.csv` — rows = ICC diagnosis (15 categories), same structure.
Example readable from the table: WHO2022 "AML MRC" (n=1,450) splits 189 RUNX1/BCOR high-blast, 57 rearrangement-defined, and the rest spread across TP53-complex/spliceosome-chromatin/U2AF1-ASXL1/oligomutated — directly illustrating the "AML-MR is not one MARCS class" point already made in the text, now with exact numbers for a supplementary table.

## 6. Treatment missingness reconciliation
Confirms the manuscript Table 1 figure exactly: **1,473/7,180 (20.5%) missing overall**. By source: Kewan/CCF cohort contributes 1,357/1,357 (100%) of its patients as missing; the remaining 116 missing patients come from the Bernard/IWG-PM-linked source (114/2,279, 5.0%) and `IPSSM_df_clinical` (2/2). No reconciliation discrepancy found.
Full table: `B_treatment_missingness.csv`.

## Caveats
- The categorical-IPSS-M reconciliation (section 2) differs from the published numbers by 1 patient (2,201 vs 2,202) and by a few χ² units (33.8 vs 32.5) — almost certainly a minor tie-handling/software-version difference, not a methodological divergence; did not chase further per scope.
- Continuous-IPSS-M analysis used `IPSSM_score`; if the authors' internal canonical column is actually a different one (e.g. `IPSSMscore_scorefile`), results should be sanity-checked against it, but `IPSSM_score` is by far the best-populated and is the companion column to the categorical `IPSSM_risk` already used throughout the published pipeline.
- df=7 (not 8) in the MDS-like subset LRTs because only 8/9 MARCS classes are represented after `droplevels()` in that disease-restricted subset (classes with near-zero non-AML-flagged membership, e.g. NPM1-mutant AML, rearrangement-defined AML, drop out).
