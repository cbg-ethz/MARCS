# Sub-structure within SRSF2-mutated myeloid disease

In the manuscript: Results (SRSF2 paragraph), Discussion, Supplementary Methods S-M6 and Supplementary
Table S24 of the v4 presubmission documents.

Outputs of `04_subcharacterisation.R` (discovery), `05_public_validation.py` / `06_public_validation.R`
(independent public cohorts) and `07_subgroup_figure.R` (`figures/SRSF2_subgroups.pdf`).

## Cohorts

| | patients | SRSF2-mutated | use |
|---|---|---|---|
| Discovery (Tazi, IWG-PM, Kewan) | 7,180 | 980 (453 in SRSF2-dominant) | co-mutation effects, diagnosis, survival |
| IWG-PM public release (cBioPortal `mds_iwg_2022`) | 2,281 | 379 with allele fractions | clonal order |
| MSK (`mds_mskcc_2020`) | 4,231 | 415 (29 CMML, 134 MDS, 215 AML); 157 with allele fractions | independent diagnosis and clonal order |
| Beat AML (`aml_ohsu_2022`) | 878 | 109, all with allele fractions; 104 with survival | independent survival and clonal order |

MSK and Beat AML were not used to learn or validate the MARCS classes; they test the sub-structure only. MSK has no
recorded sex, so allele fractions of X-linked genes (*STAG2*, *BCOR*, *ZRSR2*, *PHF6*) are not halved there and are
excluded from the clonal-order summary for that cohort. Some overlap of contributing centers with IWG-PM cannot be
excluded.

## What the co-mutations do

Overall survival within SRSF2-dominant disease, adjusted for age, sex and disease stage, cohort as stratum
(`S1_comutation_OS_within_SRSF2.csv`), with the independent estimate in SRSF2-mutated Beat AML
(`E3_public_BeatAML_OS.csv`):

| Co-mutation | Discovery HR (95% CI), q | Beat AML HR (95% CI) | Direction |
|---|---|---|---|
| *NRAS* | 1.68 (1.23–2.31), q=0.018 | 1.60 (0.81–3.16) | adverse, replicated |
| RAS pathway | 1.46 (1.14–1.88), q=0.018 | 1.79 (1.00–3.22) | adverse, replicated |
| *STAG2* | 1.40 (1.12–1.76), q=0.018 | 1.86 (1.04–3.33) | adverse, replicated |
| *ETV6* | 1.85 (1.19–2.87), q=0.023 | not evaluable (<5 carriers) | adverse |
| *IDH2* | 0.78 (0.61–0.99), q=0.11 | 0.57 (0.34–0.94) | favorable, replicated |
| *ASXL1*, *RUNX1*, *BCOR*, *TET2*, *DNMT3A*, +8 | no effect | no effect | neutral within the class |

Mutually adjusted within the class, only *STAG2* (1.42, 1.12–1.81) and *ETV6* (1.77, 1.09–2.87) remain
(`S1b_comutation_OS_multivariable.csv`); *ASXL1* and *RUNX1* carry no prognostic weight once the class is fixed,
although both are adverse among SRSF2-mutated patients overall — they are part of what defines the class.

## What the co-mutations mark

Diagnosis is confounded with cohort inside the class (AML is almost all Tazi, CMML and MDS/AML are IWG-PM only), so
every contrast is made within one cohort (`S2_comutation_by_diagnosis_adjusted.csv`).

- **Monocytic (CMML) axis.** Among all SRSF2-mutated IWG-PM patients, CMML versus MDS: *TET2* OR 3.31 (1.82–6.02,
  q=0.001), RAS pathway OR 2.48 (1.37–4.51, q=0.012), *STAG2* OR 0.11 (0.03–0.38, q=0.002). MSK independently:
  *TET2* OR 4.21 (1.60–12.5, q=0.030), *JAK2* OR 10.3 (1.40–120), *STAG2* OR 0.18 (p=0.08), RAS OR 1.51 (ns)
  (`E2_public_MSK_CMML_vs_MDS.csv`). Within SRSF2-dominant disease alone, where *TET2*-dominant cases have been
  removed by the classifier, RAS remains the monocytic marker (OR 5.49, 1.88–16.0, q=0.015).
- **Dysplastic (MDS) axis.** *STAG2* is the clearest MDS-typical lesion in both cohorts; *ASXL1*, *RUNX1* and *BCOR*
  follow it.
- **Blast progression.** Within IWG-PM, MDS/AML (10–19% blasts) versus MDS: *CEBPA* OR 4.55 (1.61–12.9, q=0.055),
  with *STAG2* and *ASXL1* trending upward; no lesion reaches q<0.05, so blast stage is not marked by a single gene.
- **Mutual exclusivity.** *TET2* and *IDH2* almost never co-occur in the class (OR 0.10, q=2×10⁻¹⁷;
  `S3_comutation_cooccurrence.csv`), as do *RUNX1* and *IDH2* (OR 0.29) and *ASXL1* and *DNMT3A* (OR 0.17);
  *ASXL1* with *STAG2* (OR 3.09) and *BCOR* with *STAG2* (OR 2.94) go together.

## Clonal order

Allele fractions in three cohorts (`E1_public_clonal_order.csv`, `V2_SRSF2_partner_clonal_order.csv`):
*SRSF2* is the largest clone in 49% of SRSF2-dominant IWG-PM patients, 58% at MSK and 39% in Beat AML. Partners are
mostly smaller than *SRSF2*: RAS pathway (79% at MSK, 65% in Beat AML, 81% for *NRAS* in IWG-PM), *SETBP1* (88% in
Beat AML), *ASXL1* (66% MSK, 59% Beat AML), *BCOR*, *STAG2*, *RUNX1* (66% at MSK, although *RUNX1* is larger in half
of Beat AML cases). *TET2* and *IDH2* are the exception: they are co-clonal or larger than *SRSF2*
(*TET2* larger in 45% of Beat AML and 18% at MSK; in the discovery data *TET2* is the larger clone in 36% of
TET2-dominant versus 13% of SRSF2-dominant patients, OR 3.8, P=0.0009).

**Transformation.** In the 187 IWG-PM members with recorded transformation (55 events), no co-mutation reached
q<0.05 for cause-specific AML transformation (`S5_comutation_transformation_IWGPM.csv`); *IDH1/IDH2* was the closest
(HR 1.69, 0.98–2.93, p=0.061). The branches therefore separate survival, not measured transformation risk, in these
numbers.

## Proposed mechanism

*SRSF2* P95 mutation is the trunk: present at clonal allele fraction, near-universal in the class, and with the same
hotspot across clonal cytopenia, MDS and AML. What follows it decides the disease, and three branches are visible:

1. **Epigenetic branch — *TET2* with, or before, *SRSF2*.** The two lesions are co-clonal, the combination is
   enriched in CMML in two independent cohorts, and it carries monocytic differentiation and the longest survival
   (50 versus 26 months in SRSF2-mutated CMML by class). MARCS assigns these patients to TET2-dominant disease, which
   is why the SRSF2-dominant class itself is *TET2*-poor. *IDH2* occupies the same functional slot through
   2-hydroxyglutarate-mediated TET inhibition, which fits its near-perfect mutual exclusivity with *TET2* — but it
   arrives with higher blasts and more AML, and is the only co-mutation associated with *better* survival in both the
   discovery data and Beat AML.
2. **Chromatin and cohesin branch — *STAG2*, *ASXL1*, *BCOR*, *RUNX1*.** Subclonal to *SRSF2*, strongly
   co-occurring with each other, MDS-typical rather than monocytic, and the core of SRSF2-dominant disease.
   *STAG2* is the one that still shortens survival once the class is fixed, in both cohorts: a cohesin hit on an
   *SRSF2* background marks the dysplastic trajectory that progresses through increasing blasts.
3. **Proliferative branch — RAS pathway, late and subclonal.** The most consistently subclonal partner in all three
   cohorts, adverse in both survival datasets, and the lesion that marks monocytic and leukaemic presentation inside
   the class. It reads as the terminal expansion rather than a disease-defining event.

So the class is one trunk with three exits: *TET2*/*IDH2* epigenetic, cohesin–chromatin dysplastic, RAS proliferative.
The clinical consequence is that *SRSF2* itself is not the prognostic variable — the branch is. Within SRSF2-mutated
disease, *STAG2* and RAS-pathway mutations identify the patients who do badly and *IDH2* those who do not, which is
also where a targeted option exists.

## Caveats

These analyses are exploratory and were not pre-planned. Gene panels differ between cohorts, allele fractions are
single-timepoint and read-count-based (not corrected for copy number or clonal purity), so "clonal order" is an
inference about relative clone size, not a demonstrated sequence. Treatment is not recorded at MSK and only partly in
the discovery cohorts. The Beat AML estimates come from 104 patients and 73 deaths; none survives multiplicity
correction on its own, and the argument rests on the direction being the same in independent data.
