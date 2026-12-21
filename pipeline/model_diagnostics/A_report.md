ClusterNum -> MARCS_class mapping (from master table, modal class per ClusterNum):
  1 -> rearrangement-defined AML
  2 -> low-blast myelodysplastic/CMML-like
  3 -> spliceosome–chromatin myelodysplasia-related
  4 -> U2AF1/ASXL1 dysplastic
  5 -> NPM1-mutant AML
  6 -> SF3B1-dominant low-blast MDS
  7 -> TP53-complex
  8 -> oligomutated MDS/AML
  9 -> RUNX1/BCOR high-blast

=== Assignment ambiguity (N=7180) ===
Median (IQR) top-1 posterior probability: 0.955 (0.752-0.996)
% patients with top-1 posterior <0.5: 5.79% (n=416)
% patients with margin (top1-top2) <0.1 ('ambiguous'): 6.32% (n=454)

Ambiguity by class (sorted by %margin<0.1 desc):
  SF3B1-dominant low-blast MDS                            n=1193  %top1<0.5=6.5  %margin<0.1=11.6
  rearrangement-defined AML                               n= 870  %top1<0.5=9.8  %margin<0.1=8.5
  oligomutated MDS/AML                                    n=1088  %top1<0.5=8.3  %margin<0.1=8.3
  low-blast myelodysplastic/CMML-like                     n= 520  %top1<0.5=8.7  %margin<0.1=8.1
  spliceosome–chromatin myelodysplasia-related          n= 913  %top1<0.5=7.4  %margin<0.1=6.6
  U2AF1/ASXL1 dysplastic                                  n= 363  %top1<0.5=3.9  %margin<0.1=3.6
  RUNX1/BCOR high-blast                                   n= 475  %top1<0.5=1.7  %margin<0.1=3.2
  TP53-complex                                            n= 613  %top1<0.5=2.3  %margin<0.1=2.0
  NPM1-mutant AML                                         n=1145  %top1<0.5=1.3  %margin<0.1=0.9

=== Bernard overlap ===
Patients present in both master table and Bernard_IWG-PM_MDS.csv with non-missing MOLECULAR_GROUP: n=2279
(Methods text states IWG-PM MDS cohort = 2,281 patients)
Adjusted Rand Index (MARCS vs Bernard MOLECULAR_GROUP): 0.2540
Adjusted Mutual Information: 0.2866
Normalized Mutual Information: 0.2945

=== Reclassification vs Bernard taxonomy ===
Overall: 834/2279 (36.6%) patients assigned by MARCS to a class other than their Bernard group's modal MARCS class
Per Bernard group:
  SF3B1                n= 373  modal_MARCS=SF3B1-dominant low-blast MDS                   discordant=  30 (8.0%)
  bi-TET2              n= 290  modal_MARCS=low-blast myelodysplastic/CMML-like            discordant=  96 (33.1%)
  TP53-complex         n= 256  modal_MARCS=TP53-complex                                   discordant=  62 (24.2%)
  IDH-STAG2            n= 217  modal_MARCS=RUNX1/BCOR high-blast                          discordant= 101 (46.5%)
  mNOS                 n= 183  modal_MARCS=oligomutated MDS/AML                           discordant=  97 (53.0%)
  CCUS-like            n= 164  modal_MARCS=oligomutated MDS/AML                           discordant=  91 (55.5%)
  No-event             n= 140  modal_MARCS=SF3B1-dominant low-blast MDS                   discordant=  55 (39.3%)
  "-7/SETBP1"          n= 108  modal_MARCS=U2AF1/ASXL1 dysplastic                         discordant=  78 (72.2%)
  BCOR/L1              n=  89  modal_MARCS=oligomutated MDS/AML                           discordant=  46 (51.7%)
  EZH2-ASXL1           n=  84  modal_MARCS=U2AF1/ASXL1 dysplastic                         discordant=   9 (10.7%)
  del(5q)              n=  71  modal_MARCS=oligomutated MDS/AML                           discordant=  28 (39.4%)
  DDX41                n=  69  modal_MARCS=oligomutated MDS/AML                           discordant=  31 (44.9%)
  U2AF1-157            n=  54  modal_MARCS=U2AF1/ASXL1 dysplastic                         discordant=  19 (35.2%)
  SRSF2                n=  49  modal_MARCS=low-blast myelodysplastic/CMML-like            discordant=  28 (57.1%)
  U2AF1-34             n=  47  modal_MARCS=oligomutated MDS/AML                           discordant=  24 (51.1%)
  AML-like             n=  43  modal_MARCS=oligomutated MDS/AML                           discordant=  20 (46.5%)
  ZRSR2                n=  29  modal_MARCS=low-blast myelodysplastic/CMML-like            discordant=  15 (51.7%)
  der(1;7)             n=  13  modal_MARCS=oligomutated MDS/AML                           discordant=   4 (30.8%)

=== Prognostic value of MARCS-driven discordance (Cox OS, adjusted for Bernard MOLECULAR_GROUP), n=2279 ===
HR (discordant vs concordant) = 0.889 (95% CI 0.779-1.014), p = 0.08016

=== LRT: Bernard alone vs Bernard+MARCS (style matching added_value_LRT_AIC.csv) ===
LR chi-sq = 73.63, df = 8, p = 9.278e-13, delta_AIC(base-extended) = 57.6
C-index: Bernard alone = 0.6804; Bernard+MARCS = 0.6977; delta = 0.0173

=== k-selection evidence (from SuppS1_BIC_k_selection.csv) ===
Raw BIC by k at chi=0.001 (lower is better):
  k= 5  raw_BIC=175092.13  delta_BIC(vs min)=100.00
  k= 6  raw_BIC=174568.29  delta_BIC(vs min)=100.00
  k= 7  raw_BIC=174138.04  delta_BIC(vs min)=100.00
  k= 8  raw_BIC=173821.52  delta_BIC(vs min)=36.18
  k= 9  raw_BIC=173791.63  delta_BIC(vs min)=6.30
  k=10  raw_BIC=173785.33  delta_BIC(vs min)=0.00
  k=11  raw_BIC=173813.30  delta_BIC(vs min)=27.96
  k=12  raw_BIC=173903.75  delta_BIC(vs min)=100.00
  k=13  raw_BIC=173941.72  delta_BIC(vs min)=100.00
Global BIC minimum at k=10 (raw_BIC=173785.33); k=9 is only 6.30 higher (below conventional strong-evidence threshold of 10)
k=11 is 27.96 higher than the minimum -> clearly worse, supporting 9-10 as the plateau and k=9 as the parsimonious, most interpretable choice within it

Sanity check element ordering: output[[5]] testBIC=173791.63 (expect k=9,chi=0.001 ~173791.63); output[[6]] testBIC=173785.33 (expect k=10,chi=0.001 ~173785.33)
k=9 vs k=10 cluster crosstab written to A_k9_vs_k10_crosstab.csv (NOTE: this is from a different/independent BIC_AIC run, cluster numeric IDs are NOT guaranteed to align with the final marcs_9k.rds labels used in the manuscript -- use only to see WHICH k=9 cluster number's patients split across two k=10 clusters, not to map onto manuscript class names without further checking)
  k9 cluster 2 (n=725) splits across k10 clusters: 1:104, 2:12, 4:574, 5:16, 7:2, 8:4, 9:13
