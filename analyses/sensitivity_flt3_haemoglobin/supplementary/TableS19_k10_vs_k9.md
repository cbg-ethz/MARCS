# Supplementary Table S19 (28 Nov 2026): the ten-class solution compared with the nine MARCS classes

The ten-class solution was fitted with the same settings as the published nine-class model (best of 100 restarts) and is reported as a sensitivity analysis; BIC favored ten clusters (Supplementary Figure S1). Agreement with the nine classes: ARI 0.69. Rows: nine MARCS classes; columns: ten-class clusters (numbering of the ten-class fit).

**A. Cross-tabulation (patients)**

| MARCS class (k=9) | k10-1 | k10-2 | k10-3 | k10-4 | k10-5 | k10-6 | k10-7 | k10-8 | k10-9 | k10-10 | Total |
|---|---|---|---|---|---|---|---|---|---|---|---|
| fusion-enriched AML | 8 | · | · | 42 | · | · | 751 | · | 69 | · | 870 |
| TET2-dominant low-blast | 1 | 71 | · | 59 | 223 | · | 2 | 3 | 3 | 158 | 520 |
| secondary-type AML | 540 | 18 | 3 | 46 | 2 | 21 | 50 | 75 | 158 | · | 913 |
| ASXL1-dominant dysplastic | 4 | 338 | · | 10 | 4 | · | · | · | 4 | 3 | 363 |
| NPM1-mutant AML | 20 | · | · | · | · | 1092 | 2 | 31 | · | · | 1,145 |
| SF3B1-dominant low-blast MDS | 1 | 17 | · | 3 | 12 | · | · | · | 3 | 1157 | 1,193 |
| TP53-complex | 5 | 6 | 539 | 21 | · | · | 3 | · | 37 | 2 | 613 |
| oligomutated | 6 | 61 | 4 | 800 | 26 | 3 | 1 | 82 | 14 | 91 | 1,088 |
| SRSF2-dominant | 118 | 5 | · | 2 | 282 | 1 | · | 58 | 8 | 1 | 475 |
| Total | 703 | 516 | 546 | 983 | 549 | 1,117 | 809 | 249 | 296 | 1,412 | 7,180 |

**B. Ten-class clusters: main nine-class source and most enriched features** (feature frequency in the cluster vs all other patients)

| k=10 cluster | n | Largest nine-class source (share of cluster) | Jaccard with that class | Most enriched features |
|---|---|---|---|---|
| k10-1 | 703 | secondary-type AML (77%) | 0.50 | RUNX1 51% vs 9%; SRSF2 32% vs 12%; FLT3 34% vs 15%; +8 18% vs 7%; NRAS 19% vs 9% |
| k10-2 | 516 | ASXL1-dominant dysplastic (66%) | 0.62 | ASXL1 74% vs 11%; U2AF1 38% vs 4%; EZH2 28% vs 3%; TET2 43% vs 21%; RUNX1 28% vs 12% |
| k10-3 | 546 | TP53-complex (99%) | 0.87 | complex karyotype 97% vs 4%; TP53 84% vs 2%; −5/del(5q) 63% vs 2%; −7/del(7q) 42% vs 5%; −17/del(17p) 29% vs 0% |
| k10-4 | 983 | oligomutated (81%) | 0.63 | U2AF1 11% vs 5%; BCOR 6% vs 4%; −7/del(7q) 9% vs 7%; MPL 2% vs 1%; IDH1 5% vs 5% |
| k10-5 | 549 | SRSF2-dominant (51%) | 0.38 | SRSF2 97% vs 7%; TET2 57% vs 19%; ASXL1 46% vs 13%; RUNX1 33% vs 11%; STAG2 24% vs 5% |
| k10-6 | 1,117 | NPM1-mutant AML (98%) | 0.93 | NPM1 96% vs 1%; FLT3 61% vs 8%; DNMT3A 52% vs 14%; PTPN11 15% vs 3%; IDH2 16% vs 7% |
| k10-7 | 809 | fusion-enriched AML (93%) | 0.81 | inv(16) 21% vs 0%; t(8;21) 20% vs 0%; CEBPA 18% vs 3%; FLT3 28% vs 15%; KIT 13% vs 1% |
| k10-8 | 249 | SRSF2-dominant (33%) | 0.09 | IDH2 100% vs 5%; DNMT3A 55% vs 18%; SRSF2 33% vs 13%; STAG2 19% vs 6%; BCOR 9% vs 4% |
| k10-9 | 296 | secondary-type AML (53%) | 0.15 | −7/del(7q) 36% vs 6%; NRAS 35% vs 9%; PTPN11 21% vs 4%; t(v;11) 16% vs 1%; KRAS 18% vs 3% |
| k10-10 | 1,412 | SF3B1-dominant low-blast MDS (82%) | 0.80 | SF3B1 51% vs 4%; TET2 30% vs 20%; ZRSR2 8% vs 2%; JAK2 7% vs 2%; MPL 2% vs 1% |

**Summary.** Eight ten-class clusters correspond mainly to a single MARCS class (Jaccard 0.38–0.93). The *TET2*-dominant low-blast class has no counterpart: its 520 patients are split mainly across k10-5 (223), k10-10 (158), k10-2 (71) and k10-4 (59). Two new clusters emerge: k10-8 (n=249; *IDH2* 100%, *DNMT3A* 55%) and k10-9 (n=296; −7/del(7q) 36%, *NRAS* 35%, *PTPN11* 21%, *KRAS* 18%). k10-8 draws on oligomutated (82), secondary-type AML (75) and SRSF2-dominant (58) patients; k10-9 mainly on secondary-type AML (158) and fusion-enriched AML (69). Sources: nov14/code/results/class_resolution/k9_by_k10_counts.csv and agreement.csv; nov14/code/pipeline/core_analyses/tables/B4_k10_*.csv.
