# Refit without genetically defined AML (alternative A, 13 Nov 2026)

Question: does learning MARCS **without** the 1,683 patients with a WHO 2022 AML entity that requires no blast threshold
(NPM1 1,143; CBFB::MYH11 174; RUNX1::RUNX1T1 163; KMT2A 122; MECOM 48; DEK::NUP214 33 — Tazi 1,637, IWG-PM 33, Kewan 13)
change the classes of the remaining 5,497 patients?

## Run on Euler
Layout: this folder next to `pipeline/class_learning/` (it reads `../../../pipeline/class_learning/data/marcs_9k.rds` and
`marcs_input_7180.csv`; override with `export MARCS_REFIT_BASE=/path`). Everything is run from this folder.

```sh
cd /cluster/work/bewi/members/mroncador/marcs/euler_refit_noGenAML
# 0. copy the module/conda lines of ../../../pipeline/class_learning/job_LOCO_Tazi_dropconst.sh into job_array_noGenAML.sh
Rscript --vanilla 01_build_input_noGenAML.R      # must print "row order verified ... TRUE"; logs dropped constant columns
mkdir -p logs && sbatch job_array_noGenAML.sh       # 240 tasks
Rscript --vanilla 03_evaluate_noGenAML.R          # after all tasks finish
```

Design (fixed before fitting):
- **k = 7**, 100 restarts: the 9 published classes minus the two classes made mostly of genetically defined AML
  (NPM1-mutant 96%, fusion-enriched 53%); primary comparison.
- **k = 5…12**, 20 restarts each: information-criterion check. If the clustNet object does not store AIC, run the
  published `local/BIC_AIC/BIC.R` on `data/input_noGenAML.rds` (chi = 0.5) instead.
- Same clustNet settings as the published fit (n_bg = 2, quick = FALSE, EMseeds = 1, chi = 0.5, edgepf = 8);
  columns constant after exclusion are dropped and logged (as in LOCO_Tazi).

Outputs (`results/`): N1 restarts/IC by k; N2 ARI vs frozen (all retained; and excluding patients frozen in
NPM1-mutant/fusion-enriched); N3 Jaccard per class; N4 matched-class profile concordance; N5 crosstab; N6 labels;
N7 projection of the excluded genetically defined AML onto the refit (where would a model that never saw them place them).

Pre-declared reading (calibrated on the instability already reported, not on an absolute cut-off):
compare ARI (patients not frozen in NPM1-mutant/fusion-enriched) with (i) the agreement of the two best published restarts
(68 vs 75, ARI 0.915), (ii) the restart-to-restart agreement of this configuration (N1b), and (iii) the NOBLAST refit
(0.61) and LOCO refits (0.29–0.55). "Not materially changed" = ARI within the restart-to-restart range of (i)/(ii) and
matched-class profile correlation ≥ 0.9. An ARI near the NOBLAST/LOCO values would mean the classes depend on the
learning sample as much as on any input change; this must then be reported as such, not as an effect of the AML entities.
Then copy `results/N6_k7_labels_retained.csv` back to `../data/` and run `../code/10_refit_tazi_compare.R`.
