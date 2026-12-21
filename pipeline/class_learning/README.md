# Class learning: input matrix, model fit, leave-one-cohort-out and blast-free refits

## Model

```r
set.seed(seed)
clustNet::get_clusters(X, k_clust = 9, n_bg = 2, quick = FALSE, EMseeds = 1,
                       bdepar = list(chi = 0.5, edgepf = 8))
```

The two background covariates (`n_bg = 2`) are AGE and SEX, the last two columns of the input. Diagnoses, treatment and
outcomes are not inputs. The frozen nine-class model is `data/marcs_9k.rds` (also `data/source/marcs_9k.rds`).

## Input

`00_build_input.R` rebuilds the 7,180 × 50 input matrix from the release matrix in `data/raw/`, dropping `ID`, `OS`,
`OS_STATUS`, `WHO_2016`, `WHO_2022`, `ICC`, `ELN2022_IPSSM` and `t(15;17)`, and checks that the result is identical to
`marcs_9k.rds$data` (log in `data/BUILD_LOG.txt`). Outputs: `data/marcs_input_7180.csv` (ID + 50 features) and
`data/cohort_and_published_class.csv`. Cohort follows the ID namespace: `PD*` Tazi (3,542), `CCF_*` Kewan (1,357),
`E-H-*` / `I-H-*` IWG-PM (2,281).

## Refit configurations (Supplementary Methods S-M14, Supplementary Table S16)

| Config | Training set | n | Features |
|---|---|---|---|
| `LOCO_Tazi` | IWG-PM + Kewan | 3,638 | 50 |
| `LOCO_IWGPM` | Tazi + Kewan | 4,899 | 50 |
| `LOCO_Kewan` | Tazi + IWG-PM | 5,823 | 50 |
| `NOBLAST` | all | 7,180 | 49 (`BM_BLASTS` removed) |
| `REPRO` | all | 7,180 | 50 (same-input repeat fit) |

## Run (SLURM cluster)

```bash
Rscript --vanilla 00_build_input.R          # input matrix and checks
Rscript --vanilla check_env.R               # packages, data and configurations
bash prepare_launcher.sh 20                 # 20 restarts per configuration plus REPRO
bash launcher.sh
./status.sh
Rscript --vanilla collect_best.R            # return/: best_<config>.rds, seed_summary.csv, all_seed_memberships.csv
```

Each job takes 5–10 h on one core (the full 7,180-patient fit about 10 h); memory and time can be set with `MARCS_MEM` and
`MARCS_TIME`. `post_refits_local.R` then assigns the held-out patients, matches labels to the frozen classes (Hungarian
matching) and computes ARI, per-class Jaccard, the held-out × reference heatmap (Supplementary Figure S18) and the held-out
class association with overall survival. Results returned from the cluster are in `return/`.
