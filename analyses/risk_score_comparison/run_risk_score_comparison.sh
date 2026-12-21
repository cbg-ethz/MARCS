#!/usr/bin/env bash
# MARCS versus IPSS-M / ELN2022 / ELN2024. Run from analyses/risk_score_comparison.
# Needs R (survival, splines, parallel) and Python 3 (pandas).
set -euo pipefail
cd "$(dirname "$0")"
# 1. all 30 populations, 200 bootstrap resamples (about 1 h on 2 cores)
TAXCOMP_B=200 Rscript code/13_score_vs_MARCS.R
# 2. the six populations used in the Abstract, 500 resamples; written with suffix _E1-E2-E3-E5-E9-M7
TAXCOMP_B=500 TAXCOMP_ONLY=E1,E2,E3,E5,E9,M7 Rscript code/13_score_vs_MARCS.R
TAXCOMP_B=500 TAXCOMP_ONLY=M7b Rscript code/13_score_vs_MARCS.R
# 3. replace those six populations (and add M7b) in SV1-SV4 with the 500-resample results
python3 - <<'PY'
import pandas as pd
ids=["E1","E2","E3","E5","E9","M7"]; sfx="_E1-E2-E3-E5-E9-M7"; R="results/score_vs_MARCS/"
order=[f"M{i}" for i in range(1,8)]+["M7b"]+[f"M{i}" for i in range(8,18)]+[f"E{i}" for i in range(1,11)]+["L1","L2","L3"]
for f in ["SV1_model_performance","SV2_paired_differences","SV3_likelihood_ratio_tests","SV4_pooling_maps"]:
    a=pd.read_csv(R+f+".csv"); b=pd.concat([pd.read_csv(R+f+sfx+".csv"), pd.read_csv(R+f+"_M7b.csv")]); ids2=ids+["M7b"]
    c=pd.concat([a[~a.pop_id.isin(ids2)],b]); c["o"]=c.pop_id.map({k:i for i,k in enumerate(order)})
    c.sort_values("o",kind="stable").drop(columns="o").to_csv(R+f+".csv",index=False)
PY
# 4. summaries
python3 code/13b_summarise_score_vs_MARCS.py > results/score_vs_MARCS/summary.txt
