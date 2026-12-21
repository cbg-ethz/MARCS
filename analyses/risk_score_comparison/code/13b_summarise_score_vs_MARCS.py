"""Summarise 13_score_vs_MARCS.R: one row per population x comparison x adjustment level, plus a compact wide view."""
import sys, pandas as pd, numpy as np
R = "results/score_vs_MARCS/"
d = pd.read_csv(R + "SV2_paired_differences.csv")
m = pd.read_csv(R + "SV1_model_performance.csv")
lr = pd.read_csv(R + "SV3_likelihood_ratio_tests.csv")
LV = {"L0": "none", "L1": "age", "L2": "age+sex", "L3": "+blasts", "L4": "+counts"}
d = d[d.metric.isin(["C", "IPA"])].copy()
d["sig"] = np.where(d.ci_lo > 0, "MARCS better", np.where(d.ci_hi < 0, "score better", "similar"))
d.loc[d.B == "base", "sig"] = np.where(d.loc[d.B == "base", "ci_lo"] > 0, "adds", "no gain")
d["txt"] = d.apply(lambda r: f"{r.diff_corrected:+.3f} ({r.ci_lo:+.3f} to {r.ci_hi:+.3f})", axis=1)
n = m.drop_duplicates("pop_id")[["pop_id", "n", "deaths"]]
d = d.merge(n, on="pop_id")
d.to_csv(R + "SV5_differences_annotated.csv", index=False)

# compact: C only; head-to-head (MARCS vs score) and added value (MARCS+score vs score), all levels
c = d[d.metric == "C"]
rows = []
for (pid, pop, a, b), g in c.groupby(["pop_id", "population", "A", "B"], sort=False):
    kind = "MARCS vs nothing" if b == "base" else ("MARCS replaces score" if a == "MARCS" else "MARCS added to score")
    r = {"pop_id": pid, "population": pop, "n": g.n.iloc[0], "events": g.deaths.iloc[0], "comparison": kind, "score": b if b != "base" else "—"}
    for _, x in g.iterrows():
        r[LV[x.level]] = x.txt + ("  *" if x.sig in ("MARCS better", "adds") else ("  †" if x.sig == "score better" else ""))
    rows.append(r)
w = pd.DataFrame(rows)
w.to_csv(R + "SV6_C_differences_wide.csv", index=False)

# headline: every situation in which MARCS beats the score (C or IPA) or adds to it
hl = d[(d.B != "base") & (d.ci_lo > 0)][["pop_id", "population", "n", "deaths", "metric", "level", "A", "B", "txt"]]
hl["level"] = hl.level.map(LV)
hl.to_csv(R + "SV7_where_MARCS_is_better_or_adds.csv", index=False)
print(w.to_string(max_colwidth=60))
print("\nWHERE MARCS IS BETTER THAN / ADDS TO THE SCORE (95% interval above 0):")
print(hl.to_string(max_colwidth=50))
