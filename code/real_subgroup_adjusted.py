#!/usr/bin/env python3
"""Organ-specific (burden-adjusted) patient-feature effects: Mantel-Haenszel odds ratio of organ involvement with vs without a feature,
stratified by the number of OTHER recorded distant sites (0,1,2,3,4+). Separates 'more metastases overall' (which the model can express
only through its single per-run frailty on shedding) from 'a different organ pattern' (which the model cannot express at all, one
parameter set per cancer type). Robins-Breslow-Greenland 95% CI; Benjamini-Hochberg q across all tests."""
import os, math, numpy as np, pandas as pd
from scipy.stats import norm
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); D = os.path.join(B, "data")
T = pd.read_csv(os.path.join(D, "patients_clean_model_types.csv"))
from real_data_summary import ORG, SITES
rows = []
for t, mp in ORG.items():
    met = T[(T.model_type == t) & (T[SITES].sum(axis=1) > 0)].copy()
    feats = {c: met[c] == 1 for c in met.columns if c.startswith(("mut_", "amp_", "del_")) and 30 <= met[c].sum() <= len(met) - 30}
    q = met.fga.quantile(2/3); feats["fga_top_third"] = met.fga > q; feats["sample_is_metastasis"] = met.sample_type == "Metastasis"
    if met.sex.nunique() > 1: feats["sex_female"] = met.sex == "Female"
    for f, g in feats.items():
        for o, col in mp.items():
            y = met[f"met_{col}"].values; other = (met[SITES].sum(axis=1) - y).clip(upper=4).values; x = g.values
            R = S = PR = PSQS = QS = 0.0; ok = True
            for s in np.unique(other):
                m = other == s; n = m.sum()
                a = np.sum(x[m] & (y[m] == 1)); b = np.sum(x[m] & (y[m] == 0)); c = np.sum(~x[m] & (y[m] == 1)); d = np.sum(~x[m] & (y[m] == 0))
                if n < 2: continue
                Ri, Si = a * d / n, b * c / n; Pi, Qi = (a + d) / n, (b + c) / n
                R += Ri; S += Si; PR += Pi * Ri; PSQS += Pi * Si + Qi * Ri; QS += Qi * Si
            if R == 0 or S == 0: continue
            orr = R / S; se = math.sqrt(PR / (2 * R * R) + PSQS / (2 * R * S) + QS / (2 * S * S))
            rows.append(dict(type=t, feature=f, organ=o, n_with=int(x.sum()), n_without=int((~x).sum()), mh_or=orr,
                             lo=math.exp(math.log(orr) - 1.96 * se), hi=math.exp(math.log(orr) + 1.96 * se), p=2 * norm.sf(abs(math.log(orr) / se))))
A = pd.DataFrame(rows); o = np.argsort(A.p.values); m = len(A); bh = np.empty(m)
bh[o] = np.minimum.accumulate((A.p.values[o] * m / (np.arange(m) + 1))[::-1])[::-1]; A["q_bh"] = np.minimum(bh, 1)
A.to_csv(os.path.join(D, "real_subgroup_organ_effects_burden_adjusted.csv"), index=False)
sig = A[A.q_bh < 0.05]
print("tests", m, "q<0.05", len(sig), "of which OR>=1.5 or <=0.67:", int(((sig.mh_or >= 1.5) | (sig.mh_or <= 1 / 1.5)).sum()))
print(sig.assign(l=lambda d: np.log(d.mh_or).abs()).sort_values("l", ascending=False).head(30).round(3).drop(columns="l").to_string())
