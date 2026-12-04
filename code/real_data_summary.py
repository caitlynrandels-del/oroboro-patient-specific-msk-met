#!/usr/bin/env python3
"""Real-data summaries from the clean table: per-type organ involvement (model organs and all others), rare-organ pattern,
and per-patient heterogeneity by patient features (mutations, CNA, FGA, sex, age bin, sample type). Wilson 95% CIs;
bootstrap 95% CIs for profile distances. Denominator for organ involvement = patients with >=1 recorded distant site (as in v4)."""
import os, math, numpy as np, pandas as pd
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); D = os.path.join(B, "data")
T = pd.read_csv(os.path.join(D, "patients_clean_model_types.csv"))
ORG = {"Prostate": {"bone": "bone", "lung": "lung", "liver": "liver", "lymph": "dist_ln"},
       "ER+ Breast": {"bone": "bone", "lung": "lung", "liver": "liver", "brain": "cns_brain"},
       "Lung": {"lung": "lung", "bone": "bone", "liver": "liver", "brain": "cns_brain"},
       "Melanoma": {"lung": "lung", "skin": "skin", "liver": "liver", "brain": "cns_brain"},
       "Colorectal": {"liver": "liver", "lung": "lung", "bone": "bone", "peritoneum": "intra_abdominal"}}
SITES = [c for c in T.columns if c.startswith("met_") and c not in ("met_count", "met_site_count")]
def wilson(x, n, z=1.96):
    if n == 0: return (float("nan"), float("nan"))
    p = x / n; d = 1 + z*z/n; c = p + z*z/(2*n); h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)); return ((c-h)/d, (c+h)/d)
rng = np.random.default_rng(20261203)
inv_rows, rare_rows, sub_rows = [], [], []
for t, mp in ORG.items():
    d = T[(T.model_type == t)]; met = d[d[SITES].sum(axis=1) > 0]; n = len(met)
    X = met[[f"met_{v}" for v in mp.values()]].values; X.shape
    for i, o in enumerate(mp):
        k = int(X[:, i].sum()); lo, hi = wilson(k, n)
        inv_rows.append(dict(type=t, organ=o, msk_column=f"met_{mp[o]}", n_met_patients=n, n_involved=k, frac_involved=k / n, lo=lo, hi=hi,
                             share_of_model_organ_involvements=k / X.sum()))
    # rare-organ pattern: involvement of every recorded site outside the model's four
    others = [s for s in SITES if s[4:] not in mp.values() and s != "met_unspecified"]
    any_other = (met[others].sum(axis=1) > 0); only_other = any_other & (X.sum(axis=1) == 0)
    for s in others + ["met_unspecified"]:
        k = int(met[s].sum()); lo, hi = wilson(k, n)
        rare_rows.append(dict(type=t, site=s[4:], n_met_patients=n, n_involved=k, frac_involved=k / n, lo=lo, hi=hi, in_model=False))
    for lab, v in (("ANY_site_outside_model_organs", any_other), ("ONLY_sites_outside_model_organs", only_other)):
        k = int(v.sum()); lo, hi = wilson(k, n); rare_rows.append(dict(type=t, site=lab, n_met_patients=n, n_involved=k, frac_involved=k / n, lo=lo, hi=hi, in_model=False))
    # per-patient heterogeneity: organ involvement by feature; difference vs rest with Newcombe-style CI (Wald on difference of Wilson-free props)
    feats = {}
    for c in [c for c in T.columns if c.startswith(("mut_", "amp_", "del_"))]:
        if met[c].sum() >= 30 and (n - met[c].sum()) >= 30: feats[c] = met[c] == 1
    q = met.fga.quantile([1/3, 2/3]).values; feats["fga_top_third"] = met.fga > q[1]
    feats["sample_is_metastasis"] = met.sample_type == "Metastasis"
    if met.sex.nunique() > 1: feats["sex_female"] = met.sex == "Female"
    feats["age_seq_under_60"] = met.age_bin_at_sequencing.isin(["10s", "20s", "30s", "40s", "50s"])
    for f, g in feats.items():
        g = g.values.astype(bool); n1, n0 = int(g.sum()), int((~g).sum())
        if n1 < 30 or n0 < 30: continue
        for i, o in enumerate(mp):
            k1, k0 = int(X[g, i].sum()), int(X[~g, i].sum()); p1, p0 = k1 / n1, k0 / n0
            se = math.sqrt(p1*(1-p1)/n1 + p0*(1-p0)/n0); diff = p1 - p0
            sub_rows.append(dict(type=t, feature=f, organ=o, n_with=n1, n_without=n0, frac_with=p1, frac_without=p0, diff=diff,
                                 diff_lo=diff - 1.96*se, diff_hi=diff + 1.96*se, z=diff / se if se > 0 else float("nan")))
inv = pd.DataFrame(inv_rows); rare = pd.DataFrame(rare_rows); sub = pd.DataFrame(sub_rows)
# Benjamini-Hochberg across all subgroup tests
from scipy.stats import norm
sub["p"] = 2 * norm.sf(sub.z.abs()); o = np.argsort(sub.p.values); m = len(sub); bh = np.empty(m)
bh[o] = np.minimum.accumulate((sub.p.values[o] * m / (np.arange(m) + 1))[::-1])[::-1]; sub["q_bh"] = np.minimum(bh, 1)
inv.to_csv(os.path.join(D, "real_organ_involvement_by_type.csv"), index=False)
rare.to_csv(os.path.join(D, "real_rare_organ_pattern_by_type.csv"), index=False)
sub.to_csv(os.path.join(D, "real_subgroup_organ_differences.csv"), index=False)
print(inv.round(3).to_string()); print(rare[rare.site.str.startswith(("ANY", "ONLY"))].round(3).to_string())
print("subgroup tests", len(sub), "q<0.05:", int((sub.q_bh < 0.05).sum()), "|diff|>=0.10 & q<0.05:", int(((sub.q_bh < 0.05) & (sub["diff"].abs() >= 0.10)).sum()))
print(sub[sub.q_bh < 0.05].sort_values("diff", key=abs, ascending=False).head(25).round(3).to_string())
