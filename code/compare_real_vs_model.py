#!/usr/bin/env python3
"""Real (MSK-MET per-patient table) vs the UNCHANGED v4 model (per-run outputs in data/model_runs). Speculative modeling only.
Model 'patient' = one simulated run with >=1 overt lesion at month 120. Real 'patient' = >=1 recorded distant site (any organ).
Organ involvement among the model's four organs is compared on the same footing (patients with >=1 of the four organs)."""
import os, sys, math, itertools, numpy as np, pandas as pd
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); D = os.path.join(B, "data"); R = os.path.join(B, "raw")
sys.argv = sys.argv[:1]
from real_data_summary import ORG, SITES, wilson
T = pd.read_csv(os.path.join(D, "patients_clean_model_types.csv"))
TL = {"Bone": "bone", "Lung": "lung", "Liver": "liver", "Dist Lymph": "lymph", "CNS Brain": "brain", "Skin": "skin", "Peritoneum": "peritoneum"}
tl = pd.read_csv(os.path.join(R, "data_timeline_diagnosis.txt"), sep="\t", usecols=["PATIENT_ID", "START_DATE", "SUBTYPE"]).dropna(subset=["START_DATE"])
rng = np.random.default_rng(7)
def boot_tvd(Xr, Xm, nb=500):
    """bootstrap CI of TVD between involvement-share profiles (rows = patients/runs, cols = 4 organs)"""
    def prof(X): s = X.sum(0); return s / s.sum()
    v = []
    for _ in range(nb):
        a = Xr[rng.integers(0, len(Xr), len(Xr))]; b = Xm[rng.integers(0, len(Xm), len(Xm))]; v.append(0.5 * np.abs(prof(a) - prof(b)).sum())
    return 0.5 * np.abs(prof(Xr) - prof(Xm)).sum(), np.percentile(v, 2.5), np.percentile(v, 97.5)
def orr(X, i, j):
    a = np.sum(X[:, i] & X[:, j]); b = np.sum(X[:, i] & ~X[:, j]); c = np.sum(~X[:, i] & X[:, j]); d = len(X) - a - b - c
    o = (a + .5) * (d + .5) / ((b + .5) * (c + .5)); se = math.sqrt(1/(a+.5) + 1/(b+.5) + 1/(c+.5) + 1/(d+.5)); return o, o * math.exp(-1.96*se), o * math.exp(1.96*se)
out = {k: [] for k in ("organ", "summary", "nk", "or", "first", "frailty")}
ARMS_ = [a for a in sys.argv_arms] if False else ("OFF", "ON")
for arm in ARMS_:
    f = os.path.join(D, "model_runs", f"runs_{arm}.csv")
    if not os.path.exists(f): continue
    M = pd.read_csv(f)
    for t, mp in ORG.items():
        orgs = list(mp); m = M[M.cancer == t]; nruns = len(m)
        if nruns == 0 or (m.overt > 0).sum() < 5: continue
        oc = np.array([[int(x) for x in s.split("|")] for s in m.overt_org]); mm = oc[m.overt.values > 0]; Xm = mm > 0
        d = T[T.model_type == t]; met = d[d[SITES].sum(axis=1) > 0]
        Xr_all = met[[f"met_{v}" for v in mp.values()]].values.astype(bool); Xr = Xr_all[Xr_all.any(1)]
        les = mm.sum(0)
        for i, o in enumerate(orgs):
            kr, km = int(Xr[:, i].sum()), int(Xm[:, i].sum()); lr, hr = wilson(kr, len(Xr)); lm, hm = wilson(km, len(Xm))
            out["organ"].append(dict(arm=arm, type=t, organ=o, real_n=len(Xr), real_frac_involved=kr / len(Xr), real_lo=lr, real_hi=hr,
                                     model_n=len(Xm), model_frac_involved=km / len(Xm), model_lo=lm, model_hi=hm,
                                     diff=km / len(Xm) - kr / len(Xr), real_share=Xr[:, i].sum() / Xr.sum(), model_share_involvement=Xm[:, i].sum() / Xm.sum(),
                                     model_share_lesions_as_calibrated=les[i] / les.sum()))
        tv, tlo, thi = boot_tvd(Xr.astype(float), Xm.astype(float))
        any_other = met[[s for s in SITES if s[4:] not in mp.values() and s != "met_unspecified"]].sum(axis=1) > 0
        k_ge2r, k_ge2m = int((Xr.sum(1) >= 2).sum()), int((Xm.sum(1) >= 2).sum())
        out["summary"].append(dict(arm=arm, type=t, model_runs=nruns, model_runs_with_overt=len(Xm), model_p_overt=len(Xm) / nruns,
                                   real_met_patients=len(met), real_with_model_organ=len(Xr), tvd_involvement_share=tv, tvd_lo=tlo, tvd_hi=thi,
                                   real_frac_ge2=k_ge2r / len(Xr), real_ge2_lo=wilson(k_ge2r, len(Xr))[0], real_ge2_hi=wilson(k_ge2r, len(Xr))[1],
                                   model_frac_ge2=k_ge2m / len(Xm), model_ge2_lo=wilson(k_ge2m, len(Xm))[0], model_ge2_hi=wilson(k_ge2m, len(Xm))[1],
                                   real_frac_any_site_outside_model=float(any_other.mean()), real_outside_lo=wilson(int(any_other.sum()), len(met))[0],
                                   real_outside_hi=wilson(int(any_other.sum()), len(met))[1], model_frac_any_site_outside_model=0.0,
                                   real_frac_no_model_organ=1 - len(Xr) / len(met)))
        for j in range(1, 5):
            kr, km = int((Xr.sum(1) == j).sum()), int((Xm.sum(1) == j).sum())
            out["nk"].append(dict(arm=arm, type=t, n_organs=j, real=kr / len(Xr), real_lo=wilson(kr, len(Xr))[0], real_hi=wilson(kr, len(Xr))[1],
                                  model=km / len(Xm), model_lo=wilson(km, len(Xm))[0], model_hi=wilson(km, len(Xm))[1]))
        for i, j in itertools.combinations(range(4), 2):
            a = orr(Xr, i, j); b = orr(Xm, i, j)
            out["or"].append(dict(arm=arm, type=t, pair=f"{orgs[i]}|{orgs[j]}", real_or=a[0], real_lo=a[1], real_hi=a[2], model_or=b[0], model_lo=b[1], model_hi=b[2],
                                  same_side_of_1=(a[0] > 1) == (b[0] > 1), cis_overlap=not (a[2] < b[1] or b[2] < a[1])))
        # first site (held out in the v4 main fit): real from timeline restricted to the model organs, ties shared
        tt = tl[tl.PATIENT_ID.isin(d.patient_id)].copy(); tt["org"] = tt.SUBTYPE.map(TL); tt = tt[tt.org.isin(orgs)]
        g = tt.groupby(["PATIENT_ID", "org"]).START_DATE.min().reset_index(); g["mn"] = g.groupby("PATIENT_ID").START_DATE.transform("min"); g = g[g.START_DATE == g.mn]
        g["w"] = 1 / g.groupby("PATIENT_ID").org.transform("count"); fr = g.groupby("org").w.sum(); npat = g.PATIENT_ID.nunique()
        fm = m.first_overt_organ.dropna(); fm = fm[fm != ""]
        for o in orgs:
            kr = fr.get(o, 0.0); km = int((fm == o).sum())
            out["first"].append(dict(arm=arm, type=t, organ=o, real_n=npat, real_share=kr / npat, real_lo=wilson(kr, npat)[0], real_hi=wilson(kr, npat)[1],
                                     model_n=len(fm), model_share=km / max(1, len(fm)), model_lo=wilson(km, len(fm))[0], model_hi=wilson(km, len(fm))[1]))
        # per-run heterogeneity in the model: frailty tertile -> organ involvement profile (does the only per-run variable change the PATTERN?)
        mo = m[m.overt > 0].copy(); q = mo.frailty.quantile([1/3, 2/3]).values
        for lab, sel in (("low", mo.frailty <= q[0]), ("high", mo.frailty > q[1])):
            X = Xm[sel.values]
            for i, o in enumerate(orgs):
                out["frailty"].append(dict(arm=arm, type=t, frailty_tertile=lab, organ=o, n=len(X), frac_involved=X[:, i].mean(), share=X[:, i].sum() / X.sum(),
                                           mean_organs=X.sum(1).mean()))
for k, v in out.items(): pd.DataFrame(v).to_csv(os.path.join(D, f"compare_{k}.csv"), index=False)
S = pd.DataFrame(out["summary"]); print(S.round(3).T.to_string())
O = pd.DataFrame(out["organ"]); print(O[O.arm == "OFF"].round(3).to_string())
print(pd.DataFrame(out["or"]).query("arm=='OFF'").round(2).to_string()); print(pd.DataFrame(out["first"]).query("arm=='OFF'").round(3).to_string())
print(pd.DataFrame(out["nk"]).query("arm=='OFF'").round(3).to_string()); print(pd.DataFrame(out["frailty"]).query("arm=='OFF'").round(3).to_string())
