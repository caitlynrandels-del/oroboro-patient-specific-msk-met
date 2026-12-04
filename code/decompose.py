#!/usr/bin/env python3
"""Universal Decomposition reporting (definition: /workspace/oroboro-launcher/knowledge/universal_decomposition.md):
R(C) = sum R(Ci) + R(I) exactly; R(I) is the remainder (interaction), reported with a 95% CI, and parts + R(I) = whole is checked.
D1 real-vs-model organ-involvement gap = pattern part + burden part + interaction (frac = share x mean organs), bootstrap CI.
D2 real data, two patient features on one organ: P11 - P00 = (P10 - P00) + (P01 - P00) + I.
D3 sandbox: two physiology changes combined (combo vs control), paired seeds.
D4 sandbox: physiology change x intervention (SSTAR or STUCK), paired seeds.
D5 original forward-combined run: SSTAR x STUCK (reporting on existing results, all seeds).
Reporting only; no model changes. Speculative modeling only."""
import os, sys, json, pickle, numpy as np, pandas as pd
B = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); D = os.path.join(B, "data"); SB = os.path.join(B, "model_sandbox")
sys.path.insert(0, os.path.join(B, "code")); _argv = sys.argv; sys.argv = sys.argv[:1]
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): from real_data_summary import ORG, SITES
rng = np.random.default_rng(85); rows = []
def add(analysis, context, outcome, whole, parts, I, Ilo, Ihi, note=""):
    chk = whole - (sum(p for _, p in parts) + I)
    rows.append(dict(analysis=analysis, context=context, outcome=outcome, whole=whole, **{f"part{i+1}_name": n for i, (n, _) in enumerate(parts)},
                     **{f"part{i+1}": p for i, (_, p) in enumerate(parts)}, interaction=I, I_lo=Ilo, I_hi=Ihi, check_whole_minus_parts_minus_I=chk,
                     check_ok=abs(chk) < 1e-9, I_ci_excludes_0=bool(Ilo > 0 or Ihi < 0), note=note))
def ci(v): v = np.asarray(v, float); m = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)); return m, m - 1.96 * se, m + 1.96 * se
# ---------- D1
T = pd.read_csv(os.path.join(D, "patients_clean_model_types.csv")); M = pd.read_csv(os.path.join(D, "model_runs", "runs_OFF.csv"))
for t, mp in ORG.items():
    orgs = list(mp); met = T[(T.model_type == t)]; Xr = met[[f"met_{v}" for v in mp.values()]].values.astype(float); Xr = Xr[Xr.sum(1) > 0]
    m = M[(M.cancer == t) & (M.overt > 0)]; Xm = (np.array([[int(x) for x in s.split("|")] for s in m.overt_org]) > 0).astype(float)
    def dec(a, b):
        sr, sm = a.sum(0) / a.sum(), b.sum(0) / b.sum(); nr, nm = a.sum(1).mean(), b.sum(1).mean()
        return sr * nr - sm * nm, (sr - sm) * nm, sm * (nr - nm), (sr - sm) * (nr - nm)
    w, p1, p2, I = dec(Xr, Xm); bs = []
    for _ in range(300): bs.append(dec(Xr[rng.integers(0, len(Xr), len(Xr))], Xm[rng.integers(0, len(Xm), len(Xm))])[3])
    bs = np.array(bs); lo, hi = np.percentile(bs, 2.5, axis=0), np.percentile(bs, 97.5, axis=0)
    for i, o in enumerate(orgs):
        add("D1 real minus model, organ involvement", t, f"fraction involved: {o}", w[i], [("pattern (share) gap", p1[i]), ("burden (organs per patient) gap", p2[i])], I[i], lo[i], hi[i],
            "frac = share x mean organs; exact algebraic split")
# ---------- D2
PAIRS = [("Prostate", "amp_AR", "fga_top_third", "bone"), ("Prostate", "amp_AR", "fga_top_third", "lymph"), ("Prostate", "del_PTEN", "fga_top_third", "liver"),
         ("Lung", "amp_EGFR", "fga_top_third", "brain"), ("Lung", "mut_EGFR", "fga_top_third", "brain"), ("Colorectal", "del_SMAD4", "mut_BRAF", "peritoneum"),
         ("Colorectal", "mut_KRAS", "mut_APC", "lung"), ("ER+ Breast", "mut_ESR1", "fga_top_third", "liver")]
for t, fa, fb, o in PAIRS:
    met = T[(T.model_type == t) & (T[SITES].sum(axis=1) > 0)].copy(); met["fga_top_third"] = (met.fga > met.fga.quantile(2/3)).astype(int)
    y = met[f"met_{ORG[t][o]}"].values; a = met[fa].values == 1; b = met[fb].values == 1
    cells = {(i, j): y[(a == i) & (b == j)] for i in (0, 1) for j in (0, 1)}; n = {k: len(v) for k, v in cells.items()}
    if min(n.values()) < 10: continue
    P = {k: v.mean() for k, v in cells.items()}; V = {k: P[k] * (1 - P[k]) / n[k] for k in cells}
    I = P[1, 1] - P[1, 0] - P[0, 1] + P[0, 0]; se = np.sqrt(sum(V.values()))
    add("D2 real data, two patient features", f"{t}: {fa} x {fb} -> {o}", "P(organ involved), both vs neither", P[1, 1] - P[0, 0],
        [(f"{fa} only", P[1, 0] - P[0, 0]), (f"{fb} only", P[0, 1] - P[0, 0])], I, I - 1.96 * se, I + 1.96 * se, f"n00={n[0,0]} n10={n[1,0]} n01={n[0,1]} n11={n[1,1]}; observational")
# ---------- D3 / D4 (sandbox)
def load(v):
    f = os.path.join(SB, v, "eval", "contrast_rows.csv")
    if not os.path.exists(f): return None
    C = pd.read_csv(f); C["eliminated"] = ((C.overt == 0) & (C.dorm_alive == 0) & (C.sponge_alive == 0)).astype(float); C["overt_any"] = (C.overt > 0).astype(float)
    C["dormant"] = C.dorm_alive.astype(float); return C.set_index(["arm", "cancer", "k"]).sort_index()
def loadfit(v):
    for sub in ("eval_fit_big", "eval"):
        f = os.path.join(SB, v, sub, "fit_rows.csv")
        if os.path.exists(f): return pd.read_csv(f).fillna({"first_overt_organ": ""}), sub
    return None, None
ctl = load("eco_control"); OUTS = ["overt_any", "eliminated", "dormant"]
combo, A_, B_ = load("eco_combo_bone9p9_PTPRC"), load("eco_bone_pO2_9p9"), load("eco_imm_PTPRC")
if combo is not None and A_ is not None and B_ is not None:
    for arm in ("BASE", "SSTAR", "STUCK"):
        for oc in OUTS:
            c0, a, b, ab = ctl.loc[arm][oc], A_.loc[arm][oc], B_.loc[arm][oc], combo.loc[arm][oc]
            Ik = ab - a - b + c0; m, lo, hi = ci(Ik.values)
            add("D3 sandbox, two physiology changes", f"arm {arm}: bone pO2 9.9 + immune(PTPRC)", oc, (ab - c0).mean(), [("bone pO2 9.9", (a - c0).mean()), ("immune PTPRC", (b - c0).mean())], m, lo, hi, "paired seeds k<100, 5 types")
    # tuned-fit loss interaction (paired bootstrap over seeds)
    os.chdir(os.path.join(SB, "eco_control", "code")); sys.path.insert(0, os.getcwd())
    with contextlib.redirect_stdout(io.StringIO()): import tune_bio as TB, mdb
    Fs = {v: loadfit(v) for v in ("eco_control", "eco_bone_pO2_9p9", "eco_imm_PTPRC", "eco_combo_bone9p9_PTPRC")}
    srcs = {v: s for v, (_, s) in Fs.items()}; Fs = {v: f for v, (f, _) in Fs.items()}
    if len(set(srcs.values())) == 1:
        L = {v: TB.evaluate_rows(f)[0] for v, f in Fs.items()}
        bs = []
        G = {v: {c: f[f.cancer == c] for c in mdb.CAN} for v, f in Fs.items()}
        G = {v: {c: {k: g for k, g in f[f.cancer == c].groupby("k")} for c in mdb.CAN} for v, f in Fs.items()}
        for _ in range(100):
            pick = {c: rng.choice(list(G["eco_control"][c].keys()), len(G["eco_control"][c])) for c in mdb.CAN}
            Lb = {v: TB.evaluate_rows(pd.concat([G[v][c][k] for c in mdb.CAN for k in pick[c]], ignore_index=True))[0] for v in Fs}
            bs.append(Lb["eco_combo_bone9p9_PTPRC"] - Lb["eco_bone_pO2_9p9"] - Lb["eco_imm_PTPRC"] + Lb["eco_control"])
        c0 = L["eco_control"]
        add("D3 sandbox, two physiology changes", "fit block C_OFF: bone pO2 9.9 + immune(PTPRC)", f"tuned-fit loss ({srcs['eco_control']})", L["eco_combo_bone9p9_PTPRC"] - c0,
            [("bone pO2 9.9", L["eco_bone_pO2_9p9"] - c0), ("immune PTPRC", L["eco_imm_PTPRC"] - c0)], L["eco_combo_bone9p9_PTPRC"] - L["eco_bone_pO2_9p9"] - L["eco_imm_PTPRC"] + c0,
            np.percentile(bs, 2.5), np.percentile(bs, 97.5), "loss is a nonlinear score, so an interaction is expected even for independent changes")
for v in ("eco_bone_pO2_32", "eco_bone_pO2_9p9", "eco_imm_PTPRC", "eco_imm_CD68", "eco_combo_bone9p9_PTPRC"):
    V = load(v)
    if V is None: continue
    for X in ("SSTAR", "STUCK"):
        for oc in OUTS:
            vb, vx, cb, cx = V.loc["BASE"][oc], V.loc[X][oc], ctl.loc["BASE"][oc], ctl.loc[X][oc]
            Ik = vx - vb - cx + cb; m, lo, hi = ci(Ik.values)
            add("D4 sandbox, physiology change x intervention", f"{v.replace('eco_', '')} x {X}", oc, (vx - cb).mean(), [(f"{v.replace('eco_', '')} on BASE", (vb - cb).mean()), (f"{X} in unchanged copy", (cx - cb).mean())], m, lo, hi, "paired seeds k<100, 5 types")
# ---------- D5 original forward-combined run (existing results)
W = pickle.load(open("/workspace/forward-combined-run/data/runs/FWD.pkl", "rb")); Wd = pd.DataFrame(W["rows"]); del W
Wd = Wd[Wd.arm.isin(["BASE", "SSTAR", "STUCK", "SSTAR_STUCK"])].copy()
Wd["overt_any"] = (Wd.overt > 0).astype(float); Wd["eliminated"] = ((Wd.overt == 0) & (Wd.dorm_alive == 0) & (Wd.sponge_alive == 0)).astype(float); Wd["dormant"] = Wd.dorm_alive.astype(float)
Wd = Wd.set_index(["arm", "cancer", "k", "sponge"]).sort_index()
for oc in OUTS:
    b, s, x, sx = (Wd.loc[a][oc] for a in ("BASE", "SSTAR", "STUCK", "SSTAR_STUCK")); Ik = sx - s - x + b; m, lo, hi = ci(Ik.values)
    add("D5 forward-combined run (existing results)", "SSTAR x STUCK, 8,000 paired tanks", oc, (sx - b).mean(), [("SSTAR", (s - b).mean()), ("STUCK", (x - b).mean())], m, lo, hi, "sponge OFF+ON, 800 seeds/type")
R = pd.DataFrame(rows); R.to_csv(os.path.join(D, "universal_decomposition.csv"), index=False)
print("rows", len(R), "all checks ok:", bool(R.check_ok.all()), "max |check|:", float(R.check_whole_minus_parts_minus_I.abs().max()))
pd.set_option("display.width", 250); print(R.drop(columns=["note"]).round(4).to_string())
