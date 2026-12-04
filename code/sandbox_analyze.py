#!/usr/bin/env python3
"""Compare each sandbox variant with the unchanged sandbox copy (eco_control) on paired seeds. Also checks that eco_control
reproduces the original forward-combined run rows (sponge OFF, BASE/SSTAR/STUCK) exactly. Speculative modeling only."""
import os, sys, json, pickle, numpy as np, pandas as pd
B = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); SB = os.path.join(B, "model_sandbox"); D = os.path.join(B, "data")
sys.path.insert(0, os.path.join(SB, "eco_control", "code")); os.chdir(os.path.join(SB, "eco_control", "code")); sys.dont_write_bytecode = True
import tune_bio as TB, mdb
VARS = ["eco_control", "eco_bone_pO2_32", "eco_bone_pO2_9p9", "eco_imm_PTPRC", "eco_imm_CD68", "eco_combo_bone9p9_PTPRC"]
rng = np.random.default_rng(11)
def outc(df):
    return pd.DataFrame(dict(overt=(df.overt > 0).astype(float), eliminated=((df.overt == 0) & (df.dorm_alive == 0) & (df.sponge_alive == 0)).astype(float),
                             reservoir=((df.dorm_alive + df.sponge_alive) > 0).astype(float), dormant=df.dorm_alive.astype(float)), index=df.index)
def pdiff(a, b):
    d = (a - b).values; m = d.mean(); se = d.std(ddof=1) / np.sqrt(len(d)); return m, m - 1.96 * se, m + 1.96 * se
def mean_ci(a):
    a = np.asarray(a, float); m = a.mean(); se = a.std(ddof=1) / np.sqrt(len(a)); return m, m - 1.96 * se, m + 1.96 * se
def _split(F): return {c: {k: g for k, g in F[F.cancer == c].groupby("k")} for c in mdb.CAN}
def _sample(S, pick): return pd.concat([S[c][k] for c in mdb.CAN for k in pick[c]], ignore_index=True)
def _pick(S): return {c: rng.choice(list(S[c].keys()), len(S[c])) for c in mdb.CAN}
NB = 100
def boot_loss(F, nb=NB):
    L0 = TB.evaluate_rows(F)[0]; S = _split(F); v = [TB.evaluate_rows(_sample(S, _pick(S)))[0] for _ in range(nb)]
    return L0, np.percentile(v, 2.5), np.percentile(v, 97.5)
def boot_loss_diff(F, Fc, nb=NB):
    """paired bootstrap: same resampled seeds k for variant and control"""
    L1, L0 = TB.evaluate_rows(F)[0], TB.evaluate_rows(Fc)[0]; S1, S0 = _split(F), _split(Fc); v = []
    for _ in range(nb):
        p = _pick(S0); v.append(TB.evaluate_rows(_sample(S1, p))[0] - TB.evaluate_rows(_sample(S0, p))[0])
    return L1 - L0, np.percentile(v, 2.5), np.percentile(v, 97.5)
rows, zrows, shares = [], [], []
data = {}; FIT_SRC = {}
for v in VARS:
    e = os.path.join(SB, v, "eval")
    if not os.path.exists(os.path.join(e, "contrast_rows.csv")): print("missing", v); continue
    fb = os.path.join(SB, v, "eval_fit_big", "fit_rows.csv"); FIT_SRC[v] = "eval_fit_big" if os.path.exists(fb) else "eval"
    F = pd.read_csv(fb if os.path.exists(fb) else os.path.join(e, "fit_rows.csv")).fillna({"first_overt_organ": ""}); Cn = pd.read_csv(os.path.join(e, "contrast_rows.csv")).fillna({"first_overt_organ": ""})
    data[v] = (F, Cn)
ctl = data.get("eco_control")
# reproduction check vs the original forward run
W = pickle.load(open("/workspace/forward-combined-run/data/runs/FWD.pkl", "rb")); Wd = pd.DataFrame(W["rows"]); del W
Wd = Wd[(Wd.sponge == False) & Wd.arm.isin(["BASE", "SSTAR", "STUCK"]) & (Wd.k < ctl[1].k.max() + 1)][["cancer", "k", "arm", "overt", "dorm_alive", "sponge_alive", "shed", "cleared"]]
mg = ctl[1].merge(Wd, on=["cancer", "k", "arm"], suffixes=("", "_orig"))
same = int(np.all([(mg[c] == mg[c + "_orig"]).values for c in ["overt", "dorm_alive", "sponge_alive", "shed", "cleared"]], axis=0).sum())
repro = dict(rows_compared=len(mg), rows_identical=same); json.dump(repro, open(os.path.join(D, "sandbox_control_reproduction.json"), "w")); print("repro", repro)
for v, (F, Cn) in data.items():
    L, lo, hi = boot_loss(F); rows.append(dict(variant=v, metric="loss_holdout", value=L, lo=lo, hi=hi))
    _, z, A, tf = TB.evaluate_rows(F)
    for k, x in z.items(): zrows.append(dict(variant=v, term=k, z=x))
    for c in mdb.CAN:
        for o, s in A[c]["share"].items(): shares.append(dict(variant=v, type=c, organ=o, model_share=s, target=mdb.TG["organ_share_involvement"][c][o]))
    key = ["cancer", "k"]; arms = {a: Cn[Cn.arm == a].set_index(key).sort_index() for a in ("BASE", "SSTAR", "STUCK")}; O = {a: outc(d) for a, d in arms.items()}
    for m in ("overt", "eliminated", "reservoir", "dormant"):
        for a in ("BASE", "SSTAR", "STUCK"):
            x = mean_ci(O[a][m]); rows.append(dict(variant=v, metric=f"{a}_p_{m}" if m != "dormant" else f"{a}_dormant_per_tank", value=x[0], lo=x[1], hi=x[2]))
        for a in ("SSTAR", "STUCK"):
            x = pdiff(O[a][m], O["BASE"][m]); rows.append(dict(variant=v, metric=f"{a}_minus_BASE_{m}", value=x[0], lo=x[1], hi=x[2]))
    if v != "eco_control":
        Fc, Cc = ctl; x = boot_loss_diff(F, Fc); rows.append(dict(variant=v, metric="VS_CONTROL_loss_holdout", value=x[0], lo=x[1], hi=x[2]))
        Oc = {a: outc(Cc[Cc.arm == a].set_index(key).sort_index()) for a in ("BASE", "SSTAR", "STUCK")}
        for a in ("BASE", "SSTAR", "STUCK"):
            for m in ("overt", "eliminated", "dormant"):
                x = pdiff(O[a][m], Oc[a][m]); rows.append(dict(variant=v, metric=f"VS_CONTROL_{a}_{m}", value=x[0], lo=x[1], hi=x[2]))
        fk = ["cancer", "k"]; a = F.groupby(fk).overt.max().gt(0).astype(float); b = Fc.groupby(fk).overt.max().gt(0).astype(float)
        x = pdiff(a, b.reindex(a.index)); rows.append(dict(variant=v, metric="VS_CONTROL_fitblock_p_overt", value=x[0], lo=x[1], hi=x[2]))
        a = F.groupby(fk).dorm_alive.sum(); b = Fc.groupby(fk).dorm_alive.sum(); x = pdiff(a, b.reindex(a.index)); rows.append(dict(variant=v, metric="VS_CONTROL_fitblock_dormant", value=x[0], lo=x[1], hi=x[2]))
json.dump(FIT_SRC, open(os.path.join(D, "sandbox_fit_source.json"), "w")); E = pd.DataFrame(rows); E.to_csv(os.path.join(D, "sandbox_effects.csv"), index=False); pd.DataFrame(zrows).to_csv(os.path.join(D, "sandbox_fit_z_terms.csv"), index=False)
pd.DataFrame(shares).to_csv(os.path.join(D, "sandbox_organ_shares.csv"), index=False)
print(E.pivot(index="metric", columns="variant", values="value").round(4).to_string())
print(E[E.metric.str.startswith("VS_CONTROL") | (E.metric == "loss_holdout")].round(4).to_string())
