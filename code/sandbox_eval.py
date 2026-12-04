#!/usr/bin/env python3
"""Evaluate one SANDBOX copy of the ecosystem model (model_sandbox/<variant>) with paired seeds. Never touches the real model.
(a) tuned-fit block: eco.run_tank, arm C_OFF, seeds k = 200000.. (the tune_bio hold-out block), scored with tune_bio.evaluate_rows;
(b) contrast block: sstar.run arms BASE, SSTAR, STUCK (sponge OFF), seeds k = 0.. (same as the forward-combined run).
Usage: sandbox_eval.py <variant_dir> <NF per type> <NC per type> <nproc>"""
import os, sys, json, time
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
VD = os.path.abspath(sys.argv[1]); NF, NC, NPROC = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
sys.path.insert(0, os.path.join(VD, "code")); os.chdir(os.path.join(VD, "code"))
import numpy as np, pandas as pd
from multiprocessing import Pool
import eco, mdb, bio, sstar, run_forward as RF, run_eco as RE
P = eco.load_base(); AR = {a["name"]: a for a in RF.ARMS}
FK = ("cancer", "k", "overt", "dorm_alive", "sponge_alive", "shed", "ever_dorm_cells", "overt_org", "ov60", "first_overt_organ", "first_overt_month")
def fit_task(a):
    c, k0, k1 = a; rows = []
    for k in range(k0, k1):
        r = eco.run_tank(P, [c], k, dict(RE.ARMS["C_OFF"]))
        for x in r["rows"]: rows.append({kk: x[kk] for kk in FK})
    return rows
def con_task(a):
    c, k0, k1 = a; rows = []
    for k in range(k0, k1):
        for nm in ("BASE", "SSTAR", "STUCK"):
            arm = AR[nm]; r = sstar.run(P, [c], k, RF.ARMS_SP["OFF"], "none", sstar=arm["sstar"], design_override=RF.FD if arm["design"] == "stuck" else None)
            d = RF.flat(r); rows.append(dict(cancer=c, k=k, arm=nm, overt=d["overt"], dorm_alive=d["dorm_alive"], sponge_alive=d["sponge_alive"],
                                             shed=d["shed"], cleared=d["cleared"], overt_org=d["overt_org"], first_overt_organ=d["first_overt_organ"], recon_fail=d["recon_fail"]))
    return rows
if __name__ == "__main__":
    t0 = time.time(); out = os.path.join(VD, "eval"); os.makedirs(out, exist_ok=True)
    with Pool(NPROC) as pool:
        ft = [(c, 200000 + s, 200000 + min(NF, s + 25)) for c in mdb.CAN for s in range(0, NF, 25)]
        rows = []; [rows.extend(r) for r in pool.imap_unordered(fit_task, ft)]
        pd.DataFrame(rows).to_csv(os.path.join(out, "fit_rows.csv"), index=False); print("fit block done", time.time() - t0, flush=True)
        ct = [(c, s, min(NC, s + 10)) for c in mdb.CAN for s in range(0, NC, 10)]
        rows = []; [rows.extend(r) for r in pool.imap_unordered(con_task, ct)]
        pd.DataFrame(rows).to_csv(os.path.join(out, "contrast_rows.csv"), index=False)
    json.dump(dict(variant=os.path.basename(VD), NF=NF, NC=NC, seconds=round(time.time() - t0), pO2=bio.PO2.tolist(), IMM=bio.IMM.tolist()), open(os.path.join(out, "meta.json"), "w"))
    print("done", os.path.basename(VD), round(time.time() - t0), "s", flush=True)
