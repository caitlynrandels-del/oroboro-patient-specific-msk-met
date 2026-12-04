#!/usr/bin/env python3
"""Run the EXISTING v4 cascade model unchanged (read-only copy in model_copy/v4) per cancer type and save per-run outputs.
Parameter set: params_calibrated.json exactly as in the v4 harness: 'OFF' = calibrated, sponge layer off; 'ON' = same + sponge layer on.
Seeds: SEEDS[type]*1000 + 500000 + k (a block not used by v4 calibration, which used +100000). No model code or parameter is changed."""
import os, sys, json, csv, time
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); MC = os.path.join(HERE, "..", "model_copy", "v4", "code"); sys.path.insert(0, MC)
import mdb
from multiprocessing import Pool
arm, N, nproc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
G = json.load(open(os.path.join(MC, "..", "params_calibrated.json"))); G.pop("_calibration", None); G.pop("sponge", None)
G["layers"] = {"sponge": arm == "ON"}
V = mdb.views(G)
KEEP = ["shed", "overt", "overt_org", "first_overt_organ", "first_overt_month", "dorm_alive", "ever_dorm_cells", "frailty", "census_ok"]
def task(a):
    c, k0, k1 = a; out = []
    for k in range(k0, k1):
        seed = mdb.SEEDS[c] * 1000 + 500000 + k; r = mdb.run_one(c, seed, V[c])
        out.append([c, seed] + [r.get(x) for x in KEEP])
    return out
if __name__ == "__main__":
    t0 = time.time(); fn = os.path.join(HERE, "..", "data", "model_runs", f"runs_{arm}.csv")
    tasks = [(c, k, min(N, k + 2000)) for c in mdb.CAN for k in range(0, N, 2000)]
    with open(fn, "w", newline="") as f, Pool(nproc) as pool:
        w = csv.writer(f); w.writerow(["cancer", "seed"] + KEEP)
        for i, rows in enumerate(pool.imap_unordered(task, tasks)):
            w.writerows(rows); f.flush(); print(f"{arm} chunk {i+1}/{len(tasks)} {time.time()-t0:.0f}s", flush=True)
    print("organs per type:", json.dumps({c: list(G["cancers"][c]["organ_permissiveness"]) for c in mdb.CAN}))
    print("done", arm, N, f"{time.time()-t0:.0f}s")
