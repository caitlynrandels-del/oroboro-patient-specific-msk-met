# Files not uploaded

Nothing was altered locally. Speculative modeling only; no clinical claims. Local folder: `patient-specific-msk-met`.

| path | size | reason |
|---|---|---|
| `raw/` (MSK-MET download, physiology downloads) | about 170 MB | raw third-party data; not redistributed here. Public Zenodo record 10.5281/zenodo.5801902; checksums in `logs/raw_sha256.txt`. Only the licence and readme were copied to `licenses/` |
| `data/patients_clean_model_types.csv` | 4,008,634 bytes | patient-level table (derived from MSK-MET); not uploaded, rebuild with `code/build_patient_table.py` |
| `data/patients_clean_all.csv.gz` | 977,068 bytes | same, all 27 cancer types, compressed binary |
| `data/model_runs/runs_OFF.csv`, `runs_ON.csv` | 9,496,829 and 3,157,552 bytes | per-run model outputs, large; rebuild with `code/run_model_unchanged.py` |
| `model_copy/` (1.3 MB) and `model_sandbox/` (6.8 MB) | - | read-only model copies and sandbox variants with large pickles and duplicated code; the original model lives in the oroboro-multidb-sim-v4 and oroboro-forward-combined-run repositories |
| `charts/*.png` (7 files) | about 608 KB total | uploaded as `.svg` wrappers with the PNG embedded as base64 (text-only upload) |
| the private conversation transcript and any private notes | - | never part of this repository |
