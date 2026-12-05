# Oroboro patient-specific MSK-MET comparison

**Scope note: speculative computational modeling only. No clinical claims and no medical advice. Nothing here is about any real, identifiable person.** All patient data used are public and de-identified.

## What this is, in plain words
A check of an existing metastasis simulation (the v4 cascade model, and the 3D ecosystem used in the forward combined run) against a public patient dataset, MSK-MET, to see where the model matches real patterns of spread and where it does not, and which data-driven changes might help. The **real model, its parameters and all earlier results were never changed**: the model was run unchanged from a read-only copy, candidate changes were tried only in sandbox copies on paired seeds, and hash checks before and after (`logs/final_hash_check.txt`) show both original folders unchanged. Every proposed change is written up in `MODEL_CHANGE_PROPOSALS.md` and waits for a go-ahead.

## What the documents report (numbers as stated in the documents)
- MSK-MET: 25,775 patients; 11,821 fall in the five cancer types the model covers (`DATA_SUMMARY.md`).
- The overall organ pattern per cancer type matches (it was fitted to this, so that is expected).
- Tested fresh: organ pairs (15 of 30 on the same side; confidence intervals overlap in 8 of 30), first-site shares (intervals overlap in 5 of 20), number of organs (too few multi-organ cases for prostate and breast), and sites the model has no compartment for (59.4% of real metastatic patients, 5,894 of 9,916, have at least one) (`COMPARISON_REAL_VS_MODEL.md`).
- The data have no record of dormancy, so the model's hold-versus-clear result cannot be checked with them.
- Sandbox physiology tests (`data/sandbox_effects.csv`): lower bone-marrow pO2 (9.9) raised the held-out fit loss by +2.951 [0.129, 6.342] versus the control (worse); the CD68 immune score gave -1.168 [-3.298, +0.209] (not distinguishable from no change).

## Start here
`README_PLAIN.md` (plain-language guide), then `COMPARISON_REAL_VS_MODEL.md`, `MODEL_CHANGE_PROPOSALS.md` (A1 to A5, none implemented), `PHYSIOLOGY_DATA_PACK.md`, `DATA_SUMMARY.md`, `SOURCES.md`, `ITERATION_LOG.md`.

## Folder map
`code/` (every script used), `logs/` (run logs, hash checks, raw-file checksums), `data/` (aggregate comparison, sandbox and decomposition tables), `charts/` (7 charts stored as `.svg` wrappers around the PNG), `licenses/` (the data licence and readme as supplied).

## Data attribution and licence
MSK-MET data: Nguyen B, Fong C, Luthra A, et al., *Genomic characterization of metastatic patterns from prospective clinical sequencing of 25,000 patients*, Cell 185(3):563-575 (2022), doi:10.1016/j.cell.2022.01.003. Files from Zenodo record **10.5281/zenodo.5801902** (CC BY 4.0), with the bundled ODC Open Database License (ODbL 1.0). Tables in `data/` derived from it are shared with this attribution under the ODbL. See `DATA_ATTRIBUTION_AND_LICENSE.md`. The raw download and the patient-level cleaned tables are **not** in this repository (see `SKIPPED_FILES.md`).

## Related repositories
- [oroboro-forward-combined-run](https://github.com/caitlynrandels-del/oroboro-forward-combined-run) - the forward run (and predator stage) that the sandbox control reproduced exactly (1,500 of 1,500 tanks).
- [oroboro-launcher](https://github.com/caitlynrandels-del/oroboro-launcher) - the launcher tool.
- [oroboro-exit-seeking-scenario](https://github.com/caitlynrandels-del/oroboro-exit-seeking-scenario) - the companion exit-seeking scenario.

## Copyright / License
Copyright (c) 2026 Caitlyn Connor Randels. All rights reserved.

Viewing and interacting with the site at https://ccrandels.com/ is permitted. Copying, modifying, redistributing, or reusing the code, design, data, or concepts (including Oroboro, Orb logic, Unified System, and RMF) without written permission is prohibited.
