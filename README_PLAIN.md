# Moving the metastasis model from "general" toward "a specific patient": plain-language guide

**Speculative computer modelling only. No clinical claims, no medical advice, and nothing here is about any real, identifiable person.** All patient data are public and de-identified.

## What was done
1. **Got real patient-level data.** MSK-MET is a public, de-identified set of **25,775 cancer patients** (Nguyen et al., *Cell* 2022), downloaded from its official Zenodo record (CC BY 4.0 / ODbL), with checksums verified. For each patient it records cancer type, which of 21 distant body sites the cancer reached, which site came first, tumour genetics and survival. **11,821 patients** match the model's five cancer types. Details are in `DATA_SUMMARY.md` and `SOURCES.md`.
2. **Ran your existing model unchanged** (read-only copy, 30,000 simulated runs per cancer type) and compared it with the real patients (`COMPARISON_REAL_VS_MODEL.md`).
3. **Collected open physiology data** (Human Protein Atlas, ICRP 89, peer-reviewed abstracts). Every model number is listed with its evidence, confidence level and gaps (`PHYSIOLOGY_DATA_PACK.md`).
4. **Tested data-driven changes in a sandbox copy only**, one at a time and then combined, on paired seeds. The sandbox copy first reproduced your forward-combined run exactly: 1,500 of 1,500 tanks.
5. **Applied your Universal Decomposition** wherever factors combine: whole = parts + interaction, with the check that they add up.

**Nothing in your real model, its parameters, the launcher or any earlier folder was changed.** Hash checks before and after confirm this. Every proposed change is written up, with its expected effect, in `MODEL_CHANGE_PROPOSALS.md` and waits for your go-ahead.

## What we learned
- **Where the model matches real patients:** each cancer type's overall organ pattern. It was fitted to this, so a match is expected.
- **Where it doesn't (tested fresh):**
  - **Which organs go together:** only half the organ pairs point the right way. For example, real melanoma that spreads to skin tends *not* to go to the lungs.
  - **Which organ comes first:** real colorectal cancer starts in the liver far more often (62% vs 39%).
  - **How many organs a prostate or breast patient has:** the model gives too few. The decomposition shows this "burden" error explains almost all of the prostate and breast gap, while in colorectal the error is all in the organ pattern.
  - **Sites the model doesn't have:** about **6 in 10** real metastatic patients have one, such as the lining of the lung (pleura), the adrenal glands, distant lymph nodes or the bowel.
- **Patient-specific differences are real and large in the data.** 50 tumour-genetics features shift *which* organ gets involved, even after allowing for the overall amount of spread. Examples: AR amplification and bone in prostate cancer; SMAD4 loss and the abdominal lining in colorectal cancer. Some pairs of features act together, beyond what each does alone. The current model uses one setting for everyone of a given cancer type, so **it can't yet represent any of this.** Making it person-specific needs model changes (Proposals A1–A5), which have not been made.
- **The data cannot inform dormancy.** There are no records of sleeping cells, so the "hold" (SSTAR) result can't be checked against these patients.

## Physiology changes tried in the sandbox
- **Lower bone-marrow oxygen (mouse measurement):** made the fit worse, because it's tangled up with an already-tuned setting. Don't adopt.
- **Immune make-up from Human Protein Atlas RNA:** little effect. The macrophage version (CD68) trends better but isn't significant. Needs more data.
- **SSTAR still gives 0% visible colonies in every version, and STUCK's effects moved by at most 1.6 points**, so the main forward-run conclusions don't depend on these entries.

## Where things are
- Docs: `SOURCES.md`, `DATA_SUMMARY.md`, `COMPARISON_REAL_VS_MODEL.md`, `MODEL_CHANGE_PROPOSALS.md`, `PHYSIOLOGY_DATA_PACK.md`, `ITERATION_LOG.md`.
- `data/`: cleaned patient tables (ODbL, derived from MSK-MET), comparison tables, sandbox and decomposition results.
- `charts/01–07`.
- `code/`: every script used.
- `model_copy/`, `model_sandbox/`: read-only model copies and sandbox variants.
- `raw/` (170 MB of original downloads) stays in the folder and is **left out of the zip for size**, apart from the small licence, readme and metadata files. The per-run model outputs (`data/model_runs/`, ~12 MB) and the sandbox per-tank rows are also left out of the zip and can be regenerated with `code/run_model_unchanged.py` and `code/sandbox_eval.py`.
