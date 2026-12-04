# COMPARISON_REAL_VS_MODEL.md — real MSK-MET patients vs the unchanged v4 model

**Speculative modelling only; no clinical claims.** The model was run **unchanged** from a read-only copy (`model_copy/v4`), using the calibrated parameter set exactly as the v4 harness uses it. The main arm is "OFF" (sponge layer off, the calibrated baseline): 30,000 runs per cancer type on a fresh seed block (+500000) that calibration never used. A sensitivity arm "ON" (sponge layer on) has 10,000 runs per type. Its P(overt) per type matches the v4 calibration report to within about half a point, which confirms the copy behaves like the original. Hash checks show the original v4 and forward-combined folders were not modified (`logs/original_*_hashes_before.txt`).

**How the two sides line up.** A real "patient" is anyone with at least one recorded distant site. A model "patient" is a run with at least one visible (overt) colony at month 120. Only the model's four organs per cancer type can be compared directly. All 95% intervals are Wilson intervals, except TVD, which uses a bootstrap (500 resamples).

**One fairness warning.** The v4 model was **calibrated to MSK-MET's organ shares**, from the same public release, so the organ-share match below is partly built in. The co-occurrence, first-site, number-of-organs (beyond the ≥2 fraction), sites-outside-the-model and patient-feature results are genuine out-of-sample tests.

## 1. Organ profile per cancer type (in-sample, so a good match is expected)
TVD is total variation distance between the share-of-involvements profiles over the four organs: 0 means identical, 1 means completely different.

| Type | Model runs | Model P(overt) | Real patients with a model organ | TVD real vs model | Real: ≥2 of the 4 organs | Model: ≥2 of the 4 organs |
|---|---|---|---|---|---|---|
| Prostate | 30,000 | 5.1% | 1,346 | 0.045 [0.024, 0.069] | 52.8% [50.2, 55.5] | 13.9% [12.3, 15.7] |
| ER+ Breast | 30,000 | 15.3% | 875 | 0.038 [0.022, 0.053] | 70.3% [67.2, 73.2] | 48.6% [47.2, 50.1] |
| Lung | 30,000 | 23.7% | 2,570 | 0.065 [0.054, 0.075] | 59.7% [57.8, 61.6] | 62.3% [61.2, 63.4] |
| Melanoma | 30,000 | 18.3% | 574 | 0.045 [0.032, 0.065] | 54.2% [50.1, 58.2] | 54.9% [53.6, 56.3] |
| Colorectal | 30,000 | 21.1% | 2,430 | 0.063 [0.054, 0.074] | 67.0% [65.1, 68.8] | 60.3% [59.1, 61.5] |

**Matches:** the organ *profile* is close for every type (TVD 0.04–0.07). **Fails:** prostate and ER+ breast have far too few multi-organ cases (prostate 13.9% vs 52.8%). This failure was already visible in the v4 calibration (fit z-scores −7.1 and −4.4).

### Per organ
| Type | Organ | Real: fraction involved | Model: fraction involved | Real share | Model share (lesion-based, as calibrated) | Model share (patient-based) |
|---|---|---|---|---|---|---|
| Prostate | bone | 84.6% [82.6, 86.4] | 58.8% [56.3, 61.2] | 0.473 | 0.528 | 0.511 |
| Prostate | lung | 18.4% [16.4, 20.5] | 9.2% [7.8, 10.7] | 0.102 | 0.074 | 0.080 |
| Prostate | liver | 20.2% [18.1, 22.4] | 13.6% [12.0, 15.5] | 0.113 | 0.113 | 0.119 |
| Prostate | lymph | 55.9% [53.2, 58.5] | 33.3% [31.0, 35.7] | 0.312 | 0.286 | 0.290 |
| ER+ Breast | bone | 87.8% [85.4, 89.8] | 63.4% [62.0, 64.8] | 0.396 | 0.436 | 0.366 |
| ER+ Breast | lung | 40.0% [36.8, 43.3] | 34.4% [33.1, 35.8] | 0.180 | 0.166 | 0.199 |
| ER+ Breast | liver | 68.0% [64.8, 71.0] | 51.7% [50.3, 53.2] | 0.307 | 0.294 | 0.299 |
| ER+ Breast | brain | 25.9% [23.1, 28.9] | 23.7% [22.5, 24.9] | 0.117 | 0.105 | 0.137 |
| Lung | lung | 64.7% [62.9, 66.6] | 64.4% [63.2, 65.5] | 0.323 | 0.357 | 0.294 |
| Lung | bone | 61.9% [60.0, 63.8] | 60.1% [58.9, 61.2] | 0.309 | 0.278 | 0.274 |
| Lung | liver | 29.1% [27.3, 30.9] | 42.4% [41.2, 43.5] | 0.145 | 0.148 | 0.193 |
| Lung | brain | 44.4% [42.5, 46.4] | 52.2% [51.0, 53.4] | 0.222 | 0.217 | 0.238 |
| Melanoma | lung | 63.9% [59.9, 67.8] | 60.1% [58.8, 61.4] | 0.350 | 0.363 | 0.305 |
| Melanoma | skin | 39.5% [35.6, 43.6] | 43.7% [42.4, 45.0] | 0.217 | 0.199 | 0.222 |
| Melanoma | liver | 39.2% [35.3, 43.3] | 45.6% [44.3, 46.9] | 0.215 | 0.214 | 0.232 |
| Melanoma | brain | 39.9% [36.0, 44.0] | 47.6% [46.3, 48.9] | 0.219 | 0.224 | 0.242 |
| Colorectal | liver | 80.9% [79.3, 82.5] | 68.1% [66.9, 69.2] | 0.391 | 0.409 | 0.328 |
| Colorectal | lung | 56.9% [54.9, 58.8] | 58.2% [57.0, 59.4] | 0.275 | 0.276 | 0.280 |
| Colorectal | bone | 20.0% [18.5, 21.6] | 29.4% [28.3, 30.5] | 0.097 | 0.093 | 0.142 |
| Colorectal | peritoneum | 49.2% [47.2, 51.2] | 51.9% [50.6, 53.1] | 0.238 | 0.222 | 0.250 |

Fractions involved overlap in only 7 of 20 organ rows. The *shares* (relative pattern) match. The absolute per-patient involvement does not, because the model gives too few organs per patient in prostate, breast and colorectal (liver) and too many in lung and melanoma.

## 2. Number of the four organs involved (only the ≥2 fraction was a calibration target)
| Type | Organs | Real | Model |
|---|---|---|---|
| Prostate | 1 | 47.2% [44.5, 49.8] | 86.1% [84.3, 87.7] |
| Prostate | 2 | 32.1% [29.7, 34.6] | 12.9% [11.3, 14.7] |
| Prostate | 3 | 15.2% [13.4, 17.2] | 0.9% [0.5, 1.5] |
| Prostate | 4 | 5.5% [4.4, 6.8] | 0.1% [0.0, 0.4] |
| ER+ Breast | 1 | 29.7% [26.8, 32.8] | 51.4% [49.9, 52.8] |
| ER+ Breast | 2 | 30.1% [27.1, 33.2] | 28.5% [27.2, 29.8] |
| ER+ Breast | 3 | 29.0% [26.1, 32.1] | 15.6% [14.6, 16.7] |
| ER+ Breast | 4 | 11.2% [9.3, 13.5] | 4.5% [3.9, 5.1] |
| Lung | 1 | 40.3% [38.4, 42.2] | 37.7% [36.6, 38.8] |
| Lung | 2 | 29.3% [27.6, 31.1] | 24.4% [23.4, 25.4] |
| Lung | 3 | 20.2% [18.7, 21.8] | 19.0% [18.2, 20.0] |
| Lung | 4 | 10.1% [9.0, 11.3] | 18.8% [17.9, 19.7] |
| Melanoma | 1 | 45.8% [41.8, 49.9] | 45.1% [43.7, 46.4] |
| Melanoma | 2 | 31.4% [27.7, 35.3] | 25.0% [23.9, 26.2] |
| Melanoma | 3 | 17.2% [14.4, 20.6] | 17.8% [16.9, 18.9] |
| Melanoma | 4 | 5.6% [4.0, 7.8] | 12.1% [11.3, 13.0] |
| Colorectal | 1 | 33.0% [31.2, 34.9] | 39.7% [38.5, 40.9] |
| Colorectal | 2 | 34.9% [33.0, 36.8] | 26.3% [25.3, 27.4] |
| Colorectal | 3 | 24.0% [22.4, 25.8] | 20.7% [19.8, 21.8] |
| Colorectal | 4 | 8.0% [7.0, 9.2] | 13.3% [12.4, 14.1] |

The CIs overlap in 5 of 20 rows. For lung and melanoma the model has too many four-organ cases, and for prostate and breast far too few.

## 3. Which organ shows metastasis first (held out from the v4 fit)
Real first sites come from the diagnosis timeline (earliest day offset among the model's four organs, ties split). Model first sites are the first overt organ in each run.

| Type | Organ | Real | Model | CIs overlap |
|---|---|---|---|---|
| Prostate | bone | 62.9% [60.3, 65.5] (n=1,317) | 53.0% [50.4, 55.4] | no |
| Prostate | lung | 6.1% [5.0, 7.6] (n=1,317) | 7.5% [6.3, 8.9] | yes |
| Prostate | liver | 3.4% [2.6, 4.6] (n=1,317) | 11.9% [10.4, 13.7] | no |
| Prostate | lymph | 27.5% [25.2, 30.0] (n=1,317) | 27.6% [25.4, 29.9] | yes |
| ER+ Breast | bone | 59.6% [56.3, 62.8] (n=856) | 42.5% [41.1, 43.9] | no |
| ER+ Breast | lung | 14.7% [12.4, 17.2] (n=856) | 17.3% [16.2, 18.4] | yes |
| ER+ Breast | liver | 22.8% [20.1, 25.7] (n=856) | 29.6% [28.3, 30.9] | no |
| ER+ Breast | brain | 2.9% [2.0, 4.3] (n=856) | 10.6% [9.8, 11.6] | no |
| Lung | lung | 36.7% [34.9, 38.6] (n=2,484) | 33.4% [32.3, 34.5] | no |
| Lung | bone | 34.9% [33.1, 36.8] (n=2,484) | 28.9% [27.9, 30.0] | no |
| Lung | liver | 9.1% [8.0, 10.3] (n=2,484) | 15.9% [15.1, 16.8] | no |
| Lung | brain | 19.3% [17.8, 20.9] (n=2,484) | 21.8% [20.8, 22.7] | yes |
| Melanoma | lung | 38.7% [34.7, 42.8] (n=559) | 33.9% [32.6, 35.1] | yes |
| Melanoma | skin | 27.7% [24.1, 31.5] (n=559) | 20.5% [19.4, 21.6] | no |
| Melanoma | liver | 16.1% [13.3, 19.4] (n=559) | 22.2% [21.1, 23.3] | no |
| Melanoma | brain | 17.5% [14.6, 20.9] (n=559) | 23.5% [22.4, 24.6] | no |
| Colorectal | liver | 61.7% [59.7, 63.6] (n=2,401) | 38.6% [37.4, 39.8] | no |
| Colorectal | lung | 16.6% [15.1, 18.1] (n=2,401) | 28.3% [27.2, 29.5] | no |
| Colorectal | bone | 2.1% [1.6, 2.8] (n=2,401) | 9.5% [8.8, 10.2] | no |
| Colorectal | peritoneum | 19.6% [18.1, 21.3] (n=2,401) | 23.6% [22.5, 24.6] | no |

CIs overlap in 5 of 20 rows. Clear misses: colorectal liver-first (real 61.7% vs model 38.6%), ER+ breast bone-first (59.6% vs 42.5%), and the model starting in the brain too often (breast 10.6% vs 2.9%) and in the liver for prostate (11.9% vs 3.4%). In the real data the first site is more concentrated in the "home" organ than the model produces.

## 4. Organ pairs that occur together (held out)
Odds ratio > 1 means the two organs tend to be involved in the same patient.

| Type | Pair | Real OR [95% CI] | Model OR [95% CI] | Same side of 1 | CIs overlap |
|---|---|---|---|---|---|
| Prostate | bone|lung | 0.80 [0.55, 1.15] | 0.16 [0.10, 0.24] | yes | no |
| Prostate | bone|liver | 1.72 [1.13, 2.62] | 0.11 [0.07, 0.16] | no | no |
| Prostate | bone|lymph | 0.28 [0.20, 0.40] | 0.10 [0.07, 0.12] | yes | no |
| Prostate | lung|liver | 3.41 [2.52, 4.61] | 0.38 [0.19, 0.77] | no | no |
| Prostate | lung|lymph | 1.79 [1.34, 2.39] | 0.28 [0.17, 0.45] | no | no |
| Prostate | liver|lymph | 2.24 [1.68, 2.99] | 0.36 [0.25, 0.53] | no | no |
| ER+ Breast | bone|lung | 1.13 [0.75, 1.71] | 0.78 [0.69, 0.88] | no | yes |
| ER+ Breast | bone|liver | 0.81 [0.52, 1.27] | 0.63 [0.56, 0.71] | yes | yes |
| ER+ Breast | bone|brain | 3.66 [1.90, 7.05] | 0.91 [0.79, 1.05] | no | no |
| ER+ Breast | lung|liver | 1.97 [1.46, 2.67] | 0.78 [0.69, 0.88] | no | no |
| ER+ Breast | lung|brain | 1.85 [1.36, 2.51] | 1.10 [0.95, 1.27] | yes | no |
| ER+ Breast | liver|brain | 2.45 [1.70, 3.53] | 0.98 [0.85, 1.12] | no | no |
| Lung | lung|bone | 0.57 [0.48, 0.67] | 1.33 [1.21, 1.47] | no | no |
| Lung | lung|liver | 1.12 [0.93, 1.34] | 1.59 [1.44, 1.76] | yes | no |
| Lung | lung|brain | 0.63 [0.53, 0.74] | 1.56 [1.42, 1.72] | no | no |
| Lung | bone|liver | 3.02 [2.48, 3.68] | 1.71 [1.55, 1.88] | yes | no |
| Lung | bone|brain | 1.63 [1.38, 1.91] | 1.55 [1.41, 1.71] | yes | yes |
| Lung | liver|brain | 1.49 [1.25, 1.76] | 1.84 [1.67, 2.02] | yes | yes |
| Melanoma | lung|skin | 0.32 [0.22, 0.46] | 1.20 [1.07, 1.34] | no | no |
| Melanoma | lung|liver | 2.55 [1.76, 3.70] | 1.11 [1.00, 1.24] | yes | no |
| Melanoma | lung|brain | 1.49 [1.05, 2.12] | 1.04 [0.94, 1.16] | yes | yes |
| Melanoma | skin|liver | 0.46 [0.32, 0.65] | 1.32 [1.18, 1.47] | no | no |
| Melanoma | skin|brain | 0.42 [0.29, 0.60] | 1.26 [1.13, 1.40] | no | no |
| Melanoma | liver|brain | 1.45 [1.03, 2.04] | 1.25 [1.12, 1.39] | yes | yes |
| Colorectal | liver|lung | 1.25 [1.02, 1.53] | 1.03 [0.93, 1.15] | yes | yes |
| Colorectal | liver|bone | 1.56 [1.18, 2.06] | 1.51 [1.34, 1.70] | yes | yes |
| Colorectal | liver|peritoneum | 0.63 [0.51, 0.77] | 1.13 [1.02, 1.26] | no | no |
| Colorectal | lung|bone | 3.46 [2.73, 4.37] | 1.82 [1.62, 2.04] | yes | no |
| Colorectal | lung|peritoneum | 0.78 [0.66, 0.91] | 1.35 [1.22, 1.49] | no | no |
| Colorectal | bone|peritoneum | 1.28 [1.05, 1.56] | 1.86 [1.66, 2.08] | yes | no |

**This is the model's weakest point:** only 15 of 30 pairs are on the same side of 1, and 8 of 30 CIs overlap. The real data have structure the model lacks. In melanoma, skin metastasis goes *against* visceral sites (skin|lung OR 0.32). In lung adenocarcinoma, lung and bone/brain go against each other. In prostate, lung and liver cluster strongly (OR 3.4), while the model makes almost every prostate pair strongly negative.

## 5. Rare-organ pattern: sites the model has no place for
| Type | Real: ≥1 site outside the model's 4 organs | Real: ONLY sites outside them | Most common outside sites | Model |
|---|---|---|---|---|
| Prostate | 53.1% [50.7, 55.4] | 10.1% [8.8, 11.6] | male genital 27.6%; bladder ut 18.4%; pns 16.6% | 0% (no compartment) |
| ER+ Breast | 61.9% [59.1, 64.7] | 8.1% [6.6, 9.8] | dist ln 43.5%; pleura 19.2%; skin 18.2% | 0% (no compartment) |
| Lung | 69.2% [67.6, 70.7] | 14.1% [12.9, 15.3] | pleura 43.0%; dist ln 20.2%; adrenal gland 15.3% | 0% (no compartment) |
| Melanoma | 53.8% [50.1, 57.4] | 6.1% [4.6, 8.1] | bone 28.5%; intra abdominal 18.6%; biliary tract 16.5% | 0% (no compartment) |
| Colorectal | 52.6% [50.8, 54.4] | 4.4% [3.7, 5.2] | dist ln 22.2%; bowel 19.4%; female genital 9.0% | 0% (no compartment) |

Pooled over the five types, **59.4% of real metastatic patients (5,894 of 9,916) have at least one recorded site outside the model's four organs, and 9.2% have only such sites.** "Unspecified distant metastasis" (61–81%) is not counted here. The model cannot represent any of these: pleura and adrenal in lung cancer, distant lymph nodes in breast and colorectal, bone in melanoma, bowel in colorectal, and others.

## 6. Person-to-person differences (the "specific" part)
Within each cancer type the model uses **one parameter set for everyone**. Its only per-run variable is a "frailty" multiplier on shedding. In the model, high-frailty runs get more organs overall: ER+ breast averages 2.4 organs vs 1.2 for low-frailty runs. The *pattern* also flattens a little: in colorectal the liver share goes from 0.37 to 0.30 (`data/compare_frailty.csv`).

The real data show feature-specific organ shifts that survive adjustment for overall burden (Mantel–Haenszel, stratified by the number of other sites). 62 of 428 tests have q < 0.05, and **50 of them excluding the biopsy-site artefact** (Prostate 12, Lung 19, Colorectal 12, Melanoma 5, ER+ Breast 2). Examples: AR amplification → bone in prostate (OR 4.7 [3.0, 7.2]); SMAD4 deletion → peritoneum in colorectal (2.5 [1.6, 3.9]); CCND1 amplification → brain in lung adenocarcinoma (2.5 [1.4, 4.2]); ESR1 mutation → liver in ER+ breast (2.3 [1.5, 3.5]); BRAF mutation is *less* often in brain in lung adenocarcinoma (OR ≈ 0.5). See `charts/06_*` and `data/real_subgroup_organ_effects_burden_adjusted.csv`. These are associations in a selected hospital cohort, not causes. The burden adjustment is coarse, so some burden effect remains.

**The unchanged model cannot express any of these differences.** That is the main reason a person-specific fit needs model changes, which are proposed, not implemented, in `MODEL_CHANGE_PROPOSALS.md`.

## 7. Sponge-ON sensitivity arm
| Type | Model P(overt) | TVD | Model ≥2 organs |
|---|---|---|---|
| Prostate | 2.9% | 0.033 [0.017, 0.088] | 7.9% [5.3, 11.6] |
| ER+ Breast | 11.2% | 0.034 [0.019, 0.059] | 38.9% [36.1, 41.8] |
| Lung | 21.2% | 0.055 [0.042, 0.069] | 58.3% [56.2, 60.4] |
| Melanoma | 14.1% | 0.038 [0.024, 0.067] | 50.4% [47.8, 53.0] |
| Colorectal | 17.7% | 0.063 [0.051, 0.076] | 52.7% [50.4, 55.1] |

With the sponge on, the organ profile is equally close, but multi-organ cases drop further (worse for prostate and breast). The co-occurrence result is essentially unchanged: 14/30 on the same side and 10/30 overlapping.


## 8. Universal Decomposition of the real-vs-model gap and of combined patient features
Definition: `/workspace/oroboro-launcher/knowledge/universal_decomposition.md`, R(C) = Σ R(Ci) + R(I) exactly, with R(I) the cross-component remainder. Every row below passes the check "parts + R(I) = whole" (largest residual 5.6e-17). Full table: `data/universal_decomposition.csv`.

### 8a. Why the organ-involvement fractions miss: pattern vs burden
For each organ, fraction involved = (share of involvements) × (mean number of the four organs per patient). So the real-minus-model gap splits exactly into a **pattern part** (share gap × model burden), a **burden part** (model share × burden gap), and the interaction R(I) (share gap × burden gap). Percentage points, bootstrap 95% CI for R(I):

| Type | Organ | Whole gap (real − model) | Pattern part | Burden part | R(I) [95% CI] | Check |
|---|---|---|---|---|---|---|
| Prostate | bone | +25.8 | -4.5 | +32.8 | **-2.49** [-4.28, -0.88] | pass |
| Prostate | lung | +9.2 | +2.6 | +5.1 | **+1.45** [+0.29, +2.39] | pass |
| Prostate | liver | +6.6 | -0.7 | +7.6 | **-0.38** [-1.32, +0.71] | pass |
| Prostate | lymph | +22.5 | +2.5 | +18.6 | **+1.41** [-0.01, +3.01] | pass |
| ER+ Breast | bone | +24.4 | +5.2 | +17.8 | **+1.44** [+0.82, +2.09] | pass |
| ER+ Breast | lung | +5.6 | -3.2 | +9.6 | **-0.89** [-1.64, -0.14] | pass |
| ER+ Breast | liver | +16.3 | +1.4 | +14.5 | **+0.40** [-0.23, +1.03] | pass |
| ER+ Breast | brain | +2.3 | -3.4 | +6.6 | **-0.95** [-1.51, -0.36] | pass |
| Lung | lung | +0.4 | +6.5 | -5.5 | **-0.56** [-0.86, -0.32] | pass |
| Lung | bone | +1.8 | +7.7 | -5.2 | **-0.66** [-0.91, -0.42] | pass |
| Lung | liver | -13.3 | -10.6 | -3.6 | **+0.91** [+0.61, +1.22] | pass |
| Lung | brain | -7.8 | -3.6 | -4.5 | **+0.31** [+0.13, +0.51] | pass |
| Melanoma | lung | +3.9 | +8.9 | -4.4 | **-0.65** [-1.21, -0.26] | pass |
| Melanoma | skin | -4.1 | -1.0 | -3.2 | **+0.07** [-0.33, +0.33] | pass |
| Melanoma | liver | -6.4 | -3.3 | -3.3 | **+0.24** [-0.02, +0.70] | pass |
| Melanoma | brain | -7.7 | -4.6 | -3.5 | **+0.33** [+0.03, +0.79] | pass |
| Colorectal | liver | +12.9 | +13.1 | -0.2 | **-0.03** [-0.35, +0.24] | pass |
| Colorectal | lung | -1.3 | -1.2 | -0.1 | **+0.00** [-0.03, +0.05] | pass |
| Colorectal | bone | -9.4 | -9.4 | -0.1 | **+0.02** [-0.16, +0.26] | pass |
| Colorectal | peritoneum | -2.7 | -2.5 | -0.1 | **+0.01** [-0.05, +0.07] | pass |

Reading: in **prostate and ER+ breast the gap is almost all burden.** The model gives each "patient" too few organs; for prostate bone, +32.8 of the +25.8-point gap is burden. In **colorectal it is all pattern** (liver +13.1 pattern, burden ≈ 0). Lung and melanoma mix both, with opposite signs. The interaction is small everywhere (≤ 2.5 pts), but its CI excludes 0 in 11 of 20 rows, so pattern and burden errors are not fully independent.

### 8b. Two patient features on one organ (real data, observational)
Whole = P(organ involved | both features) − P(… | neither), which splits into each feature alone plus R(I) = P11 − P10 − P01 + P00 (normal-approximation CI):

| Type: feature A × feature B → organ | Whole | A only | B only | R(I) [95% CI] | Check | n (neither) |
|---|---|---|---|---|---|---|
| Prostate: amp_AR x fga_top_third -> bone | +33.6 | +37.7 | +22.7 | **-26.8** [-36.0, -17.6] | pass | n00=1101 n10=75 n01=396 n11=190 |
| Prostate: amp_AR x fga_top_third -> lymph | +37.1 | +34.3 | +21.7 | **-18.9** [-32.6, -5.2] | pass | n00=1101 n10=75 n01=396 n11=190 |
| Prostate: del_PTEN x fga_top_third -> liver | +35.1 | +3.9 | +16.5 | **+14.8** [+3.3, +26.4] | pass | n00=1070 n10=106 n01=462 n11=124 |
| Lung: amp_EGFR x fga_top_third -> brain | +30.1 | +21.4 | +18.7 | **-10.0** [-23.1, +3.2] | pass | n00=2129 n10=104 n01=977 n11=139 |
| Lung: mut_EGFR x fga_top_third -> brain | +25.1 | +6.4 | +18.0 | **+0.7** [-6.8, +8.3] | pass | n00=1689 n10=544 n01=699 n11=417 |
| Colorectal: mut_KRAS x mut_APC -> lung | +16.4 | +5.6 | +1.5 | **+9.3** [+0.6, +18.0] | pass | n00=410 n10=261 n01=1199 n11=1068 |
| ER+ Breast: mut_ESR1 x fga_top_third -> liver | +35.5 | +28.7 | +13.7 | **-6.9** [-22.7, +9.0] | pass | n00=689 n10=81 n01=327 n11=54 |

Reading: in prostate, AR amplification and high FGA each raise bone and lymph involvement, but together they add less than the sum (R(I) −26.8 and −18.9 pts). Bone is already 89% involved with AR amplification, so this is largely a **ceiling**. PTEN deletion × high FGA on prostate liver (+14.8) and KRAS × APC on colorectal lung (+9.3) are **positive interactions**: the pair matters more than either alone. These are associations in a selected cohort, not causes. Any per-patient covariate model (Proposal A1) would need interaction terms, not just additive ones.

## Bottom line
- **Matches:** each cancer type's relative organ pattern, which it was fitted to, and the multi-organ fraction for lung, melanoma and colorectal.
- **Fails:** which organs go together, which organ comes first, how many organs a prostate or breast patient has, every site outside the four modelled organs (about 6 in 10 real metastatic patients have one), and every patient-level genetic difference.
- Nothing here measures dormancy, because the public data have no dormancy observations.

Files: `data/compare_*.csv`, `charts/01–06`.
