# MODEL_CHANGE_PROPOSALS.md

**Status: proposals only. Nothing in this file has been adopted into the real model, its parameters, the launcher or any existing folder.** Per the instruction "don't implement any changes except for the data until you consider the effect it's going to have on the overall model", each proposal lists what it would change, which outputs would shift, what could break the tuned fit, and how to test it. Part B reports physiology changes that **were tried in a sandbox copy only** (`model_sandbox/`) with paired seeds. Speculative modelling only; no clinical claims.

## Part A — What a per-patient fit would require (not implemented, not tested)

### What the public data can and cannot inform
| Model input | Can MSK-MET inform it? | Identifiability | Notes |
|---|---|---|---|
| Organ arrival / permissiveness per cancer type | Yes (organ involvement, first site, co-occurrence) | Only *ratios* between organs; arrival and permissiveness are confounded (both raise the same organ's share) | Already used for v4's type-level fit |
| Per-patient organ affinity (genotype → organ) | Partly: 50 burden-adjusted feature→organ associations (q<0.05) | Weak per person (one yes/no per organ per patient); acceptable at the subgroup level | Associations in a selected cohort, not mechanisms |
| Per-patient metastatic burden (shedding / frailty) | Yes: met-site count, FGA (chromosomal instability) | Moderate at the subgroup level; shedding, survival in blood and colonization are not separable from organ counts alone | Nguyen et al. report CIN tracks burden in some types |
| Timing (months to overt) | Weakly: day offsets and age bins, censored | Poor: sequencing date ≠ onset; heavy censoring | Only first-site ORDER is reliable |
| Dormancy (entry, depth, wake rate, clearance) | **No**: no dormancy, DTC or CTC observations | **Not identifiable** from this data | Would stay on Luzzi / Braun priors |
| Sponge, S\*, weave, Levy weights, cilia | No | Not identifiable | Model constructs with no observable counterpart in patient data |
| Organs outside the model (pleura, adrenal, distant LN, bowel, …) | Yes (counts) | Good for shares | Needs new compartments (structural change) |

### Proposal A1 — patient covariates on organ affinity (per-patient permissiveness multipliers)
- **Change:** organ permissiveness for patient *i* = type baseline × exp(Σ β_g·x_ig), with x from mutations/CNA/FGA and β fitted to the burden-adjusted associations.
- **Expected effect:** the organ mix varies between "patients" inside a type, which can begin to reproduce section 6 of COMPARISON. Type-level organ shares move unless the baseline is re-centred so the mean multiplier stays 1, so it must be re-centred.
- **Could break:** the tuned TVD and incidence fit (each type's shares are an average over the new mix). Overfitting risk: about 30 genes × 4 organs × 5 types is roughly 600 coefficients against 9,916 metastatic patients with one yes/no per organ. Selection bias: the hospital cohort over-represents advanced disease.
- **Test:** fit β on half the patients and score the other half (held-out per-patient log-likelihood of the organ pattern). Keep only coefficients that replicate across halves. Require that type-level TVD, incidence and DTC terms do not get worse (paired seeds).

### Proposal A2 — patient covariates on burden (frailty drawn from FGA/TMB instead of a pure random draw)
- **Change:** the frailty mean depends on FGA tertile (and possibly TMB) instead of being Gamma(k, mean 1) for everyone.
- **Expected effect:** more realistic number-of-organs spread (the model under-produces ≥2 organs in prostate and breast). P(overt) per type shifts unless shedding is re-centred.
- **Could break:** the incidence anchors (10-year metastasis probability) and the ≥2-organ fit. The frailty shape k was tuned (0.168), and a covariate-driven mean would double-count variance unless k is re-fitted.
- **Test:** compare the number-of-organs distribution and the FGA-tertile split of met-site count, model vs real, on held-out patients. Re-fit k jointly. Check the incidence z-terms.

### Proposal A3 — organ pairs (co-occurrence) through a shared-route or seeding-cascade term
- **Change:** add correlated arrival, either through a per-run latent "route" (e.g. haematogenous vs lymphatic/serosal) or through metastasis-to-metastasis reseeding (the optional v4 `reseed` layer is the nearest existing mechanism).
- **Expected effect:** this targets the weakest result (15/30 organ pairs on the right side of 1). Negative pairs such as melanoma skin vs visceral need a route split, which reseeding alone cannot produce.
- **Could break:** organ shares and the ≥2-organ fraction (both would need re-fitting). The S\*/STUCK contrasts may shift, because reseeding adds secondary shedding.
- **Test:** held-out co-occurrence ORs (sign agreement and CI overlap), first-site shares, and the paired S\*/STUCK contrasts against the current model.

### Proposal A4 — add compartments for common sites outside the model
- **Change:** add pleura, adrenal and distant lymph nodes (and bowel for colorectal), or one pooled "other" compartment per type.
- **Expected effect:** 59% of real metastatic patients have such a site, and the model would stop forcing all spread into four organs. The existing four-organ shares would fall in absolute terms.
- **Could break:** this is structural. The four-organ calibration targets, the sponge and S\* mesh (built per organ), the 3D ecosystem layout (seven organs) and all earlier paired comparisons would stop being like-for-like. Physiology for these organs (blood flow, capillary type, pO2) would need sourcing (ICRP 89 has adrenal blood flow and mass).
- **Test:** fit on the extended targets and check that the existing four-organ ratios are preserved within the current TVD. Re-run S\*/STUCK contrasts and record any shift.

### Proposal A5 — per-patient "digital twin" runs (fit each anonymous patient)
- **Change:** for each de-identified patient, condition the model on cancer type plus covariates, then score how well the simulated organ set reproduces that patient's recorded set.
- **Expected effect:** a per-patient goodness-of-fit score that shows where the model fails person by person. It would **not** be a prediction for any real person.
- **Risks:** one observation per patient is far too little to fit any free parameter per person. It is only meaningful as scoring of a covariate model (A1/A2), not as free per-patient tuning. Survival fields must not be turned into prognostic statements.
- **Test:** calibration of predicted organ probabilities (reliability curves) on held-out patients.

### Things the data cannot fix
- **Dormancy is unobserved.** Nothing in MSK-MET constrains dormancy depth, wake rate, sponge holding or the S\* hold. Those parts would stay unidentifiable, and the S\* "hold" result cannot be checked against these patients.
- **Selection bias.** The cohort is patients sequenced at one cancer centre, enriched for advanced disease and with biopsy-site inflation. Any fit should down-weight the biopsied organ (or use primary-sample patients only as a check).
- **Censoring and timing.** Sequencing time is not disease-onset time.


## Part B — physiology changes tried in the SANDBOX only (not adopted)

**Set-up.** `model_sandbox/eco_control` is a byte-identical copy of the forward-combined ecosystem code and params, with its own v4 copy. It reproduced the original forward-combined run **exactly: 1,500 of 1,500 tank rows identical** (BASE/SSTAR/STUCK, sponge OFF, seeds k < 100). Each variant changes one table entry in `params/organ_properties.json` and nothing else. All runs use paired seeds and at most 2 worker processes.
- **Tuned-fit block:** arm C_OFF, 600 hold-out seeds per type (k = 200000…), scored with the model's own `tune_bio.evaluate_rows` loss (lower = closer to the public targets). The unchanged copy scores **9.91 [7.60, 14.54]**; the tuning report gave 10.98 on 1,000 seeds.
- **Contrast block:** BASE, SSTAR and STUCK arms, 100 seeds per type × 5 types = 500 paired tanks per arm (sponge OFF).

Values are **variant minus unchanged copy** on the same seeds, as percentage points (dormant: cells per tank), with 95% CIs.

| Change | Data used | Δ tuned-fit loss | Δ P(overt), BASE | Δ P(fully cleared), BASE | Δ dormant/tank, BASE | Δ P(overt), STUCK arm | Δ dormant/tank, SSTAR arm | Recommendation |
|---|---|---|---|---|---|---|---|---|
| Bone-marrow pO2 48.9 → **32 mmHg** | SPENCER2014 upper bound (mouse, in vivo) | +0.22 [-0.53, +0.90] | -0.2 [-0.6, +0.2] | +0.2 [-0.2, +0.6] | +0.002 [-0.002, +0.006] | +0.0 [+0.0, +0.0] | +0.000 [+0.000, +0.000] | Don't adopt |
| Bone-marrow pO2 48.9 → **9.9 mmHg** | SPENCER2014 lowest peri-sinusoidal value (mouse) | +2.95 [+0.13, +6.34] | -0.6 [-1.3, +0.1] | +0.2 [-0.2, +0.6] | +0.006 [-0.013, +0.025] | -0.2 [-0.6, +0.2] | +0.000 [+0.000, +0.000] | Don't adopt as is |
| Immune score: ordinal → **HPA CD45 (PTPRC) RNA**, log-rescaled 0–2 | HPA_v26 | -0.47 [-2.07, +1.06] | +0.0 [-0.8, +0.8] | -0.8 [-1.6, -0.0] | +0.068 [+0.025, +0.111] | +1.6 [+0.5, +2.7] | +0.076 [+0.030, +0.122] | Needs more data |
| Immune score: ordinal → **HPA CD68 RNA** (macrophages), log-rescaled 0–2 | HPA_v26 | -1.17 [-3.30, +0.21] | -0.2 [-1.1, +0.7] | -0.2 [-1.1, +0.7] | +0.010 [-0.026, +0.046] | +0.8 [-0.2, +1.8] | +0.000 [-0.039, +0.039] | Needs more data (most promising) |
| Both: bone pO2 9.9 **and** PTPRC immune score | as above | +3.49 [-0.47, +7.63] | -0.6 [-1.6, +0.4] | -0.6 [-1.5, +0.3] | +0.072 [+0.026, +0.118] | +1.2 [+0.1, +2.3] | +0.076 [+0.030, +0.122] | Don't adopt |

Effects of SSTAR and STUCK in the unchanged copy (paired, same 500 tanks): SSTAR − BASE overt -24.6 pts; STUCK − BASE overt -19.6 pts, fully cleared +23.0 pts. **None of the five changes moved the SSTAR result.** Overt stays 0% in every variant. Full table: `data/sandbox_effects.csv`; organ shares: `data/sandbox_organ_shares.csv`; fit z-terms: `data/sandbox_fit_z_terms.csv`; chart `charts/07_sandbox_change_effects.png`.

### What each change does, and why the recommendation
1. **Bone pO2 → 32 mmHg.** Almost no effect: the fit loss is unchanged within its CI, and outcomes differ in 1–3 tanks of 500. **Don't adopt.** It doesn't hurt, but it doesn't help, and it rests on mouse data.
2. **Bone pO2 → 9.9 mmHg.** It **worsens the tuned fit** (loss +2.95, CI excludes 0). Lower oxygen slows waking in bone through the tuned exponent b_o2 = 0.52, so the bone share falls: prostate 0.52 → 0.32 (target 0.47) and ER+ breast 0.30 → 0.18 (target 0.40). Dormant cells in the fit block rise slightly. **Don't adopt as is.** The tuned b_o2 was fitted *with* the 48.9 value, and in bone only the product (pO2/40)^b matters, so pO2 and b_o2 are **confounded**. A data-driven bone pO2 would only make sense with b_o2 re-tuned at the same time, and with human (not mouse) niche data.
3. **Immune score from CD45 RNA.** The fit is unchanged within its CI (−0.47). Dormant cells rise a little (+0.07/tank in BASE and SSTAR), and STUCK becomes slightly less effective (overt +1.6 pts in the STUCK arm). The ranking changes a lot: liver drops from "high" to 0.8 and bone/lung rise. **Needs more data.** Bulk RNA is dominated by organ cells (hepatocytes in liver), so it measures immune-cell *density* poorly, and nothing here measures killing.
4. **Immune score from CD68 RNA.** This is the only change whose fit **trends better** (−1.17 [−3.30, +0.21]; CI just includes 0). The prostate multi-organ term improves (z −7.4 → −6.0). Outcomes are unchanged within CIs, except fewer dormant cells under STUCK (−0.04/tank). **Needs more data:** it is worth a proper test with a larger seed block and a re-tune of g_imm, ideally with single-cell or histology immune counts instead of bulk RNA.
5. **Both bone pO2 9.9 and CD45 together.** This inherits the worse fit from the pO2 change (+3.49, CI just includes 0). **Don't adopt.** The interaction is broken down in Part C.

**What would break if any of these were adopted without re-tuning:** the tuned couplings (b_o2, g_imm, a_perm) were fitted with the current table, so changing a table value shifts organ shares and the multi-organ fraction. The paired SSTAR/STUCK *differences* barely moved (|Δ| ≤ 1.6 pts), so the main forward-run conclusions do not depend on these entries.

## Part C — Universal Decomposition of combined effects (reporting only)
Definition used: `/workspace/oroboro-launcher/knowledge/universal_decomposition.md`, R(C) = Σ R(Ci) + R(I) exactly. Full table, including every check: `data/universal_decomposition.csv`. **All 70 decompositions pass the check "parts + R(I) = whole"** (largest residual 5.6e-17, rounding only).

**C1. Two physiology changes combined** (bone pO2 9.9 + CD45 immune score; percentage points, dormant in cells/tank, loss in loss units):
| Context | Outcome | Whole | Part 1 | Part 2 | R(I) [95% CI] | Check |
|---|---|---|---|---|---|---|
| arm BASE: bone pO2 9.9 + immune(PTPRC) | overt_any | -0.60 | bone pO2 9.9: -0.60 | immune PTPRC: +0.00 | **+0.00** [+0.00, +0.00] | pass |
| arm BASE: bone pO2 9.9 + immune(PTPRC) | eliminated | -0.60 | bone pO2 9.9: +0.20 | immune PTPRC: -0.80 | **+0.00** [+0.00, +0.00] | pass |
| arm BASE: bone pO2 9.9 + immune(PTPRC) | dormant | +0.072 | bone pO2 9.9: +0.006 | immune PTPRC: +0.068 | **-0.002** [-0.006, +0.002] | pass |
| arm SSTAR: bone pO2 9.9 + immune(PTPRC) | overt_any | +0.00 | bone pO2 9.9: +0.00 | immune PTPRC: +0.00 | **+0.00** [+0.00, +0.00] | pass |
| arm SSTAR: bone pO2 9.9 + immune(PTPRC) | eliminated | -0.40 | bone pO2 9.9: +0.00 | immune PTPRC: -0.40 | **+0.00** [+0.00, +0.00] | pass |
| arm SSTAR: bone pO2 9.9 + immune(PTPRC) | dormant | +0.076 | bone pO2 9.9: +0.000 | immune PTPRC: +0.076 | **+0.000** [+0.000, +0.000] | pass |
| arm STUCK: bone pO2 9.9 + immune(PTPRC) | overt_any | +1.20 | bone pO2 9.9: -0.20 | immune PTPRC: +1.60 | **-0.20** [-0.59, +0.19] | pass |
| arm STUCK: bone pO2 9.9 + immune(PTPRC) | eliminated | -0.80 | bone pO2 9.9: +0.20 | immune PTPRC: -1.20 | **+0.20** [-0.19, +0.59] | pass |
| arm STUCK: bone pO2 9.9 + immune(PTPRC) | dormant | +0.012 | bone pO2 9.9: +0.002 | immune PTPRC: +0.010 | **+0.000** [+0.000, +0.000] | pass |
| fit block C_OFF: bone pO2 9.9 + immune(PTPRC) | tuned-fit loss (eval_fit_big) | +3.493 | bone pO2 9.9: +2.951 | immune PTPRC: -0.470 | **+1.013** [-0.054, +2.978] | pass |

The two changes act **almost independently** on outcomes (R(I) ≈ 0 everywhere, CIs include 0). On the fit loss the interaction is +1.01 [−0.05, +2.98]. That is not significant, but the loss is a non-linear score, so some interaction is expected even when the changes act independently.

**C2. Physiology change × intervention.** Only the rows whose R(I) CI excludes 0 are shown here; all 30 rows are in the CSV:
| Context | Outcome | Whole | Part 1 | Part 2 | R(I) [95% CI] | Check |
|---|---|---|---|---|---|---|
| imm_PTPRC x STUCK | overt_any | -18.00 | imm_PTPRC on BASE: +0.00 | STUCK in unchanged copy: -19.60 | **+1.60** [+0.25, +2.95] | pass |
| imm_PTPRC x STUCK | dormant | -0.812 | imm_PTPRC on BASE: +0.068 | STUCK in unchanged copy: -0.822 | **-0.058** [-0.107, -0.009] | pass |
| imm_CD68 x STUCK | dormant | -0.862 | imm_CD68 on BASE: +0.010 | STUCK in unchanged copy: -0.822 | **-0.050** [-0.096, -0.004] | pass |
| combo_bone9p9_PTPRC x STUCK | overt_any | -18.40 | combo_bone9p9_PTPRC on BASE: -0.60 | STUCK in unchanged copy: -19.60 | **+1.80** [+0.39, +3.21] | pass |
| combo_bone9p9_PTPRC x STUCK | dormant | -0.810 | combo_bone9p9_PTPRC on BASE: +0.072 | STUCK in unchanged copy: -0.822 | **-0.060** [-0.113, -0.007] | pass |

The CD45 and CD68 immune scores interact with STUCK: STUCK removes slightly *more* dormant cells and (for CD45) prevents slightly *fewer* overt colonies than the sum of parts predicts. These interactions are small (≤ 6 hundredths of a cell per tank, ≤ 1.8 pts). No physiology change interacts with SSTAR: overt is already 0%, a ceiling.

**C3. SSTAR × STUCK in the existing forward-combined run** (all 8,000 paired tanks, sponge OFF and ON; reporting on existing results):
| Context | Outcome | Whole | Part 1 | Part 2 | R(I) [95% CI] | Check |
|---|---|---|---|---|---|---|
| SSTAR x STUCK, 8,000 paired tanks | overt_any | -18.73 | SSTAR: -18.73 | STUCK: -14.69 | **+14.69** [+13.90, +15.47] | pass |
| SSTAR x STUCK, 8,000 paired tanks | eliminated | +22.54 | SSTAR: +1.01 | STUCK: +20.84 | **+0.69** [+0.06, +1.32] | pass |
| SSTAR x STUCK, 8,000 paired tanks | dormant | -0.778 | SSTAR: +0.142 | STUCK: -0.766 | **-0.153** [-0.186, -0.120] | pass |

For overt colonization the interaction is large and positive (+14.7 pts). This is a **ceiling effect**: SSTAR alone already reaches 0%, so STUCK cannot add more. For fully cleared tanks the interaction is small, +0.69 pts [+0.06, +1.32]. With all 8,000 tanks its CI just excludes 0, a slightly stronger result than the earlier "not significant" note. For dormant cells, combining the two removes 0.15 more cells per tank than the parts predict.
