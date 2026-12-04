# PHYSIOLOGY_DATA_PACK.md — how physiologically grounded is each model number?

**Plain-language guide.** The model has two layers of numbers. **Body numbers** (blood flow, oxygen, organ size, stiffness, vessel type, immune make-up) describe the organs. **Coupling numbers** say how strongly each body number pushes the cancer-cell behaviour, and they were *tuned*, not measured. This pack lists every number, its current value, the best open evidence found, the source, how confident we are, and what is still missing. **Nothing here changes the real model.** Changes that were worth trying were tested only in a sandbox copy; results are in `MODEL_CHANGE_PROPOSALS.md` Part B. Speculative modelling only; no clinical claims.

Confidence: **High** = a human reference measurement of the same quantity. **Medium** = human, but a proxy, mixed methods or a range. **Low** = animal data, an ordinal judgement or an indirect proxy. **None** = assumption or tuned value with no direct measurement.

## 1. Organ body numbers (bio-grounded ecosystem, `params/organ_properties.json`)
| Parameter | Organ | Current value | Best open evidence | Source | Confidence | Gap / note |
|---|---|---|---|---|---|---|
| Tissue pO2 (mmHg) | brain | 33.8 | 33.8 ± 2.6 | CARREAU2011 Table 2 | High | — |
| | lung | 42.8 | 42.8 | CARREAU2011 | High | — |
| | liver | 40.6 | 40.6 ± 5.4 | CARREAU2011 | High | — |
| | skin | 24.0 | 24 ± 6.4 (dermal papillae; 8–35 by depth) | CARREAU2011 | Medium | depth-dependent |
| | bone (red marrow) | 48.9 | Human 48.9 ± 4.5 (CARREAU2011). **Mouse in vivo: < 32, lowest ≈ 9.9 in peri-sinusoidal regions** (SPENCER2014). A review says marrow < 10 (MDPI2021_LN). | CARREAU2011; SPENCER2014 | Medium (the sources disagree) | Measurement method matters. The niche where disseminated cells sit may be far lower than the bulk value. **Sandbox-tested at 32 and 9.9.** |
| | lymph node | 40 (PROXY: venous blood) | Range only: "< 4–46" | MDPI2021_LN (review) | Low | No human point value found; proxy kept |
| | peritoneum | 40 (PROXY) | none found | — | None | gap |
| Blood flow (% cardiac output) | brain 12; liver 6.5 arterial / 25.5 total; bronchial 2.5; skin 5.0; red marrow 3.0 (skeleton 5.0); lymph nodes 1.7; large intestine 4.0 | as listed | ICRP 89 Table 2.40 (adult male) | ICRP89 (free to access via "Free the Annals") | High | Female and age values exist in ICRP 89 but are not used |
| | peritoneum | none (transcoelomic route) | — | — | None | modelled as a separate route |
| Mass (g) | brain 1450, liver 1800, lung 1200 (with blood), skin 3300, red marrow 1170, lymphatic tissue 730 | as listed | ICRP 89 Tables 2.8, 2.15 | ICRP89 | High | peritoneum: none (median proxy) |
| Capillary type | liver, bone = sinusoidal; lung, skin = continuous; brain = BBB; lymph = lymphatic route; peritoneum = transcoelomic | as listed | qualitative | HENNIGS2021; MASSAGUE2016 | High (qualitative) | No open human number for extravasation *per pass* by vessel type |
| ECM stiffness (kPa; only the order is used) | brain 1.1, lung 1.96, liver 5.25, marrow 2.5, lymph 9.5, skin 95 | as listed | mixed AFM / SWE / MRE | GUIMARAES2020_S1; JANSEN2015 (porcine marrow); NECKSWE2017 | Medium (methods differ) | peritoneum: none (median proxy) |
| Resident immune score (0–2) | liver 2, lymph 2, lung 1, bone 1, skin 1, peritoneum 1, brain 0 | **ordinal judgement** | New: HPA v26 tissue RNA. PTPRC (CD45, all leukocytes) nTPM: lymph node 273.8, bone marrow 77.7, lung 51.5, liver 20.6, cerebral cortex 5.3, skin 3.6. CD68 (macrophages): lung 337, marrow 251, lymph node 203.4, liver 146.3, cortex 46.3, skin 24.2 | HPA_v26 (CC BY 4.0) | Low (bulk RNA is a proxy for immune-cell density, not for killing) | Bulk liver RNA is dominated by hepatocytes, so liver ranks lower on CD45 than its known NK/Kupffer richness suggests. **Sandbox-tested with both markers.** |

## 2. Coupling numbers (bio model, tuned; `params/bio_couplings_tuned.json`)
| Coupling | Tuned value | What physiology says | Confidence in value | Gap |
|---|---|---|---|---|
| f_lung (lung first-pass capture) | 0.104 | All venous return passes through the lung first (MASSAGUE2016). No open human per-pass capture fraction was found. | None (tuned) | Tuned value is low for an obligatory first capillary bed. Needs a measured value. |
| f_liver (portal first-pass, colorectal) | 0.193 | Portal blood reaches the liver first (MASSAGUE2016) | None (tuned) | same |
| e_sin (sinusoid extravasation multiplier) | 0.623 | Sinusoids are discontinuous or fenestrated, so physiology expects **> 1** relative to continuous capillaries (HENNIGS2021; MASSAGUE2016) | None (tuned) | **Tuned value points the opposite way to the physiology.** Flagged. |
| e_bbb | 0.272 | The BBB is a tight barrier, so < 1 is expected | None (tuned) | direction is consistent |
| r_lymph (prostate lymphatic share) | 0.129 | — | None | — |
| r_perit (colorectal transcoelomic share) | 0.375 | — | None | — |
| b_o2 (wake ∝ (pO2/40)^b) | 0.525 | No open human data on oxygen and dormancy exit | None | — |
| g_imm (immune clearance gain) | 0.901 | — | None | — |
| a_perm (seed-soil affinity exponent) | 1.056 | MetMap 500 penetrance gives an organ ranking (xenograft) | None | — |

## 3. Cascade numbers (v4 core, `params_calibrated.json`)
| Parameter | Current value | Evidence | Source | Confidence | Gap |
|---|---|---|---|---|---|
| Time step | 1 month | CTC half-life **1–2.4 hours** (MENG2004) | MENG2004 | High (for the CTC half-life) | With arrest_p = 1.0, a circulating cell leaves the blood within the month it enters, which is **consistent** with an hours-long half-life. No change needed. |
| arrest_p | 1.0 | see above | — | — | — |
| circ_clear_p | 0.011 | Calibrated so that ~18% of cells are lost before extravasation. Luzzi 1998: 82.1% of injected cells extravasated (mouse liver). | Luzzi 1998 (PMID 9736035) | Low (animal, one organ) | No human number |
| Ever-dormant fraction target | 0.361 | Luzzi 1998: 36.1% solitary, mostly non-dividing cells at day 13 | Luzzi 1998 | Low (animal) | — |
| DTC prevalence (ER+ breast) target | 0.306 | Braun 2005: marrow micrometastasis in 30.6% of 4,703 stage I–III patients | Braun 2005 (PMID 16120859) | Medium (not ER+-specific) | none for other types |
| CTC count | not represented | CellSearch threshold ≥ 5 CTC per 7.5 mL (177 metastatic breast patients) | CRISTOFANILLI2004 | High (as a threshold) | The model has no blood-volume or concentration readout. Linking it needs blood volume and shedding per hour (gap). |
| CTCs in long-term survivors | not represented | CTCs found 7–22 years after surgery in 13/36 without evident disease | MENG2004 | Medium (small study) | Qualitatively supports a long-lived reservoir that keeps shedding. No rate given. |
| shed_rate, frailty_k, exit_p (per type), dorm_clear_p, col thresholds, col_accept, dormancy block, Levy weights, salience, homeostasis, cell_init, fit_mix | calibrated or assumed | Fitted to incidence anchors, MSK-MET shares and the priors above | v4 SOURCES / CALIBRATION | None (fitted or assumed) | Not separately measurable in open human data |
| Organ permissiveness / arrival (per type) | calibrated | MSK-MET organ shares (in-sample); MetMap ranking | v4 SOURCES | Medium for ratios only | arrival and permissiveness are confounded |
| Sponge, S\* mesh/weave/hold weight, cilia carpet, shading, ledger, candidates | assumed | — | — | None | Model constructs with no physiological measurement |

## 4. What the sandbox tests showed (details in MODEL_CHANGE_PROPOSALS.md Parts B–C)
- **Bone-marrow oxygen.** Swapping in the lower mouse in-vivo value (9.9 mmHg) made the tuned fit worse: bone colonies fell well below the real share in prostate and breast. Bone oxygen cannot be fixed on its own, because the tuned "oxygen → waking" strength was fitted around the old value and the two are confounded. **Don't adopt** unless both are re-tuned together on human niche data. The 32 mmHg value had no measurable effect.
- **Immune make-up from Human Protein Atlas RNA.** Neither marker changed the main outcomes beyond a few tenths of a point. CD68 (macrophages) nudged the fit in the right direction, but not significantly. **Needs more data**, preferably immune-cell counts per organ (single-cell or histology) instead of bulk tissue RNA.
- **Circulation time.** The model's one-month step with immediate arrest is consistent with a CTC half-life of 1–2.4 hours. No change is needed.
- **The SSTAR and STUCK results did not depend on any of these entries.** SSTAR stayed at 0% overt in every variant, and STUCK's paired effects moved by at most 1.6 points.

## 5. Biggest remaining gaps (where better open data would matter most)
1. A measured **first-pass capture** fraction in lung and liver. The tuned values (0.10, 0.19) are low for obligatory first capillary beds.
2. **Extravasation by vessel type** in humans. The tuned sinusoid multiplier (0.62) points the opposite way to what vessel anatomy suggests.
3. **Organ-specific tumour-cell killing.** The immune score is still an ordinal judgement or an RNA proxy.
4. **Dormancy in humans:** wake rates, and how oxygen and stiffness affect them. MSK-MET has no dormancy observations.
5. Lymph-node and peritoneal oxygen, and peritoneal stiffness and size.
