#!/usr/bin/env python3
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); D = os.path.join(B, "data"); C = os.path.join(B, "charts"); os.makedirs(C, exist_ok=True)
TYPES = ["Prostate", "ER+ Breast", "Lung", "Melanoma", "Colorectal"]
def bars(df, rv, rl, rh, mv, ml, mh, title, fn, ylabel):
    fig, axs = plt.subplots(1, 5, figsize=(20, 4.2), sharey=True)
    for ax, t in zip(axs, TYPES):
        d = df[df.type == t]; x = np.arange(len(d)); w = 0.38
        ax.bar(x - w/2, d[rv], w, yerr=[d[rv] - d[rl], d[rh] - d[rv]], label="real (MSK-MET)", color="#4477aa", capsize=3)
        ax.bar(x + w/2, d[mv], w, yerr=[d[mv] - d[ml], d[mh] - d[mv]], label="model (v4, unchanged)", color="#ee7733", capsize=3)
        ax.set_xticks(x); ax.set_xticklabels(d.organ, rotation=30); ax.set_title(t)
    axs[0].set_ylabel(ylabel); axs[0].legend(fontsize=8); fig.suptitle(title + "  (95% CIs; speculative model)"); fig.tight_layout(); fig.savefig(os.path.join(C, fn), dpi=110); plt.close(fig)
O = pd.read_csv(os.path.join(D, "compare_organ.csv")); O = O[O.arm == "OFF"]
bars(O, "real_frac_involved", "real_lo", "real_hi", "model_frac_involved", "model_lo", "model_hi", "Share of metastatic patients / runs with each organ involved", "01_organ_involvement_real_vs_model.png", "fraction involved")
F = pd.read_csv(os.path.join(D, "compare_first.csv")); F = F[F.arm == "OFF"]
bars(F, "real_share", "real_lo", "real_hi", "model_share", "model_lo", "model_hi", "First organ to show metastasis (held out from the v4 fit)", "02_first_site_real_vs_model.png", "share of first sites")
R = pd.read_csv(os.path.join(D, "compare_or.csv")); R = R[R.arm == "OFF"]
fig, ax = plt.subplots(figsize=(6.5, 6))
for t, mk in zip(TYPES, "osD^v"):
    d = R[R.type == t]; ax.errorbar(d.real_or, d.model_or, xerr=[d.real_or - d.real_lo, d.real_hi - d.real_or], yerr=[d.model_or - d.model_lo, d.model_hi - d.model_or], fmt=mk, label=t, alpha=.8, capsize=2)
ax.set_xscale("log"); ax.set_yscale("log"); lim = [0.05, 10]; ax.plot(lim, lim, "k--", lw=1); ax.axhline(1, c="grey", lw=.5); ax.axvline(1, c="grey", lw=.5)
ax.set_xlabel("real odds ratio (organ pair together)"); ax.set_ylabel("model odds ratio"); ax.set_title("Organ-pair co-occurrence (held out)\n15/30 on the same side of 1; 8/30 CIs overlap"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(C, "03_cooccurrence_or_real_vs_model.png"), dpi=110); plt.close(fig)
N = pd.read_csv(os.path.join(D, "compare_nk.csv")); N = N[N.arm == "OFF"].rename(columns={"n_organs": "organ"}); N["organ"] = N.organ.astype(str) + " organs"
bars(N, "real", "real_lo", "real_hi", "model", "model_lo", "model_hi", "How many of the model's four organs are involved (among patients/runs with >=1)", "04_number_of_organs_real_vs_model.png", "fraction")
RA = pd.read_csv(os.path.join(D, "real_rare_organ_pattern_by_type.csv"))
fig, axs = plt.subplots(1, 5, figsize=(22, 4.6), sharex=True)
for ax, t in zip(axs, TYPES):
    d = RA[(RA.type == t) & ~RA.site.str.startswith(("ANY", "ONLY"))].sort_values("frac_involved").tail(10)
    ax.barh(d.site, d.frac_involved, xerr=[d.frac_involved - d.lo, d.hi - d.frac_involved], color="#228833", capsize=2)
    a = RA[(RA.type == t) & (RA.site == "ANY_site_outside_model_organs")].iloc[0]
    ax.set_title(f"{t}\nany site outside model: {a.frac_involved:.0%} (model: 0%)", fontsize=10)
fig.suptitle("Rare-organ pattern: recorded sites the model has no compartment for (real MSK-MET, 95% CIs)"); fig.tight_layout(); fig.savefig(os.path.join(C, "05_sites_outside_model_real.png"), dpi=110); plt.close(fig)
A = pd.read_csv(os.path.join(D, "real_subgroup_organ_effects_burden_adjusted.csv")); A = A[(A.q_bh < 0.05) & (A.feature != "sample_is_metastasis") & (A.n_with >= 50) & (A.n_without >= 50)]
A = A.assign(l=np.log(A.mh_or).abs()).sort_values("l", ascending=False).head(22).iloc[::-1]
fig, ax = plt.subplots(figsize=(8, 7.5)); y = np.arange(len(A))
ax.errorbar(A.mh_or, y, xerr=[A.mh_or - A.lo, A.hi - A.mh_or], fmt="o", color="#aa3377", capsize=2); ax.axvline(1, c="k", lw=1); ax.set_xscale("log")
ax.set_yticks(y); ax.set_yticklabels([f"{r.type}: {r.feature} -> {r.organ}" for r in A.itertuples()], fontsize=8)
ax.set_xlabel("odds ratio, adjusted for number of other sites (Mantel-Haenszel)"); ax.set_title("Patient features that shift the ORGAN pattern (real data, q<0.05)\nThe unchanged model has no way to express any of these")
fig.tight_layout(); fig.savefig(os.path.join(C, "06_patient_feature_organ_effects_real.png"), dpi=110); plt.close(fig)
SB = os.path.join(D, "sandbox_effects.csv")
if os.path.exists(SB):
    E = pd.read_csv(SB); mets = ["loss_holdout", "BASE_p_overt", "BASE_p_eliminated", "BASE_dormant_per_tank", "SSTAR_minus_BASE_overt", "STUCK_minus_BASE_overt", "STUCK_minus_BASE_eliminated"]
    fig, axs = plt.subplots(1, len(mets), figsize=(24, 4))
    for ax, m in zip(axs, mets):
        d = E[E.metric == m]; x = np.arange(len(d))
        ax.errorbar(x, d.value, yerr=[d.value - d.lo, d.hi - d.value], fmt="o", capsize=3)
        ax.set_xticks(x); ax.set_xticklabels(d.variant.str.replace("eco_", ""), rotation=40, fontsize=8); ax.set_title(m, fontsize=9)
    fig.suptitle("Sandbox: one data-driven change at a time vs the unchanged copy (paired seeds, 95% CIs)"); fig.tight_layout(); fig.savefig(os.path.join(C, "07_sandbox_change_effects.png"), dpi=110); plt.close(fig)
print(sorted(os.listdir(C)))
