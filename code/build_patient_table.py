#!/usr/bin/env python3
"""Build a clean per-patient table from the public MSK-MET Zenodo release (raw/). One sample per patient in this release.
Privacy-minded choices: exact ages are replaced by 10-year bins; race is not carried into the table (not needed for this work);
no timeline dates are kept except day offsets used for first-site order (summarised per patient as the first site label)."""
import os, numpy as np, pandas as pd
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = os.path.join(B, "raw"); D = os.path.join(B, "data")
s = pd.read_csv(os.path.join(R, "data_clinical_sample.txt"), sep="\t", comment="#")
p = pd.read_csv(os.path.join(R, "data_clinical_patient.txt"), sep="\t", comment="#")
DM = [c for c in s.columns if c.startswith("DMETS_DX_")]
GENES_MUT = ["TP53", "KRAS", "PIK3CA", "APC", "EGFR", "BRAF", "NRAS", "PTEN", "RB1", "CDKN2A", "ESR1", "AR", "SMAD4", "STK11", "KEAP1", "CDH1", "GATA3", "SPOP", "FOXA1", "NF1", "TERT"]
GENES_AMP = ["MYC", "ERBB2", "CCND1", "MDM2", "EGFR", "AR", "CDK4", "FGFR1"]
GENES_DEL = ["CDKN2A", "PTEN", "RB1", "SMAD4", "TP53"]
NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation", "Splice_Region", "5'Flank"}
m = pd.read_csv(os.path.join(R, "data_mutations.txt"), sep="\t", comment="#", usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"], low_memory=False)
vc_counts = m.Variant_Classification.value_counts()
# TERT promoter variants appear as 5'Flank; for other genes 5'Flank/Splice_Region are excluded
keep = m.Variant_Classification.isin(NONSYN - {"5'Flank", "Splice_Region"}) | ((m.Hugo_Symbol == "TERT") & (m.Variant_Classification == "5'Flank"))
mm = m[keep & m.Hugo_Symbol.isin(GENES_MUT)]
mut = (mm.assign(v=1).pivot_table(index="Tumor_Sample_Barcode", columns="Hugo_Symbol", values="v", aggfunc="max").reindex(columns=GENES_MUT).fillna(0).astype(int))
cna = pd.read_csv(os.path.join(R, "data_cna.txt"), sep="\t", index_col=0)
gp = pd.read_csv(os.path.join(R, "data_gene_panel_matrix.txt"), sep="\t").set_index("SAMPLE_ID")
T = pd.DataFrame({"patient_id": s.PATIENT_ID, "sample_id": s.SAMPLE_ID, "organ_system": s.ORGAN_SYSTEM, "cancer_type": s.CANCER_TYPE,
                  "subtype": s.SUBTYPE, "oncotree": s.ONCOTREE_CODE, "sample_type": s.SAMPLE_TYPE, "primary_site": s.PRIMARY_SITE,
                  "biopsied_met_site": s.METASTATIC_SITE, "gene_panel": s.GENE_PANEL, "metastatic_patient_flag": s.IS_DIST_MET_MAPPED,
                  "met_count": s.MET_COUNT, "met_site_count": s.MET_SITE_COUNT, "fga": s.FGA, "tmb": s.TMB_NONSYNONYMOUS,
                  "msi_type": s.MSI_TYPE, "tumor_purity": s.TUMOR_PURITY})
for c in DM: T["met_" + c[len("DMETS_DX_"):].lower()] = (s[c] == "Yes").astype(int)
T["n_distant_sites_recorded"] = T[[c for c in T.columns if c.startswith("met_") and c not in ("met_count", "met_site_count")]].sum(axis=1)
sid = T.sample_id
for g in GENES_MUT:
    T["mut_" + g] = mut[g].reindex(sid).fillna(0).astype(int).values if g in mut.columns else 0
for g in GENES_AMP:
    T["amp_" + g] = (cna.loc[g].reindex(sid) == 2).astype(int).values if g in cna.index else np.nan
for g in GENES_DEL:
    T["del_" + g] = (cna.loc[g].reindex(sid) == -2).astype(int).values if g in cna.index else np.nan
T["cna_profiled"] = sid.isin(cna.columns).astype(int).values
P = p.set_index("PATIENT_ID")
T["sex"] = P.SEX.reindex(T.patient_id).values
def abin(x): return np.where(pd.isna(x), "missing", (np.floor(np.asarray(x, float) / 10) * 10).astype("Int64").astype(str) + "s")
for src, dst in (("AGE_AT_SEQUENCING", "age_bin_at_sequencing"), ("AGE_AT_EVIDENCE_OF_METS", "age_bin_at_first_mets")):
    v = P[src].reindex(T.patient_id).values; b = np.array(["missing"] * len(v), dtype=object); ok = ~pd.isna(v)
    b[ok] = [f"{int(np.floor(float(a) / 10) * 10)}s" for a in v[ok]]; T[dst] = b
T["os_months"] = P.OS_MONTHS.reindex(T.patient_id).values
T["os_event_deceased"] = P.OS_STATUS.reindex(T.patient_id).astype(str).str.startswith("1").astype(int).values
# first recorded distant site per patient from the diagnosis timeline (day offsets only, earliest START_DATE; ties joined with '+')
tl = pd.read_csv(os.path.join(R, "data_timeline_diagnosis.txt"), sep="\t", usecols=["PATIENT_ID", "START_DATE", "SUBTYPE"]).dropna(subset=["START_DATE"])
tl = tl[~tl.SUBTYPE.isin(["Other"])]
fm = tl.groupby(["PATIENT_ID", "SUBTYPE"]).START_DATE.min().reset_index()
mn = fm.groupby("PATIENT_ID").START_DATE.transform("min"); first = fm[fm.START_DATE == mn].groupby("PATIENT_ID").SUBTYPE.apply(lambda x: "+".join(sorted(x)))
T["first_site_timeline"] = first.reindex(T.patient_id).values
T["timeline_site_labels"] = tl.groupby("PATIENT_ID").SUBTYPE.apply(lambda x: "|".join(sorted(set(x)))).reindex(T.patient_id).values
T.to_csv(os.path.join(D, "patients_clean_all.csv.gz"), index=False, compression="gzip")
SUB5 = {"Prostate Adenocarcinoma": "Prostate", "Breast Ductal HR+HER2-": "ER+ Breast", "Lung Adenocarcinoma": "Lung", "Melanoma Cutaneous": "Melanoma", "Colorectal MSS": "Colorectal"}
T5 = T[T.subtype.isin(SUB5)].assign(model_type=lambda d: d.subtype.map(SUB5)); T5.to_csv(os.path.join(D, "patients_clean_model_types.csv"), index=False)
# missing-data report
miss = []
for c in T.columns:
    v = T[c]; n_missing = int(v.isna().sum() + (v.astype(str) == "missing").sum())
    miss.append(dict(field=c, n_missing_all=n_missing, frac_missing_all=n_missing / len(T),
                     n_missing_model_types=int(T5[c].isna().sum() + (T5[c].astype(str) == "missing").sum())))
pd.DataFrame(miss).to_csv(os.path.join(D, "missing_data_report.csv"), index=False)
pd.Series({"patients_all": len(T), "patients_5_model_types": len(T5), "samples_with_cna_profile": int(T.cna_profiled.sum()),
           "samples_with_any_listed_gene_mutation": int((T[[f"mut_{g}" for g in GENES_MUT]].sum(axis=1) > 0).sum()),
           "mutation_records_total": len(m), "mutation_records_kept_listed_genes": len(mm)}).to_csv(os.path.join(D, "build_counts.csv"))
vc_counts.to_csv(os.path.join(D, "mutation_variant_class_counts.csv"))
print(len(T), len(T5)); print(T5.model_type.value_counts()); print(pd.DataFrame(miss).query("n_missing_all>0").to_string())
