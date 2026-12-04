# DATA_SUMMARY.md — what the public MSK-MET data contain

**Speculative modelling only; no clinical claims.** All records are de-identified and come from a single hospital's tumour-sequencing programme (MSK-IMPACT).

## What was obtained
- **25,775 patients, one tumour sample each** (15,632 primary-tumour samples, 10,143 metastasis samples), 27 cancer types and 50 subtypes. 83.6% are flagged as having distant metastasis.
- **11,821 patients** fall in the five subtypes the model covers:

| Model type | MSK-MET subtype | Patients | With ≥1 recorded distant site | Sample from a metastasis | Female |
|---|---|---|---|---|---|
| Prostate | Prostate Adenocarcinoma | 2,172 | 1,762 | 39.6% | 0% |
| ER+ Breast | Breast Ductal HR+HER2− | 1,524 | 1,151 | 38.3% | 98.1% |
| Lung | Lung Adenocarcinoma | 4,064 | 3,349 | 39.0% | 61.7% |
| Melanoma | Melanoma Cutaneous | 864 | 716 | 79.1% | 35.2% |
| Colorectal | Colorectal MSS | 3,197 | 2,938 | 34.6% | 45.5% |

## Fields in the cleaned table (`data/patients_clean_model_types.csv`, all types in `data/patients_clean_all.csv.gz`)
- **Cancer:** cancer type, subtype, OncoTree code, primary site; sample type (primary or metastasis) and the biopsied metastatic site.
- **Spread:** metastatic-patient flag, met count, met-site count, and **21 yes/no distant-site flags** (distant lymph node, lung, pleura, mediastinum, liver, biliary, intra-abdominal, bowel, CNS/brain, bone, PNS, adrenal, kidney, bladder/urinary tract, female genital, ovary, male genital, skin, head and neck, breast, unspecified). The file labels these "Distant Metastasis at Diagnosis: …".
- **First recorded distant site** from the diagnosis timeline (earliest day offset, ties joined with "+").
- **Tumour genetics:** fraction of genome altered (FGA), tumour mutation burden, MSI type, tumour purity, gene panel (IMPACT341/410/468). Protein-changing mutations in 21 genes (TP53, KRAS, PIK3CA, APC, EGFR, BRAF, NRAS, PTEN, RB1, CDKN2A, ESR1, AR, SMAD4, STK11, KEAP1, CDH1, GATA3, SPOP, FOXA1, NF1, TERT promoter). High-level amplifications (MYC, ERBB2, CCND1, MDM2, EGFR, AR, CDK4, FGFR1) and deep deletions (CDKN2A, PTEN, RB1, SMAD4, TP53) from the copy-number matrix. Every sample has a copy-number profile.
- **Person-level:** sex; 10-year age bin at sequencing and at first metastasis; overall survival months and status. Race was deliberately left out, and exact ages and dates are not kept.

## Missing data (counts out of 25,775 / out of 11,821 in the five model types)
| Field | Missing, all | Missing, five types |
|---|---|---|
| primary_site | 1 (0.0%) | 0 |
| biopsied_met_site | 15,632 (60.6%) | 7,003 |
| msi_type | 1 (0.0%) | 0 |
| tumor_purity | 407 (1.6%) | 254 |
| sex | 4 (0.0%) | 1 |
| age_bin_at_sequencing | 258 (1.0%) | 133 |
| age_bin_at_first_mets | 6,137 (23.8%) | 2,872 |
| os_months | 116 (0.5%) | 40 |
| first_site_timeline | 5,295 (20.5%) | 2,277 |
| timeline_site_labels | 5,295 (20.5%) | 2,277 |

"Biopsied met site" is blank for every primary-tumour sample, as expected. Notes:
- **No dormancy data.** The data have no record of dormant cells, disseminated tumour cells, CTC counts or time spent dormant.
- **No treatment data** in this release, and no imaging dates beyond timeline day offsets.
- **Gene panels differ** (341 to 468 genes). Gene-by-panel coverage was **not checked** in this pass. A gene missing from an older panel would read as "not mutated" for those 754 IMPACT341 samples, which is a known limitation.
- **Timeline:** 20.5% of patients (2,277 in the five types) have no dated distant-site record, so first-site analyses use the rest.

## Selection bias to keep in mind
This is a hospital panel-sequencing cohort. Patients were sequenced because they were being treated at a large cancer centre, often for advanced disease, so it **over-represents metastatic patients**. It is a picture of where cancer spread in people who had metastases, not of how often metastasis happens. Metastasis samples are themselves taken from a metastatic organ, which inflates that organ's count. This shows up as the strong "sample is a metastasis" effects in `data/real_subgroup_*`.
