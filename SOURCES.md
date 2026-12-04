# SOURCES.md — patient-specific MSK-MET work and physiology data pack

All access on **Thursday 3 December 2026**, times in **Central Time (CST, UTC−6)**. Only openly downloadable material was used, with no login. Nothing was behind a paywall, a data-use agreement or controlled access. Raw files are in `raw/` and `raw/physiology/`, with SHA-256 hashes in `logs/raw_sha256.txt`.

## 1. Patient-level data (MSK-MET)

| Item | Detail |
|---|---|
| Study | Nguyen B, Fong C, Luthra A, et al. *Genomic characterization of metastatic patterns from prospective clinical sequencing of 25,000 patients.* Cell 185(3):563–575 (2022). doi:10.1016/j.cell.2022.01.003, PMID 35120664 |
| Files used | Zenodo record **10.5281/zenodo.5801902** (title "Genomic characterization of metastatic patterns from prospective clinical sequencing of 25,000 patients", published 2022-01-04), API `https://zenodo.org/api/records/5801902`, files `https://zenodo.org/api/records/5801902/files/<name>/content` |
| Downloaded (1:38–1:41 PM CST) | `data_clinical_patient.txt`, `data_clinical_sample.txt`, `data_timeline_diagnosis.txt`, `data_timeline_status.txt`, `data_mutations.txt`, `data_cna.txt`, `data_gene_panel_matrix.txt`, `data_fusions.txt`, `data_sv.txt`, the `meta_*` files, `LICENSE`, `Readme.txt` |
| Integrity | Every data file's MD5 matched the checksum in the Zenodo record. Five files returned HTTP 500 on the first try and downloaded on one plain retry a minute later. |
| Not downloaded | `data_cna_hg19.seg` (71 MB, segment-level; not needed), timeline surgery and sequencing files (not needed). |
| Cross-checks | cBioPortal public API `https://www.cbioportal.org/api/studies/msk_met_2021` (HTTP 200; study "MSK MetTropism (MSK, Cell 2021)") → `raw/cbioportal_study_msk_met_2021.json`. cBioPortal DataHub listing `https://api.github.com/repos/cBioPortal/datahub/contents/public/msk_met_2021` (same file set) → `raw/datahub_msk_met_2021_listing.json`. |
| Licence | Zenodo record: **CC BY 4.0**. Bundled `LICENSE`: **ODC Open Database License (ODbL 1.0)**, which requires attribution, keeping derived datasets open, and sharing adapted datasets under ODbL. **The cleaned tables in `data/` are derived from MSK-MET and are shared under ODbL 1.0 with this attribution.** |
| Privacy | The data are de-identified (study patient codes, ages and day offsets only). In the cleaned table, exact ages are replaced by 10-year bins, race is dropped, and no dates are kept. No attempt was made to identify anyone. |

## 2. Model under comparison (unchanged)
- v4 linear cascade: `/workspace/oroboro-multidb-sim-v4` (code, `params_calibrated.json`, `data/targets/targets.json`). It was copied read-only into `model_copy/v4/` and run unchanged. Its own sources are in `/workspace/oroboro-multidb-sim-v4/SOURCES.md`. **Note:** v4 was calibrated to MSK-MET organ-involvement shares (from the same Zenodo release, downloaded 26 Nov 2026), so organ shares are an in-sample comparison. Co-occurrence, first-site, sites outside the model and patient-feature effects are out-of-sample.
- Bio-grounded 3D ecosystem as used in the forward combined run: `/workspace/forward-combined-run` (code + params). It was copied into `model_sandbox/eco_*` for sandbox tests only.

## 3. Physiology data (new this pass)

| Key | Source | URL | Licence / access | Values quoted (short) |
|---|---|---|---|---|
| HPA_v26 | Human Protein Atlas v26.0, RNA tissue consensus (HPA + GTEx), `rna_tissue_consensus.tsv.zip`, server Last-Modified 10 Nov 2026 18:31 GMT | https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip (from https://v26.proteinatlas.org/download/tsv/…, 302 redirect), downloaded 1:50 PM CST | HPA: **CC BY 4.0** (https://www.proteinatlas.org/about/licence). The GTEx-derived part is under GTEx user terms (open-access tier; tissue-level summaries only). Cite Uhlén et al., Science 2015 (PMID 25613900). | nTPM for PTPRC (CD45) and CD68 in bone marrow, lung, liver, lymph node, cerebral cortex, skin (`data/hpa_immune_markers_selected.csv`) |
| SPENCER2014 | Spencer JA et al. *Direct measurement of local oxygen concentration in the bone marrow of live animals.* Nature 508:269 (2014). PMID 24590072, PMC3984353 | Europe PMC REST abstract (1:49 PM CST): `raw/physiology/epmc_spencer2014.json` | Abstract (fair-use quote); Europe PMC lists the full text as open | Mouse marrow "absolute pO2 … quite low (<32 mm Hg)"; "lowest pO2 (∼9.9 mm Hg …) found in deeper peri-sinusoidal regions" |
| MENG2004 | Meng S et al. *Circulating tumor cells in patients with breast cancer dormancy.* Clin Cancer Res 10:8152 (2004). PMID 15623589 | NCBI E-utilities efetch (1:57 PM CST): `raw/physiology/pubmed_15623589.xml` | Abstract (fair-use quote) | CTC "half-life measured in 1 to 2.4 hours"; CTCs in 13/36 dormancy candidates 7–22 years after mastectomy |
| CRISTOFANILLI2004 | Cristofanilli M et al. *Circulating tumor cells, disease progression, and survival in metastatic breast cancer.* N Engl J Med 351:781 (2004). PMID 15317891 | NCBI E-utilities efetch (1:58 PM CST): `raw/physiology/pubmed_15317891.xml` | Abstract only (the full text is not open; it was not fetched) | Threshold "≥5 per 7.5 ml of whole blood"; 177 patients |
| CARREAU2011 (re-checked) | Carreau A et al. J Cell Mol Med 15:1239 (2011). PMID 21251211, PMC4373326 | Europe PMC search (1:57 PM CST): `raw/physiology/epmc_pmid_21251211.json` | Open access (Europe PMC flag Y) | Record re-confirmed. Table 2 values are carried from the bio model's SOURCES (not re-read this pass). |
| MDPI2021_LN | *Hypoxia/HIF Modulates Immune Responses.* Biomedicines 9(3):260 (2021). doi:10.3390/biomedicines9030260 | https://www.mdpi.com/2227-9059/9/3/260 (seen through web search, 1:48 PM CST) | MDPI open access, CC BY | Lymph nodes "pO2 < 4–46 mmHg"; bone marrow "pO2 < 10 mmHg" (review statements citing primary work). The range only; not used as a point value. |
| ICRP89 access | ICRP Publication 89 | https://icrp.org/page.asp?id=5 ("Free the Annals": all issues except the latest volumes are free to access); free-access issue page https://sage.cnpereading.com/toc/ANI/32/3-4 | ICRP keeps copyright; free to read; reuse of text needs permission. Only individual reference numbers are quoted. | Values as already used in the bio model (Tables 2.8, 2.15, 2.40) |

Previously sourced physiology values (CARREAU2011_T2, ICRP89_T2_40/T2_8/T2_15, HENNIGS2021, MASSAGUE2016, GUIMARAES2020_S1, JANSEN2015, NECKSWE2017, SOLASS2016, GUAN2025, GAO_RADAEVA, AEGERTER2022, plus Luzzi 1998, Braun 2005 and MetMap 500) are listed with their URLs in `/workspace/oroboro-metastasis-ecosystem-bio/SOURCES.md` and `/workspace/oroboro-multidb-sim-v4/SOURCES.md`. They were **not** re-fetched this pass except where marked "re-checked".

## 4. Considered and not used
- **AACR Project GENIE**: free, but needs registration and acceptance of terms; not used without the user doing that.
- **SEER case-level data**: needs a signed data-use agreement; not used.
- **GDC/TCGA controlled tier** (raw sequencing): controlled access; not used.
- **MetMap figshare direct download**: earlier HTTP 403; not retried.
- **NEJM full text** (Cristofanilli): not open; abstract only.
- Lymph-node and peritoneal pO2 point values, peritoneal stiffness and mass, and a cross-organ tumour-cell killing rate: **no open human source with a usable point value was found in this pass.**
