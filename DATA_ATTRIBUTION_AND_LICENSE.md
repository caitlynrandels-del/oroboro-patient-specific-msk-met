# Data attribution and licence

Speculative modeling only; no clinical claims.

- **Patient-level source:** MSK-MET. Nguyen B, Fong C, Luthra A, et al. *Genomic characterization of metastatic patterns from prospective clinical sequencing of 25,000 patients.* Cell 185(3):563-575 (2022). doi:10.1016/j.cell.2022.01.003 (PMID 35120664).
- **Files:** Zenodo record DOI **10.5281/zenodo.5801902**, published 2022-01-04. Licence stated on the Zenodo record: **CC BY 4.0**. The bundled `LICENSE` file is the **ODC Open Database License (ODbL 1.0)** (copy in `licenses/MSK-MET_ODbL_LICENSE.txt`; the Zenodo readme is in `licenses/MSK-MET_Zenodo_Readme.txt`).
- **What is shared here:** aggregate tables derived from that data (organ involvement, comparison with the model, subgroup effects, decomposition) and the code used. These derived tables are shared with attribution under the ODbL 1.0, keeping them open.
- **What is not shared here:** the raw download (`raw/`), the patient-level cleaned tables, and the per-run model outputs. They can be rebuilt from the public Zenodo record with `code/build_patient_table.py` and `code/run_model_unchanged.py`.
- **Other data sources** (Human Protein Atlas v26 under CC BY 4.0, ICRP 89 reference values, abstracts of cited papers) are listed with their licences in `SOURCES.md`.
- **Privacy:** the source data are de-identified (study patient codes, ages and day offsets only). Race was not carried into the cleaned tables and no attempt was made to identify anyone.
