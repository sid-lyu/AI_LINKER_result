# Data sources, provenance, and license notes

**Package date:** 2026-12-14

This package contains **derived tables** and **analysis code**, not raw database dumps. The source databases have their own terms; check them before redistribution or commercial use.

---

## 1. ChEMBL

| Item | Detail |
|---|---|
| Source | ChEMBL API, EMBL-EBI |
| Endpoints used | `drug_indication`, `molecule`, `activity` (STING target CHEMBL4523377 for the exploratory audit) |
| Query date | 2026-12-13 |
| Key filters | `mesh_heading` contains `Neoplasm`; `efo_term` contains `cancer`; `molecule_chembl_id__in` for batch retrieval; ATC L01/L02 classification |
| Derived files | `data/processed/chembl_anticancer_candidates_raw.csv`, `results/metrics/chembl_anticancer_expanded_vendor.csv`, `results/metrics/chembl_anticancer_all_scored.csv` |

**License note:** ChEMBL data are distributed by EMBL-EBI under its own terms (commonly CC BY-SA for the database). Verify the current ChEMBL license and attribution requirements before redistributing derived tables or integrating them into a commercial product.

**Version note:** ChEMBL is a living resource; records and ATC annotations can change. Re-running the fetch scripts may not reproduce the exact same molecule set. The package includes the tables used for the manuscript to pin the analysis.

---

## 2. PubChem

| Item | Detail |
|---|---|
| Source | PubChem PUG REST and PUG View, NCBI |
| Endpoints used | `compound/cid/.../property`, `compound/cid/.../assaysummary`, `compound/inchikey/.../cids`, `pug_view/data/compound/.../JSON?heading=Chemical Vendors` |
| Query date | 2026-12-13/14 |
| Use | Compound titles, InChIKeys, molecular properties, vendor availability, BioAssay records |
| Derived files | vendor flags in `chembl_anticancer_expanded_vendor.csv`; evidence in `phase2_candidate_evidence.csv` |

**License note:** PubChem data are provided by NCBI; check the current PubChem terms of use. Vendor availability is a boolean derived from PubChem's “Chemical Vendors” section; it is not a stock, price, or purity guarantee.

---

## 3. AqSolDB

| Item | Detail |
|---|---|
| Source | AqSolDB: Sorkun, Khetan & Er, *Scientific Data* 6, 143 (2019) |
| DOI | 10.7910/DVN/OVHAW8 |
| License | CC0 1.0 (per the project data card) |
| Label | logS (log10 mol/L) |
| Local card | `data/processed/aqsoldb_data_card.md` |

The AqSolDB data card in this package records the source file hash, row counts, label definition, and known limitations. A few AqSolDB entries used in the top ranking were inconsistent with primary sources (Hydroxyurea, Thiotepa); these are documented and corrected in `results/metrics/anticancer_combined_ranked.csv` via `logS_corrected` and `solubility_flag`.

---

## 4. Curated 156-drug library

The curated anticancer and STING agonist library was assembled in the main project from public drug information. The file `data/processed/drug_library_calibrated.csv` includes:

- 156 anticancer drugs (all human-relevant; 69 broad-spectrum flags);
- 15 STING agonists (4 invalid structures excluded);
- molecular descriptors, PubChem CIDs, InChIKeys, and solubility values/sources.

The `note` column records curation notes where available. The broad-spectrum flag is a manual annotation (“classic cytotoxic with broad tumour coverage”), not a quantitative cross-tumor metric.

---

## 5. Code license

No license has been chosen for the code in this package. Add a license (for example, MIT for the scripts) before public release. The data source terms above still apply to derived tables.

---

## 6. Redistribution caution

- This package includes **derived** ChEMBL/PubChem/AqSolDB tables; it does not include raw database dumps.
- If you redistribute the package, retain attribution to ChEMBL, PubChem, and AqSolDB, and check whether the source terms permit the intended use.
- The package is for research prioritization only; it is **not medical advice** and does not propose any compound for human use.
