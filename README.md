# AI-assisted prioritization of STING agonist × anticancer drug combinations

**Results package — 2026-12-14**

This repository contains the results, figures, paper section, and reproduction scripts for an anticancer-first AI screening of **STING agonist × anticancer drug** combinations. It is a results package, not a claim of efficacy: the combinations selected here are mechanism-based hypotheses that require wet-lab validation.

---

## 1. What was done

- Built an anticancer drug library from:
  - **156 curated anticancer drugs** (all human-relevant; 69 broad-spectrum);
  - **ChEMBL expansion**: 3,307 cancer-indication molecules → 2,034 with SMILES → 1,873 valid small molecules → **248 ATC L01/L02 antineoplastic drugs** → **115 new** (110 vendor-available; 105 L01).
- Final library: **271 real anticancer drugs** (266 vendor-available; 174 broad/cytotoxic-flagged).
- Paired with **3 known human/systemic small-molecule STING agonists**: SR-717, diABZI, STING agonist-1 → **813 combinations**.
- Ranked anticancer drugs by their **own aqueous solubility** (experimental where available; Chemprop-calibrated prediction otherwise).
- Selected **5 pairs** for wet-lab validation based on corrected top-10 ranking, direct-acting mechanism, mechanistic diversity, solubility reliability, and purchasability.

### The AI's role (important)

The model predicts **solubility only**. Anticancer identity is enforced by **ChEMBL cancer indications + ATC L01/L02**, not by a learned activity classifier. There is **no AI model for STING agonism, anticancer activity, or combination synergy**. The AI contribution is prioritization: ranking a validated drug space and auditing solubility data.

---

## 2. Key results

### 2.1 Five selected pairs

| # | Pair | Anticancer solubility | Agonist solubility (predicted) | Pair mean logS | Mechanism |
|---:|---|---:|---:|---:|---|
| 1 | SR-717 + Hydroxyurea | ~100 mg/mL | ~1.23 mg/mL | −1.169 | ribonucleotide reductase inhibition |
| 2 | SR-717 + Treosulfan | 83.7 mg/mL | ~1.23 mg/mL | −1.489 | bifunctional alkylator |
| 3 | SR-717 + Cytarabine | 43.8 mg/mL | ~1.23 mg/mL | −1.601 | nucleoside analog |
| 4 | SR-717 + Streptozotocin | 33.5 mg/mL | ~1.23 mg/mL | −1.678 | DNA alkylator / nitrosourea |
| 5 | diABZI + Hydroxyurea | ~100 mg/mL | ~0.43 mg/mL | −1.589 | RNR inhibition + potent STING activation |

Solubility values are derived from logS (mg/mL = 10^logS × MW). SR-717 and diABZI are calibrated Chemprop predictions (±10-fold). Hydroxyurea uses the literature-corrected value (0.119); the original AqSolDB value (1.119) is a +1-log outlier.

### 2.2 Model performance

- Chemprop 5-model ensemble + linear calibration (`logS_cal = −0.4795 + 0.8044 × logS_pred`).
- AqSolDB test RMSE ≈ **0.975**.
- Calibration set (n = 114): raw Chemprop RMSE **1.22**, calibrated RMSE **1.18**, R² **0.51**, Spearman **0.73**.
- Prediction error ≈ **±1 log (10×)**; solubility is for ranking, not formulation.

### 2.3 Negative result that motivated the design

An earlier solubility-first screen of a PubChem 10^8 library produced **81 pairs / 66 molecules**: 60/66 were fragment-like, the agonist side had MW 155–303, none had ChEMBL records or STING activity, and **0/81 pairs** passed a minimal non-fragment filter. The model optimized the wrong objective. The corrected design puts **identity/activity evidence first, drug-likeness second, solubility third**.

---

## 3. Repository layout

```
AI_LINKER_result/
├── README.md                      ← this file
├── DATA_SOURCES.md                ← provenance, access dates, license notes
├── MANIFEST.csv                   ← path, bytes, SHA256
├── .gitignore
├── reports/
│   ├── AI_SCREENING_METHODS_EN.md      ← journal Methods section (English)
│   ├── AI_SCREENING_CHAPTER.md         ← Chinese draft of the AI section
│   ├── ANTICANCER_DRUG_SCREEN.md       ← anticancer-first screen + solubility audit
│   ├── WETLAB_STUDY_REPORT_2026-12-14.md ← 5 pairs, dose curves, controls, readouts
│   ├── PHASE2B_WETLAB_SHORTLIST.md     ← audit of the discarded 81 pairs + re-screen
│   ├── PHASE2_REFINED.md               ← 81-pair report (negative result)
│   ├── PHASE2_PUBCHEM_10E8.md          ← initial 100-pair report (deprecated, provenance)
│   ├── PHASE1_REAL_DRUG_PAIRS.md       ← known-drug pair background
│   ├── SOLUBILITY_CALIBRATION.md       ← calibration model and metrics
│   ├── PUBLIC_SOLUBILITY_SUPPLEMENT.md ← public solubility data parsing and fixes
│   └── figures/ai_screening/
│       ├── fig_ai_screening_workflow.{png,pdf}   ← model-centric overview (training, 5-model ensemble, validation, interpretability, 5 pairs)
│       ├── fig_ai_screening_workflow_zh.{png,pdf} ← full Chinese version of the overview
│       ├── occlusion_etoglucid.png              ← atom occlusion sensitivity (Etoglucid)
│       ├── occlusion_hydroxyurea.png            ← atom occlusion sensitivity (Hydroxyurea)
│       ├── fig1_screening_funnel.{png,pdf}
│       ├── fig2_anticancer_ranking.{png,pdf}
│       ├── fig3_model_calibration.{png,pdf}
│       ├── fig4_data_audit.{png,pdf}
│       ├── fig5_selected_pairs.{png,pdf}
│       └── fig6_fragment_failure.{png,pdf}
├── results/
│   ├── README.md                  ← result file descriptions and column notes
│   └── metrics/
│       ├── anticancer_combined_ranked.csv       ← 271 anticancer drugs (master)
│       ├── anticancer_combined_pairs.csv        ← 813 pairs
│       ├── anticancer_known_ranked.csv          ← 156 curated drugs
│       ├── anticancer_known_pairs.csv            ← 156 × 3 pairs
│       ├── chembl_anticancer_expanded_vendor.csv ← 248 ATC L01/L02 + vendor
│       ├── chembl_anticancer_all_scored.csv     ← 1,873 ChEMBL molecules (incl. supportive care)
│       ├── chembl_anticancer_pairs.csv          ← 248 × 3 pairs
│       ├── solubility_calibration_cv.csv        ← calibration summary metrics
│       ├── pubchem_phase2_refined_pairs.csv     ← the discarded 81 pairs
│       ├── phase2_candidate_evidence.csv        ← evidence for the 66 molecules
│       ├── phase2_candidate_evidence_scored.csv ← scored evidence
│       ├── phase2_wetlab_shortlist_summary.json ← 0/81 summary
│       ├── phase2b_esol1m_druglike.csv           ← corrected 10,558 drug-like pool
│       ├── phase2b_vendor_flags.csv              ← purchasability for Phase 2B
│       ├── wetlab_trackA_known_pairs.csv         ← Phase 2B exploratory (superseded)
│       ├── wetlab_trackB_novel_pairs.csv         ← Phase 2B exploratory (superseded)
│       └── wetlab_trackC_hybrid_pairs.csv        ← Phase 2B exploratory (superseded)
├── data/
│   └── processed/
│       ├── drug_library_calibrated.csv           ← 156 anticancer + 15 agonists + logS
│       ├── chembl_anticancer_candidates_raw.csv  ← 3,307 ChEMBL cancer-indication molecules
│       └── aqsoldb_data_card.md                  ← AqSolDB provenance and label definition
├── scripts/
│   ├── README.md                  ← script order and dependencies
│   ├── 75_build_drug_pair_dataset.py
│   ├── 81_calibrate_solubility.py
│   ├── 89_phase2_evidence_lookup.py
│   ├── 90_phase2_wetlab_shortlist.py
│   ├── 91_phase2b_strict_rescreen.py
│   ├── 92_phase2b_esol1m_strict.py
│   ├── 93_phase2b_vendor_flags.py
│   ├── 94_wetlab_shortlists.py
│   ├── 95_anticancer_known_screen.py
│   ├── 96_chembl_anticancer_fetch.py
│   ├── 97_chembl_anticancer_score.py
│   ├── 98_chembl_antineoplastic_vendor.py
│   ├── 99_anticancer_combined.py
│   ├── 100_solubility_audit.py
│   └── 101_make_paper_figures.py
└── env/
    ├── environment.yml
    └── pip-freeze.txt
```

---

## 4. Reproducing the results

### 4.1 Environment

- Python 3.11
- RDKit (`rdkit`), Chemprop 2.3.1, pandas, numpy, matplotlib, seaborn
- The exact environment is in `env/environment.yml` and `env/pip-freeze.txt`.

### 4.2 Main pipeline (anticancer-first)

```bash
# 1. Rank the 156 curated anticancer drugs by their own solubility
python scripts/95_anticancer_known_screen.py

# 2. Fetch ChEMBL cancer-indication molecules (network; cache under data/raw/chembl_anticancer/)
python scripts/96_chembl_anticancer_fetch.py

# 3. Predict logS with the Chemprop ensemble and apply calibration
#    (requires models/chemprop_solubility_ensemble; not included, see note below)
python scripts/97_chembl_anticancer_score.py

# 4. Check PubChem vendor availability for new ChEMBL drugs
python scripts/98_chembl_antineoplastic_vendor.py

# 5. Combine the 156 + 115 drugs and pair with 3 agonists
python scripts/99_anticancer_combined.py

# 6. Apply the solubility audit corrections
python scripts/100_solubility_audit.py

# 7. Generate the paper figures
python scripts/101_make_paper_figures.py
```

**Note on model weights:** the Chemprop 5-model ensemble (`models/chemprop_solubility_ensemble`, ~44 MB) is **not included** in this results package. Predictions are already provided in `chembl_anticancer_all_scored.csv`. To rerun step 3, obtain the ensemble from the main project or contact the authors.

**Note on network steps:** steps 2 and 4 query ChEMBL and PubChem; APIs and records may change. The scripts cache responses under `data/raw/` when run.

### 4.3 Exploratory / negative-result pipeline

Scripts `89`–`94` document the discarded 81-pair screen and the Phase 2B re-screen. They are kept for provenance; they are **not** part of the final anticancer-first selection. See `reports/PHASE2B_WETLAB_SHORTLIST.md` and Fig. 6.

---

## 5. Data sources

| Source | Use | Access |
|---|---|---|
| ChEMBL API (`drug_indication`, `molecule`) | cancer indications, ATC codes, structures | 2026-12-13 |
| PubChem PUG REST / PUG View | compound properties, vendor availability, BioAssay | 2026-12-13/14 |
| AqSolDB | experimental logS | public dataset, DOI 10.7910/DVN/OVHAW8 |
| Curated 156-drug library | anticancer + STING agonist reference set | project-defined |

See `DATA_SOURCES.md` for endpoint details, license notes, and redistribution cautions.

---

## 6. Limitations and responsible use

- **Solubility is predicted**, not measured, for most ChEMBL new drugs; error ≈ ±1 log. Do not use these values as formulation specifications.
- **Combination efficacy and synergy are untested.** The 5 pairs are hypotheses; wet-lab experiments are required.
- **Vendor availability** is a PubChem boolean, not a guarantee of stock, price, purity, or current supply.
- **ATC L01/L02** is a regulatory/classification proxy for antineoplastic drugs; it is not a proof of broad-spectrum activity.
- **No activity/synergy model** is used. The AI does not predict whether a pair will work.
- **Not medical advice.** No compound here is proposed for human use.

---

## 7. Citation and contact

If you use this package, please cite the associated manuscript (to be added) and the data sources in `DATA_SOURCES.md`.

- Corresponding author: _to be added_
- Manuscript: _to be added_

## 8. License

- **Code**: no license has been chosen yet. Add a license (e.g., MIT) before public release.
- **Data**: source terms apply; see `DATA_SOURCES.md`. AqSolDB is CC0 1.0; ChEMBL and PubChem have their own terms. Do not redistribute source data beyond their terms.
