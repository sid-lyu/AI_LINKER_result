# Scripts: order, inputs, outputs, and dependencies

Run scripts from the repository root with Python 3.11 and the environment in `env/`. All paths are resolved relative to the repository root by the scripts.

---

## 1. Main anticancer-first pipeline (reproduces the reported results)

| Step | Script | Purpose | Inputs | Outputs | Needs network / model? |
|---:|---|---|---|---|---|
| 1 | `95_anticancer_known_screen.py` | Rank the 156 curated anticancer drugs by their own logS; pair with 3 agonists | `data/processed/drug_library_calibrated.csv` | `results/metrics/anticancer_known_ranked.csv`, `anticancer_known_pairs.csv` | No |
| 2 | `96_chembl_anticancer_fetch.py` | Fetch ChEMBL cancer-indication molecules (Neoplasm / cancer), ATC metadata, SMILES | ChEMBL API | `data/processed/chembl_anticancer_candidates_raw.csv` | Yes (ChEMBL) |
| 3 | `97_chembl_anticancer_score.py` | Standardize, deduplicate, predict logS with Chemprop ensemble, calibrate, ATC L01/L02 gate | raw ChEMBL CSV; `models/chemprop_solubility_ensemble` | `results/metrics/chembl_anticancer_all_scored.csv`, `chembl_anticancer_expanded.csv`, `chembl_anticancer_pairs.csv` | **Yes (model weights)** |
| 4 | `98_chembl_antineoplastic_vendor.py` | PubChem vendor availability for the new ChEMBL drugs | expanded CSV | `chembl_anticancer_expanded_vendor.csv` | Yes (PubChem) |
| 5 | `99_anticancer_combined.py` | Combine 156 + 115; rank; pair; vendor check for curated drugs | known + expanded_vendor | `anticancer_combined_ranked.csv`, `anticancer_combined_pairs.csv` | Yes (PubChem vendor) |
| 6 | `100_solubility_audit.py` | Apply the three solubility corrections; recompute corrected ranks/pairs | combined CSVs | in-place `logS_corrected`, `solubility_flag`, `rank_corrected`, corrected pair columns | No |
| 7 | `101_make_paper_figures.py` | Generate Fig. 1–6 (PNG + PDF, 300 dpi) | combined ranked, evidence, library CSVs | `reports/figures/ai_screening/fig1`–`fig6` | No |
| 8 | `102_make_jacs_style_workflow.py` | Generate the model-centric overview (workflow, parity plot, model comparison, 5-member ensemble + uncertainty, atom occlusion, calibration, 5 pairs, validation plan) | model-eval CSVs, library CSV, occlusion PNGs | `reports/figures/ai_screening/fig_ai_screening_workflow.{png,pdf}` | No (reads occlusion PNGs from 104) |
| 9 | `103_make_jacs_style_workflow_zh.py` | Full Chinese version of the model-centric overview (WenQuanYi Zen Hei font) | model-eval CSVs, library CSV, occlusion PNGs | `reports/figures/ai_screening/fig_ai_screening_workflow_zh.{png,pdf}` | No (reads occlusion PNGs from 104) |
| 10 | `104_atom_occlusion.py` | Atom occlusion sensitivity for Etoglucid and Hydroxyurea using the Chemprop 5-model ensemble | `data/processed/atom_occlusion_input.csv` is generated; model weights | `results/metrics/atom_occlusion_sensitivity.csv`, `reports/figures/ai_screening/occlusion_*.png` | **Yes (model weights)** |

**Model weights:** `models/chemprop_solubility_ensemble` (~44 MB) is not included in this results package. The predictions used in the manuscript are already in `chembl_anticancer_all_scored.csv`. To rerun step 3, obtain the ensemble from the main project or contact the authors.

**Network caches:** steps 2 and 4 cache API responses under `data/raw/` when run; that directory is not included. Re-running may produce slightly different sets because ChEMBL/PubChem are living resources.

---

## 2. Provenance scripts (document how the curated library and calibration were built)

| Script | Purpose | Notes |
|---|---|---|
| `75_build_drug_pair_dataset.py` | Build the 156 anticancer + 15 STING agonist library | Documents the manual curation and the broad-spectrum flags; output `drug_library_calibrated.csv` |
| `81_calibrate_solubility.py` | Fit the linear calibration on 114 drugs | Produces `logS_calibrated` / `logS_use` and the calibration summary |

These scripts may require upstream raw data that is not included; the processed outputs are included, so the main pipeline (steps 1–7) can run without them.

---

## 3. Exploratory / negative-result scripts (superseded, kept for provenance)

| Script | Purpose |
|---|---|
| `89_phase2_evidence_lookup.py` | Public-evidence lookup for the 66 molecules in the 81 pairs (ChEMBL, PubChem, vendor, RDKit) |
| `90_phase2_wetlab_shortlist.py` | Score the 81 pairs; show 0/81 pass |
| `91_phase2b_strict_rescreen.py` | Strict drug-likeness re-screen of the 100k layer |
| `92_phase2b_esol1m_strict.py` | Strict re-screen of the 1M ESOL layer (10,558 drug-like) |
| `93_phase2b_vendor_flags.py` | Vendor flags for Phase 2B candidates |
| `94_wetlab_shortlists.py` | Phase 2B Track A/B/C shortlists |

These are **not** part of the final anticancer-first selection. They are referenced in `reports/PHASE2B_WETLAB_SHORTLIST.md` and Fig. 6.

---

## 4. Running notes

- The scripts write to `results/metrics/` and `reports/figures/ai_screening/`; create those directories if missing (they are included in the package).
- `100_solubility_audit.py` modifies the combined CSVs in place; rerunning `99` resets the original values.
- `101_make_paper_figures.py` expects the corrected columns from step 6; run it after `100`.
- The figure script uses DejaVu Sans and the Okabe-Ito palette; no external fonts are required.
