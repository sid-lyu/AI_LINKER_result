# Results: file descriptions and column notes

All tables are CSV unless noted. Paths are relative to the repository root.

---

## 1. Main anticancer-first screen

### `anticancer_combined_ranked.csv` — 271 anticancer drugs (master table)

One row per anticancer drug (156 curated + 115 ChEMBL new).

| Column | Meaning |
|---|---|
| `source` | `known_156` (curated) or `chembl_new` (ChEMBL expansion) |
| `name` | Drug name |
| `cls` | Class (curated class, or `L01 cytotoxic` / `L02 targeted/hormonal`) |
| `broad_flag` | 1 = curated broad-spectrum flag or ChEMBL L01 |
| `logS` | Original logS (experimental or predicted) |
| `logS_corrected` | **Use this for ranking**; includes the audit corrections |
| `solubility_evidence` | `experimental` or `predicted` |
| `solubility_flag` | `experimental`, `predicted`, `corrected_outlier`, `corrected_literature`, `excluded_salt_unit_issue` |
| `solubility_note` | Reason for correction, where applicable |
| `MW`, `QED` | Molecular weight, QED |
| `vendor` | 1 = PubChem vendor exists; 0 = none found |
| `pubchem_cid`, `inchikey`, `chembl_id` | Identifiers |
| `max_phase`, `n_cancer_indications`, `atc` | ChEMBL clinical phase, cancer-indication count, ATC code |
| `rank` / `rank_corrected` | Original / corrected solubility rank |

**Important:** `rank_corrected` and `logS_corrected` are the final ranking used in the manuscript. Original values are retained for audit.

### `anticancer_combined_pairs.csv` — 813 pairs

271 anticancer drugs × 3 agonists (SR-717, diABZI, STING agonist-1).

| Column | Meaning |
|---|---|
| `agonist`, `agonist_logS` | Agonist and its calibrated logS |
| `anticancer`, `source`, `broad_flag`, `vendor` | Anticancer drug metadata |
| `anticancer_logS` | Original anticancer logS |
| `anticancer_logS_corrected` | Corrected anticancer logS |
| `pair_min_logS` / `pair_mean_logS` | Original pair min/mean |
| `pair_min_logS_corrected` / `pair_mean_logS_corrected` | Corrected pair min/mean (use these) |

`pair_min_logS` is the limiting component; for the five selected pairs, the agonist is usually limiting.

### `anticancer_known_ranked.csv` — 156 curated drugs

Ranked by their own `logS_use`; includes `broad_spectrum`, `solubility_evidence`, `use_source`.

### `anticancer_known_pairs.csv` — 156 × 3 pairs

Curated drugs paired with the three agonists; `pair_min_logS`, `pair_mean_logS`.

### `chembl_anticancer_expanded_vendor.csv` — 248 ATC L01/L02 drugs

The ChEMBL antineoplastic set after the ATC gate, including:
- `known_156` flag (133 overlap);
- `is_l01`, `is_l02`, `is_antineoplastic`;
- `logS_pred`, `logS_cal`;
- `vendor`, `pubchem_cid`, `inchikey`, `chembl_id`, `max_phase`, `n_cancer_indications`, `atc`.

### `chembl_anticancer_all_scored.csv` — 1,873 ChEMBL molecules

The full scored set **before** the ATC antineoplastic gate. It includes supportive-care and imaging entries (e.g., mannitol, dextrose) and is provided for transparency; do **not** use it as the anticancer library.

### `chembl_anticancer_pairs.csv` — 248 × 3 pairs

Pairs for the ATC-gated ChEMBL set.

### `solubility_calibration_cv.csv` — calibration summary

Summary metrics for raw Chemprop and linear calibration (n = 114): RMSE, MAE, R², Spearman, bias.

### Model validation and interpretability files

| File | Meaning |
|---|---|
| `chemprop_ensemble_metrics.csv` | Train / valid / test metrics for the 5-model ensemble (test n=950: RMSE 1.006, MAE 0.698, R² 0.811, Spearman 0.903) |
| `chemprop_ensemble_member_metrics.csv` | Per-member test RMSE for M1–M5 (0.999–1.055) |
| `chemprop_ensemble_comparison.csv` | Single Chemprop vs 5-model ensemble test metrics |
| `ensemble_uncertainty_bins.csv` | Uncertainty quartiles vs test RMSE (0.80 → 1.36) |
| `ensemble_uncertainty_diagnostics.csv` | Ensemble uncertainty summary and coverage |
| `results/predictions/chemprop_ensemble_test_individual.csv` | Test-set experimental logS and the five individual model predictions |
| `atom_occlusion_sensitivity.csv` | Per-atom occlusion ΔlogS for Etoglucid and Hydroxyurea |
| `results/predictions/atom_occlusion_predictions.csv` | Raw Chemprop predictions for the original and atom-deleted variants |

---

## 2. Negative result / Phase 2B exploratory (superseded)

These files document the discarded 81-pair screen and the Phase 2B re-screen. They are kept for provenance and for the manuscript's negative-result discussion.

| File | Meaning |
|---|---|
| `pubchem_phase2_refined_pairs.csv` | The 81 pairs (17 agonist-like × 49 anticancer-like; 66 unique molecules) |
| `phase2_candidate_evidence.csv` | Public evidence for the 66 molecules: ChEMBL records, STING activity, PubChem assays, vendor, PAINS/Brenk, fragment flags |
| `phase2_candidate_evidence_scored.csv` | The same evidence with tier labels |
| `phase2_wetlab_shortlist_summary.json` | Summary: 0/81 pairs passed any evidence tier |
| `phase2b_esol1m_druglike.csv` | Corrected 10,558 drug-like molecules from the 1M ESOL layer |
| `phase2b_vendor_flags.csv` | Purchasability for Phase 2B candidates |
| `wetlab_trackA_known_pairs.csv` | Phase 2B Track A (known-drug pairs; superseded by the anticancer-first screen) |
| `wetlab_trackB_novel_pairs.csv` | Phase 2B Track B (novel × novel; hypothesis only) |
| `wetlab_trackC_hybrid_pairs.csv` | Phase 2B Track C (known agonist × novel anticancer; hypothesis only) |

**Do not use the Phase 2B tracks as the final result.** The final selection is the five pairs in `reports/WETLAB_STUDY_REPORT_2026-12-14.md`, derived from the anticancer-first screen.

---

## 3. Units and conventions

- `logS` = log10(mol/L).
- `mg/mL` = 10^logS × MW (g/mol); 1 g/L = 1 mg/mL.
- `pair_min_logS` = min(agonist logS, anticancer logS); `pair_mean_logS` = arithmetic mean.
- `vendor = 1` means PubChem lists at least one chemical vendor; it is not a stock/price guarantee.
- `broad_flag` is a manual broad-spectrum annotation for curated drugs, or ATC L01 for ChEMBL new drugs; it is a proxy, not a clinical broad-spectrum proof.
