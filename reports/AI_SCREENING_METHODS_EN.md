# 2. AI-assisted screening

**（Journal Methods section; English draft, 2026-12-14）**

---

## 2.1 Design rationale: from solubility-first to identity-first

The starting point of this work was a data problem rather than a modeling problem. No public dataset contains measured combination effects for STING agonist–anticancer drug pairs, so a model cannot learn what the labels do not contain. We therefore framed the task as **prioritization**: use the one scalable, measurable property—aqueous solubility—to rank combinations within a compound space whose drug identity is already established.

This framing emerged from a failed first attempt. We initially applied the solubility model directly to a PubChem library of 125 million real molecules, retained the most soluble compounds, and annotated activity afterwards. The resulting 81 pairs were dominated by fragments: 60 of 66 unique molecules were fragment-like (MW < 250 or < 18 heavy atoms), and the agonist side had MW 155–303. None of the molecules had a ChEMBL record or measured STING activity, and no pair passed a minimal non-fragment filter (MW ≥ 250, ≥ 18 heavy atoms, neutral, single component, no PAINS). The model had done exactly what it was asked; the objective was mis-specified. Maximizing predicted solubility selects small polar molecules, not drugs.

We therefore inverted the hierarchy: **identity and activity evidence first, drug-likeness second, solubility third**. The model is used only where it adds information—ranking within an already valid drug space—while every decision about compound identity is an explicit, auditable rule (ChEMBL indication, ATC code) rather than a learned score. This design is deliberately conservative: it prevents the model from optimizing a proxy that is only weakly related to the biological question.

## 2.2 Compound libraries and eligibility criteria

**Curated anticancer library.** We assembled 156 clinically used anticancer drugs (all human-relevant; 69 annotated as broad-spectrum). This library served as the anchor for drug identity and for experimentally measured solubility where available.

**ChEMBL expansion.** To extend coverage beyond the curated set, we queried the ChEMBL `drug_indication` endpoint for cancer indications:

- `mesh_heading` containing “Neoplasm” (12,074 records);
- `efo_term` containing “cancer” (5,473 records).

After de-duplication, 3,307 unique molecules were retrieved. Molecules with a SMILES structure (2,034) were standardized with RDKit (largest organic fragment) and filtered to MW 150–1200, yielding 1,873 valid small molecules. We then applied an explicit antineoplastic gate: **ATC classification L01 (antineoplastic agents) or L02 (endocrine therapy)**. This yielded 248 antineoplastic drugs; 133 overlapped with the curated library, and **115 were new** (110 vendor-available; 105 L01).

The final anticancer set contained **271 drugs** (156 curated + 115 ChEMBL new; 266 vendor-available; 174 broad/cytotoxic-flagged). The STING agonist set contained three known human-relevant, systemically administered small molecules: SR-717, diABZI, and STING agonist-1.

**Why ATC L01/L02 as a gate.** Cancer indications alone include supportive care, imaging agents, and symptom-control drugs; in a pilot without the ATC gate, the ranking was dominated by mannitol, dextrose, ascorbic acid, and bisphosphonates. The ATC gate is a transparent, externally defined criterion for “antineoplastic drug” and avoids relying on a learned activity classifier for a decision the public data can already make.

## 2.3 Solubility model, calibration, and uncertainty

Aqueous solubility was expressed as logS (log10 mol/L). Experimental values were taken from AqSolDB, PubChem, and ChEMBL when available; otherwise, logS was predicted with a Chemprop ensemble.

**Model.** We used a five-model Chemprop ensemble (message-passing neural network) trained on merged solubility data and AqSolDB. Predictions from the five models were averaged; the ensemble standard deviation was retained as an uncertainty estimate.

**Calibration.** A linear calibration was fitted on 114 drugs with both Chemprop predictions and experimental logS:

`logS_cal = −0.4795 + 0.8044 × logS_pred`

**Performance.** On the AqSolDB test set, RMSE was ≈0.975. On the 114-drug calibration set, raw Chemprop RMSE was 1.22 (MAE 0.81; bias −0.23); after calibration, RMSE was 1.18, R² 0.51, and Spearman 0.73 (Fig. 3). The residual distribution was approximately centered after calibration, but the error remained ≈1 log unit (10-fold). Predictions were therefore used for **ranking**, not for quantitative formulation.

**Data audit.** Because the top of the ranking drives the selection, we checked the primary PubChem text and units for the highest-ranked drugs. Three entries required correction: Hydroxyurea (AqSolDB logS 1.119, ≈13 M, a +1-log outlier; corrected to 0.119, ≈100 mg/mL), Vinorelbine (logS 0.108 derived from the tartrate salt string “>1000 mg/ml”; replaced by the calibrated Chemprop prediction −4.298), and Thiotepa (AqSolDB 0.0018, corresponding to 190 mg/mL, inconsistent with literature; corrected to −1.28). Original values were retained alongside corrected values and explicit flags (Fig. 4).

## 2.4 Screening workflow and candidate selection

The screening proceeded in four explicit steps (Fig. 1):

1. **Identity/activity gate.** Anticancer drugs had to belong to the 156 curated drugs or to the ChEMBL cancer-indication set with ATC L01/L02; STING agonists had to be known human-relevant, systemically administered small molecules.
2. **Drug-likeness gate.** RDKit standardization, largest organic fragment, MW 150–1200, single component; fragments, salts, and metal-containing molecules were excluded.
3. **Solubility ranking.** Anticancer drugs were ranked by their own logS (experimental where available, calibrated prediction otherwise), rather than by `pair_min_logS`, which is dominated by the agonist and gives the anticancer drug little influence.
4. **Pairing and selection.** Each anticancer drug was paired with the three agonists, and `pair_min_logS` and `pair_mean_logS` were reported. From the corrected top 10, candidates were advanced if they were directly acting (excluding CYP prodrugs), mechanistically diverse, solubility-reliable, and vendor-available.

This ordering is the key methodological change relative to the failed 81-pair screen: **solubility no longer decides what counts as a drug; it only orders drugs that have already passed identity and drug-likeness gates.**

## 2.5 Interpretability and quality control

The workflow was designed so that every compound has a traceable decision path:

- **Identity** is justified by a ChEMBL cancer indication and an ATC L01/L02 code, not by a model score.
- **Drug-likeness** is justified by explicit RDKit rules (largest fragment, MW, single component, PAINS).
- **Ranking** is justified by a single learned output, logS, whose calibration and error distribution are reported (Fig. 3).
- **Exceptions** are flagged, not silently smoothed; the three solubility corrections are retained with original values and notes (Fig. 4).
- **Failure cases** are reported: the 81-pair screen and its fragment enrichment are shown in Fig. 6, and the corrected gate order follows directly from that negative result.

This design also limits over-interpretation. The model does not predict STING agonism, anticancer activity, or synergy; it predicts solubility. The biological claims therefore rest on known drug mechanisms and on the wet-lab experiments, not on a black-box activity score. The same principle guided the selection of five pairs: the criteria are stated before the experiment, and the model's contribution is limited to the ranking step.

## 2.6 Screening output and implementation

The workflow produced **271 anticancer drugs** and **813 agonist–drug pairs**. Five pairs meeting the pre-specified criteria were advanced to wet-lab validation (Table 1; Fig. 5): SR-717 + Hydroxyurea, SR-717 + Treosulfan, SR-717 + Cytarabine, SR-717 + Streptozotocin, and diABZI + Hydroxyurea. Their component solubilities and limiting values are reported in Fig. 5 and Table 1.

The pipeline was implemented in Python with RDKit and Chemprop. Scripts and intermediate tables are listed in the Data and code availability section.

---

## Table 1. Five selected STING agonist–anticancer drug pairs

| Pair | Anticancer solubility | Agonist solubility (predicted) | Pair mean logS | Mechanism |
|---|---:|---:|---:|---|
| SR-717 + Hydroxyurea | ~100 mg/mL | ~1.23 mg/mL | −1.169 | ribonucleotide reductase inhibition |
| SR-717 + Treosulfan | 83.7 mg/mL | ~1.23 mg/mL | −1.489 | bifunctional alkylator |
| SR-717 + Cytarabine | 43.8 mg/mL | ~1.23 mg/mL | −1.601 | nucleoside analog |
| SR-717 + Streptozotocin | 33.5 mg/mL | ~1.23 mg/mL | −1.678 | DNA alkylator / nitrosourea |
| diABZI + Hydroxyurea | ~100 mg/mL | ~0.43 mg/mL | −1.589 | RNR inhibition + potent STING activation |

Solubility values are logS-derived (mg/mL = 10^logS × MW). SR-717 and diABZI values are calibrated Chemprop predictions (±10-fold); Hydroxyurea uses the literature-corrected value (0.119; see Section 2.3).

---

## Figure legends

**Fig. 1. AI-assisted screening workflow and library composition.** (A) ChEMBL cancer-indication expansion: 3,307 unique molecules → 2,034 with SMILES → 1,873 valid small molecules → 248 ATC L01/L02 antineoplastic drugs → 115 new to the curated library. (B) Final anticancer library: 156 curated + 115 ChEMBL new = 271 drugs; 266 vendor-available; 174 broad/cytotoxic-flagged (69 curated + 105 ChEMBL L01). The workflow yielded 813 agonist–drug pairs and 5 selected pairs.

**Fig. 2. Anticancer drug ranking by corrected solubility.** (A) All 271 anticancer drugs ranked by corrected logS; blue, curated; orange, ChEMBL new; green stars, the four selected anticancer drugs. (B) Top 20 drugs; lollipops are colored by source, and selected drugs are green.

**Fig. 3. Solubility model performance.** (A) Chemprop-predicted logS versus experimental logS for 114 drugs (gray dashed line, identity; orange line, linear fit). (B) Residual distribution (predicted − experimental); dotted lines mark ±1 log. RMSE 1.22, R² 0.51, mean bias −0.23.

**Fig. 4. Solubility data audit.** Original values (orange), corrected values (green), and Chemprop predictions (blue crosses) for Hydroxyurea, Vinorelbine, and Thiotepa. Original values for these three entries were inconsistent with primary sources or salt forms; corrected values were used for ranking.

**Fig. 5. Selected pairs and limiting solubility.** For each pair, the agonist (blue) and anticancer drug (orange) logS are connected; the diamond marks `pair_min_logS`, the limiting component. SR-717 pairs are agonist-limited at ≈−2.46; diABZI + Hydroxyurea is limited by diABZI at ≈−3.30.

**Fig. 6. Failure analysis of the 81-pair screen.** (A) Molecular weight versus heavy atoms for the 66 unique molecules; dashed lines mark the minimal non-fragment thresholds (MW 250; 18 heavy atoms). (B) Fraction of molecules passing the non-fragment filter: 3/17 agonist-like, 2/49 anticancer-like, and 0/81 pairs. This negative result motivated the identity-first redesign. (May be placed in Supplementary Information.)

---

## Data and code availability

| Item | Path |
|---|---|
| Anticancer master table | `results/metrics/anticancer_combined_ranked.csv` |
| 813 pairs | `results/metrics/anticancer_combined_pairs.csv` |
| ChEMBL antineoplastic drugs + vendor | `results/metrics/chembl_anticancer_expanded_vendor.csv` |
| Figure source data | `results/metrics/`, `data/processed/drug_library_calibrated.csv` |
| Figure generation | `scripts/101_make_paper_figures.py` |
| Screening scripts | `scripts/95`–`100` |
