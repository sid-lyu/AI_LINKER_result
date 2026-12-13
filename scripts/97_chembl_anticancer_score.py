#!/usr/bin/env python3
"""Score the ChEMBL anticancer expansion set.

Steps:
  1. standardize SMILES (largest organic fragment) and validate with RDKit;
  2. de-duplicate against the 156 known anticancer library by InChIKey;
  3. predict logS with the 5-model Chemprop ensemble;
  4. apply the linear calibration (intercept -0.4795, slope 0.8044);
  5. flag broad-spectrum proxy (>=3 distinct cancer indications or ATC L01);
  6. rank by calibrated logS and pair with the 3 human/systemic agonists.

Outputs:
  results/metrics/chembl_anticancer_expanded.csv
  results/metrics/chembl_anticancer_pairs.csv
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/processed/chembl_anticancer_candidates_raw.csv"
LIB = ROOT / "data/processed/drug_library_calibrated.csv"
INP = ROOT / "data/processed/chembl_anticancer_chemprop_input.csv"
PRED = ROOT / "results/predictions/chembl_anticancer_chemprop.csv"
OUT_ALL = ROOT / "results/metrics/chembl_anticancer_all_scored.csv"
OUT = ROOT / "results/metrics/chembl_anticancer_expanded.csv"
OUT_PAIRS = ROOT / "results/metrics/chembl_anticancer_pairs.csv"
MODEL_DIR = ROOT / "models/chemprop_solubility_ensemble"
INTERCEPT, SLOPE = -0.4795014736457923, 0.8044460350109354
AGONISTS = ["SR-717", "diABZI", "STING agonist-1"]


def largest_fragment(smi: str) -> str:
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return ""
    frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
    if not frags:
        return ""
    big = max(frags, key=lambda x: x.GetNumHeavyAtoms())
    return Chem.MolToSmiles(big)


def main() -> None:
    raw = pd.read_csv(RAW)
    raw = raw[raw["smiles"].astype(str).str.len() > 0].copy()
    print(f"raw rows with SMILES: {len(raw)}", flush=True)

    lib = pd.read_csv(LIB)
    known_ik = set(lib["inchikey"].dropna().astype(str))
    known_names = set(lib["name"].dropna().astype(str).str.lower())

    rows = []
    for r in raw.itertuples(index=False):
        std = largest_fragment(r.smiles)
        m = Chem.MolFromSmiles(std) if std else None
        if m is None:
            continue
        mw = Descriptors.MolWt(m)
        if not (150 <= mw <= 1200):
            continue
        ik = Chem.MolToInchiKey(m)
        rows.append({
            "chembl_id": r.chembl_id,
            "pref_name": r.pref_name,
            "max_phase": r.max_phase,
            "first_approval": r.first_approval,
            "atc": r.atc,
            "smiles": std,
            "inchikey": ik,
            "MW": mw,
            "n_cancer_indications": r.n_cancer_indications,
            "max_phase_for_ind": r.max_phase_for_ind,
            "cancer_indications": r.cancer_indications,
            "known_156": int(ik in known_ik or str(r.pref_name).lower() in known_names),
        })
    df = pd.DataFrame(rows)
    print(f"valid small molecules: {len(df)}, known_156 overlap: {int(df['known_156'].sum())}", flush=True)

    # Chemprop input
    df[["smiles"]].rename(columns={"smiles": "SMILES"}).to_csv(INP, index=False)
    model_paths = [str(MODEL_DIR / f"model_{i}/best.pt") for i in range(5)]
    cmd = [
        "/root/miniforge3/envs/ailinker/bin/chemprop", "predict",
        "-i", str(INP), "-o", str(PRED), "-s", "SMILES",
        "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble",
        "--accelerator", "gpu", "--devices", "1",
    ]
    print("running chemprop...", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)

    pred = pd.read_csv(PRED).rename(columns={"logS": "logS_pred", "logS_unc": "logS_unc"})
    print(f"predictions: {len(pred)}", flush=True)
    df = df.reset_index(drop=True)
    df["logS_pred"] = pred["logS_pred"].values
    df["logS_unc"] = pred["logS_unc"].values
    df["logS_cal"] = INTERCEPT + SLOPE * df["logS_pred"]
    df["atc_l01"] = df["atc"].astype(str).str.contains("L01", na=False).astype(int)
    df["atc_l02"] = df["atc"].astype(str).str.contains("L02", na=False).astype(int)
    df["is_l01"] = df["atc_l01"]
    df["is_l02"] = df["atc_l02"]
    df["is_antineoplastic"] = ((df["is_l01"] + df["is_l02"]) > 0).astype(int)
    df["broad_proxy"] = df["is_l01"]
    df["targeted_hormonal"] = df["is_l02"]
    df["solubility_evidence"] = "predicted (Chemprop ensemble, calibrated)"

    # keep the full scored table (including supportive-care / imaging entries)
    df.sort_values(["logS_cal", "n_cancer_indications"], ascending=[False, False], inplace=True)
    df.reset_index(drop=True, inplace=True)
    df["all_rank"] = range(1, len(df) + 1)
    df.to_csv(OUT_ALL, index=False)
    print(f"wrote {OUT_ALL} ({len(df)} rows)")

    # main ranking: true antineoplastic drugs only (ATC L01/L02)
    df = df[df["is_antineoplastic"] == 1].copy()
    df = df.sort_values(["logS_cal", "n_cancer_indications"], ascending=[False, False]).reset_index(drop=True)
    df["anticancer_rank"] = range(1, len(df) + 1)
    df.to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(df)} antineoplastic rows; "
          f"L01={int(df['is_l01'].sum())}, L02={int(df['is_l02'].sum())}, "
          f"new={int((df['known_156'] == 0).sum())})")

    # pair with the 3 agonists
    lib_ago = lib[
        (lib["kind"] == "STING agonist") & (lib["valid"] == True)  # noqa: E712
        & (lib["human_relevant"] == True)  # noqa: E712
        & (lib["systemic"] == True)  # noqa: E712
        & (lib["cls"] == "small_molecule")
    ]
    pairs = []
    for _, a in lib_ago.iterrows():
        for _, d in df.iterrows():
            pairs.append({
                "agonist": a["name"],
                "agonist_logS": a["logS_use"],
                "chembl_id": d["chembl_id"],
                "pref_name": d["pref_name"],
                "max_phase": d["max_phase"],
                "broad_proxy": d["broad_proxy"],
                "n_cancer_indications": d["n_cancer_indications"],
                "anticancer_logS": d["logS_cal"],
                "pair_min_logS": min(a["logS_use"], d["logS_cal"]),
                "pair_mean_logS": (a["logS_use"] + d["logS_cal"]) / 2,
                "known_156": d["known_156"],
            })
    pairs = pd.DataFrame(pairs).sort_values(["agonist", "pair_mean_logS"], ascending=[True, False])
    pairs.to_csv(OUT_PAIRS, index=False)
    print(f"wrote {OUT_PAIRS} ({len(pairs)} pairs)")

    # preview
    print("\nTop 15 new (not known_156), broad proxy preferred:")
    new = df[(df["known_156"] == 0) & (df["broad_proxy"] == 1)].head(15)
    print(new[["anticancer_rank", "chembl_id", "pref_name", "max_phase",
               "n_cancer_indications", "logS_cal", "MW", "atc"]].to_string(index=False))


if __name__ == "__main__":
    main()
