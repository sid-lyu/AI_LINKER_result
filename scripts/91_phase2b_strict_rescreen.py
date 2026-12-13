#!/usr/bin/env python3
"""Phase 2B: strict drug-likeness re-screen of the same 10^8 PubChem funnel.

The original Phase 2 top-100k was selected mainly on predicted solubility.
That let fragment-like molecules through (MW 150-300, few heavy atoms).
This script re-filters the same 100k intermediate with explicit drug-likeness
and structural-alert filters, keeping the 10^8 screening provenance intact:

  PubChem 125,075,214 -> drug-like 102,474,140 -> ESOL top 1M
  -> Chemprop top 100k  (this file)
  -> strict drug-like pool (this script)

Filters (all must pass):
  MW 300-700, heavy atoms >= 20, QED >= 0.45, single neutral component,
  no metal, PAINS = 0, Brenk = 0, TPSA <= 150, HBD <= 5, HBA <= 10,
  rotatable bonds <= 10.

Output: results/metrics/phase2b_druglike_pool.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "results/metrics/pubchem_activity_annotated.csv"
OUT = ROOT / "results/metrics/phase2b_druglike_pool.csv"

METALS = {
    "Li", "Na", "K", "Mg", "Ca", "Fe", "Cu", "Zn", "Pt", "Pd", "Ru", "Rh",
    "Ir", "Os", "Ag", "Au", "Hg", "Pb", "As", "Sb", "Bi", "Al", "Si", "B",
}


def make_catalog(kind):
    p = FilterCatalogParams()
    p.AddCatalog(kind)
    return FilterCatalog(p)


PAINS = make_catalog(FilterCatalogParams.FilterCatalogs.PAINS)
BRENK = make_catalog(FilterCatalogParams.FilterCatalogs.BRENK)
NIH = make_catalog(FilterCatalogParams.FilterCatalogs.NIH)


def profile(smi: str) -> dict | None:
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return None
    mw = Descriptors.MolWt(m)
    return {
        "mw": mw,
        "heavy_atoms": m.GetNumHeavyAtoms(),
        "qed": QED.qed(m),
        "tpsa": rdMolDescriptors.CalcTPSA(m),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(m),
        "clogp": Descriptors.MolLogP(m),
        "charge": Chem.GetFormalCharge(m),
        "n_frags": len(Chem.GetMolFrags(m)),
        "has_metal": int(any(a.GetSymbol() in METALS for a in m.GetAtoms())),
        "pains": int(PAINS.GetFirstMatch(m) is not None),
        "brenk": int(BRENK.GetFirstMatch(m) is not None),
        "nih": int(NIH.GetFirstMatch(m) is not None),
        "inchikey": Chem.MolToInchiKey(m),
    }


def pass_strict(r: dict) -> bool:
    return (
        r is not None
        and 300 <= r["mw"] <= 700
        and r["heavy_atoms"] >= 20
        and r["qed"] >= 0.45
        and r["n_frags"] == 1
        and r["charge"] == 0
        and r["has_metal"] == 0
        and r["pains"] == 0
        and r["brenk"] == 0
        and r["tpsa"] <= 150
        and r["hbd"] <= 5
        and r["hba"] <= 10
        and r["rotb"] <= 10
    )


def main() -> None:
    df = pd.read_csv(IN)
    print(f"input rows: {len(df)}", flush=True)
    records = []
    for i, row in enumerate(df.itertuples(index=False), 1):
        if i % 20000 == 0:
            print(f"  processed {i}", flush=True)
        p = profile(row.SMILES)
        if p is None:
            continue
        p.update({
            "CID": int(row.CID),
            "SMILES": row.SMILES,
            "logS_pred": row.logS_pred,
            "logS_cal": row.logS_cal,
            "logS_unc": row.logS_unc,
            "sim_agonist": row.sim_agonist,
            "nearest_agonist": row.nearest_agonist,
            "sim_anticancer": row.sim_anticancer,
            "nearest_anticancer": row.nearest_anticancer,
        })
        records.append(p)
    out = pd.DataFrame(records)
    print(f"parsed: {len(out)}", flush=True)

    steps = [
        ("MW 300-700", out["mw"].between(300, 700)),
        ("heavy atoms >= 20", out["heavy_atoms"] >= 20),
        ("QED >= 0.45", out["qed"] >= 0.45),
        ("single component", out["n_frags"] == 1),
        ("neutral", out["charge"] == 0),
        ("no metal", out["has_metal"] == 0),
        ("PAINS = 0", out["pains"] == 0),
        ("Brenk = 0", out["brenk"] == 0),
        ("TPSA <= 150", out["tpsa"] <= 150),
        ("HBD <= 5", out["hbd"] <= 5),
        ("HBA <= 10", out["hba"] <= 10),
        ("RotB <= 10", out["rotb"] <= 10),
    ]
    mask = pd.Series(True, index=out.index)
    for name, m in steps:
        mask &= m
        print(f"after {name}: {int(mask.sum())}", flush=True)

    strict = out[mask].copy()
    strict["agonist_like"] = (strict["sim_agonist"] >= 0.20).astype(int)
    strict["anticancer_like"] = (strict["sim_anticancer"] >= 0.30).astype(int)
    strict.to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(strict)} rows)")
    print(f"agonist-like: {int(strict['agonist_like'].sum())}, "
          f"anticancer-like: {int(strict['anticancer_like'].sum())}, "
          f"both: {int((strict['agonist_like'] & strict['anticancer_like']).sum())}")


if __name__ == "__main__":
    main()
