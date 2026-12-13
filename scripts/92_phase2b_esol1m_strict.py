#!/usr/bin/env python3
"""Phase 2B: strict drug-likeness re-screen of the 1M ESOL layer.

Why: the original Phase 2 sorted by predicted solubility first, so the top-100k
contained mostly small polar fragments. This script re-filters the *1M ESOL
layer* (same 10^8 PubChem funnel) by drug-likeness BEFORE activity pairing:

  PubChem 125,075,214 -> drug-like 102,474,140 -> ESOL top 1M (this file)
  -> strict drug-like pool -> activity prior -> pairing

Cheap pre-filters (MW, cLogP) run in pandas; RDKit runs only on survivors.

Output: results/metrics/phase2b_esol1m_druglike.csv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
ESOL = ROOT / "data/processed/pubchem_esol_topk.tsv.gz"
LIB = ROOT / "data/processed/drug_library_calibrated.csv"
OUT = ROOT / "results/metrics/phase2b_esol1m_druglike.csv"

METALS = {
    "Li", "Na", "K", "Mg", "Ca", "Fe", "Cu", "Zn", "Pt", "Pd", "Ru", "Rh",
    "Ir", "Os", "Ag", "Au", "Hg", "Pb", "As", "Sb", "Bi", "Al", "Si", "B",
}
GEN = GetMorganGenerator(radius=2, fpSize=2048)


def make_catalog(kind):
    p = FilterCatalogParams()
    p.AddCatalog(kind)
    return FilterCatalog(p)


PAINS = make_catalog(FilterCatalogParams.FilterCatalogs.PAINS)
BRENK = make_catalog(FilterCatalogParams.FilterCatalogs.BRENK)
NIH = make_catalog(FilterCatalogParams.FilterCatalogs.NIH)


def fp(smi: str):
    m = Chem.MolFromSmiles(str(smi))
    return None if m is None else GEN.GetFingerprint(m)


def reference_sets():
    lib = pd.read_csv(LIB)
    lib = lib[(lib["valid"] == True) & lib["use_source"].notna()]  # noqa: E712
    ag = lib[
        (lib["kind"] == "STING agonist")
        & (lib["cls"] == "small_molecule")
        & (lib["human_relevant"] == True)  # noqa: E712
        & (lib["systemic"] == True)  # noqa: E712
    ]
    ac = lib[lib["kind"] == "anticancer"]
    ag_fps = [(r["name"], fp(r["canonical_smiles"])) for _, r in ag.iterrows()]
    ac_fps = [(r["name"], fp(r["canonical_smiles"])) for _, r in ac.iterrows()]
    ag_fps = [(n, f) for n, f in ag_fps if f is not None]
    ac_fps = [(n, f) for n, f in ac_fps if f is not None]
    return ag_fps, ac_fps


def main() -> None:
    df = pd.read_csv(ESOL, sep="\t")
    print(f"input rows: {len(df)}", flush=True)
    df = df[(df["MW"] >= 300) & (df["MW"] <= 700) & (df["cLogP"] <= 5.5)].copy()
    print(f"after MW/cLogP pre-filter: {len(df)}", flush=True)

    ag_fps, ac_fps = reference_sets()
    ag_names, ag_ref = zip(*ag_fps)
    ac_names, ac_ref = zip(*ac_fps)
    print(f"references: {len(ag_ref)} agonists, {len(ac_ref)} anticancer", flush=True)

    rows = []
    for i, row in enumerate(df.itertuples(index=False), 1):
        if i % 20000 == 0:
            print(f"  processed {i}/{len(df)}", flush=True)
        m = Chem.MolFromSmiles(str(row.SMILES))
        if m is None:
            continue
        mw = Descriptors.MolWt(m)
        qed = QED.qed(m)
        if not (300 <= mw <= 700 and qed >= 0.45):
            continue
        if m.GetNumHeavyAtoms() < 20:
            continue
        if Chem.GetFormalCharge(m) != 0 or len(Chem.GetMolFrags(m)) != 1:
            continue
        if any(a.GetSymbol() in METALS for a in m.GetAtoms()):
            continue
        if PAINS.GetFirstMatch(m) is not None or BRENK.GetFirstMatch(m) is not None:
            continue
        tpsa = rdMolDescriptors.CalcTPSA(m)
        hbd = rdMolDescriptors.CalcNumHBD(m)
        hba = rdMolDescriptors.CalcNumHBA(m)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
        if tpsa > 150 or hbd > 5 or hba > 10 or rotb > 10:
            continue
        f = GEN.GetFingerprint(m)
        sa = DataStructs.BulkTanimotoSimilarity(f, ag_ref)
        sc = DataStructs.BulkTanimotoSimilarity(f, ac_ref)
        ia, ic = int(np.argmax(sa)), int(np.argmax(sc))
        rows.append({
            "CID": int(row.CID),
            "SMILES": row.SMILES,
            "ESOL": row.ESOL,
            "cLogP": row.cLogP,
            "MW": mw,
            "QED": qed,
            "TPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "RotB": rotb,
            "heavy_atoms": m.GetNumHeavyAtoms(),
            "inchikey": Chem.MolToInchiKey(m),
            "sim_agonist": float(sa[ia]),
            "nearest_agonist": ag_names[ia],
            "sim_anticancer": float(sc[ic]),
            "nearest_anticancer": ac_names[ic],
        })
        if i % 50000 == 0:
            print(f"  survivors so far: {len(rows)}", flush=True)

    out = pd.DataFrame(rows)
    if len(out):
        out["agonist_like"] = (out["sim_agonist"] >= 0.20).astype(int)
        out["anticancer_like"] = (out["sim_anticancer"] >= 0.30).astype(int)
        out.to_csv(OUT, index=False)
        print(f"wrote {OUT} ({len(out)} rows)")
        print(f"agonist-like: {int(out['agonist_like'].sum())}, "
              f"anticancer-like: {int(out['anticancer_like'].sum())}, "
              f"both: {int((out['agonist_like'] & out['anticancer_like']).sum())}")
    else:
        print("no rows survived")


if __name__ == "__main__":
    main()
