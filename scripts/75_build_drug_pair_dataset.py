#!/usr/bin/env python3
"""Build a STING agonist x anticancer drug pair-solubility dataset.

Goal (2026-12-09 pivot):
  - no fixed MSA-2/SN-38 pair
  - any STING agonist x any anticancer drug
  - solubility only

Pair label
----------
There is no public experimental "mixture solubility" for drug pairs.  We use a
conservative component-derived surrogate:

    pair_min_logS  = min(logS_agonist, logS_anticancer)
    pair_mean_logS = mean(logS_agonist, logS_anticancer)

The minimum is the limiting concentration: a combination cannot be dissolved
more concentrated than its less-soluble component.  This is a *surrogate*, not
a measured co-solubility.

Individual logS
---------------
  - AqSolDB experimental value if the InChIKey matches
  - otherwise the existing Chemprop 5-model ensemble prediction

Outputs
-------
  data/processed/drug_library_expanded.csv
  data/processed/drug_pair_dataset.csv
  results/predictions/drug_library_expanded_chemprop.csv
  results/metrics/drug_pair_dataset_summary.json

Run:
  /root/miniforge3/envs/ailinker/bin/python scripts/75_build_drug_pair_dataset.py
"""

from __future__ import annotations

import json
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/drug_pair_smiles_cache.json"
LIB = ROOT / "data/processed/drug_library_expanded.csv"
PAIRS = ROOT / "data/processed/drug_pair_dataset.csv"
PRED = ROOT / "results/predictions/drug_library_expanded_chemprop.csv"
SUPP = ROOT / "data/processed/drug_library_public_supplement.csv"
SUMMARY = ROOT / "results/metrics/drug_pair_dataset_summary.json"
MODEL_DIR = ROOT / "models/chemprop_solubility_ensemble"


def agon(name: str, cls: str, human: bool, systemic: bool, note: str) -> dict:
    return dict(name=name, kind="STING agonist", cls=cls, human_relevant=human,
                systemic=systemic, broad_spectrum=False, note=note)


def anti(name: str, cls: str, broad: bool, note: str = "") -> dict:
    return dict(name=name, kind="anticancer", cls=cls, human_relevant=True,
                systemic=True, broad_spectrum=broad, note=note)


# --- STING agonists -------------------------------------------------------
STING = [
    agon("SR-717", "small_molecule", True, True, "non-nucleotide small-molecule STING agonist"),
    agon("diABZI", "small_molecule", True, True, "di-amidobenzimidazole STING agonist"),
    agon("DMXAA", "small_molecule", False, True, "mouse STING-specific; not human"),
    agon("E7766", "macrocycle", True, False, "macrocyclic STING agonist; local dosing"),
    agon("ADU-S100", "cyclic_dinucleotide", True, False, "cyclic dinucleotide; intratumoral"),
    agon("c-di-AMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide"),
    agon("c-di-GMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide"),
    agon("2'3'-cGAMP", "cyclic_dinucleotide", True, False, "endogenous cyclic dinucleotide"),
    agon("10-carboxymethyl-9-acridanone", "small_molecule", False, True, "CMA; mouse STING agonist"),
    agon("Flavone acetic acid", "small_molecule", False, True, "FAA; mouse STING pathway"),
    agon("BMS-986301", "small_molecule", True, True, "clinical STING agonist; structure may be absent"),
    agon("MK-1454", "cyclic_dinucleotide", True, False, "clinical cyclic dinucleotide"),
    agon("GSK3745417", "small_molecule", True, True, "clinical STING agonist"),
    agon("IMSA-101", "small_molecule", True, True, "clinical STING agonist"),
    agon("2'2'-cGAMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide isomer"),
    agon("3'3'-cGAMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide isomer"),
    agon("c-di-IMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide"),
    agon("c-di-UMP", "cyclic_dinucleotide", True, False, "cyclic dinucleotide"),
    agon("STING agonist-1", "small_molecule", True, True, "tool STING agonist"),
]

# --- Anticancer drugs ----------------------------------------------------
# broad_spectrum=True: classic cytotoxic with broad tumour coverage.
ANTI = [
    anti("Topotecan", "topoisomerase_I", True),
    anti("Etoposide", "topoisomerase_II", True),
    anti("Teniposide", "topoisomerase_II", True),
    anti("Doxorubicin", "anthracycline", True),
    anti("Daunorubicin", "anthracycline", True),
    anti("Epirubicin", "anthracycline", True),
    anti("Idarubicin", "anthracycline", True),
    anti("Valrubicin", "anthracycline", False),
    anti("Mitoxantrone", "anthracenedione", True),
    anti("Mitomycin C", "dna_alkylator", True),
    anti("Bleomycin", "dna_cleaver", True),
    anti("Dactinomycin", "rna_inhibitor", True),
    anti("Paclitaxel", "tubulin_stabilizer", True),
    anti("Docetaxel", "tubulin_stabilizer", True),
    anti("Cabazitaxel", "tubulin_stabilizer", True),
    anti("Vinblastine", "tubulin_destabilizer", True),
    anti("Vincristine", "tubulin_destabilizer", True),
    anti("Vinorelbine", "tubulin_destabilizer", True),
    anti("Vindesine", "tubulin_destabilizer", True),
    anti("Eribulin", "tubulin_destabilizer", True),
    anti("Cisplatin", "platinum", True),
    anti("Carboplatin", "platinum", True),
    anti("Oxaliplatin", "platinum", True),
    anti("Nedaplatin", "platinum", True),
    anti("Lobaplatin", "platinum", True),
    anti("Cyclophosphamide", "alkylator", True),
    anti("Ifosfamide", "alkylator", True),
    anti("Chlorambucil", "alkylator", True),
    anti("Melphalan", "alkylator", True),
    anti("Busulfan", "alkylator", True),
    anti("Temozolomide", "alkylator", True),
    anti("Dacarbazine", "alkylator", True),
    anti("Procarbazine", "alkylator", True),
    anti("Lomustine", "alkylator", True),
    anti("Carmustine", "alkylator", True),
    anti("Streptozotocin", "alkylator", True),
    anti("Methotrexate", "antimetabolite", True),
    anti("Pemetrexed", "antimetabolite", True),
    anti("5-Fluorouracil", "antimetabolite", True),
    anti("Capecitabine", "antimetabolite", True),
    anti("Gemcitabine", "antimetabolite", True),
    anti("Cytarabine", "antimetabolite", True),
    anti("Fludarabine", "antimetabolite", True),
    anti("Cladribine", "antimetabolite", True),
    anti("Clofarabine", "antimetabolite", True),
    anti("Nelarabine", "antimetabolite", True),
    anti("Azacitidine", "antimetabolite", True),
    anti("Decitabine", "antimetabolite", True),
    anti("6-Mercaptopurine", "antimetabolite", True),
    anti("6-Thioguanine", "antimetabolite", True),
    anti("Hydroxyurea", "antimetabolite", True),
    anti("Bortezomib", "proteasome", False),
    anti("Carfilzomib", "proteasome", False),
    anti("Ixazomib", "proteasome", False),
    anti("Thalidomide", "imid", False),
    anti("Lenalidomide", "imid", False),
    anti("Pomalidomide", "imid", False),
    anti("Imatinib", "targeted", False),
    anti("Dasatinib", "targeted", False),
    anti("Nilotinib", "targeted", False),
    anti("Erlotinib", "targeted", False),
    anti("Gefitinib", "targeted", False),
    anti("Osimertinib", "targeted", False),
    anti("Sorafenib", "targeted", False),
    anti("Sunitinib", "targeted", False),
    anti("Pazopanib", "targeted", False),
    anti("Cabozantinib", "targeted", False),
    anti("Crizotinib", "targeted", False),
    anti("Ceritinib", "targeted", False),
    anti("Alectinib", "targeted", False),
    anti("Vemurafenib", "targeted", False),
    anti("Dabrafenib", "targeted", False),
    anti("Trametinib", "targeted", False),
    anti("Palbociclib", "targeted", False),
    anti("Ribociclib", "targeted", False),
    anti("Abemaciclib", "targeted", False),
    anti("Olaparib", "targeted", False),
    anti("Rucaparib", "targeted", False),
    anti("Niraparib", "targeted", False),
    anti("Everolimus", "targeted", False),
    anti("Temsirolimus", "targeted", False),
    anti("Vorinostat", "targeted", False),
    anti("Romidepsin", "targeted", False),
    anti("Panobinostat", "targeted", False),
    anti("Venetoclax", "targeted", False),
    anti("Ibrutinib", "targeted", False),
    anti("Acalabrutinib", "targeted", False),
    anti("Idelalisib", "targeted", False),
    anti("Ruxolitinib", "targeted", False),
    anti("Tamoxifen", "hormonal", False),
    anti("Bicalutamide", "hormonal", False),
    anti("Letrozole", "hormonal", False),
    anti("Anastrozole", "hormonal", False),
    anti("Exemestane", "hormonal", False),
    anti("Prednisone", "steroid", True),
    anti("Dexamethasone", "steroid", True),
    anti("Prednisolone", "steroid", True),
    anti("Methylprednisolone", "steroid", True),
    anti("Thiotepa", "alkylator", True),
    anti("Treosulfan", "alkylator", True),
    anti("Mitotane", "alkylator", True),
    anti("Altretamine", "alkylator", True),
    anti("Mechlorethamine", "alkylator", True),
    anti("Estramustine", "alkylator", True),
    anti("Uramustine", "alkylator", False),
    anti("Floxuridine", "antimetabolite", True),
    anti("Pralatrexate", "antimetabolite", True),
    anti("Pentostatin", "antimetabolite", True),
    anti("Trifluridine", "antimetabolite", True),
    anti("Belotecan", "topoisomerase_I", True),
    anti("Rubitecan", "topoisomerase_I", True),
    anti("Gimatecan", "topoisomerase_I", True),
    anti("Ixabepilone", "tubulin_stabilizer", True),
    anti("Arsenic trioxide", "differentiating", True),
    anti("Tretinoin", "differentiating", False),
    anti("Bexarotene", "retinoid", False),
    anti("Fulvestrant", "hormonal", False),
    anti("Toremifene", "hormonal", False),
    anti("Flutamide", "hormonal", False),
    anti("Nilutamide", "hormonal", False),
    anti("Enzalutamide", "hormonal", False),
    anti("Apalutamide", "hormonal", False),
    anti("Darolutamide", "hormonal", False),
    anti("Abiraterone", "hormonal", False),
    anti("Megestrol", "hormonal", False),
    anti("Medroxyprogesterone", "hormonal", False),
    anti("Diethylstilbestrol", "hormonal", False),
    anti("Sirolimus", "targeted", False),
    anti("Belinostat", "targeted", False),
    anti("Chidamide", "targeted", False),
    anti("Copanlisib", "targeted", False),
    anti("Duvelisib", "targeted", False),
    anti("Alpelisib", "targeted", False),
    anti("Zanubrutinib", "targeted", False),
    anti("Tirabrutinib", "targeted", False),
    anti("Fedratinib", "targeted", False),
    anti("Pacritinib", "targeted", False),
    anti("Midostaurin", "targeted", False),
    anti("Gilteritinib", "targeted", False),
    anti("Quizartinib", "targeted", False),
    anti("Enasidenib", "targeted", False),
    anti("Ivosidenib", "targeted", False),
    anti("Talazoparib", "targeted", False),
    anti("Sotorasib", "targeted", False),
    anti("Adagrasib", "targeted", False),
    anti("Afatinib", "targeted", False),
    anti("Dacomitinib", "targeted", False),
    anti("Lapatinib", "targeted", False),
    anti("Brigatinib", "targeted", False),
    anti("Lorlatinib", "targeted", False),
    anti("Encorafenib", "targeted", False),
    anti("Cobimetinib", "targeted", False),
    anti("Binimetinib", "targeted", False),
    anti("Lenvatinib", "targeted", False),
    anti("Axitinib", "targeted", False),
    anti("Regorafenib", "targeted", False),
]


def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text())
    # migrate any entries from the first screen's cache
    old = ROOT / "data/raw/drug_selection_smiles_cache.json"
    if old.exists():
        return json.loads(old.read_text())
    return {}


def save_cache(cache: dict) -> None:
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(cache, indent=2, ensure_ascii=False))


def lookup(name: str, cache: dict) -> dict | None:
    key = name.strip().lower()
    if key in cache:
        return cache[key]
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{urllib.parse.quote(name)}/property/IsomericSMILES,CanonicalSMILES,MolecularFormula,InChIKey/JSON"
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                payload = json.load(r)
            p = payload["PropertyTable"]["Properties"][0]
            smi = p.get("SMILES") or p.get("CanonicalSMILES")
            if not smi:
                raise ValueError("no SMILES")
            rec = {"pubchem_cid": p.get("CID"), "smiles": smi,
                   "formula": p.get("MolecularFormula"), "inchikey": p.get("InChIKey")}
            cache[key] = rec
            save_cache(cache)
            time.sleep(0.15)
            return rec
        except Exception as exc:  # noqa: BLE001
            if attempt == 2:
                return {"error": f"{type(exc).__name__}: {exc}"}
            time.sleep(1.2 * (attempt + 1))
    return None


def props(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"valid": False}
    return {
        "valid": True,
        "canonical_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
        "inchikey": Chem.MolToInchiKey(mol),
        "MW": Descriptors.MolWt(mol),
        "cLogP": Descriptors.MolLogP(mol),
        "TPSA": Descriptors.TPSA(mol),
        "HBD": Descriptors.NumHDonors(mol),
        "HBA": Descriptors.NumHAcceptors(mol),
        "RotBonds": Descriptors.NumRotatableBonds(mol),
        "Rings": Descriptors.RingCount(mol),
        "AromaticRings": Descriptors.NumAromaticRings(mol),
        "FracCsp3": Descriptors.FractionCSP3(mol),
        "QED": QED.qed(mol),
    }


def build_library() -> pd.DataFrame:
    cache = load_cache()
    rows = []
    for item in STING + ANTI:
        rec = lookup(item["name"], cache)
        row = {
            **item,
            "pubchem_cid": None,
            "smiles": None,
            "formula": None,
            "pubchem_inchikey": None,
            "valid": False,
            "error": "",
        }
        if rec and "error" not in rec:
            row.update({"pubchem_cid": rec.get("pubchem_cid"), "smiles": rec.get("smiles"),
                        "formula": rec.get("formula"), "pubchem_inchikey": rec.get("inchikey")})
            row.update(props(rec["smiles"]))
        else:
            row["valid"] = False
            row["error"] = (rec or {}).get("error", "not resolved")
        rows.append(row)

    lib = pd.DataFrame(rows)
    lib["drug_id"] = [
        f"{'AG' if k == 'STING agonist' else 'AC'}-{i:03d}"
        for i, k in zip(lib.groupby("kind").cumcount() + 1, lib["kind"])
    ]
    ordered = ["drug_id", "kind", "cls", "name", "note", "human_relevant", "systemic",
               "broad_spectrum", "smiles", "canonical_smiles", "formula", "pubchem_cid",
               "inchikey", "valid", "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds",
               "Rings", "AromaticRings", "FracCsp3", "QED", "error"]
    lib = lib[ordered]
    lib.to_csv(LIB, index=False)
    print(f"library: {len(lib)} rows; valid={int(lib['valid'].sum())}")
    bad = lib[lib["valid"] == False][["name", "error"]]
    if len(bad):
        print(bad.to_string(index=False))
    return lib


def run_chemprop(lib: pd.DataFrame) -> pd.DataFrame:
    valid = lib[lib["valid"] == True].copy()  # noqa: E712
    inp = ROOT / "data/processed/_drug_library_expanded_chemprop_input.csv"
    valid[["drug_id", "smiles"]].rename(columns={"smiles": "SMILES"}).to_csv(inp, index=False)
    model_paths = [str(MODEL_DIR / f"model_{i}/best.pt") for i in range(5)]
    cmd = [
        "/root/miniforge3/envs/ailinker/bin/chemprop", "predict",
        "-i", str(inp), "-o", str(PRED), "-s", "SMILES",
        "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble",
        "--accelerator", "cpu", "--devices", "1",
    ]
    print("running chemprop ensemble...", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)
    pred = pd.read_csv(PRED).rename(columns={"logS": "logS_pred", "logS_unc": "logS_pred_unc"})
    return pred


def add_solubility(lib: pd.DataFrame, pred: pd.DataFrame) -> pd.DataFrame:
    aq = pd.read_csv(ROOT / "data/processed/aqsoldb_clean.csv")
    aq = aq[["parent_inchikey", "logS"]].dropna()
    exp = (aq.groupby("parent_inchikey", as_index=False)["logS"].median()
             .rename(columns={"parent_inchikey": "inchikey", "logS": "logS_exp"}))
    df = lib.merge(exp, on="inchikey", how="left")
    df = df.merge(pred[["drug_id", "logS_pred", "logS_pred_unc"]], on="drug_id", how="left")

    # Merge the PubChem/ChEMBL supplement; logS_final already prefers AqSolDB.
    if SUPP.exists():
        # Merge by InChIKey, not drug_id: ids shift when the library is edited.
        supp = pd.read_csv(SUPP)[["inchikey", "logS_final", "final_source"]]
        supp = supp.dropna(subset=["inchikey"]).drop_duplicates("inchikey")
        df = df.merge(supp, on="inchikey", how="left")
    else:
        df["logS_final"] = np.nan
        df["final_source"] = np.nan

    # Priority: experimental (AqSolDB/PubChem/ChEMBL) > Chemprop prediction.
    df["logS"] = df["logS_final"].where(df["logS_final"].notna(), df["logS_pred"])
    df["solubility_source"] = "predicted"
    mask = df["logS_final"].notna()
    df.loc[mask, "solubility_source"] = df.loc[mask, "final_source"]
    df.to_csv(LIB, index=False)
    return df


def build_pairs(df: pd.DataFrame) -> pd.DataFrame:
    ag = df[(df["kind"] == "STING agonist") & df["logS"].notna()].copy()
    ac = df[(df["kind"] == "anticancer") & df["logS"].notna()].copy()
    rows = []
    for _, a in ag.iterrows():
        for _, b in ac.iterrows():
            rows.append({
                "agonist_id": a["drug_id"], "agonist": a["name"], "agonist_cls": a["cls"],
                "agonist_human": a["human_relevant"], "agonist_systemic": a["systemic"],
                "logS_agonist": a["logS"], "agonist_source": a["solubility_source"],
                "anticancer_id": b["drug_id"], "anticancer": b["name"],
                "anticancer_cls": b["cls"], "anticancer_broad": b["broad_spectrum"],
                "logS_anticancer": b["logS"], "anticancer_source": b["solubility_source"],
                "pair_min_logS": min(a["logS"], b["logS"]),
                "pair_mean_logS": float(np.mean([a["logS"], b["logS"]])),
                "pair_sum_logS": float(np.sum([a["logS"], b["logS"]])),
                "n_experimental": int(a["solubility_source"] != "predicted")
                                  + int(b["solubility_source"] != "predicted"),
            })
    pairs = pd.DataFrame(rows)
    pairs["pair_label_source"] = pairs["n_experimental"].map(
        {0: "both predicted", 1: "one experimental", 2: "both experimental"}
    )
    pairs = pairs.sort_values("pair_min_logS", ascending=False).reset_index(drop=True)
    pairs.to_csv(PAIRS, index=False)
    return pairs


def main() -> None:
    lib = build_library()
    pred = run_chemprop(lib)
    lib = add_solubility(lib, pred)
    pairs = build_pairs(lib)
    summary = {
        "date": "2026-12-09",
        "n_agonists_total": int((lib["kind"] == "STING agonist").sum()),
        "n_agonists_resolved": int(((lib["kind"] == "STING agonist") & lib["valid"] == True).sum()),  # noqa: E712
        "n_anticancer_total": int((lib["kind"] == "anticancer").sum()),
        "n_anticancer_resolved": int(((lib["kind"] == "anticancer") & lib["valid"] == True).sum()),  # noqa: E712
        "n_pairs": int(len(pairs)),
        "n_pairs_both_experimental": int((pairs["n_experimental"] == 2).sum()),
        "n_pairs_one_experimental": int((pairs["n_experimental"] == 1).sum()),
        "n_pairs_both_predicted": int((pairs["n_experimental"] == 0).sum()),
        "label": "pair_min_logS = min(individual logS)",
    }
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"wrote {PAIRS}")


if __name__ == "__main__":
    main()
