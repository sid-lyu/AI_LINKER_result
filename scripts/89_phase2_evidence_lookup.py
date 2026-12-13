#!/usr/bin/env python3
"""Public-evidence lookup for Phase 2 candidate molecules.

For each unique PubChem CID in pubchem_phase2_refined_pairs.csv:
  - PubChem properties (title, InChIKey, MW, XLogP, TPSA, charge, ...)
  - PubChem Chemical Vendors boolean (purchasable at some vendor)
  - PubChem BioAssay summary (assay count / active count)
  - ChEMBL exact InChIKey lookup; if hit, max_phase + activity counts,
    including activity against human STING (CHEMBL4523377)
  - RDKit PAINS / Brenk / NIH filters, fragment-like and salt/fragment flags

Caches raw JSON under data/raw/activity_lookup/.

Output: results/metrics/phase2_candidate_evidence.csv
"""
from __future__ import annotations

import csv
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

ROOT = Path(__file__).resolve().parents[1]
PAIRS = ROOT / "results/metrics/pubchem_phase2_refined_pairs.csv"
CACHE = ROOT / "data/raw/activity_lookup"
OUT = ROOT / "results/metrics/phase2_candidate_evidence.csv"

STING_TARGET = "CHEMBL4523377"  # Stimulator of interferon genes protein, Homo sapiens
UA = {"User-Agent": "AI_LINKER-research/1.0 (academic use)"}


def fetch(url: str, cache_name: str | None = None, timeout: int = 8, retries: int = 2):
    if cache_name:
        p = CACHE / cache_name
        if p.exists():
            try:
                return json.loads(p.read_text())
            except json.JSONDecodeError:
                pass
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = json.load(r)
            if cache_name:
                p = CACHE / cache_name
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(json.dumps(data))
            return data
        except urllib.error.HTTPError as e:
            if e.code == 404:
                data = {"__error__": "404"}
                if cache_name:
                    p = CACHE / cache_name
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_text(json.dumps(data))
                return data
            last = f"HTTP {e.code}"
            time.sleep(1 + attempt)
        except Exception as e:  # timeout, connection reset, etc.
            last = str(e)
            time.sleep(1 + attempt)
    return {"__error__": f"failed: {last}"}


def is_404(d) -> bool:
    return isinstance(d, dict) and d.get("__error__") == "404"


# ---------- PubChem batch properties ----------
def pubchem_properties(cids: list[int]) -> dict[int, dict]:
    props = [
        "Title", "InChIKey", "MolecularFormula", "MolecularWeight", "XLogP",
        "TPSA", "HBondDonorCount", "HBondAcceptorCount", "RotatableBondCount",
        "Charge",
    ]
    out: dict[int, dict] = {}
    for i in range(0, len(cids), 20):
        chunk = cids[i:i + 20]
        cid_str = ",".join(map(str, chunk))
        url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid_str}"
            f"/property/{','.join(props)}/JSON"
        )
        d = fetch(url, cache_name=f"props_{chunk[0]}_{chunk[-1]}.json")
        if is_404(d) or "__error__" in d:
            continue
        for p in d.get("PropertyTable", {}).get("Properties", []):
            out[int(p["CID"])] = p
        time.sleep(0.2)
    return out


# ---------- PubChem vendor boolean ----------
def pubchem_vendor(cid: int) -> int:
    """1 if a Chemical Vendors section with Boolean true exists, else 0."""
    heading = urllib.parse.quote("Chemical Vendors")
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON"
        f"?heading={heading}"
    )
    d = fetch(url, cache_name=f"vendor_{cid}.json")
    if is_404(d) or "__error__" in d:
        return 0
    s = json.dumps(d)
    return 1 if '"Boolean": [true]' in s or '"Boolean": [ true ]' in s else 0


# ---------- PubChem BioAssay summary ----------
def pubchem_assays(cid: int) -> tuple[int, int]:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON"
    d = fetch(url, cache_name=f"assays_{cid}.json")
    if is_404(d) or "__error__" in d:
        return 0, 0
    rows = d.get("Table", {}).get("Row", [])
    cols = d.get("Table", {}).get("Columns", {}).get("Column", [])
    if not isinstance(cols, list):
        cols = []

    def cell(row_cells, name):
        try:
            return row_cells[cols.index(name)]
        except (ValueError, IndexError):
            return ""

    active = 0
    for r in rows:
        cells = r.get("Cell", [])
        if cell(cells, "Activity Outcome").lower() in {"active", "active*"}:
            active += 1
    return len(rows), active


# ---------- ChEMBL ----------
def chembl_lookup(inchikey: str) -> dict:
    out = {
        "chembl_id": "", "chembl_pref_name": "", "chembl_max_phase": "",
        "chembl_first_approval": "", "chembl_total_activities": 0,
        "chembl_sting_activities": 0, "chembl_parent_hits": 0,
    }
    if not inchikey:
        return out
    q = urllib.parse.quote(inchikey)
    url = (
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
        f"?molecule_structures__standard_inchi_key__exact={q}&limit=2"
    )
    d = fetch(url, cache_name=f"chembl_ik_{inchikey}.json")
    time.sleep(0.2)
    total = 0
    if not is_404(d) and "__error__" not in d:
        total = d.get("page_meta", {}).get("total_count", 0) or 0
    if total:
        m = d["molecules"][0]
        mid = m["molecule_chembl_id"]
        out["chembl_id"] = mid
        out["chembl_max_phase"] = m.get("max_phase") if m.get("max_phase") is not None else ""
        out["chembl_first_approval"] = m.get("first_approval") if m.get("first_approval") is not None else ""
        out["chembl_pref_name"] = m.get("pref_name") or ""
        md = fetch(f"https://www.ebi.ac.uk/chembl/api/data/molecule/{mid}.json",
                   cache_name=f"chembl_mol_{mid}.json")
        if not is_404(md) and "__error__" not in md:
            out["chembl_pref_name"] = md.get("pref_name") or out["chembl_pref_name"]
            out["chembl_max_phase"] = md.get("max_phase") if md.get("max_phase") is not None else out["chembl_max_phase"]
            out["chembl_first_approval"] = md.get("first_approval") if md.get("first_approval") is not None else out["chembl_first_approval"]
        time.sleep(0.2)
        a = fetch(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json"
            f"?molecule_chembl_id={mid}&limit=1",
            cache_name=f"chembl_act_total_{mid}.json",
        )
        if not is_404(a) and "__error__" not in a:
            out["chembl_total_activities"] = a.get("page_meta", {}).get("total_count", 0) or 0
        time.sleep(0.2)
        s = fetch(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json"
            f"?molecule_chembl_id={mid}&target_chembl_id={STING_TARGET}&limit=1",
            cache_name=f"chembl_act_sting_{mid}.json",
        )
        if not is_404(s) and "__error__" not in s:
            out["chembl_sting_activities"] = s.get("page_meta", {}).get("total_count", 0) or 0
    else:
        # fallback: connectivity-block prefix (parent / salt form)
        if len(inchikey) >= 14:
            prefix = urllib.parse.quote(inchikey[:14])
            p = fetch(
                "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
                f"?molecule_structures__standard_inchi_key__startswith={prefix}&limit=1",
                cache_name=f"chembl_prefix_{inchikey[:14]}.json",
            )
            if not is_404(p) and "__error__" not in p:
                out["chembl_parent_hits"] = p.get("page_meta", {}).get("total_count", 0) or 0
    return out


# ---------- RDKit filters ----------
def _catalog(kind) -> FilterCatalog:
    params = FilterCatalogParams()
    params.AddCatalog(kind)
    return FilterCatalog(params)


CATALOGS = {
    "pains": _catalog(FilterCatalogParams.FilterCatalogs.PAINS),
    "brenk": _catalog(FilterCatalogParams.FilterCatalogs.BRENK),
    "nih": _catalog(FilterCatalogParams.FilterCatalogs.NIH),
}


def rdkit_flags(smiles: str) -> dict:
    out = {
        "rdkit_ok": 0, "mw_rdkit": "", "heavy_atoms": "", "formal_charge": "",
        "n_frags": "", "pains": 0, "brenk": 0, "nih": 0,
        "fragment_like": 0, "ro3_fragment": 0, "has_metal": 0,
    }
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return out
    out["rdkit_ok"] = 1
    out["mw_rdkit"] = round(Descriptors.MolWt(mol), 2)
    out["heavy_atoms"] = mol.GetNumHeavyAtoms()
    out["formal_charge"] = Chem.GetFormalCharge(mol)
    frags = Chem.GetMolFrags(mol, asMols=False)
    out["n_frags"] = len(frags)
    for name, cat in CATALOGS.items():
        out[name] = 1 if cat.GetFirstMatch(mol) is not None else 0
    out["fragment_like"] = 1 if (Descriptors.MolWt(mol) < 250 or mol.GetNumHeavyAtoms() < 18) else 0
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    clogp = Descriptors.MolLogP(mol)
    out["ro3_fragment"] = 1 if (Descriptors.MolWt(mol) <= 300 and hbd <= 3 and hba <= 3 and rotb <= 3 and clogp <= 3) else 0
    metals = {"Li", "Na", "K", "Mg", "Ca", "Fe", "Cu", "Zn", "Pt", "Pd", "Ru", "Rh", "Ir", "Os", "Ag", "Au", "Hg", "Pb", "As", "Sb", "Bi", "Al", "Si", "B"}
    out["has_metal"] = 1 if any(a.GetSymbol() in metals for a in mol.GetAtoms()) else 0
    return out


def main():
    rows = list(csv.DictReader(PAIRS.open()))
    info: dict[str, dict] = {}
    for r in rows:
        for side, cid_key, smi_key in (
            ("agonist", "agonist_CID", "agonist_SMILES"),
            ("anticancer", "anticancer_CID", "anticancer_SMILES"),
        ):
            cid = int(r[cid_key])
            info.setdefault(str(cid), {"cid": cid, "side": side, "smiles": r[smi_key]})

    cids = [v["cid"] for v in info.values()]
    print(f"unique CIDs: {len(cids)}")

    props = pubchem_properties(cids)
    print(f"PubChem properties fetched: {len(props)}")

    out_rows = []
    for i, (cid_str, rec) in enumerate(sorted(info.items(), key=lambda x: int(x[0])), 1):
        cid = rec["cid"]
        p = props.get(cid, {})
        inchikey = p.get("InChIKey", "")
        print(f"[{i}/{len(info)}] CID {cid} {p.get('Title','?')[:40]}")
        vendor = pubchem_vendor(cid)
        n_assays, n_active = pubchem_assays(cid)
        chembl = chembl_lookup(inchikey)
        rd = rdkit_flags(rec["smiles"])
        out_rows.append({
            "cid": cid,
            "side": rec["side"],
            "title": p.get("Title", ""),
            "inchikey": inchikey,
            "formula": p.get("MolecularFormula", ""),
            "mw_pubchem": p.get("MolecularWeight", ""),
            "xlogp": p.get("XLogP", ""),
            "tpsa": p.get("TPSA", ""),
            "hbd": p.get("HBondDonorCount", ""),
            "hba": p.get("HBondAcceptorCount", ""),
            "rotb": p.get("RotatableBondCount", ""),
            "charge_pubchem": p.get("Charge", ""),
            "vendor": vendor,
            "pubchem_assays": n_assays,
            "pubchem_active": n_active,
            **chembl,
            **rd,
        })

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"wrote {OUT} ({len(out_rows)} rows)")


if __name__ == "__main__":
    main()
