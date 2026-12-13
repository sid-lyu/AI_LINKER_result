#!/usr/bin/env python3
"""Check PubChem purchasability for the new ChEMBL antineoplastic drugs.

For each ChEMBL row not already in the 156 library:
  InChIKey -> PubChem CID -> Chemical Vendors boolean.

Output: results/metrics/chembl_anticancer_expanded_vendor.csv
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "results/metrics/chembl_anticancer_expanded.csv"
OUT = ROOT / "results/metrics/chembl_anticancer_expanded_vendor.csv"
CACHE = ROOT / "data/raw/chembl_anticancer"


def get(url: str, fn: str):
    p = CACHE / fn
    if p.exists():
        try:
            return json.loads(p.read_text())
        except json.JSONDecodeError:
            pass
    for _ in range(2):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "AI_LINKER-research/1.0"})
            with urllib.request.urlopen(req, timeout=10) as r:
                d = json.load(r)
            p.write_text(json.dumps(d))
            return d
        except Exception:
            time.sleep(0.5)
    return {}


def lookup(ik: str):
    if not ik:
        return "", 0
    d = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{urllib.parse.quote(ik)}/cids/JSON",
            f"cid_{ik}.json")
    cids = d.get("IdentifierList", {}).get("CID", []) if isinstance(d, dict) else []
    if not cids:
        return "", 0
    cid = cids[0]
    h = urllib.parse.quote("Chemical Vendors")
    v = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading={h}",
            f"vendor_{ik}.json")
    vendor = 1 if '"Boolean": [true]' in json.dumps(v) else 0
    return cid, vendor


def main() -> None:
    df = pd.read_csv(IN)
    new = df[df["known_156"] == 0].copy()
    print(f"new ChEMBL drugs to check: {len(new)}", flush=True)
    results = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(lookup, str(r.inchikey)): r.inchikey for r in new.itertuples(index=False)}
        for i, f in enumerate(as_completed(futs), 1):
            ik = futs[f]
            results[ik] = f.result()
            if i % 25 == 0:
                print(f"  {i}/{len(futs)}", flush=True)
    df["pubchem_cid"] = df["inchikey"].map(lambda x: results.get(str(x), ("", 0))[0])
    df["vendor"] = df["inchikey"].map(lambda x: results.get(str(x), ("", 0))[1])
    df.to_csv(OUT, index=False)
    print(f"wrote {OUT}")
    sub = df[(df["known_156"] == 0) & (df["is_antineoplastic"] == 1)]
    print(f"new antineoplastic: {len(sub)}, purchasable: {int(sub['vendor'].sum())}")
    print(sub.groupby(["is_l01", "vendor"]).size().to_string())


if __name__ == "__main__":
    main()
