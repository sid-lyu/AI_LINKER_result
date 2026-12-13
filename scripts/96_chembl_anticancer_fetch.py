#!/usr/bin/env python3
"""Fetch ChEMBL anticancer-indication molecules for the expansion set.

Sources:
  drug_indication where mesh_heading contains "Neoplasm"
  drug_indication where efo_term contains "cancer"

Aggregates per molecule: distinct cancer indications, max clinical phase.
Fetches molecule details in batches (SMILES, pref_name, max_phase, ATC).

Output: data/processed/chembl_anticancer_candidates_raw.csv
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/chembl_anticancer"
OUT = ROOT / "data/processed/chembl_anticancer_candidates_raw.csv"
BASE = "https://www.ebi.ac.uk/chembl/api/data"


def fetch(url: str, cache_name: str, timeout: int = 20):
    p = CACHE / cache_name
    if p.exists():
        try:
            return json.loads(p.read_text())
        except json.JSONDecodeError:
            pass
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "AI_LINKER-research/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = json.load(r)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(data))
            return data
        except Exception as e:
            if attempt == 2:
                print("fetch failed:", url, e, flush=True)
                return {}
            time.sleep(1 + attempt)


def paged(endpoint: str, params: dict, cache_prefix: str):
    offset = 0
    while True:
        q = dict(params, limit=1000, offset=offset)
        url = f"{BASE}/{endpoint}.json?{urllib.parse.urlencode(q)}"
        data = fetch(url, f"{cache_prefix}_{offset}.json")
        items = data.get(endpoint, []) or data.get(endpoint + "s", [])
        print(f"  {endpoint} offset={offset} n={len(items)}", flush=True)
        if not items:
            break
        yield from items
        if len(items) < 1000:
            break
        offset += 1000


def main() -> None:
    agg: dict[str, dict] = defaultdict(lambda: {"terms": set(), "max_phase": 0.0, "refs": 0})
    for endpoint, params, prefix in [
        ("drug_indication", {"mesh_heading__contains": "Neoplasm"}, "mesh"),
        ("drug_indication", {"efo_term__contains": "cancer"}, "efo"),
    ]:
        for rec in paged(endpoint, params, prefix):
            mid = rec.get("molecule_chembl_id")
            if not mid:
                continue
            a = agg[mid]
            term = rec.get("mesh_heading") or rec.get("efo_term") or ""
            if term:
                a["terms"].add(term)
            try:
                a["max_phase"] = max(a["max_phase"], float(rec.get("max_phase_for_ind") or 0))
            except (TypeError, ValueError):
                pass
            a["refs"] += 1
    print(f"unique molecules from indications: {len(agg)}", flush=True)

    # keep clinical-phase molecules only (>=1), preserving all for flags
    ids = sorted(agg.keys())
    rows = []
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        url = f"{BASE}/molecule.json?molecule_chembl_id__in={','.join(chunk)}&limit=50"
        data = fetch(url, f"molecules_{i}.json")
        for m in data.get("molecules", []):
            mid = m.get("molecule_chembl_id")
            a = agg.get(mid, {})
            struct = m.get("molecule_structures") or {}
            smi = struct.get("canonical_smiles") or ""
            rows.append({
                "chembl_id": mid,
                "pref_name": m.get("pref_name") or "",
                "max_phase": m.get("max_phase") or "",
                "first_approval": m.get("first_approval") or "",
                "molecule_type": m.get("molecule_type") or "",
                "atc": ";".join(m.get("atc_classifications") or []),
                "smiles": smi,
                "cancer_indications": a.get("terms", set()),
                "n_cancer_indications": len(a.get("terms", set())),
                "max_phase_for_ind": a.get("max_phase", 0),
                "indication_refs": a.get("refs", 0),
            })
        print(f"  molecules {i + len(chunk)}/{len(ids)}", flush=True)
        time.sleep(0.2)

    df = pd.DataFrame(rows)
    df["cancer_indications"] = df["cancer_indications"].map(lambda s: "; ".join(sorted(s)))
    df.to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(df)} rows)")
    print(f"with SMILES: {int((df['smiles'].str.len() > 0).sum())}")
    print(f"phase_for_ind >= 1: {int((pd.to_numeric(df['max_phase_for_ind'], errors='coerce').fillna(0) >= 1).sum())}")
    print(f"phase_for_ind >= 3: {int((pd.to_numeric(df['max_phase_for_ind'], errors='coerce').fillna(0) >= 3).sum())}")


if __name__ == "__main__":
    main()
