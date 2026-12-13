#!/usr/bin/env python3
"""Check purchasability for the corrected Phase 2B candidates.

Queries PubChem "Chemical Vendors" boolean for:
  - top agonist-like molecules (sim_agonist >= 0.20)
  - top anticancer-like molecules (sim_anticancer >= 0.30)

Output: results/metrics/phase2b_vendor_flags.csv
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
POOL = ROOT / "results/metrics/phase2b_esol1m_druglike.csv"
OUT = ROOT / "results/metrics/phase2b_vendor_flags.csv"
CACHE = ROOT / "data/raw/activity_lookup"


def vendor(cid: int) -> tuple[int, int]:
    p = CACHE / f"p2b_vendor_{cid}.json"
    if p.exists():
        try:
            s = p.read_text()
            return cid, 1 if '"Boolean": [true]' in s else 0
        except Exception:
            pass
    heading = urllib.parse.quote("Chemical Vendors")
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON"
        f"?heading={heading}"
    )
    for _ in range(2):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "AI_LINKER-research/1.0"})
            with urllib.request.urlopen(req, timeout=8) as r:
                data = json.load(r)
            p.write_text(json.dumps(data))
            s = json.dumps(data)
            return cid, 1 if '"Boolean": [true]' in s else 0
        except Exception:
            time.sleep(0.5)
    return cid, 0


def main() -> None:
    df = pd.read_csv(POOL)
    ag = (
        df[df["sim_agonist"] >= 0.20]
        .sort_values(["sim_agonist", "ESOL"], ascending=False)
        .drop_duplicates("inchikey")
        .head(120)
    )
    ac = (
        df[df["sim_anticancer"] >= 0.30]
        .sort_values(["sim_anticancer", "ESOL"], ascending=False)
        .drop_duplicates("inchikey")
        .head(300)
    )
    target = pd.concat([ag, ac]).drop_duplicates("CID")
    print(f"querying vendors for {len(target)} CIDs", flush=True)

    flags = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(vendor, int(c)): c for c in target["CID"]}
        for i, f in enumerate(as_completed(futs), 1):
            cid, v = f.result()
            flags[cid] = v
            if i % 50 == 0:
                print(f"  {i}/{len(target)}", flush=True)

    target = target.copy()
    target["vendor"] = target["CID"].map(flags).fillna(0).astype(int)
    target.to_csv(OUT, index=False)
    print(f"wrote {OUT}")
    print(f"vendor=1: {int(target['vendor'].sum())}/{len(target)}")
    for label, sub in (("agonist-like", target[target["sim_agonist"] >= 0.20]),
                       ("anticancer-like", target[target["sim_anticancer"] >= 0.30])):
        v = sub[sub["vendor"] == 1]
        print(f"{label}: {len(v)}/{len(sub)} purchasable, top sim={v['sim_agonist'].max() if label=='agonist-like' else v['sim_anticancer'].max():.3f}")


if __name__ == "__main__":
    main()
