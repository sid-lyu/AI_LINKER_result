#!/usr/bin/env python3
"""Combine the 156 known anticancer drugs with the ChEMBL expansion.

Anticancer-first master table:
  - known_156: curated library, experimental/calibrated logS
  - chembl_new: ATC L01/L02 antineoplastic drugs not in the 156 library,
    Chemprop-calibrated logS
  - vendor flags for both
  - rank by own logS; pair with the 3 human/systemic STING agonists

Outputs:
  results/metrics/anticancer_combined_ranked.csv
  results/metrics/anticancer_combined_pairs.csv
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
KNOWN = ROOT / "results/metrics/anticancer_known_ranked.csv"
CHEMBL = ROOT / "results/metrics/chembl_anticancer_expanded_vendor.csv"
OUT = ROOT / "results/metrics/anticancer_combined_ranked.csv"
OUT_PAIRS = ROOT / "results/metrics/anticancer_combined_pairs.csv"
CACHE = ROOT / "data/raw/chembl_anticancer"
AGONISTS = ["SR-717", "diABZI", "STING agonist-1"]


def vendor_for_cid(cid) -> int:
    try:
        cid = int(float(cid))
    except (TypeError, ValueError):
        return 0
    p = CACHE / f"known_vendor_{cid}.json"
    if p.exists():
        return 1 if '"Boolean": [true]' in p.read_text() else 0
    h = urllib.parse.quote("Chemical Vendors")
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading={h}"
    for _ in range(2):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "AI_LINKER-research/1.0"})
            with urllib.request.urlopen(req, timeout=8) as r:
                d = json.load(r)
            p.write_text(json.dumps(d))
            return 1 if '"Boolean": [true]' in json.dumps(d) else 0
        except Exception:
            time.sleep(0.4)
    return 0


def main() -> None:
    known = pd.read_csv(KNOWN)
    cids = known["pubchem_cid"].tolist()
    print(f"checking vendor for {len(cids)} known drugs", flush=True)
    vendors = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(vendor_for_cid, c): c for c in cids}
        for i, f in enumerate(as_completed(futs), 1):
            vendors[futs[f]] = f.result()
            if i % 50 == 0:
                print(f"  {i}/{len(futs)}", flush=True)
    known["vendor"] = known["pubchem_cid"].map(lambda c: vendors.get(c, 0))

    k = pd.DataFrame({
        "source": "known_156",
        "name": known["name"],
        "cls": known["cls"],
        "broad_flag": known["broad_spectrum"].astype(int),
        "logS": known["logS_use"],
        "solubility_evidence": known["solubility_evidence"],
        "use_source": known["use_source"],
        "MW": known["MW"],
        "QED": known["QED"],
        "vendor": known["vendor"],
        "pubchem_cid": known["pubchem_cid"],
        "inchikey": known["inchikey"],
        "chembl_id": "",
        "max_phase": "",
        "n_cancer_indications": "",
        "atc": "",
    })

    ch = pd.read_csv(CHEMBL)
    ch = ch[(ch["is_antineoplastic"] == 1) & (ch["known_156"] == 0)].copy()
    c = pd.DataFrame({
        "source": "chembl_new",
        "name": ch["pref_name"].fillna("").astype(str).str.title(),
        "cls": ch["is_l01"].map({1: "L01 cytotoxic", 0: "L02 targeted/hormonal"}),
        "broad_flag": ch["is_l01"].astype(int),
        "logS": ch["logS_cal"],
        "solubility_evidence": "predicted",
        "use_source": "Chemprop ensemble (calibrated)",
        "MW": ch["MW"],
        "QED": "",
        "vendor": ch["vendor"].astype(int),
        "pubchem_cid": ch["pubchem_cid"],
        "inchikey": ch["inchikey"],
        "chembl_id": ch["chembl_id"],
        "max_phase": ch["max_phase"],
        "n_cancer_indications": ch["n_cancer_indications"],
        "atc": ch["atc"],
    })

    df = pd.concat([k, c], ignore_index=True)
    # de-duplicate by InChIKey, keeping the known_156 row
    df["inchikey"] = df["inchikey"].astype(str)
    df["_prio"] = (df["source"] == "known_156").astype(int)
    df = df.sort_values("_prio", ascending=False).drop_duplicates("inchikey", keep="first").drop(columns="_prio")
    df = df.sort_values(["logS", "MW"], ascending=[False, True]).reset_index(drop=True)
    df["rank"] = range(1, len(df) + 1)
    df.to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(df)} drugs; known={int((df['source']=='known_156').sum())}, "
          f"chembl_new={int((df['source']=='chembl_new').sum())})")

    rows = []
    for ago, loga in [("SR-717", -2.456929), ("diABZI", -3.296954), ("STING agonist-1", -4.950306)]:
        for _, d in df.iterrows():
            rows.append({
                "agonist": ago,
                "agonist_logS": loga,
                "anticancer": d["name"],
                "source": d["source"],
                "broad_flag": d["broad_flag"],
                "vendor": d["vendor"],
                "anticancer_logS": d["logS"],
                "solubility_evidence": d["solubility_evidence"],
                "pair_min_logS": min(loga, d["logS"]),
                "pair_mean_logS": (loga + d["logS"]) / 2,
                "chembl_id": d["chembl_id"],
                "pubchem_cid": d["pubchem_cid"],
            })
    pairs = pd.DataFrame(rows).sort_values(["agonist", "pair_mean_logS"], ascending=[True, False])
    pairs.to_csv(OUT_PAIRS, index=False)
    print(f"wrote {OUT_PAIRS} ({len(pairs)} pairs)")

    print("\nTop 25 combined:")
    print(df.head(25)[["rank", "source", "name", "cls", "broad_flag", "logS",
                       "solubility_evidence", "vendor", "max_phase"]].to_string(index=False))
    print("\nTop 15 broad (known broad flag + ChEMBL L01):")
    print(df[df["broad_flag"] == 1].head(15)[["rank", "source", "name", "cls", "logS",
                                              "solubility_evidence", "vendor", "max_phase"]].to_string(index=False))


if __name__ == "__main__":
    main()
