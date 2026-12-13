#!/usr/bin/env python3
"""Anticancer-first screen: the 156 known anticancer drugs.

The previous Phase 2 screen ranked pairs by pair_min_logS, which is almost
always the agonist's solubility; the anticancer drug barely affected the rank.
This script makes the anticancer drug the primary object:

  1. rank the 156 known anticancer drugs by their own aqueous solubility;
  2. keep broad_spectrum / human_relevant / systemic / class flags;
  3. pair each with the 3 human, systemic small-molecule STING agonists
     (SR-717, diABZI, STING agonist-1), reporting pair min and mean.

Outputs:
  results/metrics/anticancer_known_ranked.csv
  results/metrics/anticancer_known_pairs.csv
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / "data/processed/drug_library_calibrated.csv"
OUT_DRUGS = ROOT / "results/metrics/anticancer_known_ranked.csv"
OUT_PAIRS = ROOT / "results/metrics/anticancer_known_pairs.csv"

AGONISTS = ["SR-717", "diABZI", "STING agonist-1"]


def main() -> None:
    lib = pd.read_csv(LIB)
    anti = lib[(lib["kind"] == "anticancer") & (lib["valid"] == True)].copy()  # noqa: E712
    ago = lib[
        (lib["kind"] == "STING agonist")
        & (lib["valid"] == True)  # noqa: E712
        & (lib["human_relevant"] == True)  # noqa: E712
        & (lib["systemic"] == True)  # noqa: E712
        & (lib["cls"] == "small_molecule")
    ].copy()

    anti["solubility_evidence"] = anti["use_source"].map(
        lambda s: "predicted" if str(s) == "calibrated prediction" else "experimental"
    )
    anti = anti.sort_values(["logS_use", "MW"], ascending=[False, True]).reset_index(drop=True)
    anti["anticancer_rank"] = range(1, len(anti) + 1)

    keep = [
        "anticancer_rank", "name", "drug_id", "cls", "broad_spectrum",
        "human_relevant", "systemic", "MW", "QED", "logS_use",
        "solubility_evidence", "use_source", "pubchem_cid", "inchikey", "note",
    ]
    anti[keep].to_csv(OUT_DRUGS, index=False)
    print(f"wrote {OUT_DRUGS} ({len(anti)} drugs)")

    # long-format pairs with the 3 human/systemic agonists
    rows = []
    for _, a in ago.iterrows():
        for _, d in anti.iterrows():
            rows.append({
                "agonist": a["name"],
                "agonist_logS": a["logS_use"],
                "agonist_source": a["use_source"],
                "anticancer": d["name"],
                "anticancer_cls": d["cls"],
                "anticancer_broad": bool(d["broad_spectrum"]),
                "anticancer_systemic": bool(d["systemic"]),
                "anticancer_logS": d["logS_use"],
                "anticancer_source": d["use_source"],
                "pair_min_logS": min(a["logS_use"], d["logS_use"]),
                "pair_mean_logS": (a["logS_use"] + d["logS_use"]) / 2,
            })
    pairs = pd.DataFrame(rows)
    pairs = pairs.sort_values(["agonist", "pair_mean_logS"], ascending=[True, False])
    pairs.to_csv(OUT_PAIRS, index=False)
    print(f"wrote {OUT_PAIRS} ({len(pairs)} pairs)")

    # summary: top 10 overall + top 10 broad
    print("\nTop 10 anticancer by own logS:")
    print(anti[["anticancer_rank", "name", "cls", "broad_spectrum", "logS_use",
                "solubility_evidence", "use_source"]].head(10).to_string(index=False))
    print("\nTop 10 broad-spectrum:")
    print(anti[anti["broad_spectrum"] == True][  # noqa: E712
        ["anticancer_rank", "name", "cls", "logS_use", "solubility_evidence", "use_source"]
    ].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
