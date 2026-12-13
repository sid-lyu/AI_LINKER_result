#!/usr/bin/env python3
"""Solubility audit for the anticancer master table.

Three entries need correction before wet-lab selection:
  - Hydroxyurea: AqSolDB logS 1.119 is a ~+1 log outlier; literature
    ~100 mg/mL => logS ~0.119.
  - Vinorelbine: 0.108 comes from the tartrate salt string
    ">1000 mg/ml"; unreliable. Use the calibrated Chemprop prediction
    (-4.298) for the free base.
  - Thiotepa: AqSolDB 0.0018 M (190 mg/mL) is an outlier; literature
    reconstitution ~10 mg/mL => logS ~-1.28.

Adds logS_corrected / solubility_flag / solubility_note to the combined
ranked table and recomputes pair min/mean. Original values are preserved.

Outputs (in place):
  results/metrics/anticancer_combined_ranked.csv
  results/metrics/anticancer_combined_pairs.csv
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RANKED = ROOT / "results/metrics/anticancer_combined_ranked.csv"
PAIRS = ROOT / "results/metrics/anticancer_combined_pairs.csv"

CORRECTIONS = {
    "Hydroxyurea": (0.119, "corrected_outlier",
                    "AqSolDB 1.119 is ~+1 log outlier; literature ~100 mg/mL"),
    "Vinorelbine": (-4.298, "excluded_salt_unit_issue",
                    "0.108 from tartrate salt '>1000 mg/ml'; use calibrated Chemprop -4.298"),
    "Thiotepa": (-1.28, "corrected_literature",
                 "AqSolDB 0.0018 M (190 mg/mL) outlier; literature ~10 mg/mL"),
}


def main() -> None:
    df = pd.read_csv(RANKED)
    df["logS_corrected"] = df["logS"]
    df["solubility_flag"] = df.apply(
        lambda r: "predicted" if r["solubility_evidence"] == "predicted" else "experimental",
        axis=1,
    )
    df["solubility_note"] = ""
    for name, (val, flag, note) in CORRECTIONS.items():
        m = df["name"] == name
        df.loc[m, "logS_corrected"] = val
        df.loc[m, "solubility_flag"] = flag
        df.loc[m, "solubility_note"] = note

    df = df.sort_values(["logS_corrected", "MW"], ascending=[False, True]).reset_index(drop=True)
    df["rank_corrected"] = range(1, len(df) + 1)
    df.to_csv(RANKED, index=False)
    print(f"updated {RANKED}")
    print(df.head(15)[["rank_corrected", "source", "name", "logS_corrected",
                       "solubility_flag", "solubility_note"]].to_string(index=False))

    pairs = pd.read_csv(PAIRS)
    lookup = dict(zip(df["name"], df["logS_corrected"]))
    pairs["anticancer_logS_corrected"] = pairs["anticancer"].map(lookup)
    pairs["pair_min_logS_corrected"] = pairs[["agonist_logS", "anticancer_logS_corrected"]].min(axis=1)
    pairs["pair_mean_logS_corrected"] = (pairs["agonist_logS"] + pairs["anticancer_logS_corrected"]) / 2
    pairs.to_csv(PAIRS, index=False)
    print(f"updated {PAIRS}")


if __name__ == "__main__":
    main()
