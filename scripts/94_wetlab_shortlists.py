#!/usr/bin/env python3
"""Build the wet-lab handoff shortlists.

Three tracks:
  A. Known-drug pairs: 3 human/systemic small-molecule STING agonists
     x 69 broad-spectrum approved anticancer drugs (Phase 1 library).
     Both components have literature efficacy; combination untested.
  B. Novel 10^8-derived pairs: purchasable agonist-like x purchasable
     anticancer-like molecules from the corrected Phase 2B pool.
     Hypothesis only; no public efficacy data.
  C. Hybrid: known STING agonist x purchasable novel anticancer-like
     molecule from Phase 2B.

Outputs:
  results/metrics/wetlab_trackA_known_pairs.csv
  results/metrics/wetlab_trackB_novel_pairs.csv
  results/metrics/wetlab_trackC_hybrid_pairs.csv
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
PHASE1 = ROOT / "data/processed/drug_pair_calibrated.csv"
POOL = ROOT / "results/metrics/phase2b_esol1m_druglike.csv"
VENDOR = ROOT / "results/metrics/phase2b_vendor_flags.csv"
OUT_A = ROOT / "results/metrics/wetlab_trackA_known_pairs.csv"
OUT_B = ROOT / "results/metrics/wetlab_trackB_novel_pairs.csv"
OUT_C = ROOT / "results/metrics/wetlab_trackC_hybrid_pairs.csv"


def scaffold(smi: str) -> str:
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return ""
    try:
        return MurckoScaffoldSmiles(mol=m)
    except Exception:
        return ""


def diversify(df: pd.DataFrame, agonist_col: str, nearest_col: str,
              scaf_col: str, max_per_agonist: int, max_per_nearest: int,
              max_per_scaf: int, n: int) -> pd.DataFrame:
    kept = []
    counts_a: dict[str, int] = {}
    counts_n: dict[str, int] = {}
    counts_s: dict[str, int] = {}
    for _, r in df.iterrows():
        a = str(r[agonist_col])
        nn = str(r[nearest_col])
        sc = str(r[scaf_col])
        if counts_a.get(a, 0) >= max_per_agonist:
            continue
        if counts_n.get(nn, 0) >= max_per_nearest:
            continue
        if sc and counts_s.get(sc, 0) >= max_per_scaf:
            continue
        kept.append(r)
        counts_a[a] = counts_a.get(a, 0) + 1
        counts_n[nn] = counts_n.get(nn, 0) + 1
        if sc:
            counts_s[sc] = counts_s.get(sc, 0) + 1
        if len(kept) >= n:
            break
    return pd.DataFrame(kept)


def track_a() -> pd.DataFrame:
    df = pd.read_csv(PHASE1)
    broad = df[
        (df["agonist_human"] == True)  # noqa: E712
        & (df["agonist_systemic"] == True)  # noqa: E712
        & (df["agonist_cls"] == "small_molecule")
        & (df["anticancer_broad"] == True)  # noqa: E712
    ].copy()
    broad = broad.sort_values(
        ["pair_min_logS", "pair_mean_logS"], ascending=False
    ).reset_index(drop=True)
    broad["track_a_rank"] = range(1, len(broad) + 1)
    broad.to_csv(OUT_A, index=False)
    print(f"Track A: {len(broad)} known-drug pairs -> {OUT_A}")
    return broad


def track_b() -> pd.DataFrame:
    pool = pd.read_csv(POOL)
    vf = pd.read_csv(VENDOR)
    vf = vf[vf["vendor"] == 1]
    ag = vf[vf["sim_agonist"] >= 0.20].copy()
    ac = vf[vf["sim_anticancer"] >= 0.30].copy()
    print(f"Track B inputs: {len(ag)} purchasable agonist-like, {len(ac)} purchasable anticancer-like")
    if ag.empty or ac.empty:
        pd.DataFrame().to_csv(OUT_B, index=False)
        return pd.DataFrame()

    rows = []
    for _, a in ag.iterrows():
        for _, c in ac.iterrows():
            rows.append({
                "agonist_CID": int(a["CID"]),
                "agonist_SMILES": a["SMILES"],
                "agonist_MW": a["MW"],
                "agonist_QED": a["QED"],
                "agonist_ESOL": a["ESOL"],
                "agonist_sim": a["sim_agonist"],
                "agonist_nearest": a["nearest_agonist"],
                "agonist_vendor": int(a["vendor"]),
                "anticancer_CID": int(c["CID"]),
                "anticancer_SMILES": c["SMILES"],
                "anticancer_MW": c["MW"],
                "anticancer_QED": c["QED"],
                "anticancer_ESOL": c["ESOL"],
                "anticancer_sim": c["sim_anticancer"],
                "anticancer_nearest": c["nearest_anticancer"],
                "anticancer_vendor": int(c["vendor"]),
            })
    pairs = pd.DataFrame(rows)
    pairs["pair_min_ESOL"] = pairs[["agonist_ESOL", "anticancer_ESOL"]].min(axis=1)
    pairs["pair_mean_ESOL"] = pairs[["agonist_ESOL", "anticancer_ESOL"]].mean(axis=1)
    pairs["pair_min_sim"] = pairs[["agonist_sim", "anticancer_sim"]].min(axis=1)
    pairs.sort_values(
        ["pair_min_ESOL", "pair_min_sim", "pair_mean_ESOL"], ascending=False,
        inplace=True,
    )
    pairs["anticancer_scaffold"] = pairs["anticancer_SMILES"].map(scaffold)
    pairs = diversify(
        pairs, "agonist_CID", "anticancer_nearest", "anticancer_scaffold",
        max_per_agonist=5, max_per_nearest=3, max_per_scaf=2, n=30,
    )
    pairs["track_b_rank"] = range(1, len(pairs) + 1)
    pairs.to_csv(OUT_B, index=False)
    print(f"Track B: {len(pairs)} novel pairs -> {OUT_B}")
    return pairs


def track_c() -> pd.DataFrame:
    vf = pd.read_csv(VENDOR)
    ac = vf[(vf["vendor"] == 1) & (vf["sim_anticancer"] >= 0.30)].copy()
    known = [
        ("SR-717", 139434658, "ODSAJRWPLSVEHJ-UHFFFAOYSA-M", -2.456929),
        ("diABZI", 131986624, "JGLMVXWAHNTPRF-CMDGGOBGSA-N", -3.296954),
        ("STING agonist-1", 5077622, "NAGKYJATVFXZKN-UHFFFAOYSA-N", -4.950306),
    ]
    rows = []
    for name, cid, ik, logs in known:
        for _, c in ac.iterrows():
            rows.append({
                "agonist": name,
                "agonist_CID": cid,
                "agonist_inchikey": ik,
                "agonist_logS_cal": logs,
                "anticancer_CID": int(c["CID"]),
                "anticancer_SMILES": c["SMILES"],
                "anticancer_MW": c["MW"],
                "anticancer_QED": c["QED"],
                "anticancer_ESOL": c["ESOL"],
                "anticancer_sim": c["sim_anticancer"],
                "anticancer_nearest": c["nearest_anticancer"],
                "anticancer_vendor": int(c["vendor"]),
            })
    pairs = pd.DataFrame(rows)
    pairs["pair_min_ESOL"] = pairs[["agonist_logS_cal", "anticancer_ESOL"]].min(axis=1)
    pairs.sort_values(["anticancer_ESOL", "anticancer_sim"], ascending=False, inplace=True)
    pairs["anticancer_scaffold"] = pairs["anticancer_SMILES"].map(scaffold)
    pairs = diversify(
        pairs, "agonist", "anticancer_nearest", "anticancer_scaffold",
        max_per_agonist=7, max_per_nearest=3, max_per_scaf=2, n=21,
    )
    pairs["track_c_rank"] = range(1, len(pairs) + 1)
    pairs.to_csv(OUT_C, index=False)
    print(f"Track C: {len(pairs)} hybrid pairs -> {OUT_C}")
    return pairs


def main() -> None:
    track_a()
    track_b()
    track_c()


if __name__ == "__main__":
    main()
