#!/usr/bin/env python3
"""Turn Phase 2 public-evidence lookup into a wet-lab shortlist.

Reads:
  results/metrics/phase2_candidate_evidence.csv
  results/metrics/pubchem_phase2_refined_pairs.csv

Writes:
  results/metrics/phase2_candidate_evidence_scored.csv
  results/metrics/phase2_wetlab_shortlist.csv
  results/metrics/phase2_wetlab_shortlist_summary.json

Evidence tiers (per molecule):
  A (3): measured activity against human STING (agonist) / approved drug (anticancer)
  B (2): ChEMBL activity record or PubChem active assay
  C (1): drug-like + purchasable + no PAINS + similarity prior
  D (0): fragment/salt/PAINS/no vendor
A pair's tier is min(agonist tier, anticancer tier).
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EV = ROOT / "results/metrics/phase2_candidate_evidence.csv"
PAIRS = ROOT / "results/metrics/pubchem_phase2_refined_pairs.csv"
OUT_MOL = ROOT / "results/metrics/phase2_candidate_evidence_scored.csv"
OUT_PAIR = ROOT / "results/metrics/phase2_wetlab_shortlist.csv"
OUT_SUM = ROOT / "results/metrics/phase2_wetlab_shortlist_summary.json"


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def quality_ok(e: dict) -> bool:
    """Single molecule, no hard structural red flags, purchasable."""
    if int(num(e.get("rdkit_ok"))):  # parsed
        pass
    else:
        return False
    if int(num(e.get("fragment_like"))):
        return False
    if int(num(e.get("n_frags"), 1)) != 1:
        return False
    if int(num(e.get("has_metal"))):
        return False
    if int(num(e.get("pains"))):
        return False
    if int(num(e.get("vendor"))) != 1:
        return False
    mw = num(e.get("mw_rdkit") or e.get("mw_pubchem"))
    if mw and (mw < 250 or mw > 800):
        return False
    return True


def tier_agonist(e: dict, sim: float) -> tuple[int, str]:
    sting = int(num(e.get("chembl_sting_activities")))
    mp = num(e.get("chembl_max_phase"))
    acts = int(num(e.get("chembl_total_activities")))
    if sting > 0:
        return 3, "A: ChEMBL human-STING activity"
    if mp >= 1:
        return 2, "B: ChEMBL known drug (max_phase>=1)"
    if acts > 0:
        return 2, "B: ChEMBL activity record"
    if quality_ok(e) and sim >= 0.20:
        return 1, "C: drug-like + purchasable + similarity prior"
    return 0, "D: fragment/salt/PAINS/no vendor"


def tier_anticancer(e: dict, sim: float) -> tuple[int, str]:
    mp = num(e.get("chembl_max_phase"))
    acts = int(num(e.get("chembl_total_activities")))
    active = int(num(e.get("pubchem_active")))
    if mp >= 1:
        return 3, "A: ChEMBL approved/clinical drug (max_phase>=1)"
    if acts > 0 or active > 0:
        return 2, "B: ChEMBL or PubChem activity record"
    if quality_ok(e) and sim >= 0.30:
        return 1, "C: drug-like + purchasable + similarity prior"
    return 0, "D: fragment/salt/PAINS/no vendor"


def main():
    ev = {r["cid"]: r for r in csv.DictReader(EV.open())}
    pairs = list(csv.DictReader(PAIRS.open()))

    # score molecules
    mol_rows = []
    for cid, e in ev.items():
        sim = 0.0  # molecule-level tier needs pair sim; store base tier separately below
        mol_rows.append(dict(e))

    # score pairs
    scored = []
    for r in pairs:
        a = ev.get(str(r["agonist_CID"]), {})
        b = ev.get(str(r["anticancer_CID"]), {})
        a_sim = num(r["agonist_sim"])
        b_sim = num(r["anticancer_sim"])
        a_tier, a_why = tier_agonist(a, a_sim)
        b_tier, b_why = tier_anticancer(b, b_sim)
        pair_tier = min(a_tier, b_tier)
        hard_ok = quality_ok(a) and quality_ok(b)
        rec = {
            "pair_rank": int(num(r["pair_rank"])),
            "pair_tier": pair_tier,
            "hard_ok": int(hard_ok),
            "agonist_CID": r["agonist_CID"],
            "agonist_title": a.get("title", ""),
            "agonist_tier": a_tier,
            "agonist_evidence": a_why,
            "agonist_sim": a_sim,
            "agonist_logS": r["agonist_logS"],
            "agonist_QED": r["agonist_QED"],
            "agonist_vendor": a.get("vendor", ""),
            "agonist_fragment": a.get("fragment_like", ""),
            "agonist_pains": a.get("pains", ""),
            "agonist_chembl": a.get("chembl_id", ""),
            "agonist_chembl_sting": a.get("chembl_sting_activities", ""),
            "anticancer_CID": r["anticancer_CID"],
            "anticancer_title": b.get("title", ""),
            "anticancer_tier": b_tier,
            "anticancer_evidence": b_why,
            "anticancer_sim": b_sim,
            "anticancer_logS": r["anticancer_logS"],
            "anticancer_QED": r["anticancer_QED"],
            "anticancer_vendor": b.get("vendor", ""),
            "anticancer_fragment": b.get("fragment_like", ""),
            "anticancer_pains": b.get("pains", ""),
            "anticancer_chembl": b.get("chembl_id", ""),
            "anticancer_chembl_phase": b.get("chembl_max_phase", ""),
            "pair_min_logS": r["pair_min_logS"],
            "pair_sim": r["pair_sim"],
            "nearest_agonist": r["agonist_nearest"],
            "nearest_anticancer": r["anticancer_nearest"],
        }
        rec["rank_score"] = (
            rec["pair_tier"],
            1 if hard_ok else 0,
            min(a_sim, b_sim),
            num(r["pair_min_logS"]),
        )
        scored.append(rec)

    # strict shortlist: both sides pass hard quality + at least tier C on both
    strict = [r for r in scored if r["hard_ok"] and r["pair_tier"] >= 1]
    strict.sort(key=lambda r: (r["pair_tier"], min(r["agonist_sim"], r["anticancer_sim"]),
                               num(r["pair_min_logS"]), num(r["agonist_QED"]) + num(r["anticancer_QED"])),
                reverse=True)
    # relaxed: both sides hard quality only (tier may be D because of prior thresholds)
    relaxed = [r for r in scored if r["hard_ok"]]
    relaxed.sort(key=lambda r: (r["pair_tier"], min(r["agonist_sim"], r["anticancer_sim"]),
                                num(r["pair_min_logS"])), reverse=True)

    shortlist = strict[:20] if strict else relaxed[:20]

    # write molecule-level scored table
    with OUT_MOL.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(mol_rows[0].keys()) if mol_rows else ["cid"])
        w.writeheader()
        w.writerows(mol_rows)

    # write pair shortlist
    fields = list(scored[0].keys()) if scored else []
    with OUT_PAIR.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in shortlist:
            w.writerow({k: r[k] for k in fields})

    # summary
    def count(items, pred):
        return sum(1 for x in items if pred(x))

    summary = {
        "molecules": len(ev),
        "pairs": len(pairs),
        "agonist_tiers": {
            "A_sting_activity": count(scored, lambda r: r["agonist_tier"] == 3),
            "B_chembl_or_drug": count(scored, lambda r: r["agonist_tier"] == 2),
            "C_quality_similarity": count(scored, lambda r: r["agonist_tier"] == 1),
            "D_fail": count(scored, lambda r: r["agonist_tier"] == 0),
        },
        "anticancer_tiers": {
            "A_approved_or_phase": count(scored, lambda r: r["anticancer_tier"] == 3),
            "B_activity_record": count(scored, lambda r: r["anticancer_tier"] == 2),
            "C_quality_similarity": count(scored, lambda r: r["anticancer_tier"] == 1),
            "D_fail": count(scored, lambda r: r["anticancer_tier"] == 0),
        },
        "pairs_both_hard_ok": len(relaxed),
        "pairs_strict_tierC_or_better": len(strict),
        "shortlist_rows": len(shortlist),
        "molecule_flags": {
            "fragment_like": count(ev.values(), lambda e: int(num(e.get("fragment_like")))),
            "pains": count(ev.values(), lambda e: int(num(e.get("pains")))),
            "brenk": count(ev.values(), lambda e: int(num(e.get("brenk")))),
            "nih": count(ev.values(), lambda e: int(num(e.get("nih")))),
            "vendor": count(ev.values(), lambda e: int(num(e.get("vendor")))),
            "chembl_record": count(ev.values(), lambda e: bool(e.get("chembl_id"))),
            "chembl_sting": count(ev.values(), lambda e: int(num(e.get("chembl_sting_activities"))) > 0),
        },
    }
    OUT_SUM.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"wrote {OUT_MOL}, {OUT_PAIR}, {OUT_SUM}")


if __name__ == "__main__":
    main()
