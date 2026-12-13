#!/usr/bin/env python3
"""Generate publication-style figures for the AI screening section.

Outputs (PNG + PDF, 300 dpi) under reports/figures/ai_screening/:
  fig1_screening_funnel
  fig2_anticancer_ranking
  fig3_model_calibration
  fig4_data_audit
  fig5_selected_pairs
  fig6_fragment_failure
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/figures/ai_screening"
OUT.mkdir(parents=True, exist_ok=True)

# Okabe-Ito palette (colorblind-friendly)
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
RED = "#D55E00"
PURPLE = "#CC79A7"
GRAY = "#7F7F7F"
LIGHT = "#D9D9D9"

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 6.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "savefig.dpi": 300,
})


def save(fig, name: str) -> None:
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"wrote {OUT / name}.png/.pdf")


# ---------------------------------------------------------------- Figure 1
def fig1() -> None:
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.15, 1]},
        constrained_layout=True,
    )

    labels = [
        "ChEMBL cancer\nindications",
        "With SMILES",
        "Valid small\nmolecules",
        "ATC L01/L02",
        "New to the\nknown library",
    ]
    vals = [3307, 2034, 1873, 248, 115]
    colors = [BLUE, BLUE, BLUE, ORANGE, ORANGE]
    y = np.arange(len(vals))[::-1]
    axes[0].barh(y, vals, color=colors, height=0.62)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels)
    axes[0].set_xscale("log")
    axes[0].set_xlim(80, 6000)
    axes[0].set_xlabel("Molecules (log scale)")
    for yi, v in zip(y, vals):
        axes[0].text(v * 1.10, yi, f"{v:,}", va="center", fontsize=7)
    axes[0].set_title("A  ChEMBL expansion", loc="left", fontweight="bold")

    cats = ["Anticancer\ndrugs", "Vendor-\navailable", "Broad/\ncytotoxic"]
    known = np.array([156, 156, 69])
    new = np.array([115, 110, 105])
    y = np.arange(len(cats))[::-1]
    axes[1].barh(y, known, color=BLUE, height=0.55)
    axes[1].barh(y, new, left=known, color=ORANGE, height=0.55)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels(cats)
    for yi, k, n in zip(y, known, new):
        axes[1].text(k / 2, yi, f"{k}", ha="center", va="center",
                     color="white", fontsize=6.5)
        axes[1].text(k + n / 2, yi, f"{n}", ha="center", va="center",
                     color="black", fontsize=6.5)
        axes[1].text(k + n + 4, yi, f"{k + n}", va="center", fontsize=7)
    axes[1].set_xlim(0, 310)
    axes[1].set_xlabel("Number of anticancer drugs")
    axes[1].set_title("B  Final library", loc="left", fontweight="bold")

    save(fig, "fig1_screening_funnel")


# ---------------------------------------------------------------- Figure 2
def fig2() -> None:
    df = pd.read_csv(ROOT / "results/metrics/anticancer_combined_ranked.csv")
    selected = {"Hydroxyurea", "Treosulfan", "Cytarabine", "Streptozotocin"}

    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 3.5), gridspec_kw={"width_ratios": [1, 1.15]},
        constrained_layout=True,
    )

    for src, color, label in [
        ("known_156", BLUE, "Known"),
        ("chembl_new", ORANGE, "ChEMBL new"),
    ]:
        sub = df[df["source"] == src]
        axes[0].scatter(sub["rank_corrected"], sub["logS_corrected"], s=10,
                        color=color, alpha=0.65, edgecolors="none", label=label)
    sel = df[df["name"].isin(selected)]
    axes[0].scatter(sel["rank_corrected"], sel["logS_corrected"], s=55,
                    marker="*", color=GREEN, edgecolors="black", linewidths=0.4,
                    zorder=5, label="Selected")
    axes[0].set_xlabel("Rank (corrected solubility)")
    axes[0].set_ylabel("logS (corrected)")
    axes[0].legend(frameon=False, loc="lower left")
    axes[0].set_title("A  All 271 anticancer drugs", loc="left", fontweight="bold")

    top = df.nsmallest(20, "rank_corrected").copy()
    top = top.sort_values("rank_corrected")
    colors = []
    for r in top.itertuples():
        if r.name in selected:
            colors.append(GREEN)
        elif r.source == "known_156":
            colors.append(BLUE)
        else:
            colors.append(ORANGE)
    y = np.arange(len(top))
    axes[1].hlines(y, 0, top["logS_corrected"], color=colors, lw=1)
    axes[1].scatter(top["logS_corrected"], y, color=colors, s=16, zorder=3)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels(top["name"], fontsize=6.5)
    axes[1].invert_yaxis()
    axes[1].axvline(0, color=GRAY, lw=0.5, ls=":")
    axes[1].set_xlabel("logS (corrected)")
    axes[1].set_title("B  Top 20", loc="left", fontweight="bold")
    save(fig, "fig2_anticancer_ranking")


# ---------------------------------------------------------------- Figure 3
def fig3() -> None:
    lib = pd.read_csv(ROOT / "data/processed/drug_library_calibrated.csv")
    d = lib.dropna(subset=["logS_final", "logS_pred"]).copy()
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)

    axes[0].scatter(d["logS_pred"], d["logS_final"], s=12, color=BLUE,
                    alpha=0.7, edgecolors="none")
    lim = [-8, 3]
    axes[0].plot(lim, lim, color=GRAY, ls="--", lw=0.7)
    coef = np.polyfit(d["logS_pred"], d["logS_final"], 1)
    x = np.linspace(lim[0], lim[1], 100)
    axes[0].plot(x, np.polyval(coef, x), color=ORANGE, lw=1.2)
    axes[0].set_xlim(lim)
    axes[0].set_ylim(lim)
    axes[0].set_xlabel("Predicted logS (Chemprop)")
    axes[0].set_ylabel("Experimental logS")
    axes[0].text(0.04, 0.96,
                 f"n = {len(d)}\nRMSE = 1.22\nR² = 0.51",
                 transform=axes[0].transAxes, va="top", fontsize=7)
    axes[0].set_title("A  Prediction vs experiment", loc="left", fontweight="bold")

    res = d["logS_pred"] - d["logS_final"]
    axes[1].hist(res, bins=20, color=BLUE, alpha=0.85, edgecolor="white")
    axes[1].axvline(0, color=GRAY, lw=0.7)
    for v in (-1, 1):
        axes[1].axvline(v, color=RED, lw=0.6, ls=":")
    axes[1].set_xlabel("Residual (predicted − experimental)")
    axes[1].set_ylabel("Count")
    axes[1].text(0.04, 0.96,
                 f"mean = {res.mean():.2f}\nSD = {res.std():.2f}",
                 transform=axes[1].transAxes, va="top", fontsize=7)
    axes[1].set_title("B  Residual distribution", loc="left", fontweight="bold")
    save(fig, "fig3_model_calibration")


# ---------------------------------------------------------------- Figure 4
def fig4() -> None:
    drugs = ["Hydroxyurea", "Vinorelbine", "Thiotepa"]
    original = [1.119, 0.108, 0.0018]
    corrected = [0.119, -4.298, -1.28]
    predicted = [0.1847, -4.747, -0.2097]

    fig, ax = plt.subplots(figsize=(4.4, 2.4), constrained_layout=True)
    y = np.arange(len(drugs))
    for i, (o, c, p) in enumerate(zip(original, corrected, predicted)):
        ax.plot([o, c], [i, i], color=GRAY, lw=1, zorder=1)
        ax.scatter(o, i, s=42, color=RED, zorder=3,
                   label="Original" if i == 0 else None)
        ax.scatter(c, i, s=42, color=GREEN, zorder=3,
                   label="Corrected" if i == 0 else None)
        ax.scatter(p, i, s=28, marker="x", color=BLUE, zorder=3,
                   label="Chemprop" if i == 0 else None)
        ax.annotate(f"{o:.2f}", (o, i), xytext=(0, 7),
                    textcoords="offset points", ha="center", fontsize=6)
        ax.annotate(f"{c:.2f}", (c, i), xytext=(0, -11),
                    textcoords="offset points", ha="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels(drugs)
    ax.set_xlabel("logS")
    ax.set_xlim(-5.6, 1.8)
    ax.legend(frameon=False, loc="lower left")
    ax.set_title("Solubility data audit", loc="left", fontweight="bold")
    save(fig, "fig4_data_audit")


# ---------------------------------------------------------------- Figure 5
def fig5() -> None:
    pairs = [
        ("SR-717", "Hydroxyurea", -2.457, 0.119),
        ("SR-717", "Treosulfan", -2.457, -0.522),
        ("SR-717", "Cytarabine", -2.457, -0.745),
        ("SR-717", "Streptozotocin", -2.457, -0.899),
        ("diABZI", "Hydroxyurea", -3.297, 0.119),
    ]
    fig, ax = plt.subplots(figsize=(5.0, 2.9), constrained_layout=True)
    y = np.arange(len(pairs))[::-1]
    for yi, (ago, anti, la, lb) in zip(y, pairs):
        ax.plot([la, lb], [yi, yi], color=GRAY, lw=1, zorder=1)
        ax.scatter(la, yi, s=38, color=BLUE, zorder=3,
                   label="Agonist" if yi == y[0] else None)
        ax.scatter(lb, yi, s=38, color=ORANGE, zorder=3,
                   label="Anticancer" if yi == y[0] else None)
        mn = min(la, lb)
        ax.scatter(mn, yi, s=50, marker="D", color=GREEN, zorder=4,
                   label="Pair min" if yi == y[0] else None)
        ax.annotate(f"{mn:.2f}", (mn, yi), xytext=(0, -13),
                    textcoords="offset points", ha="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{a}\n+ {b}" for a, b, _, _ in pairs], fontsize=6.5)
    ax.set_xlabel("logS")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18),
              ncol=3, fontsize=6.5)
    ax.set_title("Selected pairs: component and limiting solubility",
                 loc="left", fontweight="bold")
    save(fig, "fig5_selected_pairs")


# ---------------------------------------------------------------- Figure 6
def fig6() -> None:
    ev = pd.read_csv(ROOT / "results/metrics/phase2_candidate_evidence.csv")
    for c in ("mw_rdkit", "heavy_atoms", "formal_charge", "n_frags", "pains"):
        ev[c] = pd.to_numeric(ev[c], errors="coerce")
    ev["pass"] = (
        (ev["mw_rdkit"] >= 250)
        & (ev["heavy_atoms"] >= 18)
        & (ev["formal_charge"] == 0)
        & (ev["n_frags"] == 1)
        & (ev["pains"] == 0)
    )

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    for side, color, label in [
        ("agonist", BLUE, "Agonist-like"),
        ("anticancer", ORANGE, "Anticancer-like"),
    ]:
        sub = ev[ev["side"] == side]
        ok = sub[sub["pass"]]
        bad = sub[~sub["pass"]]
        axes[0].scatter(bad["mw_rdkit"], bad["heavy_atoms"], color=color,
                        marker="x", s=16, alpha=0.6, label=f"{label} (fail)")
        axes[0].scatter(ok["mw_rdkit"], ok["heavy_atoms"], color=color,
                        marker="o", s=26, edgecolors="black", linewidths=0.3,
                        label=f"{label} (pass)")
    axes[0].axvline(250, color=GRAY, ls="--", lw=0.7)
    axes[0].axhline(18, color=GRAY, ls="--", lw=0.7)
    axes[0].set_xlabel("Molecular weight (Da)")
    axes[0].set_ylabel("Heavy atoms")
    axes[0].legend(frameon=False, loc="lower right", fontsize=6)
    axes[0].set_title("A  66 molecules from the 81 pairs", loc="left", fontweight="bold")

    cats = ["Agonist-like\n(n=17)", "Anticancer-like\n(n=49)", "Pairs\n(n=81)"]
    pass_n = [3, 2, 0]
    total = [17, 49, 81]
    frac = [p / t * 100 for p, t in zip(pass_n, total)]
    bars = axes[1].bar(range(3), frac, color=[BLUE, ORANGE, RED], width=0.6)
    for bar, p, t in zip(bars, pass_n, total):
        axes[1].text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 3,
                     f"{p}/{t}", ha="center", fontsize=7)
    axes[1].set_xticks(range(3))
    axes[1].set_xticklabels(cats)
    axes[1].set_ylabel("Passing non-fragment filter (%)")
    axes[1].set_ylim(0, 100)
    axes[1].set_title("B  Why no pair survived", loc="left", fontweight="bold")
    save(fig, "fig6_fragment_failure")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    fig6()
    print("all figures written")
