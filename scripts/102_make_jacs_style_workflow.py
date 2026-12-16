#!/usr/bin/env python3
"""Model-centric JACS-style workflow figure (v3).

Top row: three pastel cards centred on the model
  1. data & library
  2. model training + 5-model Chemprop ensemble
  3. validation / interpretability / selection

Below:
  b  parity plot on AqSolDB scaffold-disjoint test (n=950)
  c  model comparison (RMSE vs baselines)
  d  5-member ensemble RMSE + uncertainty-binned error
  e  atom occlusion sensitivity (local interpretability)
  f  calibration (n=114) + raw-to-calibrated metric comparison
  g  five selected pairs (radial map + details)
  h  planned wet-lab validation

Outputs (PNG + PDF, 300 dpi):
  reports/figures/ai_screening/fig_ai_screening_workflow.{png,pdf}
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle, RegularPolygon
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/figures/ai_screening"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
RED = "#D55E00"
PURPLE = "#CC79A7"
GRAY = "#7F7F7F"
TEAL = "#00A6A6"
PINK_FILL, PINK_EDGE = "#FDECEF", "#C0504D"
PURPLE_FILL, PURPLE_EDGE = "#EEE6F7", "#674EA7"
CYAN_FILL, CYAN_EDGE = "#DFF3F3", "#1F7A7A"

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.0,
    "axes.titlesize": 8.0,
    "axes.labelsize": 6.8,
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 6.0,
    "legend.fontsize": 5.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "savefig.dpi": 300,
})


def panel_label(ax, letter: str, x: float = -0.08, y: float = 1.07) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="left")


def card(ax, x, y, w, h, fill, edge, title):
    ax.add_patch(FancyBboxPatch(
        (x + 0.35, y - 0.35), w, h,
        boxstyle="round,pad=0.25,rounding_size=1.2",
        fc="#000000", ec="none", alpha=0.07, zorder=1,
    ))
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.25,rounding_size=1.2",
        fc=fill, ec=edge, lw=1.4, ls="--", zorder=2,
    ))
    ax.text(x + w / 2, y + h + 1.6, title, ha="center", va="center",
            fontsize=8.0, fontweight="bold", color=edge, zorder=5)


# ------------------------------------------------------------------ panel a
def panel_a(ax) -> None:
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 32)
    ax.axis("off")
    panel_label(ax, "a", x=0.002, y=1.01)

    # ----- card 1: data & library
    card(ax, 0.8, 1.0, 25.8, 27.6, PINK_FILL, PINK_EDGE, "Data & library")
    cx, cy, cw, ch = 3.2, 22.0, 2.8, 2.4
    ax.add_patch(Ellipse((cx + cw / 2, cy + ch), cw, 0.8, fc="#F4B6B6", ec=PINK_EDGE, lw=0.7, zorder=3))
    ax.add_patch(Rectangle((cx, cy), cw, ch, fc="#F4B6B6", ec=PINK_EDGE, lw=0.7, zorder=2))
    ax.add_patch(Ellipse((cx + cw / 2, cy), cw, 0.8, fc="#F4B6B6", ec=PINK_EDGE, lw=0.7, zorder=3))
    ax.text(6.6, 24.0, "156 curated\nanticancer drugs", fontsize=5.9, va="center", zorder=5)
    ax.text(6.8, 19.2, "+ ChEMBL cancer\n  indications 3,307", fontsize=5.9, va="center", zorder=5)
    ax.annotate("", xy=(13.5, 16.6), xytext=(13.5, 18.0),
                arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8))
    ax.add_patch(FancyBboxPatch((2.2, 10.4), 23.2, 5.8,
                                boxstyle="round,pad=0.2,rounding_size=0.6",
                                fc="white", ec=PINK_EDGE, lw=0.7, zorder=3))
    ax.text(13.8, 13.3, "SMILES 2,034 → valid 1,873\n→ ATC L01/L02 248 → 115 new",
            ha="center", va="center", fontsize=5.6, zorder=5)
    ax.annotate("", xy=(13.5, 9.0), xytext=(13.5, 10.3),
                arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8))
    ax.add_patch(FancyBboxPatch((2.2, 3.0), 23.2, 5.0,
                                boxstyle="round,pad=0.2,rounding_size=0.6",
                                fc="#F9D6D8", ec=PINK_EDGE, lw=0.8, zorder=3))
    ax.text(13.8, 5.5, "271 anticancer drugs\n+ 3 STING agonists", ha="center",
            va="center", fontsize=6.3, fontweight="bold", zorder=5)

    # ----- card 2: model training & 5-model ensemble
    card(ax, 28.4, 1.0, 34.0, 27.6, PURPLE_FILL, PURPLE_EDGE, "Model training & 5-model ensemble")
    ax.text(45.4, 26.0, "AqSolDB / merged solubility data", ha="center", fontsize=5.9, zorder=5)
    ax.text(45.4, 24.6, "train 8,095 · valid 935 · test 950", ha="center", fontsize=5.6,
            color=GRAY, zorder=5)
    # small D-MPNN network icon
    nn_layers = [(36.0, [21.6, 23.0]), (39.5, [21.0, 22.4, 23.8]), (43.0, [21.6, 23.0])]
    for i in range(len(nn_layers) - 1):
        x0, ys0 = nn_layers[i]
        x1, ys1 = nn_layers[i + 1]
        for y0 in ys0:
            for y1 in ys1:
                ax.plot([x0, x1], [y0, y1], color="#C9B8E8", lw=0.5, zorder=4)
    for x0, ys in nn_layers:
        for yy in ys:
            ax.add_patch(Circle((x0, yy), 0.34, fc="#C9B8E8", ec=PURPLE_EDGE, lw=0.5, zorder=5))
    ax.text(55.2, 22.3, "Chemprop D-MPNN\n5 independent models", ha="center", va="center",
            fontsize=5.9, zorder=5)
    for k in range(5):
        ax.add_patch(Circle((34.5 + k * 4.2, 18.6), 0.85, fc="#D9CCF0", ec=PURPLE_EDGE,
                            lw=0.5, zorder=4))
        ax.text(34.5 + k * 4.2, 18.6, f"M{k+1}", ha="center", va="center", fontsize=4.6, zorder=5)
    ax.annotate("", xy=(45.4, 15.8), xytext=(45.4, 17.5),
                arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8))
    ax.add_patch(FancyBboxPatch((30.4, 9.8), 30.0, 5.6,
                                boxstyle="round,pad=0.2,rounding_size=0.6",
                                fc="white", ec=PURPLE_EDGE, lw=0.7, zorder=3))
    ax.text(45.4, 12.6, "logS_ens = mean(M1..M5) ± SD\nlogS_cal = -0.4795 + 0.8044 × logS_ens",
            ha="center", va="center", fontsize=5.5, zorder=5)
    ax.text(45.4, 7.4, "test RMSE 1.006 · R² 0.811 · Spearman 0.903",
            ha="center", va="center", fontsize=5.8, zorder=5)
    ax.add_patch(FancyBboxPatch((30.4, 2.8), 30.0, 3.2,
                                boxstyle="round,pad=0.2,rounding_size=0.6",
                                fc="#D9CCF0", ec=PURPLE_EDGE, lw=0.8, zorder=3))
    ax.text(45.4, 4.4, "ranking only, not formulation", ha="center", va="center",
            fontsize=5.8, style="italic", zorder=5)

    # ----- card 3: validation, interpretability & selection
    card(ax, 64.2, 1.0, 34.8, 27.6, CYAN_FILL, CYAN_EDGE, "Validation, interpretability & selection")
    lines = [
        "✓ Test n=950: RMSE 1.006 · R² 0.811 · Spearman 0.903",
        "✓ vs baselines: XGBoost 1.090 · ESOL 2.002",
        "✓ Uncertainty: σ↑ → RMSE 0.80 → 1.36",
        "✓ Atom occlusion: O atoms contribute to solubility",
        "✓ Audit: 3 flagged drugs corrected",
    ]
    for i, t in enumerate(lines):
        ax.text(65.8, 24.2 - i * 3.1, t, fontsize=5.5, va="center", zorder=5)
    ax.add_patch(FancyBboxPatch((65.6, 3.0), 31.8, 5.0,
                                boxstyle="round,pad=0.2,rounding_size=0.6",
                                fc="#BFE8E8", ec=CYAN_EDGE, lw=0.8, zorder=3))
    ax.text(81.5, 5.5, "271 drugs × 3 agonists\n= 813 pairs → 5 selected", ha="center",
            va="center", fontsize=6.2, fontweight="bold", zorder=5)

    for x0, x1 in [(26.9, 28.3), (62.6, 64.1)]:
        ax.add_patch(FancyArrowPatch((x0, 14.8), (x1, 14.8),
                                     arrowstyle="simple", mutation_scale=15,
                                     color="#B7B7B7", lw=0, zorder=6))


# ------------------------------------------------------------------ panel b
def panel_b(ax) -> None:
    panel_label(ax, "b", x=-0.16, y=1.09)
    d = pd.read_csv(ROOT / "results/predictions/chemprop_ensemble_test_individual.csv")
    y_true = d["logS"].astype(float)
    pred = d[["logS_model_0", "logS_model_1", "logS_model_2",
              "logS_model_3", "logS_model_4"]].astype(float).mean(axis=1)
    rmse = float(np.sqrt(((pred - y_true) ** 2).mean()))
    mae = float((pred - y_true).abs().mean())
    r2 = float(1 - ((pred - y_true) ** 2).sum() / ((y_true - y_true.mean()) ** 2).sum())
    spearman = float(pd.Series(pred).corr(pd.Series(y_true), method="spearman"))

    hb = ax.hexbin(y_true, pred, gridsize=42, cmap="Blues", mincnt=1, bins="log", linewidths=0)
    lim = [-10.5, 2.0]
    ax.plot(lim, lim, color=GRAY, ls="--", lw=0.7)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("Experimental logS", fontsize=6.4)
    ax.set_ylabel("Predicted logS (5-model ensemble)", fontsize=6.4)
    ax.text(0.04, 0.96, f"n = {len(d)}\nRMSE = {rmse:.3f}\nMAE = {mae:.3f}\nR² = {r2:.3f}\nSpearman = {spearman:.3f}",
            transform=ax.transAxes, va="top", fontsize=5.6)
    ax.set_title("Model validation: AqSolDB test (scaffold-disjoint)", loc="left",
                 fontsize=7.2, fontweight="bold")


# ------------------------------------------------------------------ panel c
def panel_c(ax) -> None:
    panel_label(ax, "c", x=-0.20, y=1.09)
    models = [
        ("Consensus\n(Chemprop+XGB+ESOL)", 0.975, 0.823, 0.914),
        ("Chemprop ensemble\n(5 D-MPNN)", 1.006, 0.811, 0.903),
        ("XGBoost\n(30 descriptors)", 1.090, 0.778, 0.893),
        ("RandomForest\n(30 descriptors)", 1.160, 0.749, 0.879),
        ("ChemBERTa-2", 1.335, 0.668, 0.831),
        ("ESOL\n(Delaney)", 2.002, 0.252, 0.777),
        ("Mean baseline", 2.315, 0.000, None),
    ]
    names = [m[0] for m in models]
    rmse = [m[1] for m in models]
    y = np.arange(len(models))[::-1]
    colors = [GREEN, BLUE] + [GRAY] * (len(models) - 2)
    bars = ax.barh(y, rmse, color=colors, height=0.62)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=5.6)
    ax.set_xlim(0, 2.65)
    ax.set_xlabel("RMSE (logS)", fontsize=6.4)
    for yi, v, m in zip(y, rmse, models):
        ax.text(v + 0.04, yi, f"{v:.3f}", va="center", fontsize=5.4)
        if m[2] is not None and m[0].startswith(("Consensus", "Chemprop")):
            ax.text(v + 0.30, yi - 0.20, f"R² {m[2]:.2f} · ρ {m[3]:.2f}",
                    va="center", fontsize=4.8, color=GRAY)
    ax.set_title("Model comparison (lower RMSE is better)", loc="left",
                 fontsize=7.2, fontweight="bold")


# ------------------------------------------------------------------ panel d
def panel_d(fig, spec) -> None:
    sub = spec.subgridspec(2, 1, height_ratios=[1.0, 1.05], hspace=0.75)
    ax1 = fig.add_subplot(sub[0])
    ax2 = fig.add_subplot(sub[1])
    panel_label(ax1, "d", x=-0.24, y=1.12)

    mem = pd.read_csv(ROOT / "results/metrics/chemprop_ensemble_member_metrics.csv")
    ens = pd.read_csv(ROOT / "results/metrics/chemprop_ensemble_metrics.csv")
    ens_test = float(ens[ens["split"] == "test"]["rmse"].iloc[0])
    x = np.arange(len(mem))
    colors = [PURPLE if v > ens_test else TEAL for v in mem["rmse"]]
    ax1.bar(x, mem["rmse"], color=colors, width=0.62)
    ax1.axhline(ens_test, color=GREEN, lw=1.0, ls="--")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"M{i+1}" for i in range(len(mem))], fontsize=5.6)
    ax1.set_ylim(0.95, 1.08)
    ax1.set_ylabel("RMSE", fontsize=5.8)
    for xi, v in zip(x, mem["rmse"]):
        ax1.text(xi, v + 0.004, f"{v:.3f}", ha="center", fontsize=4.9)
    ax1.set_title(f"5-member ensemble (ensemble RMSE {ens_test:.3f})", loc="left",
                  fontsize=6.6, fontweight="bold")

    bins = pd.read_csv(ROOT / "results/metrics/ensemble_uncertainty_bins.csv")
    x2 = np.arange(len(bins))
    cols = plt.cm.YlOrRd(np.linspace(0.25, 0.85, len(bins)))
    ax2.bar(x2, bins["rmse"], color=cols, width=0.62)
    ax2.set_xticks(x2)
    ax2.set_xticklabels([f"Q{i+1}\nσ={s:.2f}" for i, s in enumerate(bins["pred_std_mean"])],
                        fontsize=5.2)
    ax2.set_ylabel("RMSE", fontsize=5.8)
    ax2.set_ylim(0, 1.55)
    for xi, v in zip(x2, bins["rmse"]):
        ax2.text(xi, v + 0.04, f"{v:.2f}", ha="center", fontsize=5.0)
    ax2.set_title("Uncertainty bins: higher σ → higher error", loc="left",
                  fontsize=6.6, fontweight="bold")


# ------------------------------------------------------------------ panel e
def panel_e(fig, spec) -> None:
    sub = spec.subgridspec(2, 1, height_ratios=[1.0, 0.08], hspace=0.38)
    top = sub[0].subgridspec(1, 2, wspace=0.05)
    ax1 = fig.add_subplot(top[0])
    ax2 = fig.add_subplot(top[1])
    cax = fig.add_subplot(sub[1])
    panel_label(ax1, "e", x=-0.06, y=1.10)

    for ax, name, title, note in [
        (ax1, "etoglucid", "Etoglucid (ChEMBL new)",
         "O atoms Δ −0.49 to −0.11 (blue: contribute to solubility)\n"
         "C atoms Δ +0.19 to +0.37 (red: removal makes it more soluble)"),
        (ax2, "hydroxyurea", "Hydroxyurea (known drug)",
         "Heavy atoms Δ +0.65 to +0.92 (red); only terminal O = −0.07"),
    ]:
        img = Image.open(OUT / f"occlusion_{name}.png")
        ax.imshow(img)
        ax.axis("off")
        ax.set_title(title, loc="left", fontsize=6.8, fontweight="bold")
        ax.text(0.0, -0.08, note, transform=ax.transAxes, va="top", ha="left",
                fontsize=4.9, color=GRAY, zorder=10)

    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(vmin=-0.6, vmax=0.9), cmap="RdBu_r")
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("Atom occlusion sensitivity (not SHAP): ΔlogS = logS(atom deleted) − logS(original)   blue: atom contributes to solubility · red: removal raises solubility",
                 fontsize=4.8)
    cb.ax.tick_params(labelsize=5.0)


# ------------------------------------------------------------------ panel f
def panel_f(fig, spec) -> None:
    sub = spec.subgridspec(2, 1, height_ratios=[1.0, 1.05], hspace=0.95)
    ax1 = fig.add_subplot(sub[0])
    ax2 = fig.add_subplot(sub[1])
    panel_label(ax1, "f", x=-0.24, y=1.12)

    lib = pd.read_csv(ROOT / "data/processed/drug_library_calibrated.csv")
    d = lib.dropna(subset=["logS_final", "logS_pred"]).copy()
    ax1.scatter(d["logS_pred"], d["logS_final"], s=7, color=BLUE, alpha=0.65, edgecolors="none")
    lim = [-8, 3]
    ax1.plot(lim, lim, color=GRAY, ls="--", lw=0.6)
    coef = np.polyfit(d["logS_pred"], d["logS_final"], 1)
    x = np.linspace(lim[0], lim[1], 100)
    ax1.plot(x, np.polyval(coef, x), color=ORANGE, lw=1.0)
    ax1.set_xlim(lim)
    ax1.set_ylim(lim)
    ax1.set_xlabel("Predicted logS", fontsize=5.8)
    ax1.set_ylabel("Experimental logS", fontsize=5.8)
    ax1.text(0.04, 0.96, f"n = {len(d)}\nRMSE = 1.22\nR² = 0.51",
             transform=ax1.transAxes, va="top", fontsize=5.2)
    ax1.set_title("Calibration (n=114)", loc="left", fontsize=6.6, fontweight="bold")

    metrics = ["RMSE ↓", "MAE ↓", "R² ↑", "Spearman ↑", "|Bias| ↓"]
    raw = [1.2226, 0.8140, 0.5148, 0.7412, 0.2258]
    cal = [1.1780, 0.8175, 0.5495, 0.7340, 0.0004]
    lower = [True, True, False, False, True]
    raw_s, cal_s = [], []
    for r, c, lb in zip(raw, cal, lower):
        if lb:
            best = min(r, c); raw_s.append(best / r); cal_s.append(best / c)
        else:
            best = max(r, c); raw_s.append(r / best); cal_s.append(c / best)
    y = np.arange(len(metrics))[::-1]
    for yi, rs, cs, r, c, name in zip(y, raw_s, cal_s, raw, cal, metrics):
        ax2.plot([rs, cs], [yi, yi], color=GRAY, lw=0.8, zorder=1)
        ax2.scatter(rs, yi, s=20, color=GRAY, zorder=3)
        ax2.scatter(cs, yi, s=20, color=GREEN, zorder=3)
        ax2.text(1.10, yi, f"{r:.2f}→{c:.2f}", va="center", fontsize=4.5, color=GRAY)
    ax2.set_yticks(y)
    ax2.set_yticklabels(metrics, fontsize=5.2)
    ax2.set_xlim(0, 1.62)
    ax2.set_xlabel("Relative skill (1 = best)", fontsize=5.8)
    ax2.set_title("Raw (gray) → calibrated (green)", loc="left", fontsize=6.4, fontweight="bold")


# ------------------------------------------------------------------ panel g
def panel_g(fig, spec) -> None:
    sub = spec.subgridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.05)
    ax = fig.add_subplot(sub[0])
    axt = fig.add_subplot(sub[1])
    panel_label(ax, "g", x=-0.04, y=1.10)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-2.1, 2.1)
    ax.set_ylim(-2.1, 2.1)

    pairs = [
        ("P1", "SR-717\n+ Hydroxyurea", "mean -1.17", BLUE),
        ("P2", "SR-717\n+ Treosulfan", "mean -1.49", ORANGE),
        ("P3", "SR-717\n+ Cytarabine", "mean -1.60", GREEN),
        ("P4", "SR-717\n+ Streptozotocin", "mean -1.68", PURPLE),
        ("P5", "diABZI\n+ Hydroxyurea", "mean -1.59", TEAL),
    ]
    angles = np.deg2rad([90, 162, 234, 306, 18])
    rad = 1.05
    ax.add_patch(RegularPolygon((0, 0), 6, radius=0.34, orientation=0.0,
                                fc="#1F7A7A", ec="#0B5E5E", lw=1.0, zorder=4))
    ax.text(0, 0, "5\npairs", ha="center", va="center", color="white",
            fontsize=6.6, fontweight="bold", zorder=5)
    for i, (tag, name, mean_txt, color) in enumerate(pairs):
        a = angles[i]
        nx, ny = rad * np.cos(a), rad * np.sin(a)
        ax.plot([0, nx], [0, ny], color="#B7B7B7", lw=0.9, zorder=1)
        ax.add_patch(RegularPolygon((nx, ny), 6, radius=0.23, orientation=np.pi / 6,
                                    fc=color, ec="white", lw=1.0, alpha=0.90, zorder=4))
        ax.text(nx, ny, tag, ha="center", va="center", color="white",
                fontsize=6.2, fontweight="bold", zorder=5)
        lx, ly = nx * 1.45, ny * 1.45
        ha = "left" if nx > 0.15 else ("right" if nx < -0.15 else "center")
        va = "bottom" if ny > 0.25 else ("top" if ny < -0.25 else "center")
        if va == "top":
            ax.text(lx, ly + 0.12, name, ha=ha, va=va, fontsize=5.4, fontweight="bold", zorder=5)
            ax.text(lx, ly - 0.28, mean_txt, ha=ha, va=va, fontsize=5.0, color=GRAY, zorder=5)
        else:
            ax.text(lx, ly + 0.08, name, ha=ha, va=va, fontsize=5.4, fontweight="bold", zorder=5)
            ax.text(lx, ly - 0.17, mean_txt, ha=ha, va=va, fontsize=5.0, color=GRAY, zorder=5)
    ax.set_title("Five selected pairs: radial map", loc="center", fontsize=7.2,
                 fontweight="bold", pad=5)

    axt.axis("off")
    axt.set_xlim(0, 1)
    axt.set_ylim(0, 1)
    axt.set_title("Pair details", loc="left", fontsize=7.2, fontweight="bold")
    cards = [
        ("P1", "SR-717 + Hydroxyurea", "RNR inhibition", "mean -1.17 · 1.23 + 100 mg/mL", BLUE),
        ("P2", "SR-717 + Treosulfan", "Alkylator", "mean -1.49 · 1.23 + 83.7 mg/mL", ORANGE),
        ("P3", "SR-717 + Cytarabine", "Nucleoside analog", "mean -1.60 · 1.23 + 43.8 mg/mL", GREEN),
        ("P4", "SR-717 + Streptozotocin", "Nitrosourea", "mean -1.68 · 1.23 + 33.5 mg/mL", PURPLE),
        ("P5", "diABZI + Hydroxyurea", "RNR inhibition", "mean -1.59 · 0.43 + 100 mg/mL", TEAL),
    ]
    for i, (tag, name, mech, detail, color) in enumerate(cards):
        y0 = 0.85 - i * 0.175
        axt.add_patch(FancyBboxPatch((0.02, y0), 0.96, 0.145,
                                     boxstyle="round,pad=0.012,rounding_size=0.03",
                                     fc=mpl.colors.to_rgba(color, 0.12), ec=color, lw=0.7))
        axt.scatter([0.10], [y0 + 0.0725], marker="h", s=95, color=color,
                    edgecolors="white", linewidths=0.5, zorder=3)
        axt.text(0.10, y0 + 0.0725, tag, ha="center", va="center", color="white",
                 fontsize=5.2, fontweight="bold", zorder=4)
        axt.text(0.17, y0 + 0.103, name, fontsize=5.7, fontweight="bold", va="center")
        axt.text(0.17, y0 + 0.062, mech, fontsize=5.0, color=GRAY, va="center")
        axt.text(0.17, y0 + 0.025, detail, fontsize=4.5, color=GRAY, va="center")


# ------------------------------------------------------------------ panel h
def panel_h(ax) -> None:
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    panel_label(ax, "h", x=-0.06, y=1.06)
    ax.text(5.0, 9.45, "Wet-lab validation (planned)", ha="center", va="center",
            fontsize=7.2, fontweight="bold", color=RED)
    ax.text(5.0, 8.95, "No experimental data yet", ha="center", va="center",
            fontsize=5.4, color=RED, style="italic")

    ox, oy, cell, gap = 0.75, 3.55, 0.72, 0.10
    ax.text(ox + 2.5 * (cell + gap), 7.60, "5 × 5 checkerboard",
            ha="center", fontsize=5.4, fontweight="bold")
    for r in range(5):
        for c in range(5):
            val = (r + c) / 8.0
            col = mpl.cm.YlOrRd(0.15 + 0.7 * val)
            ax.add_patch(FancyBboxPatch(
                (ox + c * (cell + gap), oy + r * (cell + gap)), cell, cell,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                fc=col, ec="white", lw=0.4))
    ax.text(ox + 2.5 * (cell + gap), oy - 0.35, "Anticancer dose →",
            ha="center", fontsize=5.2)
    ax.text(ox - 0.35, oy + 2.5 * (cell + gap), "Agonist dose →",
            rotation=90, ha="center", va="center", fontsize=5.2)

    assays = [
        ("STING reporter", "IFN-β · p-IRF3 · CXCL10", "#D6EAF8"),
        ("Tumour killing", "CTG IC50 · Annexin V · γH2AX", "#D5F5E3"),
        ("Synergy", "Chou-Talalay CI", "#E8DAEF"),
    ]
    for i, (title, sub, fc) in enumerate(assays):
        yy = 7.0 - i * 1.85
        ax.add_patch(FancyBboxPatch((5.2, yy - 0.72), 4.4, 1.32,
                                    boxstyle="round,pad=0.12,rounding_size=0.22",
                                    fc=fc, ec=GRAY, lw=0.5))
        ax.text(5.45, yy + 0.20, title, ha="left", va="center", fontsize=5.7,
                fontweight="bold")
        ax.text(5.45, yy - 0.28, sub, ha="left", va="center", fontsize=4.7)
    ax.text(5.0, 0.55, "n = 3 biological replicates · 24/48/72 h · H-151 / STING KO controls",
            ha="center", fontsize=4.8, color=GRAY)


def main() -> None:
    fig = plt.figure(figsize=(12.0, 12.4))
    gs = fig.add_gridspec(4, 3, height_ratios=[1.35, 1.18, 1.15, 1.15],
                          hspace=0.42, wspace=0.34)
    ax_a = fig.add_subplot(gs[0, :])
    panel_a(ax_a)
    panel_b(fig.add_subplot(gs[1, 0]))
    panel_c(fig.add_subplot(gs[1, 1]))
    panel_d(fig, gs[1, 2])
    panel_e(fig, gs[2, :2])
    panel_f(fig, gs[2, 2])
    panel_g(fig, gs[3, :2])
    panel_h(fig.add_subplot(gs[3, 2]))

    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_ai_screening_workflow.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("wrote", OUT / "fig_ai_screening_workflow.png/.pdf")


if __name__ == "__main__":
    main()
