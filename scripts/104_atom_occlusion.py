#!/usr/bin/env python3
"""Atom occlusion sensitivity for the Chemprop solubility ensemble.

For each heavy atom of a molecule, delete that atom (keep the largest fragment),
re-predict logS with the 5-model Chemprop ensemble, and compute
    delta = logS(masked) - logS(original).
Positive delta: removing the atom makes the molecule more soluble (the atom is
unfavourable for predicted solubility). Negative delta: removing it makes the
molecule less soluble (the atom contributes to predicted solubility).

This is a local occlusion-sensitivity analysis, not SHAP.

Outputs:
  data/processed/atom_occlusion_input.csv
  results/predictions/atom_occlusion_predictions.csv
  results/metrics/atom_occlusion_sensitivity.csv
  reports/figures/ai_screening/occlusion_etoglucid.png
  reports/figures/ai_screening/occlusion_hydroxyurea.png
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import matplotlib as mpl
import pandas as pd
from PIL import Image
from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "data/processed/atom_occlusion_input.csv"
PRED = ROOT / "results/predictions/atom_occlusion_predictions.csv"
OUT = ROOT / "results/metrics/atom_occlusion_sensitivity.csv"
FIG = ROOT / "reports/figures/ai_screening"

MOLS = {
    "Etoglucid": "C(COCCOCC1CO1)OCCOCC1CO1",
    "Hydroxyurea": "C(=O)(N)NO",
}
MODEL_DIR = ROOT / "models/chemprop_solubility_ensemble"


def main() -> None:
    rows = []
    meta = []
    for name, smi in MOLS.items():
        m = Chem.MolFromSmiles(smi)
        rows.append({"ID": f"{name}__orig", "SMILES": Chem.MolToSmiles(m)})
        meta.append((name, -1))
        for i in range(m.GetNumAtoms()):
            if m.GetAtomWithIdx(i).GetAtomicNum() == 1:
                continue
            rw = Chem.RWMol(m)
            rw.RemoveAtom(i)
            try:
                mm = rw.GetMol()
                Chem.SanitizeMol(mm)
            except Exception:
                continue
            frags = Chem.GetMolFrags(mm, asMols=True, sanitizeFrags=True)
            if not frags:
                continue
            big = max(frags, key=lambda x: x.GetNumHeavyAtoms())
            if big.GetNumHeavyAtoms() < 2:
                continue
            rows.append({"ID": f"{name}__mask_{i}", "SMILES": Chem.MolToSmiles(big)})
            meta.append((name, i))
    pd.DataFrame(rows).to_csv(INP, index=False)
    print(f"molecules/variants: {len(rows)}", flush=True)

    model_paths = [str(MODEL_DIR / f"model_{i}/best.pt") for i in range(5)]
    cmd = [
        "/root/miniforge3/envs/ailinker/bin/chemprop", "predict",
        "-i", str(INP), "-o", str(PRED), "-s", "SMILES",
        "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble",
        "--accelerator", "gpu", "--devices", "1",
    ]
    subprocess.run(cmd, check=True, cwd=ROOT)
    pred = pd.read_csv(PRED)
    pred_map = dict(zip(pred["ID"], pred["logS"]))

    out_rows = []
    for name, smi in MOLS.items():
        orig = pred_map[f"{name}__orig"]
        m = Chem.MolFromSmiles(smi)
        for i in range(m.GetNumAtoms()):
            if m.GetAtomWithIdx(i).GetAtomicNum() == 1:
                continue
            key = f"{name}__mask_{i}"
            if key not in pred_map:
                continue
            out_rows.append({
                "molecule": name,
                "atom_idx": i,
                "symbol": m.GetAtomWithIdx(i).GetSymbol(),
                "logS_original": orig,
                "logS_masked": pred_map[key],
                "delta_logS": pred_map[key] - orig,
            })
    df = pd.DataFrame(out_rows)
    df.to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(df)} rows)")

    # draw 2D structures with atom colours
    cmap = mpl.colormaps["RdBu_r"]
    norm = mpl.colors.Normalize(vmin=-0.6, vmax=0.9)
    for name, smi in MOLS.items():
        m = Chem.MolFromSmiles(smi)
        sub = df[df["molecule"] == name]
        delta = {int(r.atom_idx): float(r.delta_logS) for r in sub.itertuples()}
        drawer = rdMolDraw2D.MolDraw2DCairo(760, 520)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 2
        opts.fixedBondLength = 48
        opts.minFontSize = 14
        opts.maxFontSize = 20
        opts.padding = 0.05
        opts.clearBackground = True
        opts.addStereoAnnotation = True
        hi = list(delta.keys())
        hicol = {i: tuple(cmap(norm(delta[i]))[:3]) for i in hi}
        drawer.DrawMolecule(
            m,
            highlightAtoms=hi,
            highlightAtomColors=hicol,
            highlightAtomRadii={i: 0.26 for i in hi},
        )
        drawer.FinishDrawing()
        out = FIG / f"occlusion_{name.lower()}.png"
        drawer.WriteDrawingText(str(out))
        # crop whitespace
        im = Image.open(out).convert("RGB")
        import numpy as np
        arr = np.asarray(im)
        mask = arr < 250
        ys, xs = np.where(mask.any(axis=2))
        if len(xs):
            pad = 24
            box = (max(0, xs.min() - pad), max(0, ys.min() - pad),
                   min(im.width, xs.max() + pad), min(im.height, ys.max() + pad))
            im.crop(box).save(out)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
