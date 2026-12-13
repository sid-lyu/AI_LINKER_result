#!/usr/bin/env python3
"""Calibrate Chemprop logS predictions against public experimental values.

Why: after supplementing PubChem/ChEMBL, some drugs have experimental logS and
some only have Chemprop predictions.  Mixing the two scales biases rankings.
This script learns the prediction bias on drugs where both exist, then applies
the correction to prediction-only drugs.

Models compared (leave-one-out CV):
  - raw Chemprop prediction (no calibration)
  - linear calibration: logS_exp ~ a + b * logS_pred
  - XGBoost calibration: logS_exp ~ logS_pred + RDKit descriptors

Outputs:
  data/processed/drug_library_calibrated.csv
  results/metrics/solubility_calibration_cv.csv
  reports/SOLUBILITY_CALIBRATION.md

Run:
  /root/miniforge3/envs/ailinker/bin/python scripts/81_calibrate_solubility.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from xgboost import XGBRegressor

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / "data/processed/drug_library_expanded.csv"
OUT = ROOT / "data/processed/drug_library_calibrated.csv"
CV = ROOT / "results/metrics/solubility_calibration_cv.csv"
REPORT = ROOT / "reports/SOLUBILITY_CALIBRATION.md"

DESC = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Rings", "AromaticRings", "FracCsp3", "QED"]


def metrics(y, p) -> dict:
    y = np.asarray(y, float)
    p = np.asarray(p, float)
    return {
        "n": int(len(y)),
        "rmse": float(np.sqrt(mean_squared_error(y, p))),
        "mae": float(mean_absolute_error(y, p)),
        "r2": float(r2_score(y, p)),
        "spearman": float(spearmanr(y, p).correlation),
        "bias": float(np.mean(p - y)),
    }


def loo_predictions(X, y, model_factory):
    pred = np.full(len(y), np.nan)
    for i in range(len(y)):
        tr = np.ones(len(y), dtype=bool)
        tr[i] = False
        m = model_factory()
        m.fit(X[tr], y[tr])
        pred[i] = m.predict(X[i : i + 1])[0]
    return pred


def main() -> None:
    lib = pd.read_csv(LIB)
    df = lib[(lib["valid"] == True) & lib["logS_pred"].notna() & lib["logS_final"].notna()].copy()  # noqa: E712

    y = df["logS_final"].to_numpy(float)
    pred = df["logS_pred"].to_numpy(float)
    desc = df[DESC].apply(pd.to_numeric, errors="coerce").fillna(df[DESC].median(numeric_only=True)).fillna(0.0)

    X_lin = pred.reshape(-1, 1)
    X_xgb = np.column_stack([pred, desc.to_numpy(float)])

    raw_pred = pred
    lin_pred = loo_predictions(X_lin, y, lambda: LinearRegression())
    xgb_pred = loo_predictions(
        X_xgb,
        y,
        lambda: XGBRegressor(
            n_estimators=400,
            max_depth=3,
            learning_rate=0.04,
            subsample=0.8,
            colsample_bytree=0.8,
            reg_lambda=1.0,
            objective="reg:squarederror",
            n_jobs=-1,
            random_state=42,
        ),
    )

    rows = [
        {"model": "raw Chemprop", **metrics(y, raw_pred)},
        {"model": "linear calibration", **metrics(y, lin_pred)},
        {"model": "XGBoost calibration", **metrics(y, xgb_pred)},
    ]
    cv = pd.DataFrame(rows)
    cv.to_csv(CV, index=False)
    print(cv.to_string(index=False))

    # Fit the chosen model on all labelled drugs.
    best = cv.sort_values("rmse").iloc[0]["model"]
    if best == "linear calibration":
        final = LinearRegression().fit(X_lin, y)
        all_pred = lib["logS_pred"].astype(float).fillna(float(df["logS_pred"].median())).to_numpy()
        lib["logS_calibrated"] = final.predict(all_pred.reshape(-1, 1))
        coef = {"intercept": float(final.intercept_), "slope": float(final.coef_[0])}
    elif best == "XGBoost calibration":
        final = XGBRegressor(
            n_estimators=400, max_depth=3, learning_rate=0.04,
            subsample=0.8, colsample_bytree=0.8, reg_lambda=1.0,
            objective="reg:squarederror", n_jobs=-1, random_state=42,
        ).fit(X_xgb, y)
        lib["logS_calibrated"] = final.predict(
            np.column_stack([lib["logS_pred"].fillna(pred.mean()).to_numpy(float),
                             lib[DESC].apply(pd.to_numeric, errors="coerce")
                             .fillna(df[DESC].median(numeric_only=True)).fillna(0.0).to_numpy(float)])
        )
        coef = {"model": "xgboost"}
    else:
        lib["logS_calibrated"] = lib["logS_pred"]
        coef = {"model": "none"}

    # Use experimental where available; calibrated prediction otherwise.
    lib["logS_use"] = lib["logS_calibrated"]
    lib["use_source"] = "calibrated prediction"
    mask = lib["logS_final"].notna()
    lib.loc[mask, "logS_use"] = lib.loc[mask, "logS_final"]
    lib.loc[mask, "use_source"] = lib.loc[mask, "final_source"]
    lib.to_csv(OUT, index=False)

    # Residuals by experimental source, to expose condition-dependent bias.
    df["resid_raw"] = raw_pred - y
    by_source = df.groupby("final_source")["resid_raw"].agg(["count", "mean", "std"]).reset_index()

    report = f"""# 单药溶解度校准

**日期：** 2026-12-09
**数据：** {len(df)} 个同时有 Chemprop 预测和实验 logS 的药物（AqSolDB + PubChem + ChEMBL）。

## 0. 结论

在校准集上，最佳模型是 **{best}**：

| Model | n | RMSE | MAE | R² | Spearman | Bias (pred−exp) |
|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(f"| {r['model']} | {r['n']} | {r['rmse']:.2f} | {r['mae']:.2f} | {r['r2']:.2f} | {r['spearman']:.2f} | {r['bias']:+.2f} |" for _, r in cv.iterrows())}

- Raw Chemprop 的偏差是 **{cv.iloc[0]['bias']:+.2f} log 单位**（正 = 预测比实验更易溶）。
- 校准后 RMSE 从 **{cv.iloc[0]['rmse']:.2f}** 变为 **{cv.sort_values('rmse').iloc[0]['rmse']:.2f}**。

## 1. 线性校准参数

{json.dumps(coef, indent=2, ensure_ascii=False)}

## 2. 按实验来源的残差

| 来源 | n | mean(pred−exp) | std |
|---|---:|---:|---:|
{chr(10).join(f"| {r['final_source']} | {int(r['count'])} | {r['mean']:+.2f} | {r['std']:.2f} |" for _, r in by_source.iterrows())}

> 不同来源（AqSolDB / PubChem / ChEMBL）的条件不一致；残差差异本身说明校准只能部分消除偏差。

## 3. 输出

- `data/processed/drug_library_calibrated.csv`：新增 `logS_calibrated`、`logS_use`、`use_source`
- `results/metrics/solubility_calibration_cv.csv`

## 4. 限制

- 校准集只有 {len(df)} 个药，且实验条件不统一（水/PBS/pH 4.5–7.4）。
- 校准模型不能修正化学空间外的系统性错误；它只是把预测拉到实验尺度。
- 仍没有配对混合物/共溶解度数据。
"""
    REPORT.write_text(report)
    print(f"best: {best}; coef: {coef}")
    print(f"wrote {OUT}")
    print(f"wrote {REPORT}")


if __name__ == "__main__":
    main()
