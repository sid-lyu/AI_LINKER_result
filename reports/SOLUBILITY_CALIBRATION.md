# 单药溶解度校准

**日期：** 2026-12-09
**数据：** 114 个同时有 Chemprop 预测和实验 logS 的药物（AqSolDB + PubChem + ChEMBL）。

## 0. 结论

在校准集上，最佳模型是 **linear calibration**：

| Model | n | RMSE | MAE | R² | Spearman | Bias (pred−exp) |
|---|---:|---:|---:|---:|---:|---:|
| raw Chemprop | 114 | 1.22 | 0.81 | 0.51 | 0.74 | -0.23 |
| linear calibration | 114 | 1.18 | 0.82 | 0.55 | 0.73 | -0.00 |
| XGBoost calibration | 114 | 1.22 | 0.90 | 0.51 | 0.73 | -0.02 |

- Raw Chemprop 的偏差是 **-0.23 log 单位**（正 = 预测比实验更易溶）。
- 校准后 RMSE 从 **1.22** 变为 **1.18**。

## 1. 线性校准参数

{
  "intercept": -0.4795014736457923,
  "slope": 0.8044460350109354
}

## 2. 按实验来源的残差

| 来源 | n | mean(pred−exp) | std |
|---|---:|---:|---:|
| AqSolDB | 21 | +0.12 | 0.92 |
| ChEMBL (median) | 22 | -0.44 | 0.90 |
| PubChem (median) | 48 | -0.38 | 1.51 |
| PubChem + ChEMBL (median) | 23 | -0.01 | 0.91 |

> 不同来源（AqSolDB / PubChem / ChEMBL）的条件不一致；残差差异本身说明校准只能部分消除偏差。

## 3. 输出

- `data/processed/drug_library_calibrated.csv`：新增 `logS_calibrated`、`logS_use`、`use_source`
- `results/metrics/solubility_calibration_cv.csv`

## 4. 限制

- 校准集只有 114 个药，且实验条件不统一（水/PBS/pH 4.5–7.4）。
- 校准模型不能修正化学空间外的系统性错误；它只是把预测拉到实验尺度。
- 仍没有配对混合物/共溶解度数据。
