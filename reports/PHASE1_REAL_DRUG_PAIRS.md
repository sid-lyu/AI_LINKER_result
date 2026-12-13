# Phase 1：真实 STING agonist × 抗癌药配对（只看溶解度）

**日期：** 2026-12-11
**范围：** 已排除 MSA-2、SN-38、Irinotecan；只使用真实已知分子。
**判据：** `pair_min_logS = min(logS_agonist, logS_anticancer)`；实验值优先，缺失用校准后的 Chemprop 预测。

## 0. 结论

- 数据：**15 个真实 agonist × 156 个真实抗癌药 = 2340 个配对**。
- 两个组件都有实验值：0 对；只有一个实验值：1710 对（基本都是抗癌药侧）。
- 只按溶解度，**SR-717 是最靠前的广谱人用小分子 agonist**；环二核苷酸 logS 更高，但通常局部给药。
- 配对 min 由 **agonist** 决定；换抗癌药主要改变 mean，不改变 min。

## 1. Top 20（全体）

| Rank | Agonist | logS ago | 来源 | Anticancer | logS anti | 来源 | min | mean |
|---|---|---|---|---|---|---|---|---|
| 1 | 2'2'-cGAMP | -1.34 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -1.34 | -0.11 |
| 2 | 2'2'-cGAMP | -1.34 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -1.34 | -0.61 |
| 3 | 2'2'-cGAMP | -1.34 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -1.34 | -0.67 |
| 4 | 2'2'-cGAMP | -1.34 | calibrated prediction | Treosulfan | -0.52 | PubChem (median) | -1.34 | -0.93 |
| 5 | 2'2'-cGAMP | -1.34 | calibrated prediction | Cytarabine | -0.74 | PubChem (median) | -1.34 | -1.04 |
| 6 | 2'2'-cGAMP | -1.34 | calibrated prediction | Floxuridine | -0.78 | PubChem (median) | -1.34 | -1.06 |
| 7 | 2'2'-cGAMP | -1.34 | calibrated prediction | Cyclophosphamide | -0.81 | AqSolDB | -1.34 | -1.08 |
| 8 | 2'2'-cGAMP | -1.34 | calibrated prediction | Streptozotocin | -0.90 | PubChem (median) | -1.34 | -1.12 |
| 9 | 2'2'-cGAMP | -1.34 | calibrated prediction | Pentostatin | -0.91 | PubChem (median) | -1.34 | -1.13 |
| 10 | 2'2'-cGAMP | -1.34 | calibrated prediction | Arsenic trioxide | -1.07 | PubChem (median) | -1.34 | -1.20 |
| 11 | 2'2'-cGAMP | -1.34 | calibrated prediction | 5-Fluorouracil | -1.07 | AqSolDB | -1.34 | -1.20 |
| 12 | 2'2'-cGAMP | -1.34 | calibrated prediction | Gemcitabine | -1.07 | PubChem (median) | -1.34 | -1.20 |
| 13 | 2'2'-cGAMP | -1.34 | calibrated prediction | Mechlorethamine | -1.11 | AqSolDB | -1.34 | -1.23 |
| 14 | 2'2'-cGAMP | -1.34 | calibrated prediction | Ifosfamide | -1.24 | PubChem (median) | -1.34 | -1.29 |
| 15 | 2'2'-cGAMP | -1.34 | calibrated prediction | Azacitidine | -1.30 | PubChem + ChEMBL (median) | -1.34 | -1.32 |
| 16 | 2'2'-cGAMP | -1.34 | calibrated prediction | Nelarabine | -1.33 | PubChem (median) | -1.34 | -1.33 |
| 17 | ADU-S100 | -1.49 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -1.49 | -0.18 |
| 18 | ADU-S100 | -1.49 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -1.49 | -0.69 |
| 19 | ADU-S100 | -1.49 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -1.49 | -0.74 |
| 20 | ADU-S100 | -1.49 | calibrated prediction | Treosulfan | -0.52 | PubChem (median) | -1.49 | -1.00 |

## 2. Top 20（广谱、人源、系统给药小分子）

筛选：agonist 为 human-relevant + systemic + small_molecule；抗癌药为 broad_spectrum。
排除了环二核苷酸、DMXAA（小鼠特异性）、E7766（局部给药）。

| Rank | Agonist | logS ago | 来源 | Anticancer | logS anti | 来源 | min | mean |
|---|---|---|---|---|---|---|---|---|
| 1 | SR-717 | -2.46 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -2.46 | -0.67 |
| 2 | SR-717 | -2.46 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -2.46 | -1.17 |
| 3 | SR-717 | -2.46 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -2.46 | -1.23 |
| 4 | SR-717 | -2.46 | calibrated prediction | Treosulfan | -0.52 | PubChem (median) | -2.46 | -1.49 |
| 5 | SR-717 | -2.46 | calibrated prediction | Cytarabine | -0.74 | PubChem (median) | -2.46 | -1.60 |
| 6 | SR-717 | -2.46 | calibrated prediction | Floxuridine | -0.78 | PubChem (median) | -2.46 | -1.62 |
| 7 | SR-717 | -2.46 | calibrated prediction | Cyclophosphamide | -0.81 | AqSolDB | -2.46 | -1.64 |
| 8 | SR-717 | -2.46 | calibrated prediction | Streptozotocin | -0.90 | PubChem (median) | -2.46 | -1.68 |
| 9 | SR-717 | -2.46 | calibrated prediction | Pentostatin | -0.91 | PubChem (median) | -2.46 | -1.69 |
| 10 | SR-717 | -2.46 | calibrated prediction | Arsenic trioxide | -1.07 | PubChem (median) | -2.46 | -1.76 |
| 11 | SR-717 | -2.46 | calibrated prediction | 5-Fluorouracil | -1.07 | AqSolDB | -2.46 | -1.76 |
| 12 | SR-717 | -2.46 | calibrated prediction | Gemcitabine | -1.07 | PubChem (median) | -2.46 | -1.76 |
| 13 | SR-717 | -2.46 | calibrated prediction | Mechlorethamine | -1.11 | AqSolDB | -2.46 | -1.79 |
| 14 | SR-717 | -2.46 | calibrated prediction | Ifosfamide | -1.24 | PubChem (median) | -2.46 | -1.85 |
| 15 | SR-717 | -2.46 | calibrated prediction | Azacitidine | -1.30 | PubChem + ChEMBL (median) | -2.46 | -1.88 |
| 16 | SR-717 | -2.46 | calibrated prediction | Nelarabine | -1.33 | PubChem (median) | -2.46 | -1.89 |
| 17 | SR-717 | -2.46 | calibrated prediction | Mitomycin C | -1.56 | PubChem (median) | -2.46 | -2.01 |
| 18 | SR-717 | -2.46 | calibrated prediction | Temozolomide | -1.58 | PubChem (median) | -2.46 | -2.02 |
| 19 | SR-717 | -2.46 | calibrated prediction | Decitabine | -1.62 | PubChem (median) | -2.46 | -2.04 |
| 20 | SR-717 | -2.46 | calibrated prediction | Fludarabine | -1.64 | calibrated prediction | -2.46 | -2.05 |

## 3. 每个 agonist 的 Top 3 广谱搭档

| Agonist | logS ago | 来源 | Anticancer | logS anti | 来源 | min | mean |
|---|---|---|---|---|---|---|---|
| SR-717 | -2.46 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -2.46 | -0.67 |
| SR-717 | -2.46 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -2.46 | -1.17 |
| SR-717 | -2.46 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -2.46 | -1.23 |
| STING agonist-1 | -4.95 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -4.95 | -1.92 |
| STING agonist-1 | -4.95 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -4.95 | -2.42 |
| STING agonist-1 | -4.95 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -4.95 | -2.47 |
| diABZI | -3.30 | calibrated prediction | Hydroxyurea | 1.12 | AqSolDB | -3.30 | -1.09 |
| diABZI | -3.30 | calibrated prediction | Vinorelbine | 0.11 | PubChem (median) | -3.30 | -1.59 |
| diABZI | -3.30 | calibrated prediction | Thiotepa | 0.00 | AqSolDB | -3.30 | -1.65 |

## 4. 关键读法

1. `pair_min_logS` 是短板：如果 agonist 的 logS 低于抗癌药，换抗癌药不会提高 min，只会改变 mean。
2. 想在“两者都能溶”的意义上提高配对质量，必须先找更易溶的 agonist，而不是换抗癌药。
3. SR-717 是目前最靠前的人用小分子 agonist；diABZI、MSA-2 已不在本轮（MSA-2 按要求移除）。
4. 环二核苷酸（2'2'-cGAMP、ADU-S100 等）logS 高，但膜透过差、通常局部给药，不适合直接当作“普适小分子药”。

## 5. 限制

- 这不是实验测的混合物/共溶解度；配对标签仍是单药 `min`。
- 活性类别来自已知 agonist/抗癌药清单与 scaffold 先验，不是实验活性证明。
- Agonist 侧实验溶解度只有极少数；大部分 agonist 的 logS 是校准预测。
- 不同实验来源的条件（水/PBS/pH）不统一。

## 6. 输出

- `data/processed/drug_pair_calibrated.csv`
- `results/metrics/phase1_top3_by_agonist.csv`
