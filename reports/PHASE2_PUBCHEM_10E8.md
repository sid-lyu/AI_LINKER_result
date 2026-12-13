# Phase 2：PubChem 10^8 真实分子筛选（初版）

> **初版报告，已被 [PHASE2_REFINED.md](PHASE2_REFINED.md) 取代。** 初版活性参考包含了环二核苷酸，导致小磷酸糖霸榜；精修版只用小分子 agonist 参考并加了 drug-likeness/多样性约束。

**日期：** 2026-12-11
**输入：** PubChem 全库 125,075,214 个真实化合物。
**判据：** 溶解度优先；活性类别只作为 prior（先验），不是实验活性证明。

## 0. 漏斗

| 层级 | 规模 | 说明 |
|---|---:|---|
| L0 | 125,075,214 | PubChem 全库（CID-SMILES.gz） |
| L1 | 102,474,140 | drug-like 过滤（严格：禁 Si/B/Se、N–N>1、N>12、O>15、多价阳离子） |
| L2 | 1,000,000 | ESOL 粗筛 Top 1M |
| L3 | 100000 | Chemprop 校准溶解度 Top 100k |
| L4 | 845 / 1000 | agonist-like / anticancer-like（Morgan Tanimoto ≥ 0.15） |
| L5 | 845000 | 配对（各 Top 1,000） |
| L6 | 100 | 最终候选 |

## 1. Top 100 配对

| Rank | Agonist CID | logS ago | sim ago | 最近 agonist | Anticancer CID | logS anti | sim anti | 最近抗癌药 | min | sim |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 81102458 | 0.07 | 0.15 | diABZI | 168376622 | 0.09 | 0.55 | Streptozotocin | 0.07 | 0.35 |
| 2 | 81102458 | 0.07 | 0.15 | diABZI | 53910655 | 0.07 | 0.55 | Streptozotocin | 0.07 | 0.35 |
| 3 | 81102458 | 0.07 | 0.15 | diABZI | 9831371 | 0.18 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 4 | 81102458 | 0.07 | 0.15 | diABZI | 89426210 | 0.17 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 5 | 81102458 | 0.07 | 0.15 | diABZI | 168375304 | 0.16 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 6 | 81102458 | 0.07 | 0.15 | diABZI | 90985557 | 0.15 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 7 | 81102458 | 0.07 | 0.15 | diABZI | 60071691 | 0.15 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 8 | 81102458 | 0.07 | 0.15 | diABZI | 18658489 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 9 | 81102458 | 0.07 | 0.15 | diABZI | 126687688 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 10 | 81102458 | 0.07 | 0.15 | diABZI | 89042469 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 11 | 81102458 | 0.07 | 0.15 | diABZI | 140782790 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 12 | 81102458 | 0.07 | 0.15 | diABZI | 168360833 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 13 | 81102458 | 0.07 | 0.15 | diABZI | 13146016 | 0.14 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 14 | 81102458 | 0.07 | 0.15 | diABZI | 141577861 | 0.13 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 15 | 81102458 | 0.07 | 0.15 | diABZI | 117963069 | 0.12 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 16 | 81102458 | 0.07 | 0.15 | diABZI | 58782868 | 0.12 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 17 | 81102458 | 0.07 | 0.15 | diABZI | 11857071 | 0.12 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 18 | 81102458 | 0.07 | 0.15 | diABZI | 89266516 | 0.12 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 19 | 81102458 | 0.07 | 0.15 | diABZI | 90479215 | 0.12 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 20 | 81102458 | 0.07 | 0.15 | diABZI | 118450079 | 0.11 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 21 | 81102458 | 0.07 | 0.15 | diABZI | 126612490 | 0.11 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 22 | 81102458 | 0.07 | 0.15 | diABZI | 129088005 | 0.10 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 23 | 81102458 | 0.07 | 0.15 | diABZI | 159947890 | 0.10 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 24 | 81102458 | 0.07 | 0.15 | diABZI | 89009175 | 0.10 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 25 | 81102458 | 0.07 | 0.15 | diABZI | 158506290 | 0.10 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 26 | 81102458 | 0.07 | 0.15 | diABZI | 89421689 | 0.10 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 27 | 81102458 | 0.07 | 0.15 | diABZI | 89040319 | 0.09 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 28 | 81102458 | 0.07 | 0.15 | diABZI | 59451323 | 0.09 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 29 | 81102458 | 0.07 | 0.15 | diABZI | 129100081 | 0.09 | 0.51 | Streptozotocin | 0.07 | 0.33 |
| 30 | 81102458 | 0.07 | 0.15 | diABZI | 118450076 | 0.09 | 0.51 | Streptozotocin | 0.07 | 0.33 |

## 2. 方法

- 活性类别：对已知 STING agonist 和抗癌药计算 Morgan fingerprint（radius 2, 2048 bit）最大 Tanimoto。
- 配对分数：`pair_min_logS = min(logS_agonist, logS_anticancer)`；同分看 `pair_sim`。
- 没有使用释放、稳定性、肿瘤类型或靶点选择性。

## 3. 限制

- 活性类别是 **similarity prior**，不是 agonist/anticancer 活性证明。
- PubChem 分子不保证可购买/可合成；L6 需要做 vendor/合成可行性复核。
- 配对标签仍是单药 min，不是混合物/共溶解度。
- Chemprop 只覆盖 ESOL Top 1M；10^8 层是 ESOL 粗筛。

## 4. 输出

- `results/metrics/pubchem_activity_annotated.csv`
- `results/metrics/pubchem_phase2_top100_pairs.csv`
