# 2. AI 辅助筛选

**（期刊论文用 section 草稿；编号按投稿期刊调整。本节只写 AI 筛选，湿实验验证放在下一节。）**

---

## 2.1 数据来源与药物库

本研究以抗癌药为筛选主线。抗癌药库由两部分组成：

1. **已知药库**：156 个真实抗癌药（人工整理，全部 human-relevant；其中 69 个标注为 broad-spectrum（广谱））。
2. **ChEMBL 扩展**：从 ChEMBL `drug_indication` 中检索抗癌适应症（`mesh_heading` 含 Neoplasm，12,074 条；`efo_term` 含 cancer，5,473 条），去重得到 3,307 个分子；保留有 SMILES 的小分子 2,034 个；经 RDKit 标准化（最大有机片段）和 MW 150–1200 过滤，得到 1,873 个有效分子；再以 **ATC 分类 L01（antineoplastic agents）或 L02（endocrine therapy）** 作为真实抗肿瘤药门槛，得到 248 个。其中 133 个与已知药库重叠，**115 个为新增**（110 个 PubChem vendor 可购买；105 个为 L01）。

合并后共 **271 个真实抗癌药**（266 个可购买；174 个 broad/cytotoxic flag）。STING agonist 侧使用 3 个已知人源、可系统给药的小分子：SR-717、diABZI、STING agonist-1。

> 早期曾尝试从 PubChem 10^8 真实分子按溶解度取 top 再标注活性，得到的 81 对多为 MW 155–303 的 fragment（片段）（ChEMBL 记录 0 条、STING 活性 0 条）。该负结果说明溶解度优先会把药物筛成碎片，因此本研究改为“抗癌药身份/活性门槛优先，溶解度只排序”。

## 2.2 溶解度预测与校准

溶解度以 logS（log10 mol/L）表示。已知药优先采用 AqSolDB、PubChem、ChEMBL 的实验值；缺失时使用 Chemprop 预测。ChEMBL 新增药全部使用预测值。

**模型与校准：**

- Chemprop 5-model ensemble（message-passing neural network，消息传递神经网络），在合并溶解度数据与 AqSolDB 上训练；
- 线性校准：`logS_cal = −0.4795 + 0.8044 × logS_pred`；
- 校准集为 114 个同时有 Chemprop 预测和实验 logS 的药物。

**性能：** AqSolDB test RMSE ≈ 0.975；校准集 raw Chemprop RMSE 1.22，校准后 1.18，R² 0.55，Spearman 0.73。预测误差约 ±1 log（10×），因此溶解度仅用于排序，不用于精确配方。

**数据审计：** 对排序靠前的药物核对原始 PubChem 文本与单位，发现并修正 3 个异常值：Hydroxyurea（AqSolDB 1.119 为 +1 log 异常，校正为 0.119，约 100 mg/mL）、Vinorelbine（0.108 来自酒石酸盐 “>1000 mg/ml”，改用 Chemprop 预测 −4.298）、Thiotepa（AqSolDB 0.0018 对应 190 mg/mL，与文献不符，校正为 −1.28）。原始值保留，校正值用于排序。

## 2.3 筛选流程

筛选按以下顺序进行（图 1）：

1. **身份/活性门槛**：抗癌药必须属于 156 已知药或 ChEMBL 抗癌适应症 + ATC L01/L02；STING agonist 必须是已知人源、可系统给药的小分子。
2. **成药性过滤**：RDKit 标准化、最大有机片段、MW 150–1200、单一分子；排除片段/盐/金属。
3. **溶解度预测/排序**：按抗癌药自身 logS 排序，而不是按 `pair_min_logS`，避免 agonist 的溶解度主导排名。
4. **配对**：每个抗癌药与 3 个 agonist 配对，报告 `pair_min_logS = min(logS_agonist, logS_anticancer)` 与 `pair_mean_logS`。
5. **选对**：修正后 Top 10 中，优先直接起效（排除 CYP 前药）、机制分散、溶解度可靠、可购买的组合。

**AI 的作用：** Chemprop 用于溶解度预测；RDKit 用于标准化/过滤；Morgan/Tanimoto 相似度仅作为活性先验，不作为活性证明。抗癌药身份由 ChEMBL/ATC 规则保证，STING 活性来自已知文献分子。**本研究没有活性预测模型，也没有组合协同模型**；AI 的角色是 prioritization（优先级排序），不是 efficacy prediction（药效预测）。

## 2.4 结果

**数据漏斗：** 156 已知药 + 115 ChEMBL 新增 = 271 个真实抗癌药；与 3 个 agonist 组成 **813 个组合**。修正后 Top 10 抗癌药为：Etoglucid、Hydroxyurea、Eflornithine、Treosulfan、Cytarabine、Mitobronitol、Floxuridine、Cyclophosphamide、Streptozotocin、Pentostatin。

**最终 5 对（进入湿实验）：**

| # | 组合 | 抗癌药溶解度 | Agonist 溶解度（预测） | Pair mean |
|---:|---|---:|---:|---:|
| 1 | SR-717 + Hydroxyurea | ~100 mg/mL | ~1.23 mg/mL | −1.169 |
| 2 | SR-717 + Treosulfan | 83.7 mg/mL | ~1.23 mg/mL | −1.489 |
| 3 | SR-717 + Cytarabine | 43.8 mg/mL | ~1.23 mg/mL | −1.601 |
| 4 | SR-717 + Streptozotocin | 33.5 mg/mL | ~1.23 mg/mL | −1.678 |
| 5 | diABZI + Hydroxyurea | ~100 mg/mL | ~0.43 mg/mL | −1.589 |

选择依据：修正后 Top 10；直接起效（非 CYP 前药）；机制覆盖 RNR 抑制、核苷类似物、烷化剂、亚硝基脲；两端均可购买；溶解度可靠。组合的实际药效与协同性在本节不做推断，由湿实验验证。

## 2.5 局限

- 溶解度多为预测值（误差约 ±1 log）；实验值来源条件不统一，盐型/ pH/共溶剂均会影响实测；
- 没有 STING 激动活性或抗癌活性的预测模型；抗癌药身份依赖 ChEMBL/ATC 规则；
- 没有组合/协同模型；5 对是机制假设；
- PubChem vendor = true 只表示存在供应商，不代表有货、价格或纯度；
- AI 输出是优先级，不是药效证明。

---

**图 1（建议）：** AI 辅助筛选流程图——156 已知药 + ChEMBL 3,307 → 1,873 → ATC L01/L02 248 → 115 新增 → 271 抗癌药 × 3 agonist = 813 对 → 5 对。

**表 1（建议）：** 修正后 Top 10 抗癌药及其溶解度来源。

**表 2：** 最终 5 对组合与溶解度（即上表）。
