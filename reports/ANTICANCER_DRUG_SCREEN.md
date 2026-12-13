# 抗癌药主线筛选：156 个已知药 + ChEMBL 扩展

**日期：** 2026-12-13
**任务：** 以 anticancer drug（抗癌药）为筛选主线，先筛 156 个已知抗癌药，再扩展到 ChEMBL 有抗癌适应症/实测数据的抗肿瘤药；抗癌药本身按 aqueous solubility（水溶性）排序，再与已知 STING agonist 配对。

> 旧的 81 对（Phase 2）已废弃：两端多为 MW 155–303 的 fragment（片段），ChEMBL 0 条、STING 活性 0 条，不能作为药物组合。本报告是修正后的抗癌药主线结果。

---

## 0. 结论

| 集合 | 数量 |
|---|---:|
| 156 个已知抗癌药 | 156（全部 vendor 可购买；69 个 broad-spectrum） |
| ChEMBL 抗癌适应症分子（去重前） | 3,307 |
| 其中有小分子结构 | 2,034 |
| 标准化 + MW 过滤后 | 1,873 |
| ATC 抗肿瘤药（L01/L02） | 248（L01 = 224，L02 = 25） |
| 与 156 已知药重叠 | 133 |
| **ChEMBL 新增抗癌药** | **115**（110 可购买；105 个 L01） |
| **合并抗癌药总数** | **271**（266 可购买；174 个广谱/细胞毒 flag） |
| 与 3 个已知 STING agonist 的组合 | **813**（271 × 3） |

- 抗癌药侧全部是**真实药物/临床候选**：156 个来自人工整理药库，115 个来自 ChEMBL 抗癌适应症 + ATC L01/L02。
- 已知药中 69 个 broad-spectrum；ChEMBL 新增中 105 个 L01（classic cytotoxic，广谱代理）。
- 溶解度：已知药优先实验值，缺失用校准 Chemprop；新增药全部是 Chemprop 5-model ensemble + 线性校准预测。
- **组合的联合药效仍未测**；本表是湿实验优先级，不是协同证明。

---

## 1. 修正后的筛选逻辑

| 层级 | 约束 | 本报告的实现 |
|---|---|---|
| 1 | 身份/活性：抗癌侧必须是真实抗癌药或有抗癌临床/实测证据 | 156 已知药 + ChEMBL 抗癌适应症（Neoplasm/cancer）+ ATC L01/L02 |
| 2 | 成药性：非片段、单一分子、合理 MW | 标准化最大片段；MW 150–1200；小分子（有 SMILES） |
| 3 | 溶解度：只作为排序标准 | 已知药实验值优先；新增药 Chemprop 校准预测 |
| 4 | 配对：两端都是真实药物；分数报告 min 和 mean | 3 个已知 agonist × 271 个抗癌药 |

关键变化：**抗癌药身份是硬门槛，溶解度只负责排序**；不再从 PubChem 全库按溶解度取 top 后事后标注。

---

## 2. 156 个已知抗癌药：Top 20

| Rank | 抗癌药 | 类别 | Broad | logS | 来源 |
|---:|---|---|---|---:|---|
| 1 | Hydroxyurea | antimetabolite | ✅ | 1.119 | AqSolDB |
| 2 | Vinorelbine | tubulin_destabilizer | ✅ | 0.108 | PubChem (median) |
| 3 | Thiotepa | alkylator | ✅ | 0.002 | AqSolDB |
| 4 | Treosulfan | alkylator | ✅ | −0.522 | PubChem (median) |
| 5 | Cytarabine | antimetabolite | ✅ | −0.745 | PubChem (median) |
| 6 | Floxuridine | antimetabolite | ✅ | −0.781 | PubChem (median) |
| 7 | Cyclophosphamide | alkylator | ✅ | −0.815 | AqSolDB |
| 8 | Streptozotocin | alkylator | ✅ | −0.899 | PubChem (median) |
| 9 | Pentostatin | antimetabolite | ✅ | −0.914 | PubChem (median) |
| 10 | Arsenic trioxide | differentiating | ✅ | −1.066 | PubChem (median) |
| 11 | 5-Fluorouracil | antimetabolite | ✅ | −1.069 | AqSolDB |
| 12 | Gemcitabine | antimetabolite | ✅ | −1.072 | PubChem (median) |
| 13 | Mechlorethamine | alkylator | ✅ | −1.114 | AqSolDB |
| 14 | Ifosfamide | alkylator | ✅ | −1.241 | PubChem (median) |
| 15 | Azacitidine | antimetabolite | ✅ | −1.305 | PubChem + ChEMBL (median) |
| 16 | Nelarabine | antimetabolite | ✅ | −1.330 | PubChem (median) |
| 17 | Mitomycin C | dna_alkylator | ✅ | −1.559 | PubChem (median) |
| 18 | Temozolomide | alkylator | ✅ | −1.581 | PubChem (median) |
| 19 | Decitabine | antimetabolite | ✅ | −1.618 | PubChem (median) |
| 20 | Fludarabine | antimetabolite | ✅ | −1.644 | calibrated prediction |

完整 156 行：`results/metrics/anticancer_known_ranked.csv`。

---

## 3. ChEMBL 扩展：115 个新增抗癌药

流程：`drug_indication`（mesh_heading 含 Neoplasm；efo_term 含 cancer）→ 3,307 个分子 → 2,034 个有 SMILES → 1,873 个有效小分子 → ATC L01/L02 **248 个** → 去掉 133 个与 156 已知药重叠 → **115 个新增**；110 个可购买，105 个 L01。

Top 15 新增（按 Chemprop 校准 logS）：

| 合并排名 | ChEMBL ID | 药物 | ATC | logS（预测） | max phase | 抗癌适应症数 |
|---:|---|---|---|---:|---:|---:|
| 2 | CHEMBL460287 | Etoglucid | L01AG01 | 0.156 | 2 | 1 |
| 5 | CHEMBL830 | Eflornithine | L01XX79 | −0.500 | 4 | 8 |
| 8 | CHEMBL447629 | Mitobronitol | L01AX01 | −0.759 | 2 | 1 |
| 17 | CHEMBL1585 | Pipobroman | L01AX02 | −1.119 | 4 | 1 |
| 18 | CHEMBL20883 | Tegafur | L01BC03 | −1.239 | 4 | 13 |
| 20 | CHEMBL1977579 | Streptozocin | L01AD04 | −1.293 | 4 | 4 |
| 23 | CHEMBL3247378 | Darinaparsin | L01XX82 | −1.368 | 2 | 2 |
| 24 | CHEMBL1096882 | Fludarabine Phosphate | L01BB05 | −1.435 | 4 | 13 |
| 25 | CHEMBL460282 | Mannosulfan | L01AB03 | −1.462 | 2 | 1 |
| 26 | CHEMBL108358 | Tiazofurin | L01XX18 | −1.487 | 2 | 1 |
| 29 | CHEMBL216913 | Mitoguazone | L01XX16 | −1.589 | 3 | 1 |
| 34 | CHEMBL462019 | Trofosfamide | L01AA07 | −1.692 | 3 | 1 |
| 38 | CHEMBL2105348 | Ranimustine | L01AD07 | −1.741 | 3 | 1 |
| 39 | CHEMBL549386 | Fotemustine | L01AD05 | −1.744 | 3 | 1 |
| 42 | CHEMBL574 | P-Toluenesulfonamide | L01XX83 | −1.880 | 3 | 1 |

说明：

- 这些是真实的抗肿瘤药/临床候选，不是结构类似物；但部分是老药/罕见药（Etoglucid、Mitobronitol、Mannosulfan 等），下单前要确认库存。
- 5 个 PubChem vendor = false：Raltitrexed、Anagrelide、Pralsetinib、Plicamycin、Nintedanib；它们仍是真实药物，只是 PubChem 未收录 vendor。
- 近重复提示：Streptozocin 与已知 Streptozotocin 是同一活性药物的不同登记；Alitretinoin 与 Tretinoin 是立体异构体。未自动合并，避免误删真实药物。

完整 248 行 + vendor：`results/metrics/chembl_anticancer_expanded_vendor.csv`。

---

## 4. 合并总榜：271 个真实抗癌药

排序：自身 logS（已知药实验值优先，新增药校准预测）。Top 25：

| Rank | 来源 | 抗癌药 | 类别 | Broad | logS | 溶解度来源 | Vendor | Phase |
|---:|---|---|---|---|---:|---|---:|---:|
| 1 | known | Hydroxyurea | antimetabolite | ✅ | 1.119 | experimental | ✅ | — |
| 2 | new | Etoglucid | L01 cytotoxic | ✅ | 0.156 | predicted | ✅ | 2 |
| 3 | known | Vinorelbine | tubulin_destabilizer | ✅ | 0.108 | experimental | ✅ | — |
| 4 | known | Thiotepa | alkylator | ✅ | 0.002 | experimental | ✅ | — |
| 5 | new | Eflornithine | L01 cytotoxic | ✅ | −0.500 | predicted | ✅ | 4 |
| 6 | known | Treosulfan | alkylator | ✅ | −0.522 | experimental | ✅ | — |
| 7 | known | Cytarabine | antimetabolite | ✅ | −0.745 | experimental | ✅ | — |
| 8 | new | Mitobronitol | L01 cytotoxic | ✅ | −0.759 | predicted | ✅ | 2 |
| 9 | known | Floxuridine | antimetabolite | ✅ | −0.781 | experimental | ✅ | — |
| 10 | known | Cyclophosphamide | alkylator | ✅ | −0.815 | experimental | ✅ | — |
| 11 | known | Streptozotocin | alkylator | ✅ | −0.899 | experimental | ✅ | — |
| 12 | known | Pentostatin | antimetabolite | ✅ | −0.914 | experimental | ✅ | — |
| 13 | known | Arsenic trioxide | differentiating | ✅ | −1.066 | experimental | ✅ | — |
| 14 | known | 5-Fluorouracil | antimetabolite | ✅ | −1.069 | experimental | ✅ | — |
| 15 | known | Gemcitabine | antimetabolite | ✅ | −1.072 | experimental | ✅ | — |
| 16 | known | Mechlorethamine | alkylator | ✅ | −1.114 | experimental | ✅ | — |
| 17 | new | Pipobroman | L01 cytotoxic | ✅ | −1.119 | predicted | ✅ | 4 |
| 18 | new | Tegafur | L01 cytotoxic | ✅ | −1.239 | predicted | ✅ | 4 |
| 19 | known | Ifosfamide | alkylator | ✅ | −1.241 | experimental | ✅ | — |
| 20 | new | Streptozocin | L01 cytotoxic | ✅ | −1.293 | predicted | ✅ | 4 |
| 21 | known | Azacitidine | antimetabolite | ✅ | −1.305 | experimental | ✅ | — |
| 22 | known | Nelarabine | antimetabolite | ✅ | −1.330 | experimental | ✅ | — |
| 23 | new | Darinaparsin | L01 cytotoxic | ✅ | −1.368 | predicted | ✅ | 2 |
| 24 | new | Fludarabine Phosphate | L01 cytotoxic | ✅ | −1.435 | predicted | ✅ | 4 |
| 25 | new | Mannosulfan | L01 cytotoxic | ✅ | −1.462 | predicted | ✅ | 2 |

统计：271 个抗癌药，266 个 vendor 可购买；174 个 broad flag（69 已知 + 105 新增 L01）。

完整总榜：`results/metrics/anticancer_combined_ranked.csv`。

---

## 5. 与 3 个已知 STING agonist 的配对

Agonist（均为 human-relevant + systemic + 小分子，且可购买）：

| Agonist | logS（校准预测） |
|---|---:|
| SR-717 | −2.457 |
| diABZI | −3.297 |
| STING agonist-1 | −4.950 |

共 **813 对**（271 × 3）。因为 `pair_min = min(agonist, anticancer)` 通常由 agonist 决定，**抗癌药的排序应以自身 logS 为准**；`pair_mean` 用于比较同一 agonist 下的配方可行性。

SR-717 的 Top 12 配对（按 pair_mean）：

| 抗癌药 | 来源 | Broad | Vendor | anticancer logS | pair min | pair mean |
|---|---|---|---|---:|---:|---:|
| Hydroxyurea | known | ✅ | ✅ | 1.119 | −2.457 | −0.669 |
| Etoglucid | new | ✅ | ✅ | 0.156 | −2.457 | −1.151 |
| Vinorelbine | known | ✅ | ✅ | 0.108 | −2.457 | −1.174 |
| Thiotepa | known | ✅ | ✅ | 0.002 | −2.457 | −1.228 |
| Eflornithine | new | ✅ | ✅ | −0.500 | −2.457 | −1.478 |
| Treosulfan | known | ✅ | ✅ | −0.522 | −2.457 | −1.489 |
| Cytarabine | known | ✅ | ✅ | −0.745 | −2.457 | −1.601 |
| Mitobronitol | new | ✅ | ✅ | −0.759 | −2.457 | −1.608 |
| Floxuridine | known | ✅ | ✅ | −0.781 | −2.457 | −1.619 |
| Cyclophosphamide | known | ✅ | ✅ | −0.815 | −2.457 | −1.636 |
| Streptozotocin | known | ✅ | ✅ | −0.899 | −2.457 | −1.678 |
| Pentostatin | known | ✅ | ✅ | −0.914 | −2.457 | −1.685 |

diABZI 和 STING agonist-1 的抗癌药排序相同，只是 pair min/mean 整体下移（agonist logS 更低）。

完整 813 对：`results/metrics/anticancer_combined_pairs.csv`。

---

## 6. 湿实验建议

### 6.1 优先组合（标准、易采购）

1. **SR-717 + Hydroxyurea**：logS 最好（pair mean −0.669），两端均为已知药物。
2. **diABZI + Hydroxyurea**：diABZI 是强效已知 STING agonist，虽然溶解度较低（−3.297）。
3. **SR-717 + Vinorelbine** / **SR-717 + Thiotepa**：溶解度好、广谱、机制不同。
4. **SR-717 + Cytarabine** / **+ Gemcitabine**：抗代谢机制，适合与 STING 通路组合。

### 6.2 新增 ChEMBL 药的探索组合

- **SR-717 + Etoglucid**（rank 2；但 Etoglucid 是老药，需确认库存）
- **SR-717 + Eflornithine**（rank 5；8 个癌症适应症，phase 4）
- **SR-717 + Mitobronitol**（rank 8；phase 2）
- **SR-717 + Tegafur**（rank 18；13 个适应症，5-FU 前药）

### 6.3 实验矩阵

- STING 通路：THP-1 或 HEK293-STING 的 IFN-β reporter / IRF3 磷酸化；agonist 单独、抗癌药单独、组合。
- 抗癌活性：至少 2 个肿瘤细胞系；CTB/CTG 或 IncuCyte；Chou-Talalay CI。
- 溶解度：对最终 3–5 对做 shake-flask/HPLC 实测，验证预测。
- 稳定性：PBS/血浆 24–72 h。
- 对照：vehicle、H-151（STING 抑制剂）或 STING KO、已知 agonist 阳性对照。

---

## 7. 论文可写 / 不可写

**可以写：**

> We assembled 271 approved/clinical anticancer drugs (156 curated + 115 ChEMBL antineoplastic) and paired them with 3 known human/systemic STING agonists, yielding 813 combinations ranked by predicted aqueous solubility. All anticancer components have clinical/ATC evidence; 266/271 are vendor-available.

**可以写：**

> The ChEMBL expansion added 115 antineoplastic drugs not in the curated library, including 105 ATC L01 cytotoxic agents.

**不可以写：**

- 「81 对有药效」；
- 「组合已证明协同」；
- 「10^8 PubChem 新分子是抗癌药」——它们仍是 hypothesis，与本报告的真实抗癌药集合分开。

---

## 8. 文件

| 文件 | 内容 |
|---|---|
| `results/metrics/anticancer_known_ranked.csv` | 156 个已知抗癌药，按自身 logS |
| `results/metrics/anticancer_known_pairs.csv` | 156 × 3 已知药配对 |
| `data/processed/chembl_anticancer_candidates_raw.csv` | ChEMBL 抗癌适应症 3,307 个分子 |
| `results/metrics/chembl_anticancer_expanded_vendor.csv` | 248 个 ATC 抗肿瘤药 + vendor |
| `results/metrics/chembl_anticancer_all_scored.csv` | 1,873 个 ChEMBL 分子（含支持治疗，未过滤） |
| `results/metrics/anticancer_combined_ranked.csv` | 271 个真实抗癌药总榜 |
| `results/metrics/anticancer_combined_pairs.csv` | 813 个已知 agonist × 抗癌药组合 |
| `scripts/95`–`99` | 已知药排序、ChEMBL 抓取、Chemprop 打分、vendor、合并 |

---

> **数据质量注意：** 原始表中 Hydroxyurea、Vinorelbine、Thiotepa 的溶解度值有异常/单位问题；最终选对使用第 10 节的校正值。CSV 已新增 `logS_corrected`、`solubility_flag`、`solubility_note`、`rank_corrected`。

---

## 9. 限制

- 新增 ChEMBL 药的 logS 是 Chemprop 预测 + 线性校准，不是实测；已知药中也有部分为预测值。
- ATC L01 是「广谱细胞毒」的代理，不是临床广谱性的证明；L02 为靶向/激素，单独标记。
- 部分老药/罕见药可能已停产或库存紧张；PubChem vendor = true 只表示存在供应商，不保证现货/价格/纯度。
- 组合的联合药效、协同、稳定性均未测。
- 近重复：Streptozocin/Streptozotocin、Alitretinoin/Tretinoin 未自动合并，避免误删真实药物。

---

## 10. 溶解度审计与最终 5 对（2026-12-13）

### 10.1 三个需要校正的值

| 药物 | 原 logS | 问题 | 校正值 | 处理 |
|---|---:|---|---:|---|
| Hydroxyurea | 1.119 | AqSolDB 值 ≈13 M，+1 log 异常；文献 ~100 mg/mL | **0.119** | 用校正值 |
| Vinorelbine | 0.108 | 来自酒石酸盐原文 ">1000 mg/ml"，单位/盐型不可信 | **−4.298**（Chemprop 校准） | 从选对中排除 |
| Thiotepa | 0.0018 | AqSolDB 190 mg/mL 异常；文献复溶 ~10 mg/mL | **−1.28** | 从选对中排除 |

修正后 Top 10（按 `logS_corrected`）：Etoglucid、Hydroxyurea、Eflornithine、Treosulfan、Cytarabine、Mitobronitol、Floxuridine、Cyclophosphamide、Streptozotocin、Pentostatin。

### 10.2 最终选出的 5 对

选择标准：修正后 Top 10；直接起效（非 CYP 前药）；机制分散；可购买；溶解度数据可靠。

| # | 组合 | 抗癌药溶解度 | Agonist 溶解度（预测） | Pair min | Pair mean（校正） | 机制 |
|---:|---|---:|---:|---:|---:|---|
| 1 | **SR-717 + Hydroxyurea** | ~100 mg/mL（文献） | ~1.23 mg/mL | −2.457 | **−1.169** | ribonucleotide reductase 抑制 |
| 2 | **SR-717 + Treosulfan** | 83.7 mg/mL（PubChem） | ~1.23 mg/mL | −2.457 | −1.489 | alkylator（DNA 交联） |
| 3 | **SR-717 + Cytarabine** | 43.8 mg/mL（PubChem） | ~1.23 mg/mL | −2.457 | −1.601 | 核苷类似物 |
| 4 | **SR-717 + Streptozotocin** | 33.5 mg/mL（PubChem） | ~1.23 mg/mL | −2.457 | −1.678 | DNA alkylator / nitrosourea |
| 5 | **diABZI + Hydroxyurea** | ~100 mg/mL（文献） | ~0.43 mg/mL | −3.297 | −1.589 | 第二个 agonist，比较 potency 与溶解度 |

**溶解度预期：**

- SR-717 侧：约 **1.2 mg/mL（≈3.5 mM）**，校准 Chemprop 预测，误差约 ±10×；SR-717 是锂盐，游离酸可能不同。
- diABZI 侧：约 **0.43 mg/mL（≈0.5 mM）**，预测值。
- 抗癌药侧：33–100 mg/mL，**不构成瓶颈**。
- 组合的水相上限由 agonist 决定：SR-717 组合 ≈1.2 mg/mL；diABZI 组合 ≈0.43 mg/mL。
- 这是单药溶解度取 min 的估算，不是混合物/共溶解度实测；实际配制可能更低。

### 10.3 为什么排除其他 Top 10

- **Vinorelbine**：0.108 来自酒石酸盐 ">1000 mg/ml"，不可信；游离碱 Chemprop 预测 −4.75，实际很可能远低于表中值。
- **Thiotepa**：AqSolDB 190 mg/mL 异常；文献复溶约 10 mg/mL。若需要 alkylator，用 Streptozotocin 替代。
- **Cyclophosphamide / Ifosfamide**：CYP 前药，标准细胞培养下无活性（需 4-hydroxycyclophosphamide）。
- **Arsenic trioxide**：无机物，机制/配制特殊，不作为首选。
- **Etoglucid / Eflornithine / Mitobronitol**：ChEMBL 新增，logS 为预测；Etoglucid 可作探索性加选，但老药库存需确认。

### 10.4 湿实验配制提示

- 先做 **SR-717 + Hydroxyurea**（最稳）和 **diABZI + Hydroxyurea**（换 agonist）作为锚点。
- 再平行做 Treosulfan / Cytarabine / Streptozotocin 三对，覆盖 alkylator 与 antimetabolite。
- 所有组合做 8–10 点剂量曲线；agonist 与抗癌药单独对照；H-151 或 STING KO 做通路特异性对照。
- 水相储备液按 1.2 mg/mL（SR-717）与 0.43 mg/mL（diABZI）上限设计；实际可用 DMSO 储备，但最终水相浓度不要超过上限。

