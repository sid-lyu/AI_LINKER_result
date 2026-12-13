# Phase 2B：81 对复核与可交接的湿实验名单

**日期：** 2026-12-13
**范围：** 对 `results/metrics/pubchem_phase2_refined_pairs.csv`（81 对 / 66 个分子）做公共证据复核；因 81 对全部不达标，沿用同一个 10^8 PubChem 漏斗的 1M ESOL 层做严格 drug-likeness（成药性）重筛，产出三条可交接的湿实验线。

---

## 0. 结论先行

1. **81 对不能用。** 66 个分子中 60 个是 fragment-like（片段）；17 个 agonist 侧 MW 仅 155–303；ChEMBL 记录 **0** 条；人 STING 活性 **0** 条；PubChem BioAssay 仅 1 个分子有记录且全部 inactive；22/66 有 vendor（可购买）。不存在「81 个有药效的 STING agonist + 抗癌药」。
2. **修正漏斗（保留 10^8 过程）**：1M ESOL 层严格成药性过滤后剩 **10,558** 个 drug-like 分子；agonist-like **167** 个、anticancer-like **1,647** 个、两者兼有 7 个；可购买（top 查询）38 个 agonist-like、47 个 anticancer-like。
3. **新分子仍无药效证据**：最终短名单 24 个唯一分子，ChEMBL **0** 条；2 个有 PubChem assay，0 个 active；0 个有 Drug and Medication Information。它们只能写成 hypothesis（假设）。
4. **唯一能诚实写「有药效」的是 Track A**：3 个已知 STING agonist × 69 个广谱抗癌药 = **207 个组合**。组分药效有文献依据；组合本身的联合药效未测。

---

## 1. 81 对为什么失败

### 1.1 证据汇总（66 个唯一分子）

| 指标 | 结果 |
|---|---:|
| 唯一分子 | 66（17 agonist-like + 49 anticancer-like） |
| fragment-like（MW < 250 或 heavy atoms < 18） | 60 |
| agonist 侧 MW 范围 | 155–303 |
| ChEMBL 精确 InChIKey 记录 | 0 |
| ChEMBL 人 STING 活性记录 | 0 |
| PubChem BioAssay 有记录 | 1（0 active） |
| PubChem vendor = true | 22 |
| PAINS | 0 |
| Brenk alert | 27 |
| 通过「两侧均非片段」基本过滤的 pair | **0** |

### 1.2 典型误判

- **CID 20849168**（rank-1 agonist 侧）：`2-Hydroxy-3-imidazol-1-ylpropanoate`，MW 155，带负电；被标为「SR-717 类似物，Tanimoto 0.23」。它只是碎片，不可能是一个 STING agonist。
- **CID 5242388**（Nedaplatin 侧，Tanimoto 0.47）：`Pimelate(2-)`，MW 158，二羧酸阴离子；`Pimelic acid` 是代谢物，不是抗癌药。
- **CID 79463874**（diABZI 侧，Tanimoto 0.22）：`2-(2-aminoethoxy)-N-(2-morpholin-4-ylethyl)acetamide`，MW 231，是含 morpholine 的 linker-like 碎片。

### 1.3 根因

Phase 2 漏斗先按溶解度取 top（ESOL 1M → Chemprop 100k），再做强活动分类；QED ≥ 0.3 没有排除小片段，也没有 MW 下限、fragment filter、PAINS/Brenk。结果是：**溶解度最高的分子恰好是小的极性碎片**，Tanimoto 0.2 只是共享碎片，不是活性证据。

---

## 2. 修正漏斗（Phase 2B）

| 层级 | 规模 | 说明 |
|---|---:|---|
| L0 | 125,075,214 | PubChem 全库 |
| L1 | 102,474,140 | 原 drug-like 过滤 |
| L2 | 1,000,000 | ESOL top 1M（本重筛的输入层） |
| L2b | 192,326 | MW 300–700、cLogP ≤ 5.5 预过滤 |
| L3 | **10,558** | 严格成药性过滤：MW 300–700、heavy atoms ≥ 20、QED ≥ 0.45、单一中性组分、无金属、PAINS = 0、Brenk = 0、TPSA ≤ 150、HBD ≤ 5、HBA ≤ 10、RotB ≤ 10 |
| L4 | 167 / 1,647 / 7 | agonist-like（sim ≥ 0.20）/ anticancer-like（sim ≥ 0.30）/ 两者兼有 |
| L5 | 38 / 47 | 可购买（PubChem vendor = true，top 查询） |
| L6 | 20 / 19 | Track B 新分子配对 / Track C 已知 agonist × 新抗癌分子 |

脚本：`scripts/91_phase2b_strict_rescreen.py`、`92_phase2b_esol1m_strict.py`、`93_phase2b_vendor_flags.py`、`94_wetlab_shortlists.py`。

---

## 3. 三条交付线

### Track A：已知药组合（207 对）— 唯一有药效依据

筛选条件：3 个 human-relevant + systemic + small-molecule STING agonist × 69 个 broad-spectrum 抗癌药；按 `pair_min_logS` 排序，`pair_mean_logS` 打破平局。

| Agonist | logS ago | 推荐抗癌药（按 mean 排序，前 3） | pair_min | pair_mean |
|---|---:|---|---:|---:|
| SR-717 | −2.46 | Hydroxyurea、Vinorelbine、Thiotepa | −2.46 | −0.67、−1.17、−1.23 |
| diABZI | −3.30 | Hydroxyurea、Vinorelbine、Thiotepa | −3.30 | −1.09、−1.59、−1.65 |
| STING agonist-1 | −4.95 | Hydroxyurea、Vinorelbine、Thiotepa | −4.95 | −1.92、−2.42、−2.47 |

**能说的话：** 组分是已知 STING agonist / 已知抗癌药，药效有文献依据；组合的联合药效未测。
**不能说的话：** 这些组合已经被证明有协同药效。

完整 207 对：`results/metrics/wetlab_trackA_known_pairs.csv`。

### Track B：10^8 新分子配对（20 对）— hypothesis

| Rank | Agonist CID / 结构名 | sim ago | Anticancer CID / 结构名 | sim anti | nearest anti | min ESOL |
|---:|---|---:|---|---:|---|---:|
| 1 | 110305509 / 2-(2-methoxyethylsulfonylamino)-N-(2-morpholin-4-ylethyl)acetamide | 0.247 | 165142 / Theophylline 9-riboside | 0.519 | Azacitidine | −0.085 |
| 2 | 110625325 / N-(2-morpholin-4-ylethyl)-2-(propylsulfamoylamino)acetamide | 0.215 | 165142 / Theophylline 9-riboside | 0.519 | Azacitidine | −0.085 |
| 3 | 110305509 | 0.247 | 175677248 / Adenosine, 1-methoxy-N-methyl- | 0.542 | Nelarabine | −0.258 |
| 4 | 154803147 / 2,5-dimethyl-N-[2-oxo-2-(2-sulfamoylethylamino)ethyl]pyrazole-3-carboxamide | 0.221 | 175677248 | 0.542 | Nelarabine | −0.258 |
| 5 | 110305509 | 0.247 | 3007912 / floxuridine 类似物 | 0.623 | Floxuridine | −0.322 |
| 6 | 179238942 | 0.230 | 3007912 | 0.623 | Floxuridine | −0.322 |
| 7 | 110305509 | 0.247 | 54028992 / cytarabine 类似物 | 0.620 | Cytarabine | −0.332 |
| 8 | 110305509 | 0.247 | 133548358 / cytarabine 类似物 | 0.620 | Cytarabine | −0.332 |

**能说的话：** 来自 10^8 真实分子漏斗的成药性候选；两端均可购买；溶解度是预测值。
**不能说的话：** 这些是 STING agonist / 抗癌药；它们有药效。ChEMBL 0 条、PubChem 0 个 active assay。

完整 20 对：`results/metrics/wetlab_trackB_novel_pairs.csv`。

### Track C：已知 agonist × 新抗癌分子（19 对）— 最推荐的探索线

| Rank | Agonist | Anticancer CID / 结构名 | sim anti | nearest anti | ESOL |
|---:|---|---|---:|---|---:|
| 1 | SR-717 | 165142 / Theophylline 9-riboside | 0.519 | Azacitidine | −0.085 |
| 2 | diABZI | 165142 | 0.519 | Azacitidine | −0.085 |
| 3 | SR-717 | 175677248 / adenosine 类似物 | 0.542 | Nelarabine | −0.258 |
| 4 | diABZI | 175677248 | 0.542 | Nelarabine | −0.258 |
| 5 | SR-717 | 3007912 / floxuridine 类似物 | 0.623 | Floxuridine | −0.322 |
| 6 | diABZI | 3007912 | 0.623 | Floxuridine | −0.322 |
| 7 | SR-717 | 54028992 / cytarabine 类似物 | 0.620 | Cytarabine | −0.332 |
| 8 | SR-717 | 133548358 / cytarabine 类似物 | 0.620 | Cytarabine | −0.332 |

**能说的话：** agonist 侧是真实的、可购买的 STING agonist；抗癌侧来自 10^8 筛选，是 hypothesis。
**不能说的话：** 新抗癌分子已有药效；组合有协同。

完整 19 对：`results/metrics/wetlab_trackC_hybrid_pairs.csv`。

---

## 4. 湿实验建议

### 4.1 优先级

1. **先做 Track A**（3–5 对）：SR-717 + Hydroxyurea、diABZI + Hydroxyurea、STING agonist-1 + Hydroxyurea；再加 1–2 个机制不同的抗癌药（Vinorelbine、Cytarabine）。这是唯一能解释「STING agonist + 抗癌药」的干净实验。
2. **平行做 Track C**（3–5 对）：SR-717 或 diABZI + CID 165142 / 175677248 / 3007912 / 54028992。用于探索 10^8 新抗癌分子；即使抗癌侧无效，也能得到「agonist 有活性、组合无增强」的阴性结果。
3. **Track B 暂不作为主实验**：两端都是 hypothesis，失败时无法归因。

### 4.2 实验矩阵

- STING 通路：THP-1 或 HEK293-STING 的 IFN-β reporter / IRF3 磷酸化； agonist 单独、抗癌药单独、组合。
- 抗癌活性：至少 2 个肿瘤细胞系（广谱要求），CTB/CTG 或 IncuCyte；计算 Chou-Talalay CI。
- 溶解度：实测 shake-flask/HPLC（至少对最终 3–5 对），验证预测值。
- 稳定性：PBS/血浆 24–72 h；如做前药，另测释放。
- 对照：vehicle、STING 抑制剂（H-151）或 STING KO、已知 agonist 阳性对照。

### 4.3 采购

- Track A 的 3 个 agonist 和 69 个抗癌药：PubChem vendor = true 已核对；具体货号/纯度需下单前确认。
- Track C 的新抗癌分子：PubChem vendor = true 已核对（top 47 中）；价格/库存需询价。
- Track B 的 agonist-like 分子：38 个 vendor = true；但结构相似度只有 0.2–0.29，建议只作为备选。

---

## 5. 论文可写 / 不可写

**可以写：**

> We assembled 207 combinations of known STING agonists and known broad-spectrum anticancer drugs and ranked them by predicted aqueous solubility. Separately, a corrected 10^8-molecule screen yielded 10,558 drug-like molecules, from which 20 novel hypothesis pairs were prioritized.

**不可以写：**

- 「81 对有药效」；
- 「81 个新 STING agonist」；
- 「10^8 筛出了有药效的新分子」。

10^8 过程本身是完整的：125,075,214 → 102,474,140 → 1,000,000 → 10,558。问题只在**活性证据**，不在筛选规模。

---

## 6. 文件

| 文件 | 内容 |
|---|---|
| `results/metrics/wetlab_trackA_known_pairs.csv` | 207 个已知药组合 |
| `results/metrics/wetlab_trackB_novel_pairs.csv` | 20 个新分子配对 |
| `results/metrics/wetlab_trackC_hybrid_pairs.csv` | 19 个已知 agonist × 新抗癌分子 |
| `results/metrics/phase2_candidate_evidence.csv` | 81 对 66 个分子的证据 |
| `results/metrics/phase2_wetlab_shortlist_summary.json` | 81 对筛选汇总（0 通过） |
| `results/metrics/phase2b_esol1m_druglike.csv` | 10,558 个严格 drug-like 分子 |
| `results/metrics/phase2b_vendor_flags.csv` | 420 个候选的可购买性 |
| `scripts/89`–`94` | 证据核查、短名单、重筛、采购核查 |

---

## 7. 限制

- 溶解度多为预测值（ESOL / Chemprop 校准），不是实测。
- 活性分类是 Morgan/Tanimoto similarity prior（结构相似先验），不是活性证明。
- PubChem vendor boolean 只表示「至少一个 vendor」，不代表有货/价格/纯度。
- 组合药效、协同、稳定性均未测。
- 1M ESOL 层本身有溶解度偏倚；严格过滤只能缓解，不能完全消除。
