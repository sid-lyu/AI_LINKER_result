# STING agonist × 抗癌药 5 对组合：湿实验研究方案与 AI 筛选依据

**日期：** 2026-12-14
**状态：** 研究方案（planning）；尚未进行 wet lab（湿实验）
**配套数据：** `results/metrics/anticancer_combined_ranked.csv`、`anticancer_combined_pairs.csv`
**配套 AI 章节：** `reports/AI_SCREENING_CHAPTER.md`

---

## 摘要

从 **271 个真实抗癌药 × 3 个已知 STING agonist = 813 个组合**中，按修正后的溶解度排序、机制互补、直接起效、可购买性，选出 **5 对**进入湿实验：

1. SR-717 + Hydroxyurea
2. SR-717 + Treosulfan
3. SR-717 + Cytarabine
4. SR-717 + Streptozotocin
5. diABZI + Hydroxyurea

**AI（模型）在其中的作用：** Chemprop 5-model ensemble（溶解度预测）+ linear calibration（线性校准）+ RDKit 标准化/过滤 + Morgan/Tanimoto 相似度先验，用于**排序和优先级**；抗癌药身份由 ChEMBL 抗癌适应症 + ATC L01/L02 规则门槛保证，不由 AI 预测。**AI 没有预测药效，也没有预测协同**；这 5 对是机制假设，湿实验才能回答“有没有效果/协同”。

**核心边界：** 5 对的组合药效均未验证；本报告提供的是可执行的实验设计，不是疗效结论。

---

## 1. 研究目标与边界

### 1.1 目标

- 验证 5 对“已知 STING agonist + 真实抗癌药”组合在体外的：
  1. STING 通路激活（IFN-β、p-IRF3、CXCL10）；
  2. 肿瘤细胞杀伤（IC50、凋亡、DNA 损伤）；
  3. 是否出现 additive/synergistic（相加/协同）效应。
- 为后续体内实验或候选优化提供优先级。

### 1.2 边界

- **不做**：体内药效、PK/PD、制剂、IND 级安全性。
- **不声称**：5 对已被证明有效或协同；AI 发现了新药。
- **证据等级**：两端药物有文献/临床药效证据；组合是 hypothesis（假设）。

---

## 2. 选对依据

### 2.1 抗癌药主线

| 层级 | 数量 |
|---|---:|
| 156 个已知抗癌药 | 156（全部可购买；69 个 broad-spectrum） |
| ChEMBL 抗癌适应症分子 | 3,307 |
| 有 SMILES 的小分子 | 2,034 |
| 标准化 + MW 过滤 | 1,873 |
| ATC 抗肿瘤药（L01/L02） | 248 |
| 与 156 重叠 | 133 |
| ChEMBL 新增 | 115（110 可购买） |
| **合并真实抗癌药** | **271**（266 可购买；174 个 broad/cytotoxic flag） |

### 2.2 5 对的筛选标准

1. 修正后 Top 10（溶解度校正后）；
2. **直接起效**：排除 CYP 前药（Cyclophosphamide、Ifosfamide、Tegafur 等）；
3. **机制分散**：RNR 抑制、核苷类似物、烷化剂、亚硝基脲；
4. **溶解度可靠**：排除 Vinorelbine（酒石酸盐单位问题）、Thiotepa（AqSolDB 异常值）；
5. **可购买**：PubChem vendor = true。

### 2.3 5 对总表

| # | 组合 | 抗癌药 logS（校正） | 抗癌药溶解度 | Agonist logS（预测） | Agonist 溶解度 | Pair mean | 机制 |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | SR-717 + Hydroxyurea | 0.119 | ~100 mg/mL | −2.457 | ~1.23 mg/mL | −1.169 | RNR 抑制 |
| 2 | SR-717 + Treosulfan | −0.522 | 83.7 mg/mL | −2.457 | ~1.23 mg/mL | −1.489 | 双功能烷化剂 |
| 3 | SR-717 + Cytarabine | −0.745 | 43.8 mg/mL | −2.457 | ~1.23 mg/mL | −1.601 | 核苷类似物 |
| 4 | SR-717 + Streptozotocin | −0.899 | 33.5 mg/mL | −2.457 | ~1.23 mg/mL | −1.678 | DNA 烷化/亚硝基脲 |
| 5 | diABZI + Hydroxyurea | 0.119 | ~100 mg/mL | −3.297 | ~0.43 mg/mL | −1.589 | RNR 抑制 + 强效 STING |

> logS = log10(mol/L)；mg/mL 由 10^logS × MW 换算。SR-717/diABZI 为校准 Chemprop 预测（±10×）；Hydroxyurea 使用文献校正值 0.119（原 AqSolDB 1.119 为 +1 log 异常）。

---

## 3. 组合详解

### 3.1 SR-717 + Hydroxyurea

**SR-717（STING agonist）**

- 非核苷酸小分子 STING agonist（STING 激动剂），结合人 STING，激活 TBK1/IRF3 → IFN-β、CXCL10、IL-6。
- Tool compound（工具化合物），非上市药；文献中常用 1–10 µM。
- 本项目中 logS −2.457（校准预测），约 1.23 mg/mL（锂盐）。

**Hydroxyurea（抗癌药）**

- 抑制 ribonucleotide reductase（核糖核苷酸还原酶），阻断 DNA 合成，S 期停滞。
- 已上市：CML、镰状细胞病、部分实体瘤。
- 溶解度约 100 mg/mL（文献校正值；原 AqSolDB 1.119 为异常）。

**预期效果**

- Hydroxyurea 造成 replication stress（复制压力），可能增加胞质 DNA，理论上与 STING 激活形成正反馈；
- 直接抑制肿瘤细胞增殖 + STING 介导的炎症/免疫激活；
- **最稳的一对**：两端溶解度最好，机制清楚，适合作为锚点。

**风险**

- Hydroxyurea 骨髓抑制；SR-717 全身毒性未知；体外高浓度 SR-717 可能直接杀伤。

### 3.2 SR-717 + Treosulfan

**Treosulfan（抗癌药）**

- 双功能烷化剂（bifunctional alkylator），生理 pH 下自发转化为环氧化物，交联 DNA；不需要 CYP 激活，体外直接起效。
- 已上市/临床：卵巢癌、造血干细胞移植预处理。

**预期效果**

- DNA 交联 → 强 DNA 损伤 → γH2AX、凋亡；
- 损伤 DNA 可能被 cGAS 识别，叠加 STING 激活；
- 适合观察 DNA damage response（DNA 损伤反应）+ STING 的交叉。

**风险**

- 骨髓抑制、生殖毒性；体外浓度需控制。

### 3.3 SR-717 + Cytarabine

**Cytarabine（抗癌药）**

- 胞嘧啶阿拉伯糖苷；磷酸化为 ara-CTP 后掺入 DNA，抑制 DNA 聚合酶，S 期特异性。
- 已上市：AML、ALL、淋巴瘤。

**预期效果**

- S 期杀伤 + STING 炎症；
- 机制干净、临床数据多，适合做“化疗 + STING”的机制验证；
- 与 Hydroxyurea 同属 antimetabolite（抗代谢），但作用点不同（DNA 聚合酶 vs RNR）。

**风险**

- 骨髓抑制；S 期特异性意味着暴露时间很重要，短时间处理可能看不到效果。

### 3.4 SR-717 + Streptozotocin

**Streptozotocin（抗癌药）**

- 葡萄糖-亚硝基脲（glucosamine-nitrosourea），烷化 DNA；同时消耗 NAD/ATP，对胰岛 β 细胞有毒性。
- 已上市：胰腺神经内分泌肿瘤。

**预期效果**

- DNA 烷化 + 代谢应激 + STING；
- 5 对中杀伤最强，但剂量窗口最窄。

**风险**

- 肾毒性、糖尿病风险；溶液不稳定，需新鲜配制、避光；体外浓度需谨慎。

### 3.5 diABZI + Hydroxyurea

**diABZI（STING agonist）**

- 双酰胺苯并咪唑（di-amidobenzimidazole）类 STING agonist，比 SR-717 更强效；但 MW 850、溶解度低（预测 ~0.43 mg/mL）。
- Tool compound，非上市药；文献中常用 0.1–1 µM。

**预期效果**

- 用更强的 STING 激活比较“potency vs 溶解度”的权衡；
- 与第 1 对共用 Hydroxyurea，便于直接比较两个 agonist。

**风险**

- 水相浓度上限 ~0.43 mg/mL；可能需要 DMSO 储备/助溶；高浓度可能沉淀。

---

## 4. 剂量曲线设计

> 以下为**建议起始范围**，不是固定方案；正式实验前需用单药预实验测 IC50，再按 IC50 调整联合曲线。

### 4.1 单药剂量曲线

| 药物 | 储备液 | 建议检测范围 | 点数 | 溶剂 | 备注 |
|---|---|---|---:|---|---|
| SR-717 | 10 mM in DMSO | 0.03–30 µM | 8 | DMSO ≤0.1% | 锂盐；避光；避免反复冻融 |
| diABZI | 10 mM in DMSO | 0.003–10 µM | 8 | DMSO ≤0.1% | 溶解度低；观察沉淀 |
| Hydroxyurea | 1 M in water | 3–3000 µM | 8 | water | 新鲜配制 |
| Cytarabine | 10 mM in water | 0.003–30 µM | 8 | water | S 期特异性；暴露 48–72 h |
| Treosulfan | 100 mM in water | 1–1000 µM | 7 | water | pH 依赖水解；当天配制 |
| Streptozotocin | 100 mM in water | 10–3000 µM | 7 | water/citrate pH 4.5 | 新鲜、避光、冰上操作 |

**曲线拟合：** 4-parameter logistic（4PL）；报告 IC50、Hill slope、R²。

### 4.2 联合剂量设计

**方案 A：固定比例（fixed-ratio）**

- 按单药 IC50 比例配制，例如 SR-717 : chemo = IC50_ago : IC50_chemo；
- 6–8 个稀释点（1/2 或 1/3 系列）；
- 用 Chou-Talalay 计算 combination index（CI）。

**方案 B：棋盘（checkerboard）**

- 5×5 或 6×6 矩阵：agonist 与 chemo 各取 0.1×、0.3×、1×、3×、10× IC50；
- 用于观察协同区间和剂量依赖；
- 计算 CI、ZIP、HSA（至少报告 CI）。

**判读：** CI < 0.9 synergy（协同）；0.9–1.1 additive（相加）；>1.1 antagonism（拮抗）。需注意 CI 模型假设，最好用 2 种方法交叉验证。

### 4.3 细胞模型

| 用途 | 模型 | 说明 |
|---|---|---|
| STING 通路 | HEK293-STING IFN-β reporter | 稳定转染 STING + IFN-β-luc；测 agonist 活性 |
| 细胞因子 | THP-1（人单核细胞） | IFN-β、CXCL10、IL-6 ELISA |
| 肿瘤杀伤 | 2 个 STING-competent 肿瘤细胞系 | 建议 HCT116、A549；先验证 STING 表达 |
| 特异性对照 | STING-low / STING KO 细胞 | 或 H-151 预处理 |
| 免疫协同（可选） | PBMC/DC-T 共培养 | 单独肿瘤细胞系看不到免疫协同 |

### 4.4 时间线

| 时间 | 操作 |
|---|---|
| Day -1 | 铺板（贴壁细胞 5,000–10,000/孔 96-well） |
| Day 0 | 加药；单药曲线 + 联合矩阵 |
| 2–4 h | 收 p-IRF3/p-TBK1（Western blot） |
| 16–24 h | IFN-β reporter / ELISA；CXCL10 |
| 24–48 h | Annexin V/PI；γH2AX；细胞周期 |
| 48–72 h | CellTiter-Glo / CTG；IC50 |
| 72 h | 计算 CI；整理 |

---

## 5. 对照设计

| 对照 | 目的 |
|---|---|
| Vehicle（DMSO ≤0.1% / water） | 排除溶剂毒性 |
| Agonist 单药（每个剂量） | 区分 STING 直接杀伤 |
| Chemo 单药（每个剂量） | 区分化疗直接杀伤 |
| 组合 | 观察 additive/synergy |
| cGAMP 或 ADU-S100（阳性对照） | 确认 STING 通路可用 |
| H-151（STING 抑制剂）预处理 | 确认组合效应依赖 STING |
| STING KO / STING-low 细胞 | 遗传学特异性对照 |
| 未转染 HEK293（reporter 对照） | 排除 reporter 非特异激活 |
| 空白孔（仅培养基） | 背景/污染 |

**重复：** 每条件 3 个技术复孔 × 3 次独立实验（n=3 biological replicates）。

---

## 6. 读数与判读

| 读数 | 方法 | 时间 | 预期/判读 |
|---|---|---|---|
| STING 激活 | IFN-β reporter、p-IRF3、p-TBK1 | 2–24 h | agonist 单独应升高；组合是否更高 |
| 炎症因子 | CXCL10、IL-6、IFN-β ELISA | 24 h | 剂量依赖；组合增强 |
| 细胞活力 | CellTiter-Glo | 48–72 h | IC50；组合左移 |
| 凋亡 | Annexin V/PI、caspase-3 | 24–48 h | 组合增加凋亡 |
| DNA 损伤 | γH2AX | 2–24 h | 化疗/组合升高 |
| 细胞周期 | PI 流式 | 24 h | S 期阻滞（Hydroxyurea/Cytarabine） |
| 协同 | Chou-Talalay CI | 48–72 h | CI < 0.9 为协同 |
| 溶解度验证 | shake-flask/HPLC | 独立 | 验证预测值 |

**统计：** mean ± SD；two-way ANOVA；IC50 95% CI；CI 用 CompuSyn/CalcuSyn。

---

## 7. 风险与预案

| 风险 | 预案 |
|---|---|
| SR-717/diABZI 溶解/沉淀 | 先用 DMSO 储备，最终 DMSO ≤0.1%；镜下检查沉淀 |
| Streptozotocin 降解 | 当天新鲜配制，pH 4.5 柠檬酸缓冲，避光冰上 |
| Treosulfan 水解 | 当天配制，避免碱性条件 |
| 化疗药毒性过强 | 先做单药 IC50，联合从低剂量开始 |
| 细胞系 STING 表达不明 | 先 Western blot 验证 STING/cGAS；选 STING-competent 与 KO 对照 |
| 组合无协同 | 如实报告阴性；AI 优先级仍是有效输出 |
| 支原体/污染 | 常规检测；空白孔对照 |

---

## 8. AI（模型）在其中的作用

### 8.1 AI 做了什么

| 环节 | 模型/方法 | 输出 |
|---|---|---|
| 溶解度预测 | Chemprop 5-model ensemble + linear calibration | 每个 ChEMBL 新药的 logS |
| 标准化/过滤 | RDKit（最大片段、MW、PAINS/Brenk、QED） | 可比较的分子集合 |
| 活性先验 | Morgan fingerprint / Tanimoto | 与已知 agonist/抗癌药的相似度（仅先验） |
| 排序 | 规则 + 预测 logS | 271 个抗癌药的溶解度榜 |
| 数据审计 | 模型预测 vs 实验值交叉检查 | 发现 Hydroxyurea/Vinorelbine/Thiotepa 异常值 |

### 8.2 AI 没有做什么

- **没有预测 STING 激动活性**：没有 STING activity model（活性模型）；agonist 身份来自已知文献分子。
- **没有预测抗癌药效**：抗癌药身份来自 156 已知药 + ChEMBL 抗癌适应症 + ATC L01/L02 规则门槛。
- **没有预测协同**：没有 combination model（组合模型）；5 对是机制假设。
- **没有替代湿实验**：AI 只做 prioritization（优先级排序）。

### 8.3 模型性能

- Chemprop 在 AqSolDB test 上 RMSE ≈ **0.975**；
- 在 114 个有实验值的药物上，raw Chemprop RMSE **1.22**，linear calibration **1.18**，R² **0.55**，Spearman **0.73**；
- 校准参数：slope **0.8044**，intercept **−0.4795**；
- 预测误差约 ±1 log（10×），因此溶解度只用于排序，不用于精确配方。

### 8.4 一个重要的负结果

早期的 81 对（Phase 2）采用“先按溶解度取 top → 事后标活性”的顺序，结果全部是 MW 155–303 的 fragment（片段），ChEMBL 0 条、STING 活性 0 条。这证明：**溶解度优先会把药物筛成碎片**。修正后的顺序是“抗癌药身份/活性硬门槛 → 成药性 → 溶解度排序 → 配对”。这一段负结果对论文的方法学讨论很重要。

---

## 9. 结论

- 5 对是“真实 STING agonist + 真实抗癌药”的组合，机制互补、溶解度可行、可购买；
- 预期效果是 STING 通路激活 + 化疗杀伤，可能有 additive/synergistic 效应，但**未验证**；
- AI 的作用是**排序和优先级**：把 271 × 3 = 813 对缩小到 5 对，并做溶解度预测与数据审计；不是药效预测；
- 湿实验应优先做 SR-717 + Hydroxyurea 和 diABZI + Hydroxyurea 两个锚点，再平行做 Treosulfan/Cytarabine/Streptozotocin 三对。

---

## 10. 附录

### 10.1 文件

| 文件 | 内容 |
|---|---|
| `reports/ANTICANCER_DRUG_SCREEN.md` | 抗癌药主线筛选报告（含溶解度审计） |
| `reports/AI_SCREENING_CHAPTER.md` | 论文用 AI 筛选章节 |
| `results/metrics/anticancer_combined_ranked.csv` | 271 个抗癌药总榜 |
| `results/metrics/anticancer_combined_pairs.csv` | 813 对组合 |
| `results/metrics/chembl_anticancer_expanded_vendor.csv` | 248 个 ChEMBL 抗肿瘤药 + vendor |
| `scripts/95`–`100` | 排序、ChEMBL 抓取、Chemprop 打分、vendor、合并、溶解度审计 |

### 10.2 缩写

- STING：stimulator of interferon genes（干扰素基因刺激蛋白）
- RNR：ribonucleotide reductase（核糖核苷酸还原酶）
- IFN-β：interferon-beta（干扰素 β）
- CI：combination index（联合指数）
- logS：log10 aqueous solubility（水溶性，mol/L）
- CTG：CellTiter-Glo（细胞活力检测）
- H-151：STING 小分子抑制剂
