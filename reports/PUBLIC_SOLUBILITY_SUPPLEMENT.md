# 公开溶解度数据补充（修正解析）

**日期：** 2026-12-09
**来源：** AqSolDB + PubChem PUG View + ChEMBL
**换算：** logS = log10(mol/L)；多值取中位数；过滤 [-15, 0]（>1 M 视为单位/录入异常）。
**修正：** 第一版把 `mg/mL` 里的 `m` 误读成 `M`，已修正；PubChem 中含甲醇/乙醇/氯仿/DMSO/DMF/NaOH/HCl 等非水条件的字符串被剔除。

## 0. 覆盖变化

| 指标 | 数量 |
|---|---:|
| 药物总数 | 174 |
| AqSolDB 覆盖 | 21 |
| PubChem 新增（有可用数值） | 72 |
| ChEMBL 新增（有可用数值） | 48 |
| 任一来源有补充值 | 96 |
| 最终有实验/文献值 | 117 |

按类别：

| 类别 | n | AqSolDB | PubChem | ChEMBL | 有任意实验值 |
|---|---:|---:|---:|---:|---:|
| STING agonist | 16 | 0 | 0 | 1 | 1 |
| anticancer | 158 | 21 | 72 | 47 | 116 |

## 1. 有补充值的药物

| 类别 | 药物 | AqSolDB | PubChem | ChEMBL | 最终值 | 来源 |
|---|---|---|---|---|---|---|
| STING agonist | MSA-2 | nan | nan | -3.84 | -3.84 | ChEMBL (median) |
| anticancer | 5-Fluorouracil | -1.07 | nan | nan | -1.07 | AqSolDB |
| anticancer | 6-Mercaptopurine | -2.95 | nan | nan | -2.95 | AqSolDB |
| anticancer | 6-Thioguanine | -3.31 | nan | nan | -3.31 | AqSolDB |
| anticancer | Adagrasib | nan | nan | -3.03 | -3.03 | ChEMBL (median) |
| anticancer | Afatinib | nan | nan | -3.98 | -3.98 | ChEMBL (median) |
| anticancer | Alpelisib | nan | nan | -4.28 | -4.28 | ChEMBL (median) |
| anticancer | Altretamine | -3.36 | nan | nan | -3.36 | AqSolDB |
| anticancer | Anastrozole | nan | -3.21 | nan | -3.21 | PubChem (median) |
| anticancer | Arsenic trioxide | nan | -1.07 | nan | -1.07 | PubChem (median) |
| anticancer | Axitinib | nan | -6.29 | -6.30 | -6.29 | PubChem + ChEMBL (median) |
| anticancer | Azacitidine | nan | -1.35 | -0.44 | -1.30 | PubChem + ChEMBL (median) |
| anticancer | Belinostat | nan | nan | -3.25 | -3.25 | ChEMBL (median) |
| anticancer | Bexarotene | nan | -6.37 | nan | -6.37 | PubChem (median) |
| anticancer | Bicalutamide | nan | -4.67 | nan | -4.67 | PubChem (median) |
| anticancer | Bleomycin | nan | -4.70 | nan | -4.70 | PubChem (median) |
| anticancer | Bortezomib | nan | -2.00 | nan | -2.00 | PubChem (median) |
| anticancer | Brigatinib | nan | nan | -3.08 | -3.08 | ChEMBL (median) |
| anticancer | Busulfan | -2.27 | nan | nan | -2.27 | AqSolDB |
| anticancer | Cabozantinib | nan | nan | -5.28 | -5.28 | ChEMBL (median) |
| anticancer | Capecitabine | nan | -2.15 | nan | -2.15 | PubChem (median) |
| anticancer | Carmustine | -1.73 | nan | nan | -1.73 | AqSolDB |
| anticancer | Ceritinib | nan | nan | -4.62 | -4.62 | ChEMBL (median) |
| anticancer | Chlorambucil | -3.40 | nan | nan | -3.40 | AqSolDB |
| anticancer | Cladribine | nan | -1.65 | nan | -1.65 | PubChem (median) |
| anticancer | Clofarabine | nan | -1.79 | nan | -1.79 | PubChem (median) |
| anticancer | Crizotinib | nan | nan | -3.59 | -3.59 | ChEMBL (median) |
| anticancer | Cyclophosphamide | -0.81 | nan | nan | -0.81 | AqSolDB |
| anticancer | Cytarabine | nan | -0.74 | nan | -0.74 | PubChem (median) |
| anticancer | Dacarbazine | nan | -2.76 | nan | -2.76 | PubChem (median) |
| anticancer | Dacomitinib | nan | -2.67 | -5.17 | -3.92 | PubChem + ChEMBL (median) |
| anticancer | Dactinomycin | nan | -3.15 | nan | -3.15 | PubChem (median) |
| anticancer | Darolutamide | nan | nan | -4.61 | -4.61 | ChEMBL (median) |
| anticancer | Dasatinib | nan | -4.58 | nan | -4.58 | PubChem (median) |
| anticancer | Daunorubicin | nan | -2.09 | nan | -2.09 | PubChem (median) |
| anticancer | Decitabine | nan | -1.62 | nan | -1.62 | PubChem (median) |
| anticancer | Dexamethasone | -3.64 | nan | nan | -3.64 | AqSolDB |
| anticancer | Diethylstilbestrol | -4.35 | nan | nan | -4.35 | AqSolDB |
| anticancer | Docetaxel | nan | -4.80 | -5.43 | -5.12 | PubChem + ChEMBL (median) |
| anticancer | Doxorubicin | nan | -2.20 | -2.43 | -2.43 | PubChem + ChEMBL (median) |
| anticancer | Duvelisib | nan | -2.62 | nan | -2.62 | PubChem (median) |
| anticancer | Epirubicin | nan | -2.66 | nan | -2.66 | PubChem (median) |
| anticancer | Erlotinib | nan | -3.82 | -4.70 | -4.70 | PubChem + ChEMBL (median) |
| anticancer | Estramustine | nan | -6.06 | nan | -6.06 | PubChem (median) |
| anticancer | Etoposide | nan | -2.89 | -4.24 | -3.71 | PubChem + ChEMBL (median) |
| anticancer | Exemestane | nan | -4.64 | nan | -4.64 | PubChem (median) |
| anticancer | Fedratinib | nan | -5.12 | nan | -5.12 | PubChem (median) |
| anticancer | Floxuridine | nan | -0.78 | nan | -0.78 | PubChem (median) |
| anticancer | Flutamide | nan | -4.69 | -4.14 | -4.14 | PubChem + ChEMBL (median) |
| anticancer | Fulvestrant | nan | nan | -4.95 | -4.95 | ChEMBL (median) |
| anticancer | Gefitinib | nan | -4.22 | -5.19 | -5.05 | PubChem + ChEMBL (median) |
| anticancer | Gemcitabine | nan | -1.07 | nan | -1.07 | PubChem (median) |
| anticancer | Gilteritinib | nan | -2.74 | nan | -2.74 | PubChem (median) |
| anticancer | Hydroxyurea | 1.12 | nan | nan | 1.12 | AqSolDB |
| anticancer | Ibrutinib | nan | nan | -4.64 | -4.64 | ChEMBL (median) |
| anticancer | Idarubicin | nan | -2.81 | nan | -2.81 | PubChem (median) |
| anticancer | Idelalisib | nan | -3.12 | nan | -3.12 | PubChem (median) |
| anticancer | Ifosfamide | nan | -1.24 | nan | -1.24 | PubChem (median) |
| anticancer | Imatinib | nan | -4.53 | -4.51 | -4.52 | PubChem + ChEMBL (median) |
| anticancer | Irinotecan | nan | -3.74 | -2.69 | -2.84 | PubChem + ChEMBL (median) |
| anticancer | Ivosidenib | nan | -2.77 | nan | -2.77 | PubChem (median) |
| anticancer | Lapatinib | nan | -4.42 | -5.46 | -5.39 | PubChem + ChEMBL (median) |
| anticancer | Lenalidomide | nan | -2.71 | -3.34 | -2.71 | PubChem + ChEMBL (median) |
| anticancer | Letrozole | nan | -3.55 | nan | -3.55 | PubChem (median) |
| anticancer | Lomustine | -3.37 | nan | nan | -3.37 | AqSolDB |
| anticancer | Mechlorethamine | -1.11 | nan | nan | -1.11 | AqSolDB |
| anticancer | Melphalan | nan | -2.71 | nan | -2.71 | PubChem (median) |
| anticancer | Methotrexate | nan | -2.66 | -3.40 | -3.03 | PubChem + ChEMBL (median) |
| anticancer | Methylprednisolone | -3.49 | nan | nan | -3.49 | AqSolDB |
| anticancer | Midostaurin | nan | -2.76 | nan | -2.76 | PubChem (median) |
| anticancer | Mitomycin C | nan | -1.56 | nan | -1.56 | PubChem (median) |
| anticancer | Mitotane | -6.51 | nan | nan | -6.51 | AqSolDB |
| anticancer | Mitoxantrone | -1.84 | nan | nan | -1.84 | AqSolDB |
| anticancer | Nelarabine | nan | -1.33 | nan | -1.33 | PubChem (median) |
| anticancer | Nilotinib | nan | -5.42 | -5.96 | -5.69 | PubChem + ChEMBL (median) |
| anticancer | Nilutamide | nan | -4.88 | -3.80 | -3.80 | PubChem + ChEMBL (median) |
| anticancer | Niraparib | nan | nan | -2.66 | -2.66 | ChEMBL (median) |
| anticancer | Olaparib | nan | nan | -3.62 | -3.62 | ChEMBL (median) |
| anticancer | Osimertinib | nan | nan | -3.73 | -3.73 | ChEMBL (median) |
| anticancer | Paclitaxel | nan | -5.19 | -6.39 | -6.33 | PubChem + ChEMBL (median) |
| anticancer | Pacritinib | nan | nan | -3.50 | -3.50 | ChEMBL (median) |
| anticancer | Panobinostat | nan | nan | -1.70 | -1.70 | ChEMBL (median) |
| anticancer | Pazopanib | nan | nan | -5.26 | -5.26 | ChEMBL (median) |
| anticancer | Pentostatin | nan | -0.91 | nan | -0.91 | PubChem (median) |
| anticancer | Pomalidomide | nan | -4.44 | -4.09 | -4.11 | PubChem + ChEMBL (median) |
| anticancer | Prednisolone | -3.18 | nan | nan | -3.18 | AqSolDB |
| anticancer | Prednisone | nan | -3.51 | nan | -3.51 | PubChem (median) |
| anticancer | Procarbazine | nan | -2.86 | nan | -2.86 | PubChem (median) |
| anticancer | Ribociclib | nan | nan | -3.83 | -3.83 | ChEMBL (median) |
| anticancer | Rucaparib | nan | nan | -2.79 | -2.79 | ChEMBL (median) |
| anticancer | SN-38 | nan | nan | -5.93 | -5.93 | ChEMBL (median) |
| anticancer | Sirolimus | nan | -7.84 | -5.55 | -5.72 | PubChem + ChEMBL (median) |
| anticancer | Sorafenib | -6.67 | nan | nan | -6.67 | AqSolDB |
| anticancer | Sotorasib | nan | nan | -3.31 | -3.31 | ChEMBL (median) |
| anticancer | Streptozotocin | nan | -0.90 | nan | -0.90 | PubChem (median) |
| anticancer | Sunitinib | nan | -2.66 | -3.49 | -3.49 | PubChem + ChEMBL (median) |
| anticancer | Talazoparib | nan | nan | -4.35 | -4.35 | ChEMBL (median) |
| anticancer | Tamoxifen | -8.49 | nan | nan | -8.49 | AqSolDB |
| anticancer | Temozolomide | nan | -1.58 | nan | -1.58 | PubChem (median) |
| anticancer | Temsirolimus | nan | -5.64 | nan | -5.64 | PubChem (median) |
| anticancer | Teniposide | nan | -5.05 | nan | -5.05 | PubChem (median) |
| anticancer | Thalidomide | -2.68 | nan | nan | -2.68 | AqSolDB |
| anticancer | Thiotepa | 0.00 | nan | nan | 0.00 | AqSolDB |
| anticancer | Topotecan | nan | -2.69 | -2.46 | -2.62 | PubChem + ChEMBL (median) |
| anticancer | Toremifene | nan | -6.00 | nan | -6.00 | PubChem (median) |
| anticancer | Trametinib | nan | -2.79 | -5.28 | -4.03 | PubChem + ChEMBL (median) |
| anticancer | Treosulfan | nan | -0.52 | nan | -0.52 | PubChem (median) |
| anticancer | Tretinoin | nan | -2.48 | nan | -2.48 | PubChem (median) |
| anticancer | Trifluridine | nan | -1.65 | nan | -1.65 | PubChem (median) |
| anticancer | Uramustine | nan | -2.28 | nan | -2.28 | PubChem (median) |
| anticancer | Valrubicin | nan | -9.33 | nan | -9.33 | PubChem (median) |
| anticancer | Vemurafenib | nan | -2.69 | -5.39 | -4.04 | PubChem + ChEMBL (median) |
| anticancer | Venetoclax | nan | nan | -5.62 | -5.62 | ChEMBL (median) |
| anticancer | Vincristine | nan | -4.44 | nan | -4.44 | PubChem (median) |
| anticancer | Vindesine | nan | -4.03 | nan | -4.03 | PubChem (median) |
| anticancer | Vinorelbine | nan | 0.11 | nan | 0.11 | PubChem (median) |
| anticancer | Vorinostat | nan | -3.57 | -3.20 | -3.31 | PubChem + ChEMBL (median) |

## 2. 说明

- PubChem 的 `Solubility` 段常混有“Insoluble”“soluble”等定性描述；只有能解析出数值+单位的才进入中位数。
- ChEMBL 的 assay 条件（PBS、pH 4.5/7.4、水）不统一；中位数只是汇总，具体条件见 `chembl_raw`。
- 很多 PubChem 值是盐/制剂语境，换算用游离碱 MW，可能有偏差。
- 仍然没有配对混合物/共溶解度数据；补充的是单药 logS。

## 3. 输出

- `data/processed/drug_library_public_supplement.csv`
- `results/metrics/public_solubility_supplement_summary.json`
