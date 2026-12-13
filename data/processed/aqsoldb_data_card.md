# AqSolDB data card

**Created (UTC):** 2026-11-30T17:09:07.819817+00:00
**Source file:** `data/raw/aqsoldb/data_curated.csv`
**Source SHA256:** `363a42a4e4ea8e6039758146d34efdd95cde2da81c665316cacc1869e0a805ed`
**Clean file:** `data/processed/aqsoldb_clean.csv`
**Clean SHA256:** `4f4fa0210c5e91e35c293ac489db7a4cc900eb7c9b3966667a15dcc092d61277`

## Provenance

- Official dataset DOI: [10.7910/DVN/OVHAW8](https://doi.org/10.7910/DVN/OVHAW8)
- Official landing page: <https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/OVHAW8>
- The CSV used here was downloaded from the official code repository's results folder:
  <https://github.com/mcsorkun/AqSolDB/blob/master/results/data_curated.csv>
- Paper: Sorkun, Khetan & Er, *Scientific Data* 6, 143 (2019), <https://doi.org/10.1038/s41597-019-0151-1>
- License: CC0 1.0

> The Harvard Dataverse endpoint was not directly reachable from the sandbox used for this run; the official GitHub `results/data_curated.csv` was used. The SHA256 above pins the exact file.

## Counts

| Item | Value |
|---|---|
| Input rows | 9982 |
| Valid rows (parsed, non-missing logS) | 9980 |
| Invalid SMILES rows | 2 |
| Missing logS | 0 |
| Unique InChIKey (input) | 9982 |
| Multi-fragment rows (salts/mixtures) | 1098 |
| Acyclic molecules | 2952 |
| Duplicate parent InChIKey rows | 421 |

## Solubility label (logS, mol/L)

| Statistic | Value |
|---|---|
| Mean | -2.89 |
| Median | -2.62 |
| SD | 2.37 |
| Min | -13.17 |
| Max | 2.14 |
| Q1 | -4.33 |
| Q3 | -1.21 |

## Reliability groups

|  | n |
|---|---|
| G1 | 7744 |
| G2 | 235 |
| G3 | 1182 |
| G4 | 183 |
| G5 | 636 |

## Scaffold split

Method: GroupShuffleSplit on Murcko scaffolds (parent molecule; largest carbon-containing fragment).
Acyclic molecules are grouped by parent InChIKey (salt forms of the same parent stay together).
Seed search over `42`–`1041`; selected seed `735`.
Exact 80/10/10 is not enforced because the largest scaffold group is large; forcing exact ratios distorts composition.
Max deviations: row 0.011, logS 0.062, acyclic 0.011, multi-fragment 0.012.

|  | n | pct | logS_mean | logS_median | logS_sd | logS_min | logS_max | mw_mean | n_scaffolds |
|---|---|---|---|---|---|---|---|---|---|
| train | 8095 | 81.11 | -2.90 | -2.58 | 2.38 | -13.17 | 2.14 | 248.28 | 3605 |
| valid | 935 | 9.37 | -2.83 | -2.73 | 2.30 | -12.00 | 1.37 | 253.89 | 451 |
| test | 950 | 9.52 | -2.90 | -2.71 | 2.32 | -9.70 | 1.58 | 260.81 | 451 |

**Scaffold overlap:** train/valid = 0, train/test = 0, valid/test = 0 (all should be 0).

### Largest scaffold groups

- `SCAFFOLD::c1ccccc1`: 1777 rows
- `SCAFFOLD::c1ccc(-c2ccccc2)cc1`: 219 rows
- `SCAFFOLD::c1ccc2ccccc2c1`: 154 rows
- `SCAFFOLD::c1ccc(Oc2ccccc2)cc1`: 139 rows
- `SCAFFOLD::C1CCCCC1`: 119 rows
- `SCAFFOLD::c1ccncc1`: 103 rows
- `SCAFFOLD::c1ccc(Cc2ccccc2)cc1`: 79 rows
- `SCAFFOLD::c1ccc(N=Nc2ccccc2)cc1`: 62 rows
- `SCAFFOLD::O=C1C=C2CCC3C4CCCC4CCC3C2CC1`: 54 rows
- `SCAFFOLD::O=c1cc[nH]c(=O)[nH]1`: 52 rows

## Invalid rows

- `B-1579` / 3-methyl-n-oxidepyridine / `CC1=CC=C[NH++]([O-])[CH-]1` / rdkit_parse_failed
- `B-1866` / n-oxidenicotinic acid / `OC(=O)C1=C[NH++]([O-])[CH-]C=C1` / rdkit_parse_failed

## Notes and caveats

- **Two N-oxide SMILES** in the source file are invalid under RDKit's valence model and were dropped; they are saved in `aqsoldb_invalid.csv` for manual curation.
- **Salts/mixtures:** 1098 rows contain more than one fragment. The parent (largest carbon-containing fragment) is used for scaffolds and parent descriptors; the full SMILES and original row are retained.
- **Parent duplicates:** 421 rows share a parent InChIKey after salt/mixture stripping. They are kept because the measured solubility may refer to different salt forms; deduplicate later if training on parents only.
- **Split is scaffold-disjoint; seed search balances row proportions, logS, acyclic fraction, and multi-fragment fraction.** Actual ratios are reported; exact 80/10/10 was not enforced because it would distort composition.
- **Applicability domain:** AqSolDB is small-molecule data; the MSA-2–SN38 conjugates will be out-of-domain. Use predictions for ranking and attach uncertainty; calibrate experimentally.

## Files

- `data/processed/aqsoldb_clean.csv` — curated rows with `split`
- `data/processed/train.csv`, `valid.csv`, `test.csv`
- `data/processed/scaffold_split_summary.csv`
- `data/processed/scaffold_split_manifest.json`
- `data/processed/aqsoldb_invalid.csv`
- `results/figures/aqsoldb_logS_by_split.png`
