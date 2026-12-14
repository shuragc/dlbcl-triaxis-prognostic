# Phase 1D Unified Clinical Harmonization QC Report

| Cohort | Total N | Pure DLBCL | R-CHOP-like | With OS | With LymphGen | With Site Domain | With Regional LN | With LDH |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **GSE181063** | 1310 | 1047 | 732 | 1047 | 529 | 5 | 0 | 798 |
| **GSE10846** | 420 | 414 | 233 | 414 | 0 | 414 | 0 | 351 |
| **GSE125966** | 553 | 553 | 553 | 553 | 0 | 0 | 0 | 0 |
| **GSE87371** | 223 | 203 | 189 | 201 | 0 | 0 | 0 | 0 |
| **GSE98588** | 137 | 137 | 85 | 71 | 85 | 0 | 0 | 0 |
| **GSE117556** | 928 | 928 | 928 | 0 | 0 | 0 | 0 | 0 |
| **GSE23501** | 69 | 69 | 65 | 69 | 0 | 69 | 0 | 0 |
| **GSE10524** | 40 | 40 | 0 | 0 | 0 | 40 | 0 | 0 |
| **GSE61578** | 26 | 26 | 0 | 0 | 0 | 26 | 0 | 0 |
| **GSE11392** | 43 | 43 | 0 | 0 | 0 | 43 | 0 | 0 |
| **GSE34771** | 34 | 34 | 0 | 30 | 0 | 34 | 0 | 0 |
| **GSE182362** | 16 | 16 | 0 | 0 | 0 | 16 | 0 | 0 |
| **NCICCR-DLBCL** | 489 | 489 | 240 | 240 | 240 | 0 | 0 | 0 |
| **TCGA-DLBC** | 58 | 58 | 0 | 46 | 0 | 46 | 25 | 0 |
| **CTSP-DLBCL1** | 45 | 45 | 0 | 37 | 0 | 8 | 0 | 0 |

## Cross-Cohort Summary (Pure DLBCL Included)
- **Total harmonized rows**: 4391 (Pure DLBCL: 4102)
- **Site domains**: `{'Nodal_ENI0': 413, 'IP_CNS': 79, 'Nodal': 533, 'GI_Mucosa': 37, 'Other_Extranodal': 26, 'IP_Testis': 26}`
- **Regional LN strata (TCGA-DLBC)**: `{'Superficial_HeadNeck': 12, 'Superficial_Inguinal': 4, 'Deep_Abdominal': 3, 'Superficial_Axilla': 4, 'Deep_Thoracic': 2}`
- **LymphGen / Chapuy mapped labels (before adding full Wright 2020 7-class)**: `{'BN2': 108, 'Other': 367, 'EZB-MYC-': 172, 'MCD': 67, 'ST2': 59, 'Composite': 7, 'EZB-MYC+': 7, 'N1': 23, 'EZB': 22, 'A53': 22}`
- **Serum LDH binary labels**: `{'raised': 703, 'normal': 446}`
