# Tri-Axis Transcriptomic Disentanglement & Prognostic Framework in DLBCL (`dlbcl-triaxis-prognostic`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25173422.svg)](https://doi.org/10.5281/zenodo.25173422)
[![Release](https://img.shields.io/github/v/release/shuragc/dlbcl-triaxis-prognostic)](https://github.com/shuragc/dlbcl-triaxis-prognostic/releases/tag/v1.0.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Reproducible code, locked models, publication figures, supplementary tables, and interactive clinical risk calculator for:**

> *Tri-Axis Transcriptomic Disentanglement of Genetic Subtypes, Anatomic Niche, and Lactate Dehydrogenase–Associated Metabolic Reprogramming Refines Prognosis and Therapeutic Stratification in Diffuse Large B-Cell Lymphoma*

## Authors & Correspondence

- **Chao Guo**\* (ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594); Email: [guochao@cjfh.org.cn](mailto:guochao@cjfh.org.cn))
- **Ya-yue Gao**
- **Zhen-ling Li**

**Affiliation:** Department of Hematology, China-Japan Friendship Hospital  
**Funding:** Not applicable.  
**Conflict of Interest:** No conflict of interest was reported.

---

## Overview

Integrating **15 harmonized open-access bulk DLBCL cohorts ($N = 4,083$ pure DLBCL across six platforms)**, **3 single-cell RNA-seq atlases (64,467 post-QC cells)**, official `LymphoMAP` single-nucleus references, and open `TCGA-DLBC` MAF/ASCAT genomic profiles, this framework disentangles diffuse large B-cell lymphoma (DLBCL) into three biologically orthogonal transcriptomic axes:

1. **Parenchymal Exclusion Filter ($\mathcal{G}_{\mathrm{PEF}}$, 202 genes):** Single-cell–guided, multi-compartment–guarded organ background filter that removes normal brain, testis, and gastrointestinal transcripts while preserving authentic TME markers (`SPP1`, `DCN`, `CLDN5`), preventing a **24.3%** gastrointestinal LymphGen subtype flip rate.
2. **Axis 1 (`LG7-RNA`):** Single-sample Within-Sample Rank-INT 7-dimensional genetic reconstruction achieving held-out **Macro-AUROC = 0.948**, external `GSE117556` `MHG` **AUROC = 0.982**, and direct genomic validation against `TCGA-DLBC` ASCAT FGA ($\rho = 0.444$) and *TP53*/17p loss (**AUROC = 0.837**).
3. **Axis 2 (`Site-TME`):** Within-cohort two-way genotype × site variance partitioning ($N = 224$) identifying six genotype-independent site programs (`FDR < 0.05`) and a genotype-orthogonal immune-privileged adaptation score (**external PCNSL vs. nodal AUROC = 0.927**).
4. **Axis 3 (`LDH-RNA`):** Stage-, extranodal-, and genotype-adjusted Warburg glycolysis (`HK2`/`HK1`/`TKT`/`PLIN2`) and T-cell desertification (`IL7R`/`CD3G`/`CD28`/`CTLA4`) program validating across four external cohorts (`GSE10846 >3× ULN` **AUROC = 0.760**), independently predicting OS beyond clinical serum LDH (**HR = 1.360, $p = 7.57 \times 10^{-8}$**) and IPI (**HR = 1.222, $p = 0.0022$**), and resolving high-LDH R-CHOP patients ($n = 619$) into **Bulk-Driven High** (5-year OS **68.5%**) versus **Concordant High** (**53.3%**, HR = **1.59**, $p = 3.81 \times 10^{-4}$).
5. **Hierarchical Ridge `TriAxisScore` (Zero-Test-Peeking Platform-Anchored):** Validates without refitting in **5/5 independent external R-CHOP cohorts ($N = 1,105$, HR = 1.773, $p = 6.26 \times 10^{-23}$, C-index = 0.651, 5-year OS 87.2% vs. 58.6%)**, improves zero-refit risk stratification beyond IPI (**0.678 → 0.708**, $P_{\mathrm{LRT}} = 9.72 \times 10^{-12}$), exact NCCN-IPI (**0.723 → 0.776**, $P_{\mathrm{LRT}} = 3.02 \times 10^{-5}$), COO, a 4-class `LGsig`-like proxy, and strict nested-CV Ridge DNA LymphGen 7-class (**0.719 vs. 0.682**, $P_{\mathrm{LRT}} = 4.46 \times 10^{-5}$).

---

## Repository Structure

| Path | Description |
| :--- | :--- |
| `scripts/phase1_*` | Open-access GEO/GDC data download, clinical QC harmonization, Wright et al. (2020) LymphGen merging, and cross-platform expression standardization |
| `scripts/phase2_*` | Single-cell PCNSL/Nodal/CSF Harmony integration, 202-gene $\mathcal{G}_{\mathrm{PEF}}$ purification, bulk contamination audit, and `LymphoMAP` scoring |
| `scripts/phase3_*` | Axis 1 (`LG7-RNA` + `TCGA-DLBC` MAF/ASCAT validation), Axis 2 (`Site-TME` two-way variance partitioning & biopsy-site drift), and Axis 3 (`LDH-RNA` & 2×2 discordance) |
| `scripts/phase4_*` | Zero-test-peeking platform-reference anchoring, Hierarchical Ridge `TriAxisScore` training/validation, zero-refit M0–M4 benchmarks, calibration, DCA, and target landscape |
| `scripts/phase5_*` | Strictly-external & nested-CV head-to-head model comparison, publication figure polishing, Supplementary Tables Excel builder, and interactive HTML calculator builder |
| `data_processed/prognostic/triaxis_cox_models.rds` | Locked Hierarchical Ridge `TriAxisScore` coefficients, cutoffs, and frozen platform-reference anchors |
| `data_processed/singlecell/PEF_exclusion_genes.csv` | Purified 202-gene Parenchymal Exclusion Filter ($\mathcal{G}_{\mathrm{PEF}}$) |
| `results/` | Verified Phase 2–4 CSV outputs and publication-grade figures (Figures 1–8 + Supplemental Figure S1, PDF & 300 dpi PNG) |
| `manuscript/Supplementary_Tables_S1_to_S13.xlsx` | Complete styled 14-sheet Supplementary Tables S1–S13 workbook |
| `manuscript/TriAxis_DLBCL_Interactive_Clinical_Report.html` | Self-contained offline interactive clinical explorer and exact 23-term Ridge `TriAxisScore` risk calculator *(Research Use Only)* |
| `manuscript/TRIPOD_AI_Checklist.md` | Complete TRIPOD+AI (2024) reporting checklist |

> **Note on Raw Data:** Multi-gigabyte raw public expression matrices (`data_raw/`, intermediate `.rds`/`.tsv.gz` matrices) are excluded from GitHub to stay lightweight and comply with public redistribution norms; every dataset is 100% open-access via NCBI GEO (`GSE181063`, `GSE117556`, `GSE125966`, `GSE10846`, `GSE87371`, `GSE98588`, `GSE23501`, `GSE11392`, `GSE10524`, `GSE34771`, `GSE61578`, `GSE182362`, `GSE182434`, `GSE181304`, `GSE175510`) and NCI GDC (`NCICCR-DLBCL`, `TCGA-DLBC`, `CTSP-DLBCL1`) using `scripts/phase1_*`.

---

## Requirements

- **R ≥ 4.3** (tested on R 4.6.2): `data.table`, `survival`, `glmnet`, `pROC`, `timeROC`, `limma`, `edgeR`, `GSVA`, `Seurat`, `harmony`, `ggplot2`, `patchwork`, `openxlsx`
- **Python ≥ 3.10** (tested on Python 3.11): standard library + `pandas` (for Phase 1 clinical harmonization and Phase 5 HTML report generation)

## Citation

If you use this code, locked models, 202-gene $\mathcal{G}_{\mathrm{PEF}}$, or interactive clinical risk calculator, please cite:

> Guo C, Gao Y-y, Li Z-l. *Tri-Axis Transcriptomic Disentanglement of Genetic Subtypes, Anatomic Niche, and LDH-Associated Metabolic Reprogramming in DLBCL* (v1.0.0). Zenodo. 2026. https://doi.org/10.5281/zenodo.25173422

- **Version `v1.0.0` DOI:** [10.5281/zenodo.25173422](https://doi.org/10.5281/zenodo.25173422)
- **All-Versions Concept DOI:** [10.5281/zenodo.25173421](https://doi.org/10.5281/zenodo.25173421)
- **Zenodo Record:** [https://zenodo.org/records/25173422](https://zenodo.org/records/25173422)

## License

This repository is licensed under the **MIT License**. See [LICENSE](LICENSE) for details.
